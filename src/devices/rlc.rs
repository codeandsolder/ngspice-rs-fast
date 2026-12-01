//! Resistor, capacitor and inductor — the first porting targets.
//!
//! Static and state-independent dynamic operators feed linear DC/AC through
//! [`Device::assemble_linear`]. Separately,
//! [`Device::stamp`] implements the SPICE trap/Gear companion models for C and
//! L from accepted charge/flux history (roadmap M3); the two paths never mix.
//! Each type follows its C counterpart:
//!
//! | Rust | C parser | C stamping |
//! | --- | --- | --- |
//! | [`Resistor`] | `src/spicelib/parser/inp2r.c` | `src/spicelib/devices/res/resload.c` |
//! | [`Capacitor`] | `src/spicelib/parser/inp2c.c` | `src/spicelib/devices/cap/capload.c` |
//! | [`Inductor`] | `src/spicelib/parser/inp2l.c` | `src/spicelib/devices/ind/indload.c` |
//!
//! Fields hold the supplied scalar values. [`crate::devices::passive`] projects bounded
//! model geometry, TC1/TC2, TEMP/TNOM, scale and multiplicity into effective
//! scalars before delegating here. Literal factory support is unchanged;
//! behavioural values, AC-only resistance and other advanced setters error
//! explicitly rather than silently modifying or omitting physics.

use crate::maths::{Coefficients, Companion};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

use crate::devices::noise::{
    CELSIUS_TO_KELVIN, DeviceNoise, FlickerLaw, NoiseContext, NoiseFamily, NoiseKind, NoiseSource,
};
use crate::devices::traits::{AnalysisMode, Device, StampContext};

/// State slots of a capacitor (`CAPqcap`, `CAPccap`) or inductor
/// (`INDflux`, `INDvolt`): the integrated quantity and its derivative.
pub(super) const QUANTITY: usize = 0;
pub(super) const REACTIVE_STATE_COUNT: usize = 2;
const DERIVATIVE: usize = 1;

/// Both the supplied initial coordinate and its stored charge or flux must
/// be representable. Zero and signed coefficients retain their native law.
pub(super) fn valid_linear_storage_initial(coefficient: Real, initial: Option<Real>) -> bool {
    coefficient.is_finite()
        && initial.is_none_or(|value| value.is_finite() && (coefficient * value).is_finite())
}

/// The coefficients of a companion transient load, checked against the mode.
fn companion_coefficients<'a>(
    context: &StampContext<'a>,
    name: &str,
) -> SpiceResult<&'a Coefficients> {
    let AnalysisMode::Transient { dt, .. } = context.mode else {
        return Err(SpiceError::circuit(format!(
            "{name}: companion stamping needs a transient load"
        )));
    };
    let coefficients = context.integration.ok_or_else(|| {
        SpiceError::circuit(format!(
            "{name}: companion transient load without integration coefficients"
        ))
    })?;
    // These must be the very same trial timestep, not merely close.
    if coefficients.dt().partial_cmp(&dt) != Some(std::cmp::Ordering::Equal) {
        return Err(SpiceError::circuit(format!(
            "{name}: load timestep {dt} differs from integration timestep {}",
            coefficients.dt()
        )));
    }
    Ok(coefficients)
}

/// Integrates one element as `NIintegrate` does: `quantity` is the trial
/// charge/flux and `capacitance` the C or L it was derived with. Reads only
/// accepted history and touches nothing.
/// `(MODEINITTRAN, MODEINITPRED)` of a transient load.
fn transient_phase(context: &StampContext<'_>) -> (bool, bool) {
    let predict = context.states.phase() == crate::devices::IterationPhase::Predict;
    let initial = predict && context.states.initial_transient();
    (initial, predict && !initial)
}

fn integrate(
    context: &StampContext<'_>,
    coefficients: &Coefficients,
    quantity: Real,
    capacitance: Real,
    name: &str,
) -> SpiceResult<Companion> {
    // Composed devices may own additional non-reactive slots after this
    // pair. The shared scalar load reads/writes only its first two slots.
    if context.states.len() < REACTIVE_STATE_COUNT {
        return Err(SpiceError::circuit(format!(
            "{name}: companion load without its two state slots"
        )));
    }
    let needed = coefficients.charge_history_len();
    let mut history = crate::maths::integrator::ChargeHistory::new(quantity);
    for age in 1..=needed {
        history.push(context.states.accepted(age, QUANTITY).ok_or_else(|| {
            SpiceError::circuit(format!(
                "{name}: order {} needs {needed} accepted point(s), have {}",
                coefficients.order(),
                context.states.depth()
            ))
        })?)?;
    }
    let previous = if coefficients.needs_previous_derivative() {
        Some(
            context
                .states
                .accepted(1, DERIVATIVE)
                .ok_or_else(|| SpiceError::circuit(format!("{name}: no accepted derivative")))?,
        )
    } else {
        None
    };
    coefficients.integrate(&history, previous, capacitance)
}

/// Records a DC point's charge/flux with zero derivative, when the load
/// tracks state (the transient operating point, C `MODETRANOP`).
fn record_dc_state(context: &mut StampContext<'_>, quantity: Real) -> SpiceResult<()> {
    if context.states.is_empty() {
        return Ok(());
    }
    if !quantity.is_finite() {
        return Err(SpiceError::circuit("nonfinite charge/flux at DC"));
    }
    context.states.set(QUANTITY, quantity)?;
    context.states.set(DERIVATIVE, 0.0)
}

/// Thermal source law independent of the electrical conductance stamp.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum ThermalConductance {
    /// Preserve the reference resistor's signed density arithmetic.
    #[default]
    Signed,
    /// Use the magnitude of the electrical conductance.
    Magnitude,
    /// A physical generator with negative conductance has undefined PSD.
    Nonnegative,
}

impl ThermalConductance {
    fn evaluate(self, conductance: Real) -> SpiceResult<Real> {
        match self {
            Self::Signed => Ok(conductance),
            Self::Magnitude => Ok(conductance.abs()),
            Self::Nonnegative if conductance >= 0. => Ok(conductance),
            Self::Nonnegative => Err(SpiceError::circuit(
                "undefined thermal noise of negative physical conductance",
            )),
        }
    }
}

/// A resistor's `.noise` description (`resnoise.c`, with the `ressetup.c`
/// defaults): the `noisy` switch, the flicker law
/// `m KF abs(I/m)^AF / (area f^EF)` and the noise temperature.
#[derive(Debug, Clone, PartialEq)]
pub struct ResistorNoise {
    /// C `RESnoisy`: `false` (`noisy=0`) removes the resistor from `.noise`
    /// entirely, names included. Default `true`.
    pub noisy: bool,
    /// Thermal generator law, independent of signed electrical impedance.
    pub thermal_conductance: ThermalConductance,
    /// Flicker coefficient `KF` (default 0, no flicker noise).
    pub kf: Real,
    /// Flicker current exponent `AF` (default 1).
    pub af: Real,
    /// Flicker frequency exponent `EF` (default 1).
    pub ef: Real,
    /// C `RESeffNoiseArea`: `(L - 2 SHORT)^LF (W - 2 NARROW)^WF` when the
    /// instance gives `l` or `w`, else 1.
    pub area: Real,
    /// The parallel multiplier `m` (default 1).
    pub multiplicity: Real,
    /// Instance `temp=` in Celsius; `None` for the circuit temperature.
    pub temperature: Option<Real>,
    /// The model name; `None` for C's default resistor model (a literal resistor).
    pub model: Option<String>,
}

impl Default for ResistorNoise {
    fn default() -> Self {
        Self {
            noisy: true,
            thermal_conductance: ThermalConductance::Signed,
            kf: 0.0,
            af: 1.0,
            ef: 1.0,
            area: 1.0,
            multiplicity: 1.0,
            temperature: None,
            model: None,
        }
    }
}

/// ngspice's smallest resistor magnitude (`RESMIN`, `resparam.c`).
pub(crate) const RES_MIN: Real = 1e-12;

/// The `RES_RESIST` setter (`resparam.c`): a resistance in `[0, RESMIN)` is
/// raised to `RESMIN`, one in `(-RESMIN, 0)` lowered to `-RESMIN`, each with
/// C's warning on standard error. Other values pass unchanged.
pub(crate) fn res_resist(name: &str, value: Real) -> Real {
    let clamped = clamp_resistance(value);
    if clamped.to_bits() != value.to_bits() {
        eprintln!("warning: Value of resistor {name} is too small, set to {clamped:.6e}");
    }
    clamped
}

/// The numerical part of the C resistance setter, without diagnostics.
pub(super) fn clamp_resistance(value: Real) -> Real {
    if (0.0..RES_MIN).contains(&value) {
        RES_MIN
    } else if value < 0.0 && value > -RES_MIN {
        -RES_MIN
    } else {
        value
    }
}

fn validate_resistance(name: &str, resistance: Real) -> SpiceResult<()> {
    if !resistance.is_finite() || resistance == 0.0 || !(1.0 / resistance).is_finite() {
        return Err(SpiceError::circuit(format!(
            "resistor {name}: resistance must be finite and nonzero with finite conductance"
        )));
    }
    Ok(())
}

/// A resistor, `r1 n1 n2 <value> [tc1=… tc2=…]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Resistor {
    name: String,
    terminals: [NodeId; 2],
    /// Resistance in ohms, as parsed. A behavioural `R={expr}` value is not
    /// modelled yet.
    resistance: Real,
    /// What `.noise` sees; the default for a literal resistor.
    noise: ResistorNoise,
}

impl Resistor {
    /// Builds a resistor.
    ///
    /// # Errors
    ///
    /// [`SpiceError::Circuit`] for non-finite or zero resistance/conductance overflow.
    pub fn new(
        name: impl Into<String>,
        terminals: [NodeId; 2],
        resistance: Real,
    ) -> SpiceResult<Self> {
        let name = name.into();
        validate_resistance(&name, resistance)?;
        Ok(Self {
            name,
            terminals,
            resistance,
            noise: ResistorNoise::default(),
        })
    }

    /// The same resistor with the given `.noise` description.
    #[must_use = "the returned resistor carries the replacement noise description"]
    pub fn with_noise(self, noise: ResistorNoise) -> Self {
        Self { noise, ..self }
    }

    /// The `.noise` description.
    #[must_use = "the returned parameters determine the resistor noise law"]
    pub const fn noise_parameters(&self) -> &ResistorNoise {
        &self.noise
    }

    /// The resistance in ohms.
    #[must_use = "the returned resistance is the physical branch value in ohms"]
    pub const fn resistance(&self) -> Real {
        self.resistance
    }

    /// The conductance ngspice stamps, `1/R` (`resload.c` computes it as
    /// `1/model->RESconduct`).
    #[must_use = "the returned reciprocal resistance supplies the resistor stamp"]
    pub fn conductance(&self) -> Real {
        1.0 / self.resistance
    }
}

impl Device for Resistor {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        crate::devices::models::PreparationDependencies::THERMAL
    }

    /// `ressetup.c`.
    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        setup.conductance(self.terminals[0], self.terminals[1]);
        Ok(true)
    }
    fn observation_parameter(
        &self,
        keyword: &str,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<Option<Real>> {
        Ok(match keyword {
            "r" | "resistance" => Some(self.resistance),
            "g" | "conductance" => Some(self.conductance()),
            "temp" => Some(context.temperature),
            "m" | "scale" => Some(1.),
            "tc1" | "tc2" | "dtemp" => Some(0.),
            _ => None,
        })
    }
    fn parameter_geometry_scale(
        &self,
        key: crate::devices::sweep::ParameterKey,
    ) -> crate::devices::sweep::GeometryScale {
        use crate::devices::sweep::{GeometryScale, ParameterKey};
        if matches!(key, ParameterKey::Native("l" | "w")) {
            GeometryScale::Length
        } else {
            GeometryScale::Identity
        }
    }

    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        crate::devices::passive::instance_parameter(
            crate::devices::passive::PassiveKind::Resistor,
            keyword,
        )
    }
    fn with_instance_parameter(
        &self,
        parameter: &str,
        value: Real,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        if parameter == "resistance" {
            let resistance = clamp_resistance(value);
            validate_resistance(&self.name, resistance)?;
            return Ok(Box::new(Self {
                resistance,
                ..self.clone()
            }));
        }
        crate::devices::passive::swept_resistor(self, (parameter, value), context)
    }

    /// Linear in `.disto`: C gives this device no distortion routine
    /// (`DEVdisto = NULL`, `res/resinit.c`), so it enters only through its
    /// small-signal matrix.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> crate::primitives::SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'r'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        stamp_conductance(self.terminals, 1. / self.resistance, context)
    }
    fn assemble_linear(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        assemble_conductance(self.terminals, 1. / self.resistance, context)
    }

    fn resistor_metadata(&self) -> Option<crate::devices::sweep::ResistorMetadata> {
        Some(crate::devices::sweep::ResistorMetadata {
            origin: crate::devices::sweep::ResistorOrigin::Literal,
            supplied: self.resistance,
            multiplicity: 1.0,
        })
    }

    /// A literal resistor has no temperature or multiplicity law: the supplied
    /// scalar is the effective resistance, checked by the constructor's rules.
    fn resistor_effective(
        &self,
        supplied: Real,
        _context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Real> {
        validate_resistance(&self.name, supplied)?;
        Ok(clamp_resistance(supplied))
    }

    /// A literal resistor: C's default resistor model and the resistance
    /// alone given ([`crate::devices::sensitivity`]).
    fn sensitivity(
        &self,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        Ok(Box::new(
            crate::devices::sensitivity::ResistorSensitivity::new(
                &self.name,
                self.terminals,
                crate::devices::sensitivity::PassiveInputs::Literal {
                    value: self.resistance,
                    initial_condition: None,
                },
                context,
            ),
        ))
    }

    /// Pole-zero load: C `respzld.c` (the `ac=` conductance when given, as `resacld.c`) equals the AC load with `s` for `j omega`.
    fn assemble_pole_zero(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> crate::primitives::SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    /// `resnoise.c`: thermal noise `4 k T / R` at the instance temperature
    /// and the flicker law of [`ResistorNoise`], driven by the operating-point
    /// current (C `REScurrent`). `noisy=0` is noiseless.
    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        resistor_noise(
            self.terminals,
            1. / self.resistance,
            &self.noise,
            self.noise.model.as_deref(),
            context,
            None,
            sources,
        )
    }
}

/// The four real nodal stamps in the existing load order. Their positions
/// never change for this two-terminal element, so a bound matrix can reuse
/// the verified batch instead of repeating per-node/element lookup.
fn stamp_nodal(
    context: &mut StampContext<'_>,
    [p, n]: [NodeId; 2],
    value: Real,
) -> SpiceResult<()> {
    context.stamp_fixed([(p, p, value), (p, n, -value), (n, p, -value), (n, n, value)])
}

pub(super) fn stamp_conductance(
    terminals: [NodeId; 2],
    conductance: Real,
    context: &mut StampContext<'_>,
) -> SpiceResult<()> {
    if context.mode.is_ac() {
        return Err(SpiceError::circuit("use complex equation assembly for AC"));
    }
    stamp_nodal(context, terminals, conductance)
}
pub(super) fn assemble_conductance(
    terminals: [NodeId; 2],
    conductance: Real,
    context: &mut crate::devices::linear::LinearContext<'_>,
) -> SpiceResult<()> {
    context.nodal(terminals, conductance, false)
}

/// Evaluate the resistor's generators at the operating point.
pub(super) fn resistor_noise<'a>(
    terminals: [NodeId; 2],
    conductance: Real,
    n: &ResistorNoise,
    model: Option<&'a str>,
    context: &NoiseContext<'_>,
    temperature_kelvin: Option<Real>,
    sources: &mut Vec<NoiseSource>,
) -> SpiceResult<DeviceNoise<'a>> {
    if !n.noisy {
        return Ok(DeviceNoise::Noiseless);
    }
    let thermal = n.thermal_conductance.evaluate(conductance)?;
    let current = (context.voltage(terminals[0]) - context.voltage(terminals[1])) * conductance;
    let temperature = temperature_kelvin.unwrap_or_else(|| {
        n.temperature
            .map_or_else(|| context.circuit_kelvin(), |t| t + CELSIUS_TO_KELVIN)
    });
    // resnoise.c: `RESm * RESfNcoef * pow(fabs(REScurrent / RESm), RESfNexp)
    // / (RESeffNoiseArea * pow(freq, RESef))`.
    let numerator = n.multiplicity * n.kf * (current / n.multiplicity).abs().powf(n.af);
    sources.extend([
        NoiseSource::new(
            "_thermal",
            terminals,
            NoiseKind::Thermal {
                conductance: thermal,
                temperature,
            },
        ),
        NoiseSource::new(
            "_1overf",
            terminals,
            NoiseKind::Flicker {
                numerator,
                law: FlickerLaw::Area {
                    area: n.area,
                    exponent: n.ef,
                },
            },
        ),
    ]);
    Ok(DeviceNoise::Sources {
        family: NoiseFamily::Resistor,
        model,
        total: true,
    })
}

/// Borrowed inputs to the charge/flux equation kernels. The owning device
/// supplies a validated effective value and IC; no identity or history is
/// allocated here. The two families keep their distinct C stamp ordering.
pub(super) struct ReactiveLoad<'a> {
    pub(super) bias: Option<&'a crate::devices::passive_bias::PassiveInitialization>,
    pub(super) name: &'a str,
    pub(super) terminals: [NodeId; 2],
    pub(super) value: Real,
    pub(super) initial: Option<Real>,
}

impl ReactiveLoad<'_> {
    fn exact_initial(&self) -> Option<Real> {
        self.bias
            .and_then(crate::devices::passive_bias::PassiveInitialization::exact_initial)
    }

    fn exact_bias_history(context: &StampContext<'_>) -> bool {
        context.mode.is_bias()
            && context.bias_analysis == Some(crate::primitives::AnalysisKind::Transient)
    }

    fn retained_quantity(&self, context: &StampContext<'_>) -> SpiceResult<Real> {
        context.states.accepted(1, QUANTITY).ok_or_else(|| {
            SpiceError::circuit(format!("{}: no accepted startup storage", self.name))
        })
    }

    /// Perform `NIintegrate` and publish the trial charge/flux and derivative.
    /// MODEINITTRAN patches state1 before integration and its derivative
    /// afterwards; the trial owns those patches until acceptance.
    fn companion(
        &self,
        context: &mut StampContext<'_>,
        coefficients: &Coefficients,
        quantity: Real,
        initial: bool,
    ) -> SpiceResult<Companion> {
        if initial {
            context.states.patch_state1(QUANTITY, quantity)?;
        }
        let companion = integrate(context, coefficients, quantity, self.value, self.name)?;
        if initial {
            context
                .states
                .patch_state1(DERIVATIVE, companion.derivative)?;
        }
        context.states.set(QUANTITY, quantity)?;
        context.states.set(DERIVATIVE, companion.derivative)?;
        Ok(companion)
    }

    pub(super) fn stamp_capacitor(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let [positive, negative] = self.terminals;
        let v = context.node_voltage(positive) - context.node_voltage(negative);
        let charge = self.value * v;
        if let Some(bias) = self.bias {
            bias.stamp_capacitor(self.terminals, context)?;
        }
        if context.mode.is_dc() {
            let charge = if Self::exact_bias_history(context) {
                self.exact_initial()
                    .map_or(charge, |voltage| self.value * voltage)
            } else {
                charge
            };
            return record_dc_state(context, charge);
        }
        if context.mode.is_ac() {
            return Err(SpiceError::circuit("use complex equation assembly for AC"));
        }
        let coefficients = companion_coefficients(context, self.name)?;
        // capload.c: MODEINITPRED keeps CKTstate1's charge; MODEINITTRAN
        // copies the charge, then the integrated current, into CKTstate1.
        let (initial, predicting) = transient_phase(context);
        let charge = if predicting {
            context
                .states
                .accepted(1, QUANTITY)
                .ok_or_else(|| SpiceError::circuit(format!("{}: no accepted charge", self.name)))?
        } else if initial && !context.states.uic() && self.exact_initial().is_some() {
            self.retained_quantity(context)?
        } else if initial && context.states.uic() {
            // cond1 (MODEUIC && MODEINITTRAN): vcap = CAPinitCond, which
            // CAPgetic defaults to the node voltages of the uic start vector
            // (the .ic values), the point this load sees.
            self.value * self.initial.unwrap_or(v)
        } else {
            charge
        };
        let companion = self.companion(context, coefficients, charge, initial)?;
        stamp_nodal(context, self.terminals, companion.conductance)?;
        context.stamp_rhs(positive, -companion.current)?;
        context.stamp_rhs(negative, companion.current)
    }
    pub(super) fn assemble_capacitor(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        context.system.has_initial_conditions |= self.initial.is_some();
        if let Some(bias) = self.bias {
            bias.release_capacitor(context)?;
        }
        context.nodal(self.terminals, self.value, true)
    }

    pub(super) fn stamp_inductor(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let row = context.branch(0)?;
        let exact_bias = Self::exact_bias_history(context);
        let current = context.row_value(row)?;
        let mut flux = self.value
            * if exact_bias {
                self.exact_initial().unwrap_or(current)
            } else {
                current
            };
        for term in context.mutual {
            let current = context.row_value(term.row)?;
            let mutual_flux = term.inductance
                * if exact_bias {
                    term.exact_startup.unwrap_or(current)
                } else {
                    current
                };
            flux += mutual_flux;
        }
        if context.mode.is_dc() {
            record_dc_state(context, flux)?;
            if let Some(bias) = self.bias
                && bias.stamp_owned_branch(self.terminals, row, context)?
            {
                return Ok(());
            }
            return crate::devices::linear::branch_stamp(
                context.matrix,
                context.unknowns,
                self.terminals,
                row,
            );
        }
        if context.mode.is_ac() {
            return Err(SpiceError::circuit("use complex equation assembly for AC"));
        }
        let coefficients = companion_coefficients(context, self.name)?;
        // indload.c: MODEINITPRED keeps CKTstate1's flux (the mutual flux
        // is not added); MODEINITTRAN copies the flux, then the integrated
        // voltage, into CKTstate1.
        let (initial, predicting) = transient_phase(context);
        let flux = if predicting {
            context
                .states
                .accepted(1, QUANTITY)
                .ok_or_else(|| SpiceError::circuit(format!("{}: no accepted flux", self.name)))?
        } else if initial
            && !context.states.uic()
            && (self.exact_initial().is_some()
                || context
                    .mutual
                    .iter()
                    .any(|term| term.exact_startup.is_some()))
        {
            self.retained_quantity(context)?
        } else if initial && context.states.uic() {
            // MODEUIC && MODEINITTRAN: INDinduct/m * INDinitCond, plus each
            // MUTfactor * the coupled inductor's INDinitCond.
            // INDgetic defaults INDinitCond to the uic start vector's value.
            let mut flux = self.value * self.initial.unwrap_or(context.row_value(row)?);
            for term in context.mutual {
                let mutual_flux = term.inductance * term.initial;
                flux += mutual_flux;
            }
            flux
        } else {
            flux
        };
        let companion = self.companion(context, coefficients, flux, initial)?;
        crate::devices::linear::branch_stamp(
            context.matrix,
            context.unknowns,
            self.terminals,
            row,
        )?;
        context.matrix.add(row, row, -companion.conductance)?;
        let ag0 = coefficients.ag()[0];
        for term in context.mutual {
            context.matrix.add(row, term.row, -ag0 * term.inductance)?;
        }
        context.rhs.add_to(row, companion.current)
    }
    /// `v+ - v- - L di/dt - sum(M di_k/dt) = 0`: the mutual terms are
    /// off-diagonal `E` entries between branch rows (`mutacld.c` stamps
    /// `-j omega M` there in AC).
    pub(super) fn assemble_inductor(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        let branch = context.branch(self.terminals)?;
        // v+ - v- - L di/dt = 0, i positive from + to -.
        context.system.e.add(branch, branch, -self.value)?;
        for term in context.mutual {
            context.system.e.add(branch, term.row, -term.inductance)?;
        }
        context.system.has_initial_conditions |= self.initial.is_some();
        Ok(())
    }
}

/// `CAPacLoad`: multiply by frequency before applying the parallel multiplier.
pub(super) fn assemble_capacitor_ac(
    terminals: [NodeId; 2],
    value: Real,
    m: Real,
    context: &mut crate::devices::linear::LinearContext<'_>,
) -> SpiceResult<()> {
    let [p, n] = terminals;
    let terms = [value];
    context.scaled_dynamic_sum(p, p, &terms, m)?;
    context.scaled_dynamic_sum(n, n, &terms, m)?;
    context.scaled_dynamic_sum(p, n, &terms, -m)?;
    context.scaled_dynamic_sum(n, p, &terms, -m)
}

/// `INDacLoad`: multiply by frequency before dividing by the parallel multiplier.
pub(super) fn assemble_inductor_ac(
    terminals: [NodeId; 2],
    value: Real,
    m: Real,
    context: &mut crate::devices::linear::LinearContext<'_>,
) -> SpiceResult<()> {
    let branch = context.branch(terminals)?;
    context.dynamic_group(branch, branch, &[value], -1., m)?;
    for term in context.mutual {
        context.system.e.add(branch, term.row, -term.inductance)?;
    }
    Ok(())
}

/// A literal scalar storage device, specialized at compile time for
/// charge (capacitor) or flux (inductor).
///
/// Both physical families share
/// material and initialization binding, but have distinct electrical stamps.
#[derive(Debug, Clone, PartialEq)]
pub struct LinearStorage<const INDUCTIVE: bool> {
    name: String,
    terminals: [NodeId; 2],
    coefficient: Real,
    initial: Option<Real>,
    bias: Option<Box<crate::devices::passive_bias::PassiveInitialization>>,
}

impl<const INDUCTIVE: bool> LinearStorage<INDUCTIVE> {
    const KIND: crate::devices::traits::StorageKind = if INDUCTIVE {
        crate::devices::traits::StorageKind::Inductor
    } else {
        crate::devices::traits::StorageKind::Capacitor
    };

    /// Construct physical storage in farads and volts for a capacitor,
    /// or henries and amperes for an inductor. Zero and signed coefficients
    /// retain their native equations.
    ///
    /// # Errors
    /// Nonfinite coefficient, initial coordinate or initial stored quantity.
    pub fn new(
        name: impl Into<String>,
        terminals: [NodeId; 2],
        coefficient: Real,
        initial: Option<Real>,
    ) -> SpiceResult<Self> {
        let name = name.into();
        if !valid_linear_storage_initial(coefficient, initial) {
            return Err(SpiceError::circuit(format!(
                "{} {name}: coefficient, initial coordinate and stored quantity must be finite",
                Self::family_name()
            )));
        }
        Ok(Self {
            name,
            terminals,
            coefficient,
            initial,
            bias: None,
        })
    }

    const fn family_name() -> &'static str {
        use crate::devices::traits::StorageKind;
        match Self::KIND {
            StorageKind::Capacitor => "capacitor",
            StorageKind::Inductor => "inductor",
        }
    }

    const fn passive_kind() -> crate::devices::passive::PassiveKind {
        use crate::devices::{passive::PassiveKind, traits::StorageKind};
        match Self::KIND {
            StorageKind::Capacitor => PassiveKind::Capacitor,
            StorageKind::Inductor => PassiveKind::Inductor,
        }
    }

    fn load(&self) -> ReactiveLoad<'_> {
        ReactiveLoad {
            name: &self.name,
            terminals: self.terminals,
            value: self.coefficient,
            initial: crate::devices::passive_bias::initial_value(
                self.bias.as_deref(),
                self.initial,
            ),
            bias: self.bias.as_deref(),
        }
    }
}

/// A capacitor, `c1 n1 n2 <value> [ic=…]`, storing charge.
pub type Capacitor = LinearStorage<false>;

/// An inductor, `l1 n1 n2 <value> [ic=…]`, storing magnetic flux.
/// Its branch-current coordinate enforces a short at DC.
pub type Inductor = LinearStorage<true>;

impl Capacitor {
    /// The capacitance in farads.
    #[must_use = "the returned capacitance determines stored charge per volt"]
    pub const fn capacitance(&self) -> Real {
        self.coefficient
    }

    /// The `ic=` initial voltage, if any.
    #[must_use = "the result supplies the capacitor initial voltage when specified"]
    pub const fn initial_voltage(&self) -> Option<Real> {
        self.initial
    }
}

impl Inductor {
    /// The inductance in henries.
    #[must_use = "the returned inductance determines stored flux per ampere"]
    pub const fn inductance(&self) -> Real {
        self.coefficient
    }

    /// The `ic=` initial current, if any.
    #[must_use = "the result supplies the inductor initial current when specified"]
    pub const fn initial_current(&self) -> Option<Real> {
        self.initial
    }
}

impl<const INDUCTIVE: bool> Device for LinearStorage<INDUCTIVE> {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        crate::devices::models::PreparationDependencies::THERMAL
    }

    fn bind_passive_initialization(
        &mut self,
        policy: crate::devices::passive_bias::PassiveInitialization,
    ) -> SpiceResult<()> {
        if !valid_linear_storage_initial(self.coefficient, policy.storage_ic()) {
            return Err(SpiceError::circuit(format!(
                "{} {}: prepared initial stored quantity must be finite",
                Self::family_name(),
                self.name
            )));
        }
        crate::devices::passive_bias::bind(&mut self.bias, Self::KIND, policy)
    }

    fn passive_initialization(
        &self,
    ) -> Option<&crate::devices::passive_bias::PassiveInitialization> {
        self.bias.as_deref()
    }

    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        let [p, n] = self.terminals;
        if !INDUCTIVE {
            setup.conductance(p, n);
        }
        if self.branch_currents() != 0 {
            setup.inductor(p, n, setup.branch(0)?);
        }
        Ok(true)
    }

    fn observation_parameter(
        &self,
        keyword: &str,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<Option<Real>> {
        use crate::devices::traits::StorageKind;
        Ok(match (Self::KIND, keyword) {
            (StorageKind::Capacitor, "c" | "cap" | "capacitance")
            | (StorageKind::Inductor, "l" | "inductance") => Some(self.coefficient),
            (_, "temp") => Some(context.temperature),
            (_, "m" | "scale") => Some(1.),
            (_, "tc1" | "tc2" | "dtemp") => Some(0.),
            (_, "ic") => Some(self.initial.unwrap_or(0.)),
            _ => None,
        })
    }

    fn parameter_geometry_scale(
        &self,
        key: crate::devices::sweep::ParameterKey,
    ) -> crate::devices::sweep::GeometryScale {
        use crate::devices::sweep::{GeometryScale, ParameterKey};
        if !INDUCTIVE && matches!(key, ParameterKey::Native("l" | "w")) {
            GeometryScale::Length
        } else {
            GeometryScale::Identity
        }
    }

    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        crate::devices::passive::instance_parameter(Self::passive_kind(), keyword)
    }

    fn with_instance_parameter(
        &self,
        parameter: &str,
        value: Real,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        let mut replacement = crate::devices::passive::swept_literal(
            &self.name,
            self.terminals,
            Self::passive_kind(),
            self.coefficient,
            self.initial,
            (parameter, value),
            context,
        )?;
        if let Some(policy) = &self.bias {
            replacement.bind_passive_initialization((**policy).clone())?;
        }
        Ok(replacement)
    }

    /// Both literal storage devices are linear in distortion analysis:
    /// `DEVdisto = NULL` in `capinit.c` and `indinit.c`.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> crate::primitives::SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    /// Ideal charge and flux storage is noiseless (`DEVnoise = NULL`).
    fn noise(
        &self,
        _context: &crate::devices::noise::NoiseContext<'_>,
        _sources: &mut Vec<crate::devices::noise::NoiseSource>,
    ) -> crate::primitives::SpiceResult<crate::devices::noise::DeviceNoise<'_>> {
        Ok(crate::devices::noise::DeviceNoise::Noiseless)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        if INDUCTIVE { 'l' } else { 'c' }
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    /// Flux storage always owns a branch; charge storage only reserves
    /// a constraint branch for an exact prepared bias.
    fn branch_currents(&self) -> usize {
        usize::from(INDUCTIVE || crate::devices::passive_bias::needs_branch(self.bias.as_deref()))
    }

    fn branch_quantity(&self, _branch: usize) -> crate::devices::BranchQuantity {
        if INDUCTIVE {
            crate::devices::BranchQuantity::Current
        } else {
            crate::devices::BranchQuantity::BiasCurrent
        }
    }

    fn expression_current_branch(&self) -> Option<usize> {
        INDUCTIVE.then_some(0)
    }

    /// Charge and current, or flux and voltage.
    fn state_count(&self) -> usize {
        REACTIVE_STATE_COUNT
    }

    fn truncation_slot(&self) -> Option<usize> {
        Some(QUANTITY)
    }

    fn storage_element(
        &self,
        _context: &crate::devices::models::ModelContext,
    ) -> Option<SpiceResult<crate::devices::traits::StorageElement>> {
        Some(Ok(crate::devices::traits::StorageElement {
            kind: Self::KIND,
            value: self.coefficient,
            initial: self.load().initial,
        }))
    }

    fn inductance(
        &self,
        _context: &crate::devices::models::ModelContext,
    ) -> Option<SpiceResult<crate::devices::traits::InductanceValue>> {
        INDUCTIVE.then(|| {
            Ok(crate::devices::traits::InductanceValue {
                effective: self.coefficient,
                coupling_base: self.coefficient,
                initial: self.load().initial.unwrap_or(0.),
                exact_startup: self.exact_startup_storage(),
            })
        })
    }

    /// DC/transient laws follow `capload.c` and `indload.c` respectively.
    /// The flux companion includes the ordered mutual inductance terms.
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let load = self.load();
        if INDUCTIVE {
            load.stamp_inductor(context)
        } else {
            load.stamp_capacitor(context)
        }
    }

    fn assemble_linear(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        let load = self.load();
        if INDUCTIVE {
            load.assemble_inductor(context)
        } else {
            load.assemble_capacitor(context)
        }
    }

    /// Default-model capacitor/inductor sensitivity records.
    fn sensitivity(
        &self,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        use crate::devices::sensitivity::{PassiveInputs, ReactiveKind, ReactiveSensitivity};
        let kind = if INDUCTIVE {
            ReactiveKind::Inductor
        } else {
            ReactiveKind::Capacitor
        };
        Ok(Box::new(ReactiveSensitivity::new(
            kind,
            &self.name,
            self.terminals,
            PassiveInputs::Literal {
                value: self.coefficient,
                initial_condition: self.initial,
            },
            context,
            !INDUCTIVE && crate::devices::passive_bias::needs_branch(self.bias.as_deref()),
        )))
    }

    /// Pole-zero load uses the same physical coefficients as AC.
    fn assemble_pole_zero(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> crate::primitives::SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }
}

#[cfg(test)]
mod tests {
    use super::{Capacitor, Inductor, Resistor};
    use crate::devices::traits::Device;
    use crate::primitives::NodeId;

    fn nodes() -> [NodeId; 2] {
        [NodeId::new(1), NodeId::GROUND]
    }

    #[test]
    fn a_resistor_knows_its_conductance() {
        let resistor = Resistor::new("r1", nodes(), 1000.0).unwrap();
        assert_eq!(resistor.name(), "r1");
        assert_eq!(resistor.designator(), 'r');
        assert_eq!(resistor.terminals(), &nodes());
        assert_eq!(resistor.resistance(), 1000.0);
        assert_eq!(resistor.conductance(), 0.001);
        assert_eq!(resistor.branch_currents(), 0);
        assert!(!resistor.is_nonlinear());
    }

    #[test]
    fn a_capacitor_records_its_initial_condition() {
        let capacitor = Capacitor::new("c1", nodes(), 1e-6, Some(1.5)).unwrap();
        assert_eq!(capacitor.capacitance(), 1e-6);
        assert_eq!(capacitor.initial_voltage(), Some(1.5));
        assert_eq!(capacitor.designator(), 'c');
        assert_eq!(
            Capacitor::new("c1", nodes(), 1e-6, None)
                .unwrap()
                .initial_voltage(),
            None
        );
    }

    #[test]
    fn an_inductor_adds_a_branch_current() {
        let inductor = Inductor::new("l1", nodes(), 1e-3, Some(0.2)).unwrap();
        assert_eq!(inductor.inductance(), 1e-3);
        assert_eq!(inductor.initial_current(), Some(0.2));
        assert_eq!(inductor.designator(), 'l');
        assert_eq!(inductor.branch_currents(), 1);
    }

    #[test]
    fn non_finite_values_are_rejected_at_construction() {
        assert!(Resistor::new("r1", nodes(), f64::INFINITY).is_err());
        assert!(Capacitor::new("c1", nodes(), f64::NAN, None).is_err());
        assert!(Inductor::new("l1", nodes(), f64::INFINITY, None).is_err());
        for initial in [-2., 2.] {
            assert!(Capacitor::new("c1", nodes(), f64::MAX, Some(initial)).is_err());
            assert!(Inductor::new("l1", nodes(), f64::MAX, Some(initial)).is_err());
        }
        assert!(Capacitor::new("c1", nodes(), -f64::MAX, Some(0.5)).is_ok());
        assert!(Inductor::new("l1", nodes(), 0., Some(f64::MAX)).is_ok());
    }

    #[test]
    fn prepared_initial_storage_must_be_representable() {
        use crate::devices::{passive_bias::PassiveInitialization, traits::StorageKind};

        let mut capacitor = Capacitor::new("c1", nodes(), f64::MAX, None).unwrap();
        let mut inductor = Inductor::new("l1", nodes(), f64::MAX, None).unwrap();
        for (device, kind) in [
            (&mut capacitor as &mut dyn Device, StorageKind::Capacitor),
            (&mut inductor as &mut dyn Device, StorageKind::Inductor),
        ] {
            let valid = PassiveInitialization::new(kind, Some(-0.5), []).unwrap();
            device.bind_passive_initialization(valid).unwrap();
            for initial in [-2., 2.] {
                let invalid = PassiveInitialization::new(kind, Some(initial), []).unwrap();
                assert!(device.bind_passive_initialization(invalid).is_err());
                assert_eq!(
                    device.passive_initialization().unwrap().storage_ic(),
                    Some(-0.5)
                );
            }
        }
    }

    #[test]
    fn companion_stamping_requires_a_companion_transient_load() {
        let capacitor = Capacitor::new("c1", nodes(), 1e-6, None).unwrap();
        assert!(stamp_error(&capacitor).contains("without integration coefficients"));
        let inductor = Inductor::new("l1", nodes(), 1e-3, None).unwrap();
        assert!(stamp_error(&inductor).contains("missing branch-row binding"));
        assert_eq!(capacitor.state_count(), 2);
        assert_eq!(inductor.state_count(), 2);
    }

    fn stamp_error(device: &dyn Device) -> String {
        use crate::maths::{SparseMatrix, Vector};
        use crate::primitives::NodeTable;
        let nodes = NodeTable::new();
        let unknowns = crate::devices::traits::MnaUnknowns::new();
        let mut matrix = SparseMatrix::new(1, 1);
        let mut rhs = Vector::zeros(1);
        let solution = Vector::zeros(1);
        let mut context = crate::devices::traits::StampContext {
            matrix: &mut matrix,
            rhs: crate::devices::traits::StampRhs::dense(&mut rhs),
            unknowns: &unknowns,
            nodes: &nodes,
            solution: &solution,
            temperature: 27.0,
            nominal_temperature: 27.0,
            gmin: crate::devices::DEFAULT_GMIN,
            configured_gmin: crate::devices::DEFAULT_GMIN,
            reltol: crate::devices::DEFAULT_RELTOL,
            frequency: 0.,
            mode: crate::devices::traits::AnalysisMode::Transient { time: 0., dt: 1e-6 },
            analysis_kind: None,
            bias_analysis: None,
            branches: 0..0,
            controls: &[],
            mutual: &[],
            integration: None,
            states: crate::devices::state::DeviceState::none(),
            forcing: None,
            source_factor: 1.,
            voltage_source_value: &mut 0.,
        };
        device.stamp(&mut context).unwrap_err().to_string()
    }
}
