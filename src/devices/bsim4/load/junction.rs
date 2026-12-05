//! Junction diode conduction/reverse tunneling and depletion charge stages.
//! Ownership: BSIM4 load inventory fields cbs/cbd/gbs/gbd and capbs/capbd;
//! charge also writes QBS/QBD (no integration here).
use std::cmp::Ordering;

use super::{
    EXP_THRESHOLD, Instance, LoadCkt, MIN_EXP, Model, SizeParam, limited_exponential, state,
};
use crate::devices::bsim_physics::{JunctionCapacitance, JunctionDepletion};
use crate::devices::nonlinear::exponential_junction_at_argument;
use crate::maths::taylor::{Constitutive, branch_call};
use crate::primitives::SpiceResult;

/// Body-source and body-drain voltage, selecting bulk-resistance internal
/// nodes when present. Both are already polarity-normalized and limited.
#[derive(Clone, Copy)]
pub(super) struct JunctionBias<S = f64> {
    pub(super) source: S,
    pub(super) drain: S,
}

/// Temperature-prepared diode quantities for one physical junction.
/// The drain/source selection occurs once, not inside the constitutive law.
#[derive(Clone, Copy)]
struct JunctionDiode {
    saturation: f64,
    thermal: f64,
    breakdown_voltage: f64,
    breakdown_coefficient: f64,
    breakdown_at_zero: f64,
    forward_voltage: f64,
    forward_current: f64,
    forward_slope: f64,
    reverse_voltage: f64,
    reverse_current: f64,
    reverse_slope: f64,
}

impl JunctionDiode {
    /// The change of the reverse breakdown exponential from equilibrium.
    /// In the same unclipped branch, factor the zero-bias exponential
    /// and use expm1; never cancel across an exponential clamp.
    fn breakdown_difference<S: Constitutive>(
        &self,
        argument: &S,
        reverse_argument: &S,
        reverse_exp: &S,
        clipped: bool,
    ) -> S {
        if argument.primal().abs() < 0.5
            && self.thermal > 0.
            && self.thermal.is_finite()
            && self.breakdown_coefficient.is_finite()
            && self.breakdown_voltage / self.thermal <= EXP_THRESHOLD
            && !clipped
            && reverse_argument.primal().is_finite()
            && self.breakdown_at_zero.is_finite()
        {
            argument
                .clone()
                .scale(-1.)
                .exp_m1()
                .scale(-self.breakdown_at_zero)
        } else {
            argument
                .constant(self.breakdown_at_zero)
                .add(&reverse_exp.clone().scale(-self.breakdown_coefficient))
        }
    }

    /// C diode modes select distinct forward and reverse continuations.
    /// Return the physical current and its partial, including gmin.
    fn evaluate<S: Constitutive>(
        &self,
        selector: i32,
        voltage: &S,
        gmin: f64,
    ) -> SpiceResult<Option<(S, S)>> {
        if self.saturation <= 0. {
            return Ok(Some((voltage.clone().scale(gmin), voltage.constant(gmin))));
        }
        let argument = voltage.clone().divide_constant(self.thermal)?;
        let (current, slope) = match selector {
            0 => self.unclipped(voltage, &argument)?,
            1 => self.forward_limited(voltage, &argument),
            2 => self.both_limited(voltage, &argument)?,
            _ => return Ok(None),
        };
        Ok(Some((
            voltage.constant(gmin).mul_add(voltage, &current),
            slope.offset(gmin),
        )))
    }

    fn unclipped<S: Constitutive>(&self, voltage: &S, argument: &S) -> SpiceResult<(S, S)> {
        let reverse_argument = voltage
            .clone()
            .offset(self.breakdown_voltage)
            .divide_constant(self.thermal)?;
        let reverse = reverse_argument.clone().scale(-1.).exp();
        let (forward, forward_slope) = exponential(argument, self.thermal, self.saturation);
        let difference = self.breakdown_difference(argument, &reverse_argument, &reverse, false);
        let reverse_slope = reverse
            .scale(self.breakdown_coefficient)
            .divide_constant(self.thermal)?;
        Ok((
            voltage
                .constant(self.saturation)
                .mul_add(&difference, &forward),
            voltage
                .constant(self.saturation)
                .mul_add(&reverse_slope, &forward_slope),
        ))
    }

    fn forward_limited<S: Constitutive>(&self, voltage: &S, argument: &S) -> (S, S) {
        if argument.compare(-EXP_THRESHOLD) == Some(Ordering::Less) {
            (
                voltage.constant(self.saturation * (MIN_EXP - 1.)),
                voltage.constant(0.),
            )
        } else if voltage
            .compare(self.forward_voltage)
            .is_some_and(Ordering::is_le)
        {
            exponential(argument, self.thermal, self.saturation)
        } else {
            let slope = self.forward_current / self.thermal;
            let edge_argument = self.forward_voltage / self.thermal;
            let edge = if edge_argument.abs() < 0.5 {
                self.saturation * edge_argument.exp_m1()
            } else {
                self.forward_current - self.saturation
            };
            (
                voltage.constant(slope).mul_add(
                    &voltage.clone().offset(-self.forward_voltage),
                    &voltage.constant(edge),
                ),
                voltage.constant(slope),
            )
        }
    }

    fn both_limited<S: Constitutive>(&self, voltage: &S, argument: &S) -> SpiceResult<(S, S)> {
        if voltage.compare(self.reverse_voltage) == Some(Ordering::Less) {
            let (difference, derivative) =
                branch_call!(argument, limited_forward(argument, self.thermal))?;
            let edge = voltage.constant(self.reverse_slope).mul_add(
                &voltage.clone().offset(-self.reverse_voltage),
                &voltage.constant(self.reverse_current),
            );
            let slope = derivative.mul_add(&edge, &difference.clone().scale(self.reverse_slope));
            Ok((difference.multiply(&edge), slope))
        } else if voltage
            .compare(self.forward_voltage)
            .is_some_and(Ordering::is_le)
        {
            let (difference, derivative) =
                branch_call!(argument, limited_forward(argument, self.thermal))?;
            let reverse_argument = voltage
                .clone()
                .offset(self.breakdown_voltage)
                .divide_constant(self.thermal)?;
            let clipped = reverse_argument.compare(EXP_THRESHOLD) == Some(Ordering::Greater);
            let (reverse, reverse_slope) = if clipped {
                (voltage.constant(MIN_EXP), voltage.constant(0.))
            } else {
                let exponential = reverse_argument.clone().scale(-1.).exp();
                let slope = exponential.clone().divide_constant(self.thermal)?;
                (exponential, slope)
            };
            let reverse_difference =
                self.breakdown_difference(argument, &reverse_argument, &reverse, clipped);
            Ok((
                difference.add(&reverse_difference).scale(self.saturation),
                voltage
                    .constant(self.breakdown_coefficient)
                    .mul_add(&reverse_slope, &derivative)
                    .scale(self.saturation),
            ))
        } else {
            Ok((
                voltage.constant(self.forward_slope).mul_add(
                    &voltage.clone().offset(-self.forward_voltage),
                    &voltage.constant(self.forward_current),
                ),
                voltage.constant(self.forward_slope),
            ))
        }
    }
}

/// The same cancellation- and overflow-safe exponential law used by the
/// scalar junctions, lifted from its scaled conductance rather than exp(v/Vt).
fn exponential<S: Constitutive>(argument: &S, thermal: f64, saturation: f64) -> (S, S) {
    let (value, slope) = exponential_junction_at_argument(argument.primal(), thermal, saturation);
    let slope = argument.clone().exp_with_primal(slope);
    let current = argument
        .clone()
        .compose_derivative(value, &slope.clone().scale(thermal));
    (current, slope)
}

fn limited_forward<S: Constitutive>(argument: &S, thermal: f64) -> SpiceResult<(S, S)> {
    if argument.compare(-EXP_THRESHOLD) == Some(Ordering::Less) {
        Ok((argument.constant(MIN_EXP - 1.), argument.constant(0.)))
    } else if argument.primal().abs() < 0.5 {
        let difference = argument.clone().exp_m1();
        let slope = difference.clone().offset(1.).divide_constant(thermal)?;
        Ok((difference, slope))
    } else {
        let exponential = argument.clone().exp();
        let slope = exponential.clone().divide_constant(thermal)?;
        Ok((exponential.offset(-1.), slope))
    }
}

/// One trap-assisted tunnelling law, shared by area, sidewall and
/// gate-sidewall terms on both physical junctions. C stores the negative
/// of its exponent derivative because the tunnelling current is subtracted.
fn reverse_tunneling<S: Constitutive>(
    voltage: S,
    thermal: f64,
    threshold: f64,
) -> SpiceResult<(S, S)> {
    let distance = voltage.clone().scale(-1.).offset(threshold);
    let normalized = -voltage.primal() / thermal;
    let (value, derivative) = if distance.compare(threshold * 1e-3) == Some(Ordering::Less) {
        (normalized * 1e3, voltage.constant(1e3 / thermal))
    } else {
        let reciprocal = voltage.constant(1.).divide(&distance)?;
        let derivative = if threshold > 0.
            && thermal > 0.
            && threshold.is_finite()
            && thermal.is_finite()
            && voltage.primal().is_finite()
        {
            let factor = voltage.constant(threshold).divide(&distance)?;
            factor.clone().multiply(&factor.divide_constant(thermal)?)
        } else {
            // Keep the reference nonphysical argument propagation.
            voltage
                .clone()
                .multiply(&reciprocal)
                .mul_add(&reciprocal, &reciprocal)
                .scale(threshold / thermal)
        };
        (normalized * threshold * reciprocal.primal(), derivative)
    };
    // The independently rationalized slope avoids cancellation of the two
    // quotient partials at very large reverse bias. Use it to lift the
    // original rounded argument rather than differentiating the quotient.
    let argument = voltage.compose_derivative(value, &derivative.clone().scale(-1.));
    let (exponential, slope) = limited_exponential(argument.clone());
    let difference = if argument.primal().abs() < 0.5 {
        argument.exp_m1()
    } else {
        exponential.offset(-1.)
    };
    Ok((difference, slope.multiply(&derivative)))
}

/// One temperature-bound trap-assisted tunnelling region.
#[derive(Clone, Copy)]
struct Tunnel {
    density: f64,
    thermal: f64,
    threshold: f64,
}

/// Preserve bottom/side/gate-side order, including empty regions, but
/// bind their temperature factors only once. The empty set has no laws
/// or guards to evaluate.
struct Tunnels(Option<[Option<Tunnel>; 3]>);

impl Tunnels {
    fn new(thermal: f64, terms: [(f64, f64, f64); 3]) -> Self {
        let terms = terms.map(|(density, emission, threshold)| {
            (density != 0.).then_some(Tunnel {
                density,
                thermal: thermal * emission,
                threshold,
            })
        });
        Self(terms.iter().any(Option::is_some).then_some(terms))
    }

    fn apply<S: Constitutive>(&self, voltage: &S, current: S, slope: S) -> SpiceResult<(S, S)> {
        let Some([area, sidewall, gate]) = self.0 else {
            return Ok((current, slope));
        };
        let evaluate = |ordinal, term: Option<Tunnel>| {
            let _scope = voltage.branch_scope(ordinal);
            let Some(Tunnel {
                density,
                thermal,
                threshold,
            }) = term
            else {
                return Ok((voltage.constant(0.), voltage.constant(0.)));
            };
            let (difference, derivative) = reverse_tunneling(voltage.clone(), thermal, threshold)?;
            Ok::<_, crate::primitives::SpiceError>((
                difference.scale(density),
                derivative.scale(density),
            ))
        };
        let (area, area_slope) = evaluate(0, area)?;
        let (sidewall, sidewall_slope) = evaluate(1, sidewall)?;
        let (gate, gate_slope) = evaluate(2, gate)?;
        Ok((
            current.add(&area.add(&sidewall).add(&gate).scale(-1.)),
            slope.add(&area_slope.add(&sidewall_slope).add(&gate_slope)),
        ))
    }
}

struct Junction {
    diode: JunctionDiode,
    tunnels: Tunnels,
    capacitance: JunctionDepletion,
}

/// Keep the same separately rounded geometry products and ordered sum
/// as temperature preparation, which sets the limiting continuations.
fn saturation_current(geometry: [f64; 3], density: [f64; 3]) -> f64 {
    let [area, perimeter, gate_perimeter] = geometry;
    if area <= 0. && perimeter <= 0. {
        return 0.;
    }
    let area_current = area * density[0];
    let sidewall_current = perimeter * density[1];
    let gate_current = gate_perimeter * density[2];
    (area_current + sidewall_current) + gate_current
}

impl Junction {
    fn source(model: &Model, here: &Instance, size: &SizeParam) -> Self {
        let saturation = saturation_current(
            [here.Aseff, here.Pseff, size.weffCJ * here.nf],
            [
                model.SjctTempSatCurDensity,
                model.SjctSidewallTempSatCurDensity,
                model.SjctGateSidewallTempSatCurDensity,
            ],
        );
        Self {
            diode: JunctionDiode {
                saturation,
                thermal: model.vtm * model.SjctEmissionCoeff,
                breakdown_voltage: model.bvs,
                breakdown_coefficient: model.xjbvs,
                breakdown_at_zero: here.XExpBVS,
                forward_voltage: here.vjsmFwd,
                forward_current: here.IVjsmFwd,
                forward_slope: here.SslpFwd,
                reverse_voltage: here.vjsmRev,
                reverse_current: here.IVjsmRev,
                reverse_slope: here.SslpRev,
            },
            tunnels: Tunnels::new(
                model.vtm0,
                [
                    (here.SjctTempRevSatCur, model.njtsstemp, model.vtss),
                    (here.SswTempRevSatCur, model.njtsswstemp, model.vtssws),
                    (here.SswgTempRevSatCur, model.njtsswgstemp, model.vtsswgs),
                ],
            ),
            capacitance: JunctionDepletion::new([
                JunctionCapacitance {
                    zero: model.SunitAreaTempJctCap * here.Aseff,
                    potential: model.PhiBS,
                    grading: model.SbulkJctBotGradingCoeff,
                },
                JunctionCapacitance {
                    zero: model.SunitLengthSidewallTempJctCap * here.Pseff,
                    potential: model.PhiBSWS,
                    grading: model.SbulkJctSideGradingCoeff,
                },
                JunctionCapacitance {
                    zero: model.SunitLengthGateSidewallTempJctCap * size.weffCJ * here.nf,
                    potential: model.PhiBSWGS,
                    grading: model.SbulkJctGateSideGradingCoeff,
                },
            ]),
        }
    }

    fn drain(model: &Model, here: &Instance, size: &SizeParam) -> Self {
        let saturation = saturation_current(
            [here.Adeff, here.Pdeff, size.weffCJ * here.nf],
            [
                model.DjctTempSatCurDensity,
                model.DjctSidewallTempSatCurDensity,
                model.DjctGateSidewallTempSatCurDensity,
            ],
        );
        Self {
            diode: JunctionDiode {
                saturation,
                thermal: model.vtm * model.DjctEmissionCoeff,
                breakdown_voltage: model.bvd,
                breakdown_coefficient: model.xjbvd,
                breakdown_at_zero: here.XExpBVD,
                forward_voltage: here.vjdmFwd,
                forward_current: here.IVjdmFwd,
                forward_slope: here.DslpFwd,
                reverse_voltage: here.vjdmRev,
                reverse_current: here.IVjdmRev,
                reverse_slope: here.DslpRev,
            },
            tunnels: Tunnels::new(
                model.vtm0,
                [
                    (here.DjctTempRevSatCur, model.njtsdtemp, model.vtsd),
                    (here.DswTempRevSatCur, model.njtsswdtemp, model.vtsswd),
                    (here.DswgTempRevSatCur, model.njtsswgdtemp, model.vtsswgd),
                ],
            ),
            capacitance: JunctionDepletion::new([
                JunctionCapacitance {
                    zero: model.DunitAreaTempJctCap * here.Adeff,
                    potential: model.PhiBD,
                    grading: model.DbulkJctBotGradingCoeff,
                },
                JunctionCapacitance {
                    zero: model.DunitLengthSidewallTempJctCap * here.Pdeff,
                    potential: model.PhiBSWD,
                    grading: model.DbulkJctSideGradingCoeff,
                },
                JunctionCapacitance {
                    zero: model.DunitLengthGateSidewallTempJctCap * size.weffCJ * here.nf,
                    potential: model.PhiBSWGD,
                    grading: model.DbulkJctGateSideGradingCoeff,
                },
            ]),
        }
    }

    fn current<S: Constitutive>(
        &self,
        selector: i32,
        voltage: &S,
        gmin: f64,
    ) -> SpiceResult<(S, S)> {
        let (current, slope) = self
            .diode
            .evaluate(selector, voltage, gmin)?
            .ok_or_else(|| {
                crate::primitives::SpiceError::circuit("invalid BSIM4 junction diode mode")
            })?;
        self.tunnels.apply(voltage, current, slope)
    }
}

/// Temperature/geometry-bound source and drain physical junctions. Rebuilt
/// only with a new prepared instance, including swept sensitivity stand-ins.
/// Scalar Newton and physical Taylor evaluation use this same immutable pair.
pub(in crate::devices::bsim4) struct Junctions {
    selector: i32,
    source: Junction,
    drain: Junction,
}

impl Junctions {
    pub(in crate::devices::bsim4) fn new(model: &Model, here: &Instance, size: &SizeParam) -> Self {
        Self {
            selector: model.dioMod,
            source: Junction::source(model, here, size),
            drain: Junction::drain(model, here, size),
        }
    }

    pub(super) fn current_constitutive<S: Constitutive>(
        &self,
        here: &mut Instance,
        gmin: f64,
        bias: &JunctionBias<S>,
    ) -> SpiceResult<[S; 2]> {
        // Keep the reference source-before-drain order.
        let (source, source_slope) = branch_call!(
            bias.source,
            self.source.current(self.selector, &bias.source, gmin)
        )?;
        let (drain, drain_slope) = branch_call!(
            bias.drain,
            self.drain.current(self.selector, &bias.drain, gmin)
        )?;
        here.cbs = source.primal();
        here.gbs = source_slope.primal();
        here.cbd = drain.primal();
        here.gbd = drain_slope.primal();
        Ok([source, drain])
    }

    pub(super) fn charge_constitutive<S: Constitutive>(
        &self,
        here: &mut Instance,
        bias: &JunctionBias<S>,
        mut record: impl FnMut(usize, &S),
    ) -> SpiceResult<[S; 2]> {
        let (source_charge, source_capacitance) = branch_call!(
            bias.source,
            self.source
                .capacitance
                .evaluate(&bias.source, |charge| record(state::QBS, charge))
        )?;
        here.capbs = source_capacitance.primal();
        let (drain_charge, drain_capacitance) = branch_call!(
            bias.drain,
            self.drain
                .capacitance
                .evaluate(&bias.drain, |charge| record(state::QBD, charge))
        )?;
        here.capbd = drain_capacitance.primal();
        Ok([source_charge, drain_charge])
    }

    #[inline(never)]
    pub(super) fn current(
        &self,
        here: &mut Instance,
        ckt: &dyn LoadCkt,
        bias: JunctionBias,
    ) -> SpiceResult<()> {
        self.current_constitutive(here, ckt.gmin(), &bias)?;
        Ok(())
    }

    #[inline(never)]
    pub(super) fn charge(
        &self,
        here: &mut Instance,
        ckt: &mut dyn LoadCkt,
        bias: JunctionBias,
    ) -> SpiceResult<()> {
        self.charge_constitutive(here, &bias, |slot, charge| {
            ckt.set_state0(slot, *charge);
        })?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use ngspice_conformance::arithmetic as oracle_math;

    use super::*;

    fn diode() -> JunctionDiode {
        JunctionDiode {
            saturation: 1e-12,
            thermal: 0.026,
            breakdown_voltage: 0.026 * 2_f64.ln(),
            breakdown_coefficient: 1.,
            breakdown_at_zero: 0.5,
            forward_voltage: 0.1,
            forward_current: 1e-12 * (0.1_f64 / 0.026).exp(),
            forward_slope: 1e-12
                * (oracle_math::add_product(
                    (0.1_f64 / 0.026).exp(),
                    0.5,
                    (-0.1_f64 / 0.026).exp(),
                ))
                / 0.026,
            reverse_voltage: -1.,
            reverse_current: 1e-5,
            reverse_slope: -1e-4,
        }
    }

    #[test]
    fn all_diode_modes_preserve_tiny_bias_and_differential_conductance() {
        for selector in [0, 1, 2] {
            let diode = diode();
            let gain = if selector == 1 { 1. } else { 1.5 };
            let expected = gain * diode.saturation / diode.thermal;
            for voltage in [-1e-22, -1e-18, 1e-18, 1e-22] {
                let (current, slope) = diode.evaluate(selector, &voltage, 0.).unwrap().unwrap();
                assert!((current / (expected * voltage) - 1.).abs() < 8. * f64::EPSILON);
                assert!((slope / expected - 1.).abs() < 8. * f64::EPSILON);
            }
        }
    }

    #[test]
    fn diode_clips_and_continuations_retain_their_defined_regions() {
        let mut diode = diode();
        diode.breakdown_voltage = 40. * diode.thermal;
        diode.breakdown_at_zero = MIN_EXP;
        let (current, slope) = diode.evaluate(2, &0., 0.).unwrap().unwrap();
        assert_eq!(current.to_bits(), 0_f64.to_bits());
        assert!((slope / (diode.saturation / diode.thermal) - 1.).abs() < f64::EPSILON);
        let (current, _) = diode.evaluate(0, &0., 0.).unwrap().unwrap();
        // Mode zero retains the C zero-bias floor but uses the unclipped
        // reverse exponential, unlike mode two.
        assert!(current > 0.);
        let (current, slope) = diode
            .evaluate(1, &(-36. * diode.thermal), 0.)
            .unwrap()
            .unwrap();
        assert_eq!(current, diode.saturation * (MIN_EXP - 1.));
        assert_eq!(slope, 0.);
        diode.forward_voltage = 1e-18;
        diode.forward_current = diode.saturation;
        let (current, _) = diode.evaluate(1, &2e-18, 0.).unwrap().unwrap();
        assert!(
            (current / (2e-18 * diode.saturation / diode.thermal) - 1.).abs() < 4. * f64::EPSILON
        );
    }

    fn close(actual: f64, expected: f64, absolute: f64) {
        assert!(
            (actual - expected).abs() <= oracle_math::add_product(absolute, 8e-12, expected.abs()),
            "{actual:.17e} != {expected:.17e}"
        );
    }

    fn sample(jet: &crate::maths::taylor::Jet, time: f64) -> f64 {
        jet.coefficients()
            .iter()
            .rev()
            .fold(0., |value, coefficient| value.mul_add(time, *coefficient))
    }

    #[test]
    fn diode_modes_share_current_and_partial_germs() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        let diode = diode();
        let gmin = 1e-14;
        let order = 8;
        for selector in [0, 1, 2] {
            for bias in [-1.25, -0.95, -0.7, -0.1, -1e-18, 0., 0.05, 0.15, 1.] {
                let rate = 0.01;
                let voltage = Differential::<1>::variable(0, Jet::affine(order, bias, rate))?;
                let (current, slope) = diode.evaluate(selector, &voltage, gmin)?.unwrap();
                let (scalar_current, scalar_slope) =
                    diode.evaluate(selector, &bias, gmin)?.unwrap();
                close(current.value.value(), scalar_current, 1e-28);
                close(slope.value.value(), scalar_slope, 1e-28);
                let partial = current.gradient[0].as_ref().unwrap();
                for (&actual, &expected) in partial
                    .coefficients()
                    .iter()
                    .zip(slope.value.coefficients())
                {
                    close(actual, expected, 1e-25);
                }
                for time in [-0.03, 0.03] {
                    let (expected, expected_slope) = diode
                        .evaluate(selector, &rate.mul_add(time, bias), gmin)?
                        .unwrap();
                    close(sample(&current.value, time), expected, 1e-25);
                    close(sample(&slope.value, time), expected_slope, 1e-25);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn diode_continuation_selects_the_right_hand_germ_at_joins() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        let diode = diode();
        let gmin = 1e-14;
        for (selector, bias) in [
            (1, diode.forward_voltage),
            (2, diode.forward_voltage),
            (2, diode.reverse_voltage),
        ] {
            for rate in [-0.01, 0.01] {
                let voltage = Differential::<1>::variable(0, Jet::affine(8, bias, rate))?;
                let (current, slope) = diode.evaluate(selector, &voltage, gmin)?.unwrap();
                let time = 0.03;
                let (expected, expected_slope) = diode
                    .evaluate(selector, &rate.mul_add(time, bias), gmin)?
                    .unwrap();
                close(sample(&current.value, time), expected, 1e-25);
                close(sample(&slope.value, time), expected_slope, 1e-25);
            }
        }
        Ok(())
    }

    #[test]
    fn reverse_tunneling_shares_the_physical_derivative_across_exponential_regions()
    -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        for (bias, rate) in [
            (-1e18, 1e15),
            (-100., 0.001),
            (-8., 0.001),
            (-3., 0.001),
            (-0.02, 0.001),
            (0., 0.001),
            (0.5, 0.001),
            (9.995, 0.001),
        ] {
            let voltage = Differential::<1>::variable(0, Jet::affine(8, bias, rate))?;
            let (difference, derivative) = reverse_tunneling(voltage, 0.1, 10.)?;
            let (value, slope) = reverse_tunneling(bias, 0.1, 10.)?;
            close(difference.value.value(), value, 1e-24);
            close(derivative.value.value(), slope, 1e-24);
            for (degree, &expected) in derivative.value.coefficients().iter().enumerate() {
                let actual = difference.gradient[0]
                    .as_ref()
                    .map_or(0., |gradient| gradient.coefficients()[degree]);
                close(-actual, expected, 1e-300);
            }
            for time in [-0.03, 0.03] {
                let (value, slope) = reverse_tunneling(rate.mul_add(time, bias), 0.1, 10.)?;
                close(sample(&difference.value, time), value, 1e-24);
                close(sample(&derivative.value, time), slope, 1e-24);
            }
        }
        Ok(())
    }

    #[test]
    fn active_tunneling_terms_preserve_exact_series_and_only_active_guards() -> SpiceResult<()> {
        use crate::maths::taylor::{
            BranchCapture, Jet, ObservedDifferential, differential::Differential,
        };
        use std::cell::RefCell;

        let thermal = 0.025;
        let base_terms = [(1e-14, 2., 2.), (2e-14, 4., 4.), (3e-14, 5., 8.)];
        for mask in 0..8 {
            let terms = std::array::from_fn(|i| {
                let (density, emission, threshold) = base_terms[i];
                (
                    if mask & (1 << i) == 0 { 0. } else { density },
                    emission,
                    threshold,
                )
            });
            for bias in [-5., -0.5, 0., 0.25, 2.1, 4.1, 8.1] {
                let rate = 0.001;
                let comparisons = RefCell::new(BranchCapture::default());
                let voltage = Differential::<1>::variable(0, Jet::affine(8, bias, rate))?;
                let observed = ObservedDifferential::new(voltage, Some(&comparisons));
                let (current, slope) = Tunnels::new(thermal, terms).apply(
                    &observed,
                    observed.constant(0.),
                    observed.constant(0.),
                )?;
                let mut expected_guards = 0;
                for (density, emission, threshold) in terms {
                    if density != 0. {
                        let trace = RefCell::new(BranchCapture::default());
                        let local = ObservedDifferential::new(
                            Differential::<1>::variable(0, Jet::affine(8, bias, rate))?,
                            Some(&trace),
                        );
                        reverse_tunneling(local, thermal * emission, threshold)?;
                        expected_guards += trace.into_inner().finish()?.len();
                    }
                }
                assert_eq!(
                    std::mem::take(&mut *comparisons.borrow_mut())
                        .finish()?
                        .len(),
                    expected_guards
                );
                // Independent original exponential continuation and derivative,
                // using actual terminal bias rather than the shared kernel.
                for time in [0., 0.001, 0.02] {
                    let voltage = rate.mul_add(time, bias);
                    let mut expected_current = 0.;
                    let mut expected_slope = 0.;
                    for (density, emission, threshold) in terms {
                        let width = thermal * emission;
                        let distance = threshold - voltage;
                        let (arg, derivative) = if distance < threshold * 1e-3 {
                            (-1000. * voltage / width, 1000. / width)
                        } else {
                            (
                                -voltage * threshold / (width * distance),
                                (threshold / distance).powi(2) / width,
                            )
                        };
                        let (value, gradient) = if arg > EXP_THRESHOLD {
                            (
                                super::super::MAX_EXP * (1. + arg - EXP_THRESHOLD),
                                super::super::MAX_EXP,
                            )
                        } else if arg < -EXP_THRESHOLD {
                            (MIN_EXP, 0.)
                        } else {
                            (arg.exp(), arg.exp())
                        };
                        expected_current -= oracle_math::product(density, (value - 1.));
                        expected_slope += oracle_math::product(density * gradient, derivative);
                    }
                    close(sample(&current.inner.value, time), expected_current, 1e-26);
                    close(sample(&slope.inner.value, time), expected_slope, 1e-26);
                }
                for (degree, &expected) in slope.inner.value.coefficients().iter().enumerate() {
                    let actual = current.inner.gradient[0]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, expected, 1e-26);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reverse_tunneling_retains_tiny_current_and_large_reverse_derivative() {
        let (difference, derivative) = reverse_tunneling(-1e-18, 0.1, 10.).unwrap();
        assert!((difference / 1e-17 - 1.).abs() < 4. * f64::EPSILON);
        assert!((derivative / 10. - 1.).abs() < 4. * f64::EPSILON);
        let (_, derivative) = reverse_tunneling(-1e18, 0.1, 10.).unwrap();
        assert!((derivative / (super::super::MAX_EXP * 1e-33) - 1.).abs() < 4. * f64::EPSILON);
    }
}
