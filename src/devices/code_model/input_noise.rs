//! Native spectral input-current generators. Deterministic input-network
//! buffering is independent of these physical noise injection coordinates.

use super::input_network::{InputSpectralLoading, PreparedDifferentialInput};
use crate::devices::{
    Device, LinearContext, ModelContext, StampContext,
    distortion::{DeviceDistortion, DistortionContext},
    noise::{DeviceNoise, NoiseContext, NoiseCoordinate, NoiseFamily, NoiseSource},
    sensitivity::{DeviceSensitivity, FixedLinearSensitivity},
    setup::MatrixSetup,
};
use crate::maths::Vector;
use crate::primitives::{Complex, NodeId, Real, SpiceError, SpiceResult, Wide};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("input noise: {message}"))
}

/// White plus signed 1/f corner, in amplitude units per square-root hertz.
/// A zero amplitude disables this generator. Negative corner frequencies
/// are not silently reflected or clamped.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct WhiteFlickerNoise {
    amplitude: Real,
    corner: Real,
}

impl WhiteFlickerNoise {
    /// Resolve physical white amplitude and signed flicker corner.
    ///
    /// # Errors
    /// Nonfinite coefficients or negative white amplitude.
    pub fn new(amplitude: Real, corner: Real) -> SpiceResult<Self> {
        if !amplitude.is_finite() || amplitude < 0. || !corner.is_finite() {
            return Err(invalid("invalid white/flicker coefficients"));
        }
        Ok(Self { amplitude, corner })
    }

    /// Whether this generator is present at all spectral points.
    #[must_use = "the result indicates whether to allocate a noise source"]
    pub const fn active(self) -> bool {
        self.amplitude != 0.
    }

    /// Whether this generator requires frequency-local evaluation.
    #[must_use = "the result determines whether spectral refresh is needed"]
    pub const fn depends_on_frequency(self) -> bool {
        self.active() && self.corner != 0.
    }

    /// Evaluate amplitude² * (1 + corner/frequency) as a physical PSD.
    /// No intermediate amplitude square or ratio may force avoidable
    /// overflow/underflow; an actually negative density is diagnosed.
    ///
    /// # Errors
    /// Invalid spectral frequency, negative or unrepresentable density.
    pub fn density(self, frequency: Real) -> SpiceResult<Real> {
        if !self.active() {
            return Ok(0.);
        }
        let density = if self.corner == 0. {
            self.amplitude * self.amplitude
        } else {
            if !frequency.is_finite() || frequency <= 0. {
                return Err(invalid("flicker noise needs a positive finite frequency"));
            }
            if self.corner < -frequency {
                return Err(invalid("negative white/flicker spectral density"));
            }
            let sum = frequency + self.corner;
            if sum == 0. {
                return Ok(0.);
            }
            let square = self.amplitude * self.amplitude;
            let ratio = sum / frequency;
            let direct = square * ratio;
            if square.is_normal() && ratio.is_normal() && direct.is_normal() {
                direct
            } else {
                // In the only overflowing-sum case both terms are positive;
                // halving cannot discard a material term in this range.
                let (numerator, power) = if sum.is_finite() {
                    (sum, 0)
                } else {
                    (0.5_f64.mul_add(self.corner, 0.5 * frequency), 1)
                };
                Wide::product_ratio(
                    &[self.amplitude, self.amplitude, numerator],
                    frequency,
                    power,
                )
                .hi
            }
        };
        if !density.is_finite() || density < 0. {
            return Err(invalid("unrepresentable white/flicker spectral density"));
        }
        Ok(density)
    }
}

/// Bias-local return topology of an equivalent input-voltage generator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum InputVoltageDrive {
    /// A ground-referenced command current.
    Ground {
        /// Signed command transconductance.
        tangent: Real,
    },
    /// A coherent command current with two physical supply returns.
    Rails {
        /// Supply terminals, in the same order as the command tangents.
        rails: [NodeId; 2],
        /// Signed branch command derivatives before spectral filtering.
        tangents: [Real; 2],
    },
}

/// Equivalent input-referred voltage noise, transported through the
/// prepared input network to the command-current injection coordinate.
///
/// The nonlinear driver supplies its independently evaluated command
/// derivatives and return topology at the accepted bias point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InputVoltageNoise {
    /// Input-referred voltage PSD law.
    pub law: WhiteFlickerNoise,
    /// Loading policy of the equivalent voltage perturbation.
    pub loading: InputSpectralLoading,
}

impl InputVoltageNoise {
    /// Whether a non-disabled generator needs per-frequency refresh.
    #[must_use = "the result selects spectral noise refresh rather than fixed-bias reuse"]
    pub fn depends_on_frequency(self, input: &PreparedDifferentialInput) -> bool {
        self.law.active()
            && (self.law.depends_on_frequency()
                || input.spectral_depends_on_frequency(self.loading))
    }

    /// Produce one independent generator with coherent command and return
    /// currents. The rail-returned law preserves the correlation between
    /// both branch currents; splitting it into independent generators
    /// would change the physical terminal covariance.
    ///
    /// The injection coordinates and identity stay fixed even when the
    /// gains are zero; only an absent input-voltage law omits the generator.
    ///
    /// # Errors
    /// Invalid spectral material, unrepresentable response or nonfinite
    /// command tangent.
    pub fn source(
        self,
        input: &PreparedDifferentialInput,
        context: &ModelContext,
        drive: InputVoltageDrive,
        destination: NodeId,
    ) -> SpiceResult<Option<NoiseSource>> {
        if !self.law.active() {
            return Ok(None);
        }
        if !context.frequency.is_finite() || context.frequency < 0. {
            return Err(invalid("invalid voltage-noise frequency"));
        }
        let density = self.law.density(context.frequency)?;
        let tangents = match drive {
            InputVoltageDrive::Ground { tangent } => [tangent, 0.],
            InputVoltageDrive::Rails { tangents, .. } => tangents,
        };
        if tangents.iter().any(|tangent| !tangent.is_finite()) {
            return Err(invalid("nonfinite voltage-noise command tangent"));
        }
        let response = if tangents.into_iter().all(|tangent| tangent == 0.) {
            Complex::ZERO
        } else {
            input.differential_response(
                TAU * context.frequency,
                context.configured_gmin,
                self.loading,
            )?
        };
        let [upper, lower] = tangents.map(|tangent| Complex::real(tangent) * response);
        let gain = upper + lower;
        if !gain.is_finite() || !upper.is_finite() || !lower.is_finite() {
            return Err(invalid("nonfinite voltage-noise injection gain"));
        }
        let mut injections = vec![(NoiseCoordinate::Node(destination), gain)];
        if let InputVoltageDrive::Rails { rails, .. } = drive {
            injections.extend([
                (NoiseCoordinate::Node(rails[0]), -upper),
                (NoiseCoordinate::Node(rails[1]), -lower),
            ]);
        }
        Ok(Some(NoiseSource::generalized(
            "input_voltage",
            density,
            injections,
        )))
    }
}

/// Physical primary-input current noise, independent of the deterministic input filters.
///
/// Each input has its own ground-referenced generator.
/// Frequency-proportional common-mode current has two independent coherent
/// generators, one returning through each supply rail.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct InputCurrentNoiseSpec {
    /// Independent input noise in primary input order.
    pub independent: [WhiteFlickerNoise; 2],
    /// Coefficient of common-mode noise amplitude, in A/sqrt(Hz) per Hz.
    pub common_frequency_coefficient: Real,
}

/// Bound spectral-only component; no deterministic loads or time histories.
/// Its physical input and rail terminals retain the caller's node identities.
#[derive(Debug, Clone)]
pub struct InputCurrentNoise {
    name: String,
    // Input positive, input negative, positive supply, negative supply.
    terminals: [NodeId; 4],
    spec: InputCurrentNoiseSpec,
}

impl InputCurrentNoise {
    /// Bind the native input-noise generators to their physical terminals.
    ///
    /// # Errors
    /// Negative or nonfinite common frequency coefficient.
    pub fn new(
        name: impl Into<String>,
        inputs: [NodeId; 2],
        rails: [NodeId; 2],
        spec: InputCurrentNoiseSpec,
    ) -> SpiceResult<Self> {
        if !spec.common_frequency_coefficient.is_finite() || spec.common_frequency_coefficient < 0.
        {
            return Err(invalid("invalid common-current coefficient"));
        }
        Ok(Self {
            name: name.into(),
            terminals: [inputs[0], inputs[1], rails[0], rails[1]],
            spec,
        })
    }

    fn common_density(&self, frequency: Real) -> SpiceResult<Real> {
        let coefficient = self.spec.common_frequency_coefficient;
        if coefficient == 0. {
            return Ok(0.);
        }
        if !frequency.is_finite() || frequency <= 0. {
            return Err(invalid(
                "common-current noise needs a positive finite frequency",
            ));
        }
        let amplitude = coefficient * frequency;
        let density = amplitude * amplitude;
        if !density.is_finite() {
            return Err(invalid("unrepresentable common-current spectral density"));
        }
        Ok(density)
    }

    fn append(
        &self,
        frequency: Real,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let independent = [
            self.spec.independent[0].density(frequency)?,
            self.spec.independent[1].density(frequency)?,
        ];
        let common = self.common_density(frequency)?;
        let [positive, negative, upper, lower] = self.terminals;
        for (index, ((node, law), density)) in [positive, negative]
            .into_iter()
            .zip(self.spec.independent)
            .zip(independent)
            .enumerate()
        {
            if law.active() {
                sources.push(NoiseSource::generalized(
                    if index == 0 { "in_plus" } else { "in_minus" },
                    density,
                    vec![(NoiseCoordinate::Node(node), Complex::real(1.))],
                ));
            }
        }
        if self.spec.common_frequency_coefficient != 0. {
            for (name, rail) in [("common_upper", upper), ("common_lower", lower)] {
                // Preserve exact KCL for each independent covariance factor:
                // the rail returns the sum of both coherent input currents.
                let injection = |node, weight| (NoiseCoordinate::Node(node), Complex::real(weight));
                sources.push(NoiseSource::generalized(
                    name,
                    common,
                    vec![
                        injection(positive, FRAC_1_SQRT_2),
                        injection(negative, FRAC_1_SQRT_2),
                        injection(rail, -2. * FRAC_1_SQRT_2),
                    ],
                ));
            }
        }
        if self.spec.independent.iter().any(|law| law.active())
            || self.spec.common_frequency_coefficient != 0.
        {
            Ok(DeviceNoise::Sources {
                family: NoiseFamily::AnalogCodeModel,
                model: None,
                total: true,
            })
        } else {
            Ok(DeviceNoise::Noiseless)
        }
    }
}

impl Device for InputCurrentNoise {
    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'a'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn setup_matrix(&self, _setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        Ok(true)
    }

    fn stamp(&self, _context: &mut StampContext<'_>) -> SpiceResult<()> {
        Ok(())
    }

    fn assemble_linear(&self, _context: &mut LinearContext<'_>) -> SpiceResult<()> {
        Ok(())
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        _bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_linear(context)
    }

    fn sensitivity(
        &self,
        _context: &crate::devices::ModelContext,
    ) -> SpiceResult<Box<dyn DeviceSensitivity + '_>> {
        Ok(Box::new(FixedLinearSensitivity::new(self, false)))
    }

    fn distortion(&self, _context: &DistortionContext<'_>) -> SpiceResult<DeviceDistortion> {
        Ok(DeviceDistortion::Linear)
    }

    fn noise_depends_on_frequency(&self) -> bool {
        self.spec.common_frequency_coefficient != 0.
            || self
                .spec
                .independent
                .iter()
                .any(|law| law.depends_on_frequency())
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        self.append(context.model_context.frequency, sources)
    }
}
