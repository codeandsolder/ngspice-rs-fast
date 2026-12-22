//! Constitutive laws shared by the conservative BSIM charge models.
//! Numerical rationalizations select by the constant term; physical
//! continuations select by the entire one-sided germ.
#[cfg(test)]
pub(super) mod nqs_test;

use std::cmp::Ordering;

use crate::maths::taylor::{Constitutive, Local, branch_call, reference_product};
use crate::primitives::{Real, SpiceResult};

const EXP_LIMIT: Real = 34.;
const MIN_EXP: Real = 1.713_908_431e-15;
const MAX_EXP: Real = 5.834_617_425e14;

/// The clipped thermal softplus and its independent voltage and slope-factor
/// partials. The upper asymptote is linear; the lower one is proportional
/// to the thermal slope factor. Preserve the reference clipping constants.
pub(super) fn thermal_softplus<S: Constitutive>(
    voltage: &S,
    factor: &S,
    thermal: Real,
) -> SpiceResult<(S, S, S)> {
    let argument = voltage.clone().divide(&factor.clone().scale(thermal))?;
    if argument.compare(EXP_LIMIT) == Some(Ordering::Greater) {
        return Ok((voltage.clone(), voltage.constant(1.), voltage.constant(0.)));
    }
    if argument.compare(-EXP_LIMIT) == Some(Ordering::Less) {
        let slope = thermal * MIN_EXP.ln_1p();
        return Ok((
            factor.clone().scale(slope),
            voltage.constant(0.),
            voltage.constant(slope),
        ));
    }
    thermal_softplus_interior(voltage, factor, thermal, argument)
}

/// Interior of the clipped thermal softplus.
fn thermal_softplus_interior<S: Constitutive>(
    voltage: &S,
    factor: &S,
    thermal: Real,
    argument: S,
) -> SpiceResult<(S, S, S)> {
    // For z > 0, evaluate the linear asymptote plus its small tail.
    // This also avoids cancellation of the n-partial in automatic differentiation.
    if argument.primal() > 0. {
        let inverse = argument.clone().scale(-1.).exp();
        let divisor = inverse.clone().offset(1.);
        let tail = inverse.clone().divide(&divisor)?;
        let sigmoid = divisor.scaled_reciprocal(1.)?;
        let logarithm = inverse.ln_1p()?;
        let entropy = argument.mul_add(&tail, &logarithm);
        let value = factor
            .clone()
            .multiply(&logarithm.scale(thermal))
            .add(voltage);
        let factor_partial = entropy.scale(thermal);
        let value = value.with_partials([voltage, factor], [&sigmoid, &factor_partial]);
        Ok((value, sigmoid, factor_partial))
    } else {
        let exponential = argument.clone().exp();
        let sigmoid = exponential
            .clone()
            .divide(&exponential.clone().offset(1.))?;
        let logarithm = exponential.ln_1p()?;
        let entropy = argument.scale(-1.).mul_add(&sigmoid, &logarithm);
        let value = factor.clone().multiply(&logarithm.scale(thermal));
        let factor_partial = entropy.scale(thermal);
        let value = value.with_partials([voltage, factor], [&sigmoid, &factor_partial]);
        Ok((value, sigmoid, factor_partial))
    }
}

/// BSIM4 effective overdrive, shared between intrinsic DC and the
/// cvchargeMod=1 charge law. Returns value, partial in Vgst and partial in n.
pub(super) fn effective_overdrive<S: Constitutive>(
    voltage: &S,
    factor: &S,
    thermal: Real,
    mstar: Real,
    offset: Real,
    oxide_ratio: Real,
) -> SpiceResult<(S, S, S)> {
    let (numerator, numerator_voltage, numerator_factor) = branch_call!(
        voltage,
        thermal_softplus(&voltage.clone().scale(mstar), factor, thermal)
    )?;
    let argument = voltage
        .clone()
        .scale(mstar - 1.)
        .offset(offset)
        .divide(&factor.clone().scale(thermal))?;
    let (exponential, exp_slope) = if argument.compare(-EXP_LIMIT) == Some(Ordering::Less) {
        (voltage.constant(MIN_EXP), voltage.constant(0.))
    } else if argument.compare(EXP_LIMIT) == Some(Ordering::Greater) {
        (voltage.constant(MAX_EXP), voltage.constant(0.))
    } else {
        let value = argument.clone().exp();
        (value.clone(), value)
    };
    let denominator_voltage = exp_slope
        .clone()
        .scale(oxide_ratio * (mstar - 1.) / thermal);
    let denominator_factor = argument
        .scale(-1.)
        .mul_add(&exp_slope, &exponential)
        .scale(oxide_ratio);
    let denominator = factor
        .clone()
        .multiply(&exponential.scale(oxide_ratio))
        .offset(mstar);
    let value = numerator.divide(&denominator)?;
    let voltage_partial = value
        .clone()
        .scale(-1.)
        .mul_add(&denominator_voltage, &numerator_voltage.scale(mstar))
        .divide(&denominator)?;
    let factor_partial = value
        .clone()
        .scale(-1.)
        .mul_add(&denominator_factor, &numerator_factor)
        .divide(&denominator)?;
    let value = value.with_partials([voltage, factor], [&voltage_partial, &factor_partial]);
    Ok((value, voltage_partial, factor_partial))
}

/// Bias-dependent overlap charge and capacitance. The two rationalized
/// square-root offsets are essential in the small-charge/large-bias tails.
pub(super) fn overlap<S: Constitutive>(
    voltage: S,
    base: Real,
    extra: Real,
    kappa: Real,
) -> SpiceResult<(S, S)> {
    const DELTA: Real = 0.02;
    // No nonlinear overlap component: the charge law is exactly linear.
    if extra == 0. {
        return Ok((voltage.constant(base), voltage.scale(base)));
    }
    let offset = voltage.clone().offset(DELTA);
    let root = offset
        .clone()
        .mul_add(&offset, &voltage.constant(4. * DELTA))
        .sqrt()?;
    // These are algebraically equivalent expressions, not separate
    // physical branches. Do not emit a constitutive event here.
    let half = if offset.primal() > 0. {
        offset.add(&root).scaled_reciprocal(-2. * DELTA)?
    } else {
        offset.add(&root.clone().scale(-1.)).scale(0.5)
    };
    let ratio = half.clone().scale(-4.).divide_constant(kappa)?;
    let secondary = ratio.clone().offset(1.).sqrt()?;
    let secondary_offset = ratio.divide(&secondary.clone().offset(1.))?;
    let correction = secondary_offset
        .clone()
        .divide(&secondary)?
        .multiply(&half.clone().scale(-1.).divide(&root)?);
    let capacitance = voltage
        .constant(extra)
        .mul_add(&correction.scale(-1.), &voltage.constant(base + extra));
    let correction = half
        .scale(-1.)
        .multiply(&secondary_offset.divide(&secondary.offset(1.))?);
    let charge = voltage
        .constant(extra)
        .mul_add(&correction, &voltage.scale(base + extra));
    Ok((capacitance, charge))
}

#[derive(Clone, Copy)]
pub(super) struct JunctionCapacitance {
    pub(super) zero: Real,
    pub(super) potential: Real,
    pub(super) grading: Real,
}

/// A reverse integral bound to its constant capacitance geometry.
struct DepletionRegion {
    zero: Real,
    potential: Real,
    integral_scale: Real,
    grading: DepletionGrading,
}

enum DepletionGrading {
    Half,
    Logarithmic,
    Power { grading: Real, exponent: Real },
}

impl DepletionRegion {
    fn new(part: JunctionCapacitance) -> Option<Self> {
        (part.zero > 0.).then(|| Self {
            zero: part.zero,
            potential: part.potential,
            integral_scale: part.potential * part.zero,
            grading: if part.grading.to_bits() == 0.5_f64.to_bits() {
                DepletionGrading::Half
            } else if part.grading.to_bits() == 1_f64.to_bits() {
                DepletionGrading::Logarithmic
            } else {
                DepletionGrading::Power {
                    grading: part.grading,
                    exponent: 1. - part.grading,
                }
            },
        })
    }

    fn reverse<S: Constitutive>(&self, voltage: &S) -> SpiceResult<(S, S)> {
        let relative = voltage.clone().scale(-1.).divide_constant(self.potential)?;
        match self.grading {
            DepletionGrading::Half => {
                let root = relative.clone().offset(1.).sqrt()?;
                Ok((
                    root.scaled_reciprocal(1.)?,
                    relative.divide(&root.offset(1.))?.scale(-2.),
                ))
            }
            DepletionGrading::Logarithmic => {
                let log = relative.ln_1p()?;
                Ok((log.clone().scale(-1.).exp(), log.scale(-1.)))
            }
            DepletionGrading::Power { grading, exponent } => {
                let log = relative.ln_1p()?;
                let factor = log.clone().scale(-grading).exp();
                let integral = log
                    .scale(exponent)
                    .exp_m1()
                    .scale(-1.)
                    .divide_constant(exponent)?;
                Ok((factor, integral))
            }
        }
    }
}

/// Three temperature/geometry-bound junction regions. The reverse integral
/// and quadratic forward continuation meet at zero bias. Inactive reverse
/// regions are absent; retain the exact ordered forward reduction and
/// reference state-write sequence, including an empty bottom region.
pub(super) struct JunctionDepletion {
    regions: [Option<DepletionRegion>; 3],
    zero: Real,
    forward_slope: Real,
}

impl JunctionDepletion {
    pub(super) fn new(parts: [JunctionCapacitance; 3]) -> Self {
        let [bottom, side, gate] = parts;
        Self {
            regions: parts.map(DepletionRegion::new),
            zero: bottom.zero + side.zero + gate.zero,
            forward_slope: bottom.zero * bottom.grading / bottom.potential
                + side.zero * side.grading / side.potential
                + gate.zero * gate.grading / gate.potential,
        }
    }

    /// Returns charge and differential capacitance before multiplicity.
    pub(super) fn evaluate<S: Constitutive>(
        &self,
        voltage: &S,
        mut observe_charge: impl FnMut(&S),
    ) -> SpiceResult<(S, S)> {
        if voltage.compare(0.) == Some(Ordering::Less) {
            let mut charge = voltage.constant(0.);
            let mut cap = voltage.constant(0.);
            for (index, region) in self.regions.iter().enumerate() {
                if let Some(region) = region {
                    let (factor, integral) = region.reverse(voltage)?;
                    charge = voltage
                        .constant(region.integral_scale)
                        .mul_add(&integral, &charge);
                    cap = voltage.constant(region.zero).mul_add(&factor, &cap);
                    observe_charge(&charge);
                } else if index == 0 {
                    observe_charge(&charge);
                }
            }
            Ok((charge, cap))
        } else {
            let increment = voltage.clone().scale(self.forward_slope);
            let charge = voltage.clone().multiply(
                &voltage
                    .constant(0.5)
                    .mul_add(&increment, &voltage.constant(self.zero)),
            );
            observe_charge(&charge);
            Ok((charge, increment.offset(self.zero)))
        }
    }
}

/// Tangent-matched rational continuation of a linear constitutive factor.
/// Below the join, the displacement is compressed toward -1/stiffness;
/// both value and first partial match the linear law at the join.
#[inline]
pub(super) fn rational_floor<S: Constitutive>(
    x: S,
    join: Real,
    offset: Real,
    stiffness: Real,
) -> SpiceResult<(S, S)> {
    if x.compare(join) == Some(Ordering::Less) {
        let displacement = x.offset(-join);
        let one = displacement.constant(1.);
        let inverse = one
            .clone()
            .divide(&displacement.scale(-stiffness).add(&one))?;
        let limit = join + offset - stiffness.recip();
        let value = inverse
            .constant(stiffness.recip())
            .mul_add(&inverse, &inverse.constant(limit));
        let slope = inverse.clone().multiply(&inverse);
        Ok((value, slope))
    } else {
        let one = x.constant(1.);
        Ok((x.offset(offset), one))
    }
}

/// Reciprocal of the same continued resistance/body-bias factor.
#[inline]
pub(super) fn reciprocal_floor<S: Constitutive>(
    x: S,
    join: Real,
    stiffness: Real,
) -> SpiceResult<(S, S)> {
    let (value, slope) = branch_call!(x, rational_floor(x, join, 1., stiffness))?;
    let reciprocal = value.scaled_reciprocal(1.)?;
    let derivative = slope
        .scale(-1.)
        .multiply(&reciprocal.clone().multiply(&reciprocal));
    Ok((reciprocal, derivative))
}

/// Smooth positive half-root, evaluated using its conjugate on the small
/// negative tail. The selection is numerical, not a physical branch.
pub(super) fn positive_half_sum<S: Constitutive>(x: S, root: S, product: S) -> SpiceResult<S> {
    if x.primal() >= 0. {
        Ok(root.midpoint(&x))
    } else {
        product.scale(2.).divide(&root.add(&x.scale(-1.)))
    }
}

/// Regularized positive part and its partial in the input coordinate.
#[inline]
pub(super) fn smooth_positive<S: Constitutive>(
    x: S,
    quarter_width_squared: Real,
) -> SpiceResult<(S, S)> {
    if quarter_width_squared == 0.
        && let Some(direction) = x.compare(0.)
    {
        return Ok(match direction {
            Ordering::Less => (x.constant(0.), x.constant(0.)),
            Ordering::Greater => {
                let slope = x.constant(1.);
                (x, slope)
            }
            Ordering::Equal => (x.clone().scale(0.5), x.constant(0.5)),
        });
    }
    let root = x
        .clone()
        .mul_add(&x, &x.constant(4. * quarter_width_squared))
        .sqrt()?;
    positive_from_root(x, &root, quarter_width_squared)
}

/// Value and slope of the regularized positive part from its existing
/// square root. Sharing the root also avoids re-evaluating the body limiter.
#[inline]
fn positive_from_root<S: Constitutive>(x: S, root: &S, width: Real) -> SpiceResult<(S, S)> {
    let value = positive_half_sum(x.clone(), root.clone(), x.constant(width))?;
    let slope_value = value.clone().divide(root)?.primal();
    let curvature = x
        .constant(2. * width)
        .divide(root)?
        .divide(root)?
        .divide(root)?;
    let slope = x.clone().compose_derivative(slope_value, &curvature);
    let value = x.compose_derivative(value.primal(), &slope);
    Ok((value, slope))
}

/// A prepared quadratic drain root. Evaluate only the value, gaps and
/// partials consumed by the caller; all evaluations use the same root.
pub(super) struct DrainRoot<S> {
    saturation: S,
    drain: S,
    difference: S,
    root: S,
    delta: Real,
    abrupt: Option<Ordering>,
}

/// Independent root partials for numerical cross-checks.
#[cfg(test)]
pub(super) struct DrainSmoothing<S> {
    pub(super) effective: S,
    pub(super) drain_excess: S,
    pub(super) saturation_partial: S,
    pub(super) drain_partial: S,
}

#[inline]
pub(super) fn smooth_drain<S: Constitutive>(
    saturation: S,
    drain: S,
    delta: Real,
) -> SpiceResult<DrainRoot<S>> {
    let difference = saturation
        .clone()
        .add(&drain.clone().scale(-1.))
        .offset(-delta);
    // Zero smoothing is the exact minimum, not a singular square root.
    // The full one-sided germ selects the active side at a crossing.
    let abrupt = if delta == 0. {
        difference.compare(0.)
    } else {
        None
    };
    let root = match abrupt {
        Some(Ordering::Less) => difference.clone().scale(-1.),
        Some(Ordering::Greater) => difference.clone(),
        Some(Ordering::Equal) => difference.constant(0.),
        None => difference
            .clone()
            .mul_add(&difference, &saturation.clone().scale(4. * delta))
            .sqrt()?,
    };
    Ok(DrainRoot {
        saturation,
        drain,
        difference,
        root,
        delta,
        abrupt,
    })
}

impl<S: Constitutive> DrainRoot<S> {
    /// Smaller root of y² - (sat + drain + delta)y + sat*drain = 0.
    #[inline]
    pub(super) fn effective(&self) -> SpiceResult<S> {
        if let Some(side) = self.abrupt {
            return Ok(match side {
                Ordering::Less => self.saturation.clone(),
                Ordering::Greater => self.drain.clone(),
                Ordering::Equal => self.saturation.clone().midpoint(&self.drain),
            });
        }
        let denominator = self
            .saturation
            .clone()
            .add(&self.drain)
            .offset(self.delta)
            .add(&self.root);
        // Use the conjugate where its denominator is nonzero. Outside that
        // numerical region the direct quadratic root is still the same law.
        if denominator.primal() > 0. && self.delta >= 0. {
            Ok(self
                .saturation
                .clone()
                .divide(&denominator)?
                .scale(2.)
                .multiply(&self.drain))
        } else {
            Ok(self
                .saturation
                .clone()
                .add(&self.difference.clone().midpoint(&self.root).scale(-1.)))
        }
    }

    /// The small drain gap is evaluated directly, without subtracting the root.
    #[inline]
    pub(super) fn drain_excess(&self) -> SpiceResult<S> {
        if let Some(side) = self.abrupt {
            return Ok(match side {
                Ordering::Less => self.difference.clone().scale(-1.),
                Ordering::Greater => self.difference.constant(0.),
                Ordering::Equal => self.difference.clone().scale(-0.5),
            });
        }
        positive_half_sum(
            self.drain
                .clone()
                .add(&self.saturation.clone().scale(-1.))
                .offset(-self.delta),
            self.root.clone(),
            self.drain.clone().scale(self.delta),
        )
    }

    #[inline]
    fn abrupt_slopes(&self) -> Option<[Real; 2]> {
        self.abrupt.map(|side| match side {
            Ordering::Less => [1., 0.],
            Ordering::Greater => [0., 1.],
            // At a stationary crossing choose the symmetric local tangent.
            // A nonstationary Taylor germ has already selected its side.
            Ordering::Equal => [0.5, 0.5],
        })
    }

    #[cfg(test)]
    fn saturation_excess(&self) -> SpiceResult<S> {
        positive_half_sum(
            self.difference.clone(),
            self.root.clone(),
            self.saturation.clone().scale(self.delta),
        )
    }

    /// Evaluate both gaps and independent local partials for reference tests.
    #[cfg(test)]
    pub(super) fn evaluate(&self) -> SpiceResult<DrainSmoothing<S>> {
        let effective = self.effective()?;
        let drain_excess = self.drain_excess()?;
        if let Some([sat, drain]) = self.abrupt_slopes() {
            return Ok(DrainSmoothing {
                saturation_partial: effective.constant(sat),
                drain_partial: effective.constant(drain),
                effective,
                drain_excess,
            });
        }
        let saturation_excess = self.saturation_excess()?;
        Ok(DrainSmoothing {
            effective,
            saturation_partial: drain_excess.clone().divide(&self.root)?,
            drain_partial: saturation_excess.divide(&self.root)?,
            drain_excess,
        })
    }
}

/// A drain root with its two reference-local input directions. Its value
/// law is the same generic quadratic used by every other consumer. Only
/// the stack-local Newton projection uses implicit partials directly;
/// the underlying physical differential retains its complete value germ.
pub(super) struct LocalDrainRoot<S, const N: usize> {
    root: DrainRoot<S>,
    saturation_partials: [Real; N],
    drain_partials: [Real; N],
}

#[inline]
pub(super) fn smooth_local_drain<S: Constitutive, const N: usize>(
    saturation: Local<S, N>,
    drain: Local<S, N>,
    delta: Real,
) -> SpiceResult<LocalDrainRoot<S, N>> {
    Ok(LocalDrainRoot {
        root: smooth_drain(saturation.value, drain.value, delta)?,
        saturation_partials: saturation.partials,
        drain_partials: drain.partials,
    })
}

impl<S: Constitutive, const N: usize> LocalDrainRoot<S, N> {
    #[inline]
    fn project(&self, value: S, slopes: [Real; 2]) -> Local<S, N> {
        let [sat, drain] = slopes;
        Local::new(
            value,
            std::array::from_fn(|i| {
                reference_product(
                    sat,
                    self.saturation_partials[i],
                    drain * self.drain_partials[i],
                )
            }),
        )
    }

    /// The implicit partials of the smaller quadratic root y are
    /// (drain-y)/root and (saturation-y)/root. Evaluate the gaps without
    /// subtracting nearly equal voltages.
    #[inline]
    fn slopes(&self, drain_excess: Real) -> SpiceResult<[Real; 2]> {
        if let Some(slopes) = self.root.abrupt_slopes() {
            return Ok(slopes);
        }
        let root = self.root.root.primal();
        let saturation_gap = positive_half_sum(
            self.root.difference.primal(),
            root,
            self.root.saturation.primal() * self.root.delta,
        )?;
        Ok([drain_excess / root, saturation_gap / root])
    }

    #[inline]
    pub(super) fn effective(&self) -> SpiceResult<Local<S, N>> {
        if let Some(slopes) = self.root.abrupt_slopes() {
            return Ok(self.project(self.root.effective()?, slopes));
        }
        let root = self.root.root.primal();
        let excess = positive_half_sum(
            self.root.drain.primal() - self.root.saturation.primal() - self.root.delta,
            root,
            self.root.drain.primal() * self.root.delta,
        )?;
        let slopes = self.slopes(excess)?;
        Ok(self.project(self.root.effective()?, slopes))
    }

    #[inline]
    pub(super) fn effective_and_excess(&self) -> SpiceResult<(Local<S, N>, Local<S, N>)> {
        let excess = self.root.drain_excess()?;
        let slopes = self.slopes(excess.primal())?;
        let root = self.root.root.primal();
        // 1 - dy/dd = (root - (sat-y))/root, using the conjugate
        // half-root rather than subtracting a slope rounded to unity.
        let complement = if self.root.abrupt.is_some() {
            1. - slopes[1]
        } else {
            positive_half_sum(
                -self.root.difference.primal(),
                root,
                self.root.saturation.primal() * self.root.delta,
            )? / root
        };
        Ok((
            self.project(self.root.effective()?, slopes),
            self.project(excess, [-slopes[0], complement]),
        ))
    }
}

/// Smooth lower body-bias limit and its exact differential. The conjugate
/// expression preserves the zero and tiny-bias limit without subtracting
/// nearly equal threshold voltages.
pub(super) fn body_lower_limit<S: Constitutive>(bias: &S, cutoff: Real) -> SpiceResult<(S, S)> {
    const DELTA: Real = 0.001;
    let argument = bias.clone().offset(-cutoff).offset(-DELTA);
    let width = -DELTA * cutoff;
    let root = argument
        .clone()
        .mul_add(&argument, &bias.constant(4. * width))
        .sqrt()?;
    let half = positive_half_sum(argument.clone(), root.clone(), bias.constant(width))?;
    let slope_value = half.clone().divide(&root)?.primal();
    let curvature = bias
        .constant(2. * width)
        .divide(&root)?
        .divide(&root)?
        .divide(&root)?;
    let derivative = argument.compose_derivative(slope_value, &curvature);
    let sum = bias.clone().offset(cutoff - DELTA);
    let value = if sum.primal() <= 0. && cutoff < 0. {
        bias.clone()
            .scale(2. * cutoff)
            .divide(&sum.add(&root.scale(-1.)))?
    } else {
        half.offset(cutoff)
    };
    Ok((
        bias.clone().compose_derivative(value.primal(), &derivative),
        derivative,
    ))
}

/// BSIM4 upper body-bias limiter at 0.95 phi, in addition to the common
/// lower threshold. Both are smooth physical laws.
pub(super) fn bsim4_body_limit<S: Constitutive>(
    bias: &S,
    cutoff: Real,
    phi: Real,
) -> SpiceResult<(S, S)> {
    let (lower, lower_partial) = body_lower_limit(bias, cutoff)?;
    let upper_limit = 0.95 * phi;
    // Use one root for both the conjugate smaller root and its partial.
    // The upper smoothing difference is sat - drain - delta.
    let upper = smooth_drain(bias.constant(upper_limit), lower.clone(), 0.001)?;
    let (_, slope) = if upper_limit == 0. {
        // Preserve the exact zero-width one-sided positive-part law.
        branch_call!(lower, smooth_positive(upper.difference.clone(), 0.))
    } else {
        positive_from_root(upper.difference.clone(), &upper.root, 0.001 * upper_limit)
    }?;
    let value = lower.compose_derivative(upper.effective()?.primal(), &slope);
    Ok((value, slope.multiply(&lower_partial)))
}

/// Surface potential, square-root factor and local partials of the
/// upper-limited BSIM4 body potential.
pub(super) struct SurfacePotential<S> {
    pub(super) potential: S,
    pub(super) root: S,
    pub(super) potential_partial: S,
    pub(super) root_partial: S,
}

pub(super) fn surface_potential<S: Constitutive>(
    body: &S,
    phi: Real,
) -> SpiceResult<SurfacePotential<S>> {
    let potential = body.clone().scale(-1.).offset(phi);
    let root = potential.clone().sqrt()?;
    let root_partial = root.scaled_reciprocal(-0.5)?;
    Ok(SurfacePotential {
        potential,
        root,
        potential_partial: body.constant(-1.),
        root_partial,
    })
}

/// Short/narrow-channel threshold factor and its exact exponent partial.
/// BSIM4 uses expm1 near zero instead of losing the small difference from
/// unity; the original `MIN_EXP` regularizer is retained.
fn threshold_rolloff<S: Constitutive>(argument: &S) -> SpiceResult<(S, S)> {
    if argument.compare(EXP_LIMIT) != Some(Ordering::Less) {
        return Ok((
            argument.constant(1. / (MAX_EXP - 2.)),
            argument.constant(0.),
        ));
    }
    // Divide numerator and denominator by exp(x). Evaluate the
    // resulting even law on the negative exponential tail.
    // This retains a zero derivative at the exact extremum.
    let sign = if argument.primal() < 0. { -1. } else { 1. };
    let z = argument.clone().scale(-sign);
    let exponential = z.clone().exp();
    let offset = z.exp_m1().scale(-1.);
    let denominator = offset
        .clone()
        .mul_add(&offset, &exponential.clone().scale(2. * MIN_EXP));
    let value = exponential.clone().divide(&denominator)?;
    let slope = offset
        .scale(-sign)
        .multiply(&exponential.offset(1.))
        .divide(&denominator)?
        .multiply(&value);
    let value = argument.clone().compose_derivative(value.primal(), &slope);
    Ok((value, slope))
}

/// Short/narrow-channel factor and independent body/depletion partials.
pub(super) fn channel_rolloff<S: Constitutive>(
    body: &S,
    depletion: &S,
    depletion_root: &S,
    body_coefficient: Real,
    length_factor: Real,
    argument_scale: Real,
) -> SpiceResult<LocalPart<S, 2>> {
    let (body_factor, slope) = branch_call!(
        body,
        rational_floor(body.clone().scale(body_coefficient), -0.5, 1., 8.)
    )?;
    let length = depletion_root
        .clone()
        .multiply(&body_factor)
        .scale(length_factor);
    let argument = length.scaled_reciprocal(argument_scale)?;
    let (value, exponent_partial) = branch_call!(argument, threshold_rolloff(&argument))?;
    let common = exponent_partial.multiply(&argument).scale(-1.);
    let body_partial = common
        .clone()
        .multiply(&slope)
        .scale(body_coefficient)
        .divide(&body_factor)?;
    let depletion_partial = common.scale(0.5).divide(depletion)?;
    Ok(LocalPart {
        value,
        partials: [body_partial, depletion_partial],
    })
}

/// Bias-independent threshold coefficients shared by both generations.
/// The fixed term includes nominal, reference surface, temperature and
/// width corrections; the linear body term includes their body partial.
pub(super) struct ThresholdParameters {
    pub(super) fixed: Real,
    pub(super) surface: Real,
    pub(super) body: Real,
    pub(super) short: Real,
    pub(super) narrow: Real,
    pub(super) eta0: Real,
    pub(super) etab: Real,
    pub(super) theta0vb0: Real,
}

impl ThresholdParameters {
    /// Value and independent partials in body, drain, surface-root,
    /// short-channel factor, narrow-channel factor.
    pub(super) fn evaluate<S: Constitutive>(
        &self,
        body: &S,
        drain: &S,
        surface: &S,
        short: &S,
        narrow: &S,
    ) -> SpiceResult<LocalPart<S, 5>> {
        let (eta, slope) = branch_call!(
            body,
            rational_floor(
                body.clone().scale(self.etab).offset(self.eta0),
                1e-4,
                0.,
                2e4,
            )
        )?;
        let dibl = eta.scale(-self.theta0vb0);
        let value = body
            .clone()
            .scale(self.body)
            .offset(self.fixed)
            .add(&surface.clone().scale(self.surface))
            .add(&short.clone().scale(self.short))
            .add(&narrow.clone().scale(self.narrow));
        let value = dibl.clone().mul_add(drain, &value);
        let body_partial = slope
            .scale(-self.etab * self.theta0vb0)
            .mul_add(drain, &body.constant(self.body));
        Ok(LocalPart {
            value,
            partials: [
                body_partial,
                dibl,
                body.constant(self.surface),
                body.constant(self.short),
                body.constant(self.narrow),
            ],
        })
    }
}

/// Subthreshold slope-factor parameters, including the bias-dependent
/// charge sharing coefficients and interface/oxide capacitances.
pub(super) struct SlopeParameters {
    pub(super) depletion: Real,
    pub(super) coupling: [Real; 3],
    pub(super) interface: Real,
    pub(super) oxide: Real,
}

impl SlopeParameters {
    /// Value and independent partials in body, drain, depletion depth
    /// and the short-channel threshold factor.
    pub(super) fn evaluate<S: Constitutive>(
        &self,
        body: &S,
        drain: &S,
        depletion: &S,
        theta: &S,
    ) -> SpiceResult<LocalPart<S, 4>> {
        let [constant, body_coefficient, drain_coefficient] = self.coupling;
        let coupling = body.constant(drain_coefficient).mul_add(
            drain,
            &body
                .constant(body_coefficient)
                .mul_add(body, &body.constant(constant)),
        );
        let capacitance = depletion.scaled_reciprocal(self.depletion)?;
        let raw = coupling
            .clone()
            .mul_add(theta, &capacitance.clone().offset(self.interface))
            .divide_constant(self.oxide)?;
        let (value, slope) = branch_call!(raw, rational_floor(raw, -0.5, 1., 8.))?;
        let scale = slope.scale(self.oxide.recip());
        let body_partial = theta.clone().scale(body_coefficient).multiply(&scale);
        let drain_partial = theta.clone().scale(drain_coefficient).multiply(&scale);
        let depletion_partial = capacitance.scale(-1.).divide(depletion)?.multiply(&scale);
        let theta_partial = coupling.multiply(&scale);
        Ok(LocalPart {
            value,
            partials: [
                body_partial,
                drain_partial,
                depletion_partial,
                theta_partial,
            ],
        })
    }
}

/// Saturation-shape coefficient, with the exact overdrive partial.
/// The sign of a1 selects a parameterization, not a trajectory event.
#[inline]
pub(super) fn saturation_shape<S: Constitutive>(
    overdrive: &S,
    a1: Real,
    a2: Real,
) -> SpiceResult<(S, S)> {
    if a1 == 0. {
        return Ok((overdrive.constant(a2), overdrive.constant(0.)));
    }
    let (argument, width) = if a1 > 0. {
        (
            overdrive
                .constant(-a1)
                .mul_add(overdrive, &overdrive.constant(1. - a2 - 0.0001)),
            0.0001 * (1. - a2),
        )
    } else {
        (
            overdrive
                .constant(a1)
                .mul_add(overdrive, &overdrive.constant(a2 - 0.0001)),
            0.0001 * a2,
        )
    };
    let (root, partial) = branch_call!(argument, smooth_positive(argument, width))?;
    let value = if a1 > 0. {
        root.scale(-1.).offset(1.)
    } else {
        root
    };
    Ok((value, partial.scale(a1)))
}

/// Substrate-current multiplier before the channel-current product.
/// The exponential is clipped exactly where the compact model clips it.
#[inline]
pub(super) fn impact_ionization<S: Constitutive>(
    excess: &S,
    alpha: Real,
    beta: Real,
) -> SpiceResult<(S, S)> {
    if alpha <= 0. || beta <= 0. {
        return Ok((excess.constant(0.), excess.constant(0.)));
    }
    if excess.compare(beta / EXP_LIMIT) == Some(Ordering::Greater) {
        let argument = excess.scaled_reciprocal(-beta)?;
        let coefficient = argument.clone().exp().scale(alpha);
        let slope = coefficient
            .clone()
            .multiply(&argument.scale(-1.).offset(1.));
        Ok((coefficient.multiply(excess), slope))
    } else {
        let slope = alpha * MIN_EXP;
        Ok((excess.clone().scale(slope), excess.constant(slope)))
    }
}

/// Early voltage due to substrate-current-induced body effect. The
/// caller supplies the version-specific enable predicate.
#[inline]
pub(super) fn substrate_early_voltage<S: Constitutive>(
    excess: &S,
    length: Real,
    threshold: Real,
    scale: Real,
    enabled: bool,
) -> SpiceResult<(S, S)> {
    if !enabled {
        return Ok((excess.constant(MAX_EXP), excess.constant(0.)));
    }
    if excess.compare(threshold / EXP_LIMIT) == Some(Ordering::Greater) {
        let argument = excess.scaled_reciprocal(threshold)?;
        let value = argument.clone().exp().scale(length / scale);
        let slope = argument.scale(-1.).divide(excess)?.multiply(&value);
        Ok((value, slope))
    } else {
        Ok((
            excess.constant(MAX_EXP * length / scale),
            excess.constant(0.),
        ))
    }
}

/// Channel conductance before the series-resistance correction. Independent
/// coordinates are overdrive, bulk factor, effective drain, saturation field
/// times length, and mobility/oxide/geometry coefficient.
#[inline]
pub(super) fn channel_conductance<S: Constitutive>(
    overdrive: &S,
    bulk: &S,
    drain: &S,
    field: &S,
    beta: &S,
    thermal: Real,
) -> SpiceResult<LocalPart<S, 5>> {
    let thermal_overdrive = overdrive.clone().offset(2. * thermal);
    let half_drain = drain.clone().scale(0.5).divide(&thermal_overdrive)?;
    let edge = bulk
        .clone()
        .scale(-1.)
        .mul_add(&half_drain, &overdrive.constant(1.));
    let field_ratio = drain.clone().divide(field)?;
    let denominator = field_ratio.clone().offset(1.);
    let normalized = overdrive.clone().divide(&denominator)?;
    let gain = beta.clone().multiply(&normalized);
    let value = gain.clone().multiply(&edge);
    let gate_partial = beta.clone().divide(&denominator)?.multiply(
        &bulk
            .clone()
            .multiply(&half_drain)
            .multiply(&overdrive.clone().divide(&thermal_overdrive)?)
            .add(&edge),
    );
    let bulk_partial = gain.clone().scale(-1.).multiply(&half_drain);
    let drain_partial = gain
        .scale(-0.5)
        .multiply(bulk)
        .divide(&thermal_overdrive)?
        .add(
            &value
                .clone()
                .scale(-1.)
                .divide(field)?
                .divide(&denominator)?,
        );
    let field_partial = value
        .clone()
        .multiply(&field_ratio)
        .divide(field)?
        .divide(&denominator)?;
    let beta_partial = normalized.multiply(&edge);
    Ok(LocalPart {
        value,
        partials: [
            gate_partial,
            bulk_partial,
            drain_partial,
            field_partial,
            beta_partial,
        ],
    })
}

/// Conductance loaded by the intrinsic source/drain series resistance.
#[inline]
pub(super) fn series_conductance<S: Constitutive>(
    conductance: &S,
    resistance: &S,
) -> SpiceResult<LocalPart<S, 2>> {
    let denominator = conductance
        .clone()
        .mul_add(resistance, &conductance.constant(1.));
    let inverse = denominator.scaled_reciprocal(1.)?;
    let value = conductance.clone().multiply(&inverse);
    let conductance_partial = inverse.clone().multiply(&inverse);
    let resistance_partial = value.clone().scale(-1.).multiply(&value);
    Ok(LocalPart {
        value,
        partials: [conductance_partial, resistance_partial],
    })
}

/// Smaller root of a*y²/2 - b*y + c = 0, regular in the linear limit.
pub(super) struct SaturationRoot<S> {
    pub(super) value: S,
    discriminant: S,
}

impl<S: Constitutive> SaturationRoot<S> {
    pub(super) fn new(a: &S, b: S, c: S) -> SpiceResult<Self> {
        let discriminant = a
            .clone()
            .scale(-2.)
            .mul_add(&c, &b.clone().multiply(&b))
            .sqrt()?;
        let value = if b.primal() > 0. {
            c.divide(&b.add(&discriminant))?.scale(2.)
        } else {
            b.add(&discriminant.clone().scale(-1.)).divide(a)?
        };
        Ok(Self {
            value,
            discriminant,
        })
    }

    #[cfg(test)]
    pub(super) fn derivative(&self, da: &S, db: &S, dc: &S) -> SpiceResult<S> {
        let y = &self.value;
        y.clone()
            .scale(0.5)
            .multiply(y)
            .mul_add(da, &y.clone().scale(-1.).mul_add(db, dc))
            .divide(&self.discriminant)
    }
}

/// Saturation voltage and implicit local partials. Inputs are the thermal
/// overdrive, bulk factor, saturation field times length, resistance-width
/// product and saturation shape. The rationalized root includes the
/// zero-resistance/unit-shape linear limit without a separate model branch.
#[inline]
pub(super) fn saturation_voltage<S: Constitutive>(
    drive: &S,
    bulk: &S,
    field: &S,
    resistance: &S,
    shape: &S,
) -> SpiceResult<LocalPart<S, 5>> {
    let shape_delta = shape.clone().scale(-1.).offset(1.).divide(shape)?;
    let bulk_resistance = bulk.clone().multiply(resistance);
    let inverse_shape = shape.scaled_reciprocal(1.)?;
    let shape_term = inverse_shape.clone().scale(2.).offset(-1.);
    let mixed = bulk_resistance.clone().scale(3.).add(&shape_term);
    let quadratic = bulk
        .clone()
        .scale(2.)
        .multiply(&bulk_resistance.clone().add(&shape_delta));
    let linear = drive.clone().mul_add(&mixed, &bulk.clone().multiply(field));
    let drive_resistance = drive.clone().multiply(resistance);
    let constant = drive
        .clone()
        .multiply(&drive_resistance.clone().scale(2.).add(field));
    let root = SaturationRoot::new(&quadratic, linear, constant)?;
    let y = &root.value;
    let gap = bulk.clone().scale(-1.).mul_add(y, drive);
    let double_gap = gap.clone().add(drive);
    let drive_partial = y
        .clone()
        .scale(-1.)
        .mul_add(&mixed, &drive_resistance.clone().scale(4.).add(field));
    let bulk_partial = y.clone().multiply(&y.clone().mul_add(
        &bulk_resistance.scale(2.).add(&shape_delta),
        &drive_resistance.scale(-3.).add(&field.clone().scale(-1.)),
    ));
    let resistance_partial = gap.clone().multiply(&double_gap);
    let shape_partial = y
        .clone()
        .multiply(&double_gap)
        .multiply(&inverse_shape.clone().multiply(&inverse_shape));
    Ok(LocalPart {
        partials: [
            drive_partial.divide(&root.discriminant)?,
            bulk_partial.divide(&root.discriminant)?,
            gap.divide(&root.discriminant)?,
            resistance_partial.divide(&root.discriminant)?,
            shape_partial.divide(&root.discriminant)?,
        ],
        value: root.value,
    })
}

/// Saturation Early voltage with local partials in overdrive, bulk factor,
/// saturation voltage, field times length, resistance-width product and
/// saturation shape.
#[inline]
pub(super) fn saturation_early_voltage<S: Constitutive>(
    overdrive: &S,
    bulk: &S,
    saturation: &S,
    field: &S,
    resistance: &S,
    shape: &S,
    thermal: Real,
) -> SpiceResult<LocalPart<S, 6>> {
    let drive = overdrive.clone().offset(2. * thermal);
    let half_saturation = saturation.clone().scale(0.5).divide(&drive)?;
    let edge = bulk
        .clone()
        .scale(-1.)
        .mul_add(&half_saturation, &overdrive.constant(1.));
    let inverse_shape = shape.scaled_reciprocal(1.)?;
    let denominator = bulk
        .clone()
        .mul_add(resistance, &inverse_shape.clone().scale(2.).offset(-1.));
    let product = resistance.clone().multiply(overdrive);
    let numerator = product
        .clone()
        .scale(2.)
        .mul_add(&edge, &field.clone().add(saturation));
    let value = numerator.divide(&denominator)?;
    let drive_partial = bulk
        .clone()
        .multiply(&half_saturation)
        .multiply(&overdrive.clone().divide(&drive)?)
        .add(&edge)
        .multiply(&resistance.clone().scale(2.));
    let bulk_partial = product.clone().scale(-2.).mul_add(
        &half_saturation,
        &value.clone().scale(-1.).multiply(resistance),
    );
    let saturation_partial = product.scale(-1.).multiply(bulk).divide(&drive)?.offset(1.);
    let field_partial = overdrive.constant(1.);
    let resistance_partial = overdrive
        .clone()
        .scale(2.)
        .mul_add(&edge, &value.clone().scale(-1.).multiply(bulk));
    let shape_partial = value
        .clone()
        .scale(2.)
        .multiply(&inverse_shape.clone().multiply(&inverse_shape));
    Ok(LocalPart {
        value,
        partials: [
            drive_partial.divide(&denominator)?,
            bulk_partial.divide(&denominator)?,
            saturation_partial.divide(&denominator)?,
            field_partial.divide(&denominator)?,
            resistance_partial.divide(&denominator)?,
            shape_partial.divide(&denominator)?,
        ],
    })
}

/// Drain-induced barrier-lowering Early voltage with exact partials in the
/// thermal overdrive, bulk factor, saturation voltage and effective body
/// bias. The caller retains the model generation's enable predicate.
#[inline]
pub(super) fn dibl_early_voltage<S: Constitutive>(
    drive: &S,
    bulk: &S,
    saturation: &S,
    body: &S,
    theta: Real,
    body_coefficient: Real,
) -> SpiceResult<LocalPart<S, 4>> {
    let denominator = bulk.clone().mul_add(saturation, drive);
    let ratio = drive.clone().divide(&denominator)?;
    let base = ratio.clone().multiply(drive).scale(theta.recip());
    let (body_factor, slope) = reciprocal_floor(body.clone().scale(body_coefficient), -0.9, 20.)?;
    let scaled = body_factor.clone().scale(theta.recip());
    let derivative_factor = ratio.clone().multiply(&scaled);
    let drain_factor = derivative_factor.clone().scale(-1.).multiply(&ratio);
    let drive_partial = ratio.scale(-1.).offset(2.).multiply(&derivative_factor);
    let bulk_partial = drain_factor.clone().multiply(saturation);
    let saturation_partial = drain_factor.multiply(bulk);
    let body_partial = base.clone().multiply(&slope).scale(body_coefficient);
    let value = base.multiply(&body_factor);
    Ok(LocalPart {
        value,
        partials: [
            drive_partial,
            bulk_partial,
            saturation_partial,
            body_partial,
        ],
    })
}

/// Charge-thickness effective overdrive and its gate partial. The smooth
/// positive root also retains the dependence of its width on overdrive.
pub(super) fn charge_overdrive<S: Constitutive>(
    overdrive: S,
    k1ox: Real,
    moin: Real,
    thermal: Real,
    sqrt_phi: Real,
) -> SpiceResult<(S, S)> {
    let (denominator, surface) = if k1ox <= 0. {
        (0.25 * moin * thermal, 0.5 * sqrt_phi)
    } else {
        (moin * thermal * k1ox * k1ox, k1ox * sqrt_phi)
    };
    let product = overdrive.clone().offset(2. * surface).multiply(&overdrive);
    let delta_phi = product
        .clone()
        .divide_constant(denominator)?
        .ln_1p()?
        .scale(thermal);
    let delta_phi_slope = overdrive
        .clone()
        .offset(surface)
        .scale(2. * thermal)
        .divide(&product.offset(denominator))?;
    let argument = overdrive.clone().add(&delta_phi.scale(-1.)).offset(-0.001);
    let root = argument
        .clone()
        .mul_add(&argument, &overdrive.clone().scale(0.004))
        .sqrt()?;
    let value = positive_half_sum(argument, root.clone(), overdrive.scale(0.001))?;
    let slope = delta_phi_slope
        .scale(-1.)
        .offset(1.)
        .mul_add(&value, &value.constant(0.001))
        .divide(&root)?;
    Ok((value, slope))
}

/// Normalized bulk depletion charge, with its differential capacitance.
/// The negative-potential continuation is linear and the positive root
/// is rationalized to retain very small nonzero charges.
#[inline]
pub(super) fn depletion_charge<S: Constitutive>(k1: Real, increment: S) -> SpiceResult<(S, S)> {
    if k1 == 0. {
        return Ok((increment.constant(0.), increment.constant(0.)));
    }
    if increment.compare(0.) == Some(Ordering::Less) {
        let slope = increment.constant(1.);
        return Ok((increment, slope));
    }
    let base = 0.5 * k1;
    // Use the fused primal through the common arithmetic, not a separately rounded base square.
    let root = increment
        .constant(base)
        .mul_add(&increment.constant(base), &increment)
        .sqrt()?;
    let slope = root.scaled_reciprocal(base)?;
    let difference = if base > 0. {
        increment.divide(&root.offset(base))?
    } else {
        root.offset(-base)
    };
    Ok((difference.scale(k1), slope))
}

/// Constitutive value and analytic partials in the local input coordinates.
pub(super) struct LocalPart<S, const N: usize = 3> {
    pub(super) value: S,
    partials: [S; N],
}

/// Conservative channel inversion, bulk and source charges in reference
/// orientation, before accumulation/depletion, overlap or junction terms.
/// The 50/50 source fraction is half the inversion charge, not half the
/// gate charge. The normalized ratios retain the regularizing 1e-20 in both
/// the values and the exact derivatives.
pub(super) fn channel_inversion<S: Constitutive>(
    overdrive: &S,
    drain: &S,
    bulk: &S,
    oxide_area: &S,
    partition: Real,
    regularization: Real,
) -> SpiceResult<[LocalPart<S, 4>; 3]> {
    let one = overdrive.constant(1.);
    let weighted_drain = bulk.clone().multiply(drain);
    let width = weighted_drain
        .clone()
        .scale(-0.5)
        .add(overdrive)
        .offset(regularization);
    let ratio = weighted_drain.clone().divide(&width)?;
    let normalized_sum = overdrive.clone().offset(regularization).divide(&width)?;
    let fraction = ratio.clone().scale(1. / 12.);
    let edge = fraction.clone().scale(-1.).offset(0.5);
    // weighted_drain * d(fraction)/d(weighted_drain).
    let weighted_fraction_partial = fraction.clone().multiply(&normalized_sum);
    let inversion_gate_partial = ratio.clone().scale(-1.).mul_add(&fraction, &one);
    let inversion_weighted_partial = weighted_fraction_partial
        .clone()
        .add(&edge.clone().scale(-1.));
    let inversion_value = weighted_drain.clone().scale(-1.).mul_add(&edge, overdrive);
    let part = |value: S, du: S, dd: S, da: S| LocalPart {
        value: value.clone().multiply(oxide_area),
        partials: [
            du.multiply(oxide_area),
            dd.multiply(oxide_area),
            da.multiply(oxide_area),
            value,
        ],
    };
    let inversion = part(
        inversion_value.clone(),
        inversion_gate_partial.clone(),
        inversion_weighted_partial.clone().multiply(bulk),
        inversion_weighted_partial.clone().multiply(drain),
    );
    let complement = bulk.clone().scale(-1.).offset(1.);
    let normalized_drain = drain.clone().divide(&width)?;
    let bulk_gate_partial = complement
        .clone()
        .multiply(&normalized_drain)
        .multiply(&fraction);
    let bulk_drain_partial = complement
        .clone()
        .multiply(&inversion_weighted_partial.clone().scale(-1.));
    let bulk_factor_partial = complement
        .clone()
        .multiply(&normalized_drain)
        .multiply(&normalized_sum)
        .scale(1. / 12.)
        .add(&edge)
        .multiply(drain)
        .scale(-1.);
    let bulk_charge = part(
        complement.multiply(drain).multiply(&edge),
        bulk_gate_partial,
        bulk_drain_partial,
        bulk_factor_partial,
    );
    let (source_value, source_gate_partial, source_weighted_partial) = if partition > 0.5 {
        (
            weighted_drain.mul_add(
                &fraction.clone().scale(0.5).offset(-0.25),
                &overdrive.clone().scale(-0.5),
            ),
            ratio
                .scale(-0.5)
                .mul_add(&fraction, &overdrive.constant(-0.5)),
            fraction
                .clone()
                .add(&weighted_fraction_partial)
                .scale(0.5)
                .offset(-0.25),
        )
    } else if partition < 0.5 {
        partition_40_60(overdrive, &weighted_drain, &ratio, &width)?
    } else {
        (
            inversion_value.scale(-0.5),
            inversion_gate_partial.scale(-0.5),
            inversion_weighted_partial.scale(-0.5),
        )
    };
    let source = part(
        source_value,
        source_gate_partial,
        source_weighted_partial.clone().multiply(bulk),
        source_weighted_partial.multiply(drain),
    );
    Ok([inversion, bulk_charge, source])
}

/// Independent local coordinates of the abrupt charge model, in the
/// reference source-oriented frame. The surface term is `k1ox*sqrt(phi_s)`.
pub(super) struct CapZeroBias<S> {
    pub(super) gate: S,
    pub(super) body_cv: S,
    pub(super) surface: S,
    pub(super) drain: S,
    pub(super) bulk_factor: S,
}

/// Prepared, bias-independent parameters of the abrupt C-V model.
#[derive(Clone, Copy)]
pub(super) struct CapZeroParameters {
    pub(super) flatband: Real,
    pub(super) phi: Real,
    pub(super) body_effect: Real,
    pub(super) oxide_area: Real,
    pub(super) partition: Real,
}

impl<S: Constitutive, const N: usize> LocalPart<S, N> {
    fn scaled(&self, factor: Real) -> Self {
        Self {
            value: self.value.clone().scale(factor),
            partials: self.partials.clone().map(|partial| partial.scale(factor)),
        }
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            value: self.value.clone().add(&other.value),
            partials: std::array::from_fn(|i| self.partials[i].clone().add(&other.partials[i])),
        }
    }
}

impl<S: Constitutive, const N: usize> LocalPart<S, N> {
    /// Project the independent constitutive partials onto terminal biases.
    pub(super) fn project<const M: usize>(&self, coordinates: &[[Real; M]; N]) -> [Real; M] {
        std::array::from_fn(|column| {
            self.partials
                .iter()
                .zip(coordinates)
                .fold(0., |sum, (partial, direction)| {
                    reference_product(partial.primal(), direction[column], sum)
                })
        })
    }
}

impl<S: Constitutive, const N: usize> LocalPart<S, N> {
    /// Compose reference-local first derivatives with an outer coordinate
    /// basis while retaining the shared constitutive value unchanged.
    #[inline]
    pub(super) fn into_local<const M: usize>(
        self,
        inputs: [&crate::maths::taylor::Local<S, M>; N],
    ) -> crate::maths::taylor::Local<S, M> {
        let partials = self.project(&inputs.map(|input| input.partials));
        crate::maths::taylor::Local::new(self.value, partials)
    }
}

/// BSIM4 capMod=0: accumulation, depletion, inversion in the linear
/// region, and saturated inversion. The latter is the exact endpoint of
/// the same Ward-Dutton law, with no numerical 1e-20 regularization.
/// Returns gate, bulk and drain charges and all five local partials.
pub(super) fn cap_zero<S: Constitutive>(
    bias: &CapZeroBias<S>,
    parameters: CapZeroParameters,
) -> SpiceResult<[LocalPart<S, 5>; 3]> {
    let CapZeroParameters {
        flatband,
        phi,
        body_effect,
        oxide_area,
        partition,
    } = parameters;
    let zero = bias.gate.constant(0.);
    let accumulation = bias
        .gate
        .clone()
        .add(&bias.body_cv.clone().scale(-1.))
        .offset(-flatband);
    let overdrive = bias
        .gate
        .clone()
        .add(&bias.surface.clone().offset(phi + flatband).scale(-1.));
    let accumulating = accumulation
        .compare(0.)
        .is_some_and(|order| order != Ordering::Greater);
    if accumulating
        || overdrive
            .compare(0.)
            .is_some_and(|order| order != Ordering::Greater)
    {
        let (charge, slope) = if accumulating {
            (accumulation, bias.gate.constant(1.))
        } else {
            branch_call!(accumulation, depletion_charge(body_effect, accumulation))?
        };
        let gate = LocalPart {
            value: charge.scale(oxide_area),
            partials: [
                slope.clone().scale(oxide_area),
                slope.scale(-oxide_area),
                zero.clone(),
                zero.clone(),
                zero.clone(),
            ],
        };
        let bulk = gate.scaled(-1.);
        let drain = LocalPart {
            value: zero.clone(),
            partials: std::array::from_fn(|_| zero.clone()),
        };
        return Ok([gate, bulk, drain]);
    }

    let saturation = overdrive.clone().divide(&bias.bulk_factor)?;
    let gap = bias
        .bulk_factor
        .clone()
        .scale(-1.)
        .mul_add(&bias.drain, &overdrive);
    if gap.compare(0.) != Some(Ordering::Greater) {
        return cap_zero_saturation(bias, parameters, &overdrive, &saturation);
    }

    let [inversion, bulk, source] = channel_inversion(
        &overdrive,
        &bias.drain,
        &bias.bulk_factor,
        &bias.gate.constant(oxide_area),
        partition,
        0.,
    )?;
    let project = |part: LocalPart<S, 4>| {
        let [gate, drain, factor, _oxide] = part.partials;
        let surface = gate.clone().scale(-1.);
        LocalPart {
            value: part.value,
            partials: [gate, zero.clone(), surface, drain, factor],
        }
    };
    let inversion = project(inversion);
    let bulk = project(bulk);
    let source = project(source);
    let surface = LocalPart {
        value: bias.surface.clone().scale(oxide_area),
        partials: [
            zero.clone(),
            zero.clone(),
            bias.gate.constant(oxide_area),
            zero.clone(),
            zero,
        ],
    };
    let bulk = bulk.add(&surface.scaled(-1.));
    let gate = inversion.add(&bulk.scaled(-1.));
    let drain = if partition > 0.5 {
        // For 0/100 partition the drain charge vanishes quadratically
        // at saturation. Compute that small charge directly instead of
        // subtracting the almost equal source and inversion charges.
        cap_zero_drain_tail(bias, &overdrive, gap, oxide_area)?
    } else {
        inversion.add(&source).scaled(-1.)
    };
    Ok([gate, bulk, drain])
}

/// Rationalized 0/100 drain charge in the linear region.
fn cap_zero_drain_tail<S: Constitutive>(
    bias: &CapZeroBias<S>,
    overdrive: &S,
    gap: S,
    oxide_area: Real,
) -> SpiceResult<LocalPart<S, 5>> {
    let width = gap.clone().midpoint(overdrive);
    let ratio = gap.clone().divide(&width)?;
    let value = gap.scale(-0.5 * oxide_area).multiply(&ratio);
    let gate_partial = ratio
        .clone()
        .scale(0.5)
        .offset(-1.)
        .multiply(&ratio)
        .scale(oxide_area);
    let weighted_partial = ratio
        .clone()
        .scale(-0.25)
        .offset(1.)
        .multiply(&ratio)
        .scale(oxide_area);
    Ok(LocalPart {
        value,
        partials: [
            gate_partial.clone(),
            overdrive.constant(0.),
            gate_partial.scale(-1.),
            weighted_partial.clone().multiply(&bias.bulk_factor),
            weighted_partial.multiply(&bias.drain),
        ],
    })
}

/// The saturation endpoint is evaluated directly: the 0/100 drain
/// charge and its derivatives are identically zero, not a subtraction
/// between nearly equal inversion and source charges.
fn cap_zero_saturation<S: Constitutive>(
    bias: &CapZeroBias<S>,
    parameters: CapZeroParameters,
    overdrive: &S,
    saturation: &S,
) -> SpiceResult<[LocalPart<S, 5>; 3]> {
    let CapZeroParameters {
        flatband,
        phi,
        oxide_area,
        partition,
        ..
    } = parameters;
    let zero = bias.gate.constant(0.);
    let third = oxide_area / 3.;
    let two_thirds = 2. * third;
    let saturation_slope = bias.bulk_factor.scaled_reciprocal(third)?;
    let gate = LocalPart {
        value: saturation.clone().scale(-third).add(
            &bias
                .gate
                .clone()
                .offset(-flatband)
                .offset(-phi)
                .scale(oxide_area),
        ),
        partials: [
            saturation_slope.clone().scale(-1.).offset(oxide_area),
            zero.clone(),
            saturation_slope.clone(),
            zero.clone(),
            saturation_slope.multiply(saturation),
        ],
    };
    let inversion = LocalPart {
        value: overdrive.clone().scale(two_thirds),
        partials: [
            bias.gate.constant(two_thirds),
            zero.clone(),
            bias.gate.constant(-two_thirds),
            zero.clone(),
            zero,
        ],
    };
    let bulk = inversion.add(&gate.scaled(-1.));
    let drain_fraction = if partition > 0.5 {
        0.
    } else if partition < 0.5 {
        0.4
    } else {
        0.5
    };
    let drain = inversion.scaled(-drain_fraction);
    Ok([gate, bulk, drain])
}

/// Evaluate the Ward-Dutton polynomial and its overdrive/weighted-drain partials.
fn partition_40_60<S: Constitutive>(
    overdrive: &S,
    weighted_drain: &S,
    ratio: &S,
    width: &S,
) -> SpiceResult<(S, S, S)> {
    // Evaluate the Ward-Dutton cubic divided by width² without forming
    // powers of a small dimensional voltage in numerator/denominator.
    let normalized_gate = overdrive.clone().divide(width)?;
    let ratio_squared = ratio.clone().multiply(ratio);
    let gate_squared = normalized_gate.clone().multiply(&normalized_gate);
    let mixed = normalized_gate.multiply(ratio);
    let polynomial = ratio_squared
        .clone()
        .scale(2. / 3.)
        .add(&gate_squared)
        .add(&mixed.clone().scale(-4. / 3.));
    let value = overdrive
        .clone()
        .mul_add(
            &polynomial,
            &weighted_drain
                .clone()
                .multiply(&ratio_squared)
                .scale(-2. / 15.),
        )
        .scale(-0.5);
    let relative = value.clone().divide(width)?;
    let du = gate_squared
        .clone()
        .scale(3.)
        .add(&mixed.clone().scale(-8. / 3.))
        .add(&ratio_squared.clone().scale(2. / 3.))
        .scale(-0.5)
        .add(&relative.clone().scale(-2.));
    let dt = gate_squared
        .scale(-4. / 3.)
        .add(&mixed.scale(4. / 3.))
        .add(&ratio_squared.scale(-0.4))
        .scale(-0.5)
        .add(&relative);
    Ok((value, du, dt))
}

/// Effective gate voltage and local gate derivative after poly-Si depletion.
/// BSIM3 and BSIM4 use the same law, but their reference electron-charge
/// constants differ. The prepared scale preserves that distinction.
pub(super) fn poly_depletion<S: Constitutive>(
    voltage: S,
    threshold: Real,
    doping: Real,
    permittivity: Real,
    oxide_capacitance: Real,
    electron_charge: Real,
) -> SpiceResult<(S, S)> {
    if !(1e18 < doping && doping < 1e25 && permittivity != 0.)
        || voltage.compare(threshold) != Some(Ordering::Greater)
    {
        let slope = voltage.constant(1.);
        return Ok((voltage, slope));
    }
    let scale =
        1e6 * electron_charge * permittivity * doping / (oxide_capacitance * oxide_capacitance);
    let overdrive = voltage.clone().offset(-threshold);
    let root = overdrive
        .clone()
        .scale(2.)
        .divide_constant(scale)?
        .offset(1.)
        .sqrt()?;
    // Rationalize the two small square-root differences; the gate slope
    // must not subtract nearly equal halves near the depletion threshold.
    let gate_drop = overdrive.scale(2.).divide(&root.clone().offset(1.))?;
    let poly = gate_drop
        .clone()
        .scale(0.5)
        .multiply(&gate_drop)
        .divide_constant(scale)?;
    let barrier = poly.clone().scale(-1.).offset(1.07);
    let band_root = barrier
        .clone()
        .mul_add(&barrier, &voltage.constant(0.224))
        .sqrt()?;
    let band_drop = poly
        .scale(2.24)
        .divide(&barrier.clone().scale(-1.).offset(2.24).add(&band_root))?;
    let slope = gate_drop.scale(-0.5).divide(&root.scale(scale))?.mul_add(
        &barrier.divide(&band_root)?.offset(1.),
        &voltage.constant(1.),
    );
    Ok((voltage.add(&band_drop.scale(-1.)), slope))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::maths::taylor::{Jet, differential::Differential};

    const ORDER: usize = 8;
    type Law = Differential<1>;

    fn close(actual: Real, expected: Real, absolute: Real) {
        // Preserve the independently rounded relative term in the error budget.
        let relative = 4e-12 * expected.abs();
        let budget = absolute + relative;
        assert!(
            (actual - expected).abs() <= budget,
            "{actual:.17e} != {expected:.17e}"
        );
    }

    fn variable(bias: Real, rate: Real) -> SpiceResult<Law> {
        Law::variable(0, Jet::affine(ORDER, bias, rate))
    }

    fn value_at(jet: &Jet, time: Real) -> Real {
        jet.coefficients()
            .iter()
            .rev()
            .fold(0., |value, coefficient| value.mul_add(time, *coefficient))
    }

    fn check_charge_gradient(charge: &Law, cap: &Law) {
        let gradient = charge.gradient[0].as_ref().unwrap();
        for (&actual, &expected) in gradient.coefficients().iter().zip(cap.value.coefficients()) {
            close(actual, expected, 2e-26);
        }
    }

    #[test]
    fn body_limits_and_surface_potential_match_reference_and_directional_derivatives()
    -> SpiceResult<()> {
        let cutoff: Real = -3.;
        let phi: Real = 0.75;
        for bias in [
            -30.0_f64, -3., -2.999, -0.5, -1e-16, 0., 1e-16, 0.1, 0.7125, 1.5,
        ] {
            for direction in [-1., 1.] {
                let rate = if bias.abs() > 0. && bias.abs() < 1e-12 {
                    0.1 * bias.abs() * direction
                } else {
                    0.0001 * direction
                };
                let input = variable(bias, rate)?;
                let (lower, lower_partial) = body_lower_limit(&input, cutoff)?;
                check_charge_gradient(&lower, &lower_partial);
                let (limited_body, exact_partial) = bsim4_body_limit(&input, cutoff, phi)?;
                check_charge_gradient(&limited_body, &exact_partial);
                let body = Law::variable(0, limited_body.value.clone())?;
                let surface = surface_potential(&body, phi)?;
                check_charge_gradient(&surface.potential, &surface.potential_partial);
                check_charge_gradient(&surface.root, &surface.root_partial);
                for time in [0., 0.001, 0.02] {
                    let b = value_at(&body.value, time);
                    close(value_at(&surface.potential.value, time), phi - b, 1e-14);
                    close(value_at(&surface.root.value, time), (phi - b).sqrt(), 1e-14);
                }
                for time in [0., 0.001, 0.02] {
                    let b = rate.mul_add(time, bias);
                    let x = b - cutoff - 0.001;
                    let raw = cutoff + x.midpoint(x.mul_add(x, -0.004 * cutoff).sqrt());
                    let upper = 0.95 * phi;
                    let x = upper - raw - 0.001;
                    let limited = upper - x.midpoint(x.mul_add(x, 0.004 * upper).sqrt());
                    close(value_at(&lower.value, time), raw, 3e-15);
                    close(value_at(&limited_body.value, time), limited, 3e-15);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn threshold_rolloff_matches_independent_equations() -> SpiceResult<()> {
        for bias in [-10.0_f64, -1., -1e-8, 0., 1e-8, 1., 34.] {
            let rate = if bias.abs() < 1e-6 { 1e-11 } else { 0.001 };
            for direction in [-1., 1.] {
                let slope = rate * direction;
                let input = variable(bias, slope)?;
                let (value, partial) = threshold_rolloff(&input)?;
                for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                    let actual = value.gradient[0]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, expected, 1e-10 * value.value.value().abs().max(1.));
                }
                for time in [0.001, 0.02] {
                    let z = slope.mul_add(time, bias);
                    let reference = if z >= 34. {
                        1. / (MAX_EXP - 2.)
                    } else {
                        let e = z.exp();
                        z.exp_m1().mul_add(z.exp_m1(), 2. * MIN_EXP * e).recip() * e
                    };
                    close(value_at(&value.value, time), reference, 1e-20);
                }
            }
        }
        Ok(())
    }

    fn verify_local<const N: usize>(part: &LocalPart<Differential<N>, N>) {
        for (coordinate, partial) in part.partials.iter().enumerate() {
            for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                let actual = part.value.gradient[coordinate]
                    .as_ref()
                    .map_or(0., |g| g.coefficients()[degree]);
                close(actual, expected, 1e-18);
            }
        }
    }

    // Independent C continuation, with separate numerator and denominator
    // products rounded before their offsets are added.
    fn slope_factor_reference(value: Real) -> Real {
        if value < -0.5 {
            let numerator_increment = 3. * value;
            let denominator_increment = 8. * value;
            (1. + numerator_increment) / (3. + denominator_increment)
        } else {
            1. + value
        }
    }

    #[test]
    fn shared_threshold_and_slope_factors_match_reference_trajectories() -> SpiceResult<()> {
        for body in [-3.1, -0.3, 0.1] {
            let depth = 1e-7;
            let b = Differential::<2>::variable(0, Jet::affine(ORDER, body, 0.003))?;
            let d = Differential::<2>::variable(1, Jet::affine(ORDER, depth, 1e-10))?;
            for scale in [-1e-6, 1e-6] {
                let rolloff = channel_rolloff(&b, &d, &d.clone().sqrt()?, 0.2, 0.003, scale)?;
                verify_local(&rolloff);
                for t in [0., 0.01, 0.02] {
                    let x = 0.2 * 0.003_f64.mul_add(t, body);
                    let factor = slope_factor_reference(x);
                    let arg = scale / (0.003 * 1e-10_f64.mul_add(t, depth).sqrt() * factor);
                    let e = arg.exp();
                    let square = (e - 1.).powi(2);
                    let regularizer = 2. * e * MIN_EXP;
                    let expected = e / (square + regularizer);
                    close(value_at(&rolloff.value.value, t), expected, 1e-15);
                }
            }
        }
        for eta0 in [-0.03, 0.07] {
            let parameters = ThresholdParameters {
                fixed: 0.4,
                surface: 0.2,
                body: -0.1,
                short: -0.3,
                narrow: -0.2,
                eta0,
                etab: 0.02,
                theta0vb0: 0.5,
            };
            let point = [-0.3, 0.4, 0.8, 0.2, 0.1];
            let rates = [0.002, 0.003, -0.004, 0.001, -0.002];
            let local =
                |i: usize| Differential::<5>::variable(i, Jet::affine(ORDER, point[i], rates[i]));
            let law =
                parameters.evaluate(&local(0)?, &local(1)?, &local(2)?, &local(3)?, &local(4)?)?;
            verify_local(&law);
            for t in [0., 0.01, 0.02] {
                let [b, drain, root, short, narrow] =
                    std::array::from_fn(|i| rates[i].mul_add(t, point[i]));
                let x = 0.02_f64.mul_add(b, eta0);
                let eta = if x < 1e-4 {
                    let scaled_eta = 2e4 * x;
                    (2e-4 - x) / (3. - scaled_eta)
                } else {
                    x
                };
                let surface_shift = 0.2 * root;
                let body_shift = 0.1 * b;
                let short_shift = 0.3 * short;
                let narrow_shift = 0.2 * narrow;
                let dibl_shift = 0.5 * eta * drain;
                let expected =
                    0.4 + surface_shift - body_shift - short_shift - narrow_shift - dibl_shift;
                close(value_at(&law.value.value, t), expected, 1e-15);
            }
        }
        for interface in [-0.01, 0.001] {
            let parameters = SlopeParameters {
                depletion: 1e-10,
                coupling: [0.001, -0.0002, 0.0003],
                interface,
                oxide: 0.01,
            };
            let point = [-0.3, 0.4, 1e-7, 0.2];
            let rates = [0.002, 0.003, 1e-10, 0.001];
            let local =
                |i: usize| Differential::<4>::variable(i, Jet::affine(ORDER, point[i], rates[i]));
            let law = parameters.evaluate(&local(0)?, &local(1)?, &local(2)?, &local(3)?)?;
            verify_local(&law);
            for t in [0., 0.01, 0.02] {
                let [b, drain, depth, theta] =
                    std::array::from_fn(|i| rates[i].mul_add(t, point[i]));
                let body_coupling = 0.0002 * b;
                let drain_coupling = 0.0003 * drain;
                let coupling = 0.001 - body_coupling + drain_coupling;
                let coupled_charge = coupling * theta;
                let depletion = 1e-10 / depth;
                let raw = (depletion + coupled_charge + interface) / 0.01;
                let expected = slope_factor_reference(raw);
                close(value_at(&law.value.value, t), expected, 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn saturation_and_early_voltages_share_exact_local_partials() -> SpiceResult<()> {
        type Local = Differential<6>;
        for point in [
            [0.8, 1.2, 0.5, 0.2, 0.8, -0.5],
            [0.1, 0.8, 0.1, 0., 1., -1.1],
            [1e-12, 1., 0.8, 1e-13, 0.999_999_999_999, 0.1],
        ] {
            let thermal = 0.026;
            let rates = [point[0] * 0.02, 0.003, 0.004, 0.001, -0.002, 0.003];
            let local = |i: usize| Local::variable(i, Jet::affine(ORDER, point[i], rates[i]));
            let overdrive = local(0)?;
            let bulk = local(1)?;
            let field = local(2)?;
            let resistance = local(3)?;
            let shape = local(4)?;
            let body = local(5)?;
            let drive = overdrive.offset(2. * thermal);
            let saturation = saturation_voltage(&drive, &bulk, &field, &resistance, &shape)?;
            for (coordinate, partial) in saturation.partials.iter().enumerate() {
                for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                    let actual = saturation.value.gradient[coordinate]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, expected, 3e-15);
                }
            }
            // Independent coordinates for the local Early-voltage laws.
            let independent_sat = Local::variable(2, saturation.value.value.clone())?;
            let early = saturation_early_voltage(
                &local(0)?,
                &local(1)?,
                &independent_sat,
                &Local::variable(3, field.value)?,
                &Local::variable(4, resistance.value)?,
                &Local::variable(5, shape.value)?,
                thermal,
            )?;
            let dibl = dibl_early_voltage(
                &drive,
                &bulk,
                &independent_sat,
                &Local::variable(3, body.value)?,
                0.2,
                1.,
            )?;
            for (value, partials) in [
                (&early.value, early.partials.as_slice()),
                (&dibl.value, dibl.partials.as_slice()),
            ] {
                for (coordinate, partial) in partials.iter().enumerate() {
                    for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                        let actual = value.gradient[coordinate]
                            .as_ref()
                            .map_or(0., |g| g.coefficients()[degree]);
                        close(actual, expected, 3e-15);
                    }
                }
            }
            for time in [0., 0.001, 0.02] {
                let [
                    gate_drive,
                    bulk_factor,
                    field_voltage,
                    resistance,
                    shape,
                    body,
                ]: [Real; 6] = std::array::from_fn(|i| rates[i].mul_add(time, point[i]));
                let thermal_drive = 2. * thermal;
                let drive = gate_drive + thermal_drive;
                let resistive_bulk = bulk_factor * resistance;
                let shape_term = (1. - shape) / shape;
                let quadratic = 2. * bulk_factor * (resistive_bulk + shape_term);
                let linear = drive.mul_add(
                    (3. * bulk_factor).mul_add(resistance, 2. / shape - 1.),
                    bulk_factor * field_voltage,
                );
                let constant = drive * (2. * drive).mul_add(resistance, field_voltage);
                let saturated = value_at(&saturation.value.value, time);
                // Check the polynomial rather than a second copy of the root.
                let residual = (0.5 * quadratic * saturated)
                    .mul_add(saturated, (-linear).mul_add(saturated, constant));
                close(residual, 0., 3e-14 * constant.abs());
                let expected_early = (2. * resistance * gate_drive).mul_add(
                    (-0.5 * bulk_factor).mul_add(saturated / drive, 1.),
                    field_voltage + saturated,
                ) / bulk_factor.mul_add(resistance, 2. / shape - 1.);
                let body_factor = if body < -0.9 {
                    20.0_f64.mul_add(body, 17.) / (0.8 + body)
                } else {
                    1. / (1. + body)
                };
                let expected_dibl =
                    drive * drive / bulk_factor.mul_add(saturated, drive) / 0.2 * body_factor;
                close(value_at(&early.value.value, time), expected_early, 1e-14);
                close(value_at(&dibl.value.value, time), expected_dibl, 1e-14);
            }
        }
        Ok(())
    }

    #[test]
    fn channel_and_series_conductance_match_reference_and_partial_germs() -> SpiceResult<()> {
        type Local = Differential<6>;
        for point in [
            [0.8, 1.2, 0.2, 0.5, 0.003, 150.],
            [0.1, 0.8, 0., 0.1, 0.002, 0.],
            [1e-12, 1., 1e-13, 0.8, 0.001, 50.],
        ] {
            let rates = [point[0] * 0.02, 0.003, point[0] * 0.01, 0.004, 1e-5, 0.5];
            let local = |i: usize| Local::variable(i, Jet::affine(ORDER, point[i], rates[i]));
            let thermal = 0.026;
            let channel = channel_conductance(
                &local(0)?,
                &local(1)?,
                &local(2)?,
                &local(3)?,
                &local(4)?,
                thermal,
            )?;
            let series = series_conductance(&channel.value, &local(5)?)?;
            for (coordinate, partial) in channel.partials.iter().enumerate() {
                for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                    let actual = channel.value.gradient[coordinate]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, expected, 1e-22);
                }
            }
            for coordinate in 0..6 {
                let upstream = channel.value.gradient[coordinate]
                    .as_ref()
                    .map_or_else(|| Jet::constant(ORDER, 0.), Clone::clone);
                let mut expected = series.partials[0].value.multiply(&upstream);
                if coordinate == 5 {
                    expected = expected.add(&series.partials[1].value);
                }
                for (degree, &coefficient) in expected.coefficients().iter().enumerate() {
                    let actual = series.value.gradient[coordinate]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, coefficient, 1e-22);
                }
            }
            for time in [0., 0.001, 0.02] {
                let [
                    gate_drive,
                    bulk_factor,
                    drain,
                    field_voltage,
                    beta,
                    resistance,
                ]: [Real; 6] = std::array::from_fn(|i| rates[i].mul_add(time, point[i]));
                let thermal_drive = 2. * thermal;
                let drive = gate_drive + thermal_drive;
                let reference =
                    beta * gate_drive * (-0.5_f64).mul_add(bulk_factor * drain / drive, 1.)
                        / (1. + drain / field_voltage);
                close(value_at(&channel.value.value, time), reference, 1e-24);
                close(
                    value_at(&series.value.value, time),
                    reference / reference.mul_add(resistance, 1.),
                    1e-24,
                );
            }
        }
        Ok(())
    }

    #[test]
    fn transport_continuations_match_reference_and_one_sided_partials() -> SpiceResult<()> {
        for a1 in [-0.4, 0., 0.4] {
            for bias in [0., 0.1, 1., 3., 20.] {
                let a2 = 0.8;
                let (value, slope) = saturation_shape(&variable(bias, 0.01)?, a1, a2)?;
                if a1 != 0. {
                    check_charge_gradient(&value, &slope);
                }
                for time in [0., 0.02] {
                    let u = 0.01_f64.mul_add(time, bias);
                    let reference = if a1 > 0. {
                        let x = (-a1).mul_add(u, 1. - a2 - 0.0001);
                        1. - x.midpoint(x.mul_add(x, 0.0004 * (1. - a2)).sqrt())
                    } else if a1 < 0. {
                        let x = a1.mul_add(u, a2 - 0.0001);
                        x.midpoint(x.mul_add(x, 0.0004 * a2).sqrt())
                    } else {
                        a2
                    };
                    close(value_at(&value.value, time), reference, 1e-15);
                }
            }
        }
        let threshold = 0.34;
        for bias in [0., 1e-18, threshold / 34., 0.04, 0.4] {
            for rate in [-0.0001, 0.0001] {
                let input = variable(bias, rate)?;
                let (impact, slope) = impact_ionization(&input, 2., threshold)?;
                check_charge_gradient(&impact, &slope);
                let (early, slope) = substrate_early_voltage(&input, 1., threshold, 2., true)?;
                for (degree, &expected) in slope.value.coefficients().iter().enumerate() {
                    let actual = early.gradient[0]
                        .as_ref()
                        .map_or(0., |g| g.coefficients()[degree]);
                    close(actual, expected, 1e-25);
                }
                for time in [0.001, 0.02] {
                    let x = rate.mul_add(time, bias);
                    let (i, v) = if x > threshold / 34. {
                        (2. * x * (-threshold / x).exp(), 0.5 * (threshold / x).exp())
                    } else {
                        (2. * MIN_EXP * x, 0.5 * MAX_EXP)
                    };
                    close(value_at(&impact.value, time), i, 1e-25);
                    close(value_at(&early.value, time), v, 1e-25);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn thermal_overdrive_matches_reference_and_local_partials() -> SpiceResult<()> {
        type Local = Differential<2>;
        const THERMAL: Real = 0.03125;
        const FACTOR: Real = 1.5;
        let scale = THERMAL * FACTOR;
        for argument in [-60., -34., -25., -1., 0., 1., 25., 34., 60.] {
            for direction in [-1., 1.] {
                let voltage = scale * argument;
                let rates = [direction * 0.015, 0.001];
                let input = Local::variable(0, Jet::affine(ORDER, voltage, rates[0]))?;
                let factor = Local::variable(1, Jet::affine(ORDER, FACTOR, rates[1]))?;
                for (value, voltage_partial, factor_partial) in [
                    thermal_softplus(&input, &factor, THERMAL)?,
                    effective_overdrive(&input, &factor, THERMAL, 0.6, -0.02, 1.7)?,
                ] {
                    for (coordinate, partial) in
                        [voltage_partial, factor_partial].iter().enumerate()
                    {
                        for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                            let actual = value.gradient[coordinate]
                                .as_ref()
                                .map_or(0., |g| g.coefficients()[degree]);
                            close(actual, expected, 3e-15);
                        }
                    }
                }
                let (soft, _, _) = thermal_softplus(&input, &factor, THERMAL)?;
                let (effective, _, _) =
                    effective_overdrive(&input, &factor, THERMAL, 0.6, -0.02, 1.7)?;
                let reference = |v: Real, n: Real| {
                    let z = v / (THERMAL * n);
                    if z > 34. {
                        v
                    } else if z < -34. {
                        THERMAL * n * MIN_EXP.ln_1p()
                    } else {
                        THERMAL * n * z.exp().ln_1p()
                    }
                };
                for time in [0.001, 0.025] {
                    let v = rates[0].mul_add(time, voltage);
                    let n = rates[1].mul_add(time, FACTOR);
                    close(value_at(&soft.value, time), reference(v, n), 1e-27);
                    let z = (-0.4_f64).mul_add(v, -0.02) / (n * THERMAL);
                    let exponential = if z < -34. {
                        MIN_EXP
                    } else if z > 34. {
                        MAX_EXP
                    } else {
                        z.exp()
                    };
                    let expected = reference(0.6 * v, n) / (1.7 * n).mul_add(exponential, 0.6);
                    close(value_at(&effective.value, time), expected, 1e-27);
                }
            }
        }
        Ok(())
    }

    fn cap_zero_reference(point: [Real; 5], p: CapZeroParameters) -> [Real; 3] {
        let [gate, body, surface, drain, bulk] = point;
        let argument = gate - body - p.flatband;
        let overdrive = gate - (p.flatband + p.phi + surface);
        let area = p.oxide_area;
        if argument <= 0. {
            let charge = area * argument;
            return [charge, -charge, 0.];
        }
        if overdrive <= 0. {
            let half = p.body_effect * 0.5;
            let charge = area * p.body_effect * (half.mul_add(half, argument).sqrt() - half);
            return [charge, -charge, 0.];
        }
        let saturation = overdrive / bulk;
        if drain >= saturation {
            let gate_charge = area * (gate - p.flatband - p.phi - saturation / 3.);
            let inversion = 2. * area / 3. * overdrive;
            let fraction = if p.partition > 0.5 {
                0.
            } else if p.partition < 0.5 {
                0.4
            } else {
                0.5
            };
            return [gate_charge, inversion - gate_charge, -inversion * fraction];
        }
        // Direct C capMod=0 linear-region formula; it computes the drain
        // partition rather than the complementary source partition.
        let sum = 2.0f64.mul_add(saturation, -drain);
        let ratio = drain / (3. * sum);
        let correction = ratio * drain;
        let factor = 0.25 * area * bulk;
        let gate_charge = area * (-0.5_f64).mul_add(drain - correction, gate - p.flatband - p.phi);
        let drain_charge = if p.partition > 0.5 {
            factor * (-3.0_f64).mul_add(correction, 2.0f64.mul_add(drain, -sum))
        } else if p.partition < 0.5 {
            let polynomial = (8. * saturation).mul_add(
                saturation,
                (-6. * saturation).mul_add(drain, 1.2 * drain * drain),
            );
            factor * (ratio / sum).mul_add(-polynomial, drain - sum)
        } else {
            -factor * (sum + correction)
        };
        let inversion = 2. * factor * (sum + correction);
        [gate_charge, inversion - gate_charge, drain_charge]
    }

    #[test]
    fn abrupt_zero_hundred_drain_charge_retains_quadratic_saturation_tail() -> SpiceResult<()> {
        type Local = Differential<2>;
        let area = 2e-12;
        let gate = 0.875;
        let surface = 0.375;
        let drive = gate - surface;
        let gap = 2.0_f64.powi(-40);
        let drain = drive - gap;
        let rate = gap * 0.25;
        let gate_jet = Local::variable(0, Jet::constant(ORDER, gate))?;
        let drain_jet = Local::variable(1, Jet::affine(ORDER, drain, rate))?;
        let [_, _, charge] = cap_zero(
            &CapZeroBias {
                gate: gate_jet,
                body_cv: Local::constant(ORDER, 0.),
                surface: Local::constant(ORDER, surface),
                drain: drain_jet,
                bulk_factor: Local::constant(ORDER, 1.),
            },
            CapZeroParameters {
                flatband: -0.5,
                phi: 0.5,
                body_effect: 0.75,
                oxide_area: area,
                partition: 1.,
            },
        )?;
        // Use the independently known gap rather than subtracting two
        // nearly equal sampled voltages in the reference calculation.
        for time in [0., 0.01, 0.025] {
            let g = (-rate).mul_add(time, gap);
            let width = drive.midpoint(g);
            let reference = -0.5 * area * g * g / width;
            close(value_at(&charge.value.value, time), reference, 0.);
        }
        for (coordinate, partial) in [(0, &charge.partials[0]), (1, &charge.partials[3])] {
            for (&actual, &expected) in charge.value.gradient[coordinate]
                .as_ref()
                .unwrap()
                .coefficients()
                .iter()
                .zip(partial.value.coefficients())
            {
                close(actual, expected, 1e-300);
            }
        }
        Ok(())
    }

    #[test]
    fn abrupt_cv_matches_reference_regions_and_all_local_jacobian_germs() -> SpiceResult<()> {
        type Local = Differential<5>;
        for partition in [0., 0.5, 1.] {
            let parameters = CapZeroParameters {
                flatband: -0.5,
                phi: 0.5,
                body_effect: 0.75,
                oxide_area: 2e-12,
                partition,
            };
            for point in [
                [-0.5, 0.25, 0.375, 0.1, 1.],
                [-0.25, 0.25, 0.375, 0.1, 1.],
                [-0.125, 0.25, 0.375, 0.1, 1.],
                [0.375, 0.25, 0.375, 0.1, 1.],
                [0.875, 0.25, 0.375, 0., 1.],
                [0.875, 0.25, 0.375, 0.2, 1.25],
                [0.875, 0.25, 0.375, 0.5, 1.],
                [0.875, 0.25, 0.375, 0.7, 1.25],
            ] {
                for direction in [-1., 1.] {
                    let rates = [0.02, 0.003, -0.002, 0.04, 0.004].map(|v| v * direction);
                    let law = |index: usize| {
                        Local::variable(index, Jet::affine(ORDER, point[index], rates[index]))
                    };
                    let charges = cap_zero(
                        &CapZeroBias {
                            gate: law(0)?,
                            body_cv: law(1)?,
                            surface: law(2)?,
                            drain: law(3)?,
                            bulk_factor: law(4)?,
                        },
                        parameters,
                    )?;
                    for part in &charges {
                        for (coordinate, partial) in part.partials.iter().enumerate() {
                            for (degree, &expected) in
                                partial.value.coefficients().iter().enumerate()
                            {
                                let actual = part.value.gradient[coordinate]
                                    .as_ref()
                                    .map_or(0., |g| g.coefficients()[degree]);
                                close(actual, expected, 3e-25);
                            }
                        }
                    }
                    for time in [0., 1e-3, 0.025] {
                        let sample = std::array::from_fn(|i| rates[i].mul_add(time, point[i]));
                        let expected = cap_zero_reference(sample, parameters);
                        for (charge, reference) in charges.iter().zip(expected) {
                            close(value_at(&charge.value.value, time), reference, 3e-25);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn rational_continuations_match_reference_and_one_sided_partials() -> SpiceResult<()> {
        // Original C rational factors, parameterized here only to share
        // the independent verification of their linear and continued sides.
        for (join, offset, stiffness, numerator, denominator) in [
            (-0.5, 1., 8., [1., 3.], [3., 8.]),
            (1e-4, 0., 2e4, [2e-4, -1.], [3., -2e4]),
            (2e-8, 0., 1e8, [8e-16, -2e-8], [6e-8, -2.]),
            (0.1, 0., 20., [0.2, -1.], [3., -20.]),
            (-0.9, 1., 20., [0.8, 1.], [17., 20.]),
            (-0.8, 1., 10., [0.6, 1.], [7., 10.]),
        ] {
            let reference = |x: Real| {
                if x < join {
                    f64::mul_add(numerator[1], x, numerator[0])
                        / f64::mul_add(denominator[1], x, denominator[0])
                } else {
                    x + offset
                }
            };
            for (shift, direction) in [(-0.2, -1.), (0., -1.), (0., 1.), (0.2, 1.)] {
                let bias = join + shift / stiffness;
                let rate = direction / (8. * stiffness);
                let (value, slope) =
                    rational_floor(variable(bias, rate)?, join, offset, stiffness)?;
                check_charge_gradient(&value, &slope);
                for time in [0., 1e-3, 0.02] {
                    let x = rate.mul_add(time, bias);
                    close(value_at(&value.value, time), reference(x), 2e-26);
                }
            }
        }
        for (bias, rate) in [(-1.2, 0.01), (-0.9, -0.01), (-0.9, 0.01), (0., -0.01)] {
            let (value, slope) = reciprocal_floor(variable(bias, rate)?, -0.9, 20.)?;
            check_charge_gradient(&value, &slope);
            for time in [0., 1e-3, 0.02] {
                let x = rate.mul_add(time, bias);
                let reference = if x < -0.9 {
                    20.0f64.mul_add(x, 17.) / (0.8 + x)
                } else {
                    1. / (1. + x)
                };
                close(value_at(&value.value, time), reference, 2e-26);
            }
        }
        Ok(())
    }

    #[test]
    fn mixed_junction_depletion_has_exact_one_sided_charge_and_partial_series() -> SpiceResult<()> {
        let parts = [
            JunctionCapacitance {
                zero: 2e-12,
                potential: 0.6,
                grading: 0.5,
            },
            JunctionCapacitance {
                zero: 3e-13,
                potential: 0.9,
                grading: 1.,
            },
            JunctionCapacitance {
                zero: 4e-13,
                potential: 0.8,
                grading: 0.33,
            },
        ];
        let depletion = JunctionDepletion::new(parts);
        for (bias, rate) in [
            (-0.9, 0.04),
            (-1e-14, -0.02),
            (0., -0.04),
            (0., 0.04),
            (0.25, -0.03),
        ] {
            let (charge, cap) = depletion.evaluate(&variable(bias, rate)?, |_| {})?;
            let (scalar_charge, scalar_cap) = depletion.evaluate(&bias, |_| {})?;
            close(charge.value.value(), scalar_charge, 2e-28);
            close(cap.value.value(), scalar_cap, 2e-28);
            check_charge_gradient(&charge, &cap);
            let mut expected = [0.; ORDER + 1];
            let reverse = bias < 0. || (bias == 0. && rate < 0.);
            for part in parts {
                if reverse {
                    let mut coefficient =
                        part.zero * (1. - bias / part.potential).powf(-part.grading);
                    for (degree, term) in (0_u32..).zip(&mut expected) {
                        *term += coefficient;
                        let degree = Real::from(degree);
                        coefficient *= (part.grading + degree) / (degree + 1.) * rate
                            / (part.potential - bias);
                    }
                } else {
                    let scaled_bias = bias * part.grading / part.potential;
                    let zero_degree = part.zero * (1. + scaled_bias);
                    expected[0] += zero_degree;
                    expected[1] += rate * part.zero * part.grading / part.potential;
                }
            }
            for (n, (&actual, &analytic)) in
                cap.value.coefficients().iter().zip(&expected).enumerate()
            {
                close(actual, analytic, 2e-28);
                if n < ORDER {
                    close(
                        charge.value.coefficients()[n + 1],
                        rate * analytic / Real::from(u32::try_from(n + 1).unwrap()),
                        2e-28,
                    );
                }
            }
            let sample = 0.02;
            let (reference, _) = depletion.evaluate(&rate.mul_add(sample, bias), |_| {})?;
            close(value_at(&charge.value, sample), reference, 2e-25);
        }
        Ok(())
    }

    #[test]
    fn overlap_uses_one_charge_law_and_preserves_analytic_capacitance() -> SpiceResult<()> {
        let base = 1.3e-12;
        let extra = 4.7e-13;
        let kappa = 0.6;
        for bias in [-1e6, -1., 0., 1., 1e6] {
            let (cap, charge) = overlap(variable(bias, 0.001)?, base, 0., kappa)?;
            check_charge_gradient(&charge, &cap);
            close(charge.primal(), bias * base, 0.);
        }
        for bias in [-10., -0.8, -0.02, 0., 0.5, 10., 1e6] {
            let rate = 0.001;
            let (cap, charge) = overlap(variable(bias, rate)?, base, extra, kappa)?;
            check_charge_gradient(&charge, &cap);
            for sample in [-0.03, 0.03] {
                let v = rate.mul_add(sample, bias);
                let offset = v + 0.02;
                let square = offset * offset;
                let root = (square + 0.08).sqrt();
                let half = 0.5 * (offset - root);
                let secondary = (1. - 4. * half / kappa).sqrt();
                // Reference's original, unrationalized charge formula.
                let linear_charge = (base + extra) * v;
                let barrier_drop = 0.5 * kappa * (secondary - 1.);
                let overlap_correction = extra * (half + barrier_drop);
                let reference = linear_charge - overlap_correction;
                close(value_at(&charge.value, sample), reference, 2e-23);
            }
        }
        Ok(())
    }

    #[test]
    fn saturation_and_charge_overdrive_preserve_higher_order_partials() -> SpiceResult<()> {
        type Local = Differential<3>;
        let rates = [0.01, -0.02, 0.005];
        for a in [-0.1, 0., 0.1] {
            let b = 1.;
            let c = 0.125;
            let root = SaturationRoot::new(
                &Local::variable(0, Jet::affine(ORDER, a, rates[0]))?,
                Local::variable(1, Jet::affine(ORDER, b, rates[1]))?,
                Local::variable(2, Jet::affine(ORDER, c, rates[2]))?,
            )?;
            for i in 0..3 {
                let basis: [Local; 3] =
                    std::array::from_fn(|j| Local::constant(ORDER, if i == j { 1. } else { 0. }));
                let partial = root.derivative(&basis[0], &basis[1], &basis[2])?;
                for (&actual, &expected) in root.value.gradient[i]
                    .as_ref()
                    .unwrap()
                    .coefficients()
                    .iter()
                    .zip(partial.value.coefficients())
                {
                    close(actual, expected, 2e-15);
                }
            }
            for time in [-0.02, 0.02] {
                let x = value_at(&root.value.value, time);
                let aa = rates[0].mul_add(time, a);
                let bb = rates[1].mul_add(time, b);
                let cc = rates[2].mul_add(time, c);
                let quadratic_term = aa * x * x * 0.5;
                let linear_term = bb * x;
                close(quadratic_term - linear_term + cc, 0., 3e-15);
            }
        }
        for k1 in [0., 0.4] {
            for (bias, rate) in [(1e-20, 1e-21), (0.001, 0.0001), (0.5, 0.01)] {
                let (value, slope) = charge_overdrive(variable(bias, rate)?, k1, 15., 0.026, 0.8)?;
                check_charge_gradient(&value, &slope);
                let time = 0.02;
                let (expected, _) =
                    charge_overdrive(rate.mul_add(time, bias), k1, 15., 0.026, 0.8)?;
                close(value_at(&value.value, time), expected, 1e-30);
            }
        }
        Ok(())
    }

    #[test]
    fn inversion_partitions_match_independent_charge_formulas_and_full_partial_germs()
    -> SpiceResult<()> {
        type Local = Differential<4>;
        let area = 1.7e-12;
        for partition in [0., 0.5, 1.] {
            for (overdrive, drain, bulk) in [
                (0.8, 0., 1.2),
                (0.8, 0.2, 1.2),
                (0.8, 0.6, 1.2),
                (0.2, 0.1, 1.),
                (1e-21, 1e-22, 0.8),
            ] {
                let rates = [overdrive * 0.01, overdrive * 0.01, -0.003, area * 0.02];
                let point = [overdrive, drain, bulk, area];
                let [u, d, a, c] = point;
                let laws = channel_inversion(
                    &Local::variable(0, Jet::affine(ORDER, u, rates[0]))?,
                    &Local::variable(1, Jet::affine(ORDER, d, rates[1]))?,
                    &Local::variable(2, Jet::affine(ORDER, a, rates[2]))?,
                    &Local::variable(3, Jet::affine(ORDER, c, rates[3]))?,
                    partition,
                    1e-20,
                )?;
                for law in &laws {
                    for (coordinate, partial) in law.partials.iter().enumerate() {
                        for (degree, &expected) in partial.value.coefficients().iter().enumerate() {
                            let actual = law.value.gradient[coordinate]
                                .as_ref()
                                .map_or(0., |g| g.coefficients()[degree]);
                            close(actual, expected, 3e-26);
                        }
                    }
                }
                for time in [0., 0.01, 0.025] {
                    let [u, d, a, c]: [Real; 4] =
                        std::array::from_fn(|i| rates[i].mul_add(time, point[i]));
                    // Independently evaluate the original C cubic and charge laws.
                    let weighted = a * d;
                    let width = (-0.5_f64).mul_add(weighted, u) + 1e-20;
                    let denominator = 12. * width;
                    let gate_drop = weighted * (0.5 - weighted / denominator);
                    let gate = c * (u - gate_drop);
                    let half_drain = d * 0.5;
                    let bulk_drop = weighted * d / denominator;
                    let bulk = c * (1. - a) * (half_drain - bulk_drop);
                    let source = if partition > 0.5 {
                        let half_drive = u * 0.5;
                        let quarter_weighted = weighted * 0.25;
                        let correction = weighted * weighted * 0.5 / denominator;
                        -c * (half_drive + quarter_weighted - correction)
                    } else if partition < 0.5 {
                        let quadratic = 2. * weighted * weighted / 3.;
                        let scaled_weighted = 4. * weighted / 3.;
                        let mixed = u * (u - scaled_weighted);
                        let gate_cubic = u * (quadratic + mixed);
                        let drain_cubic = 2. * weighted * weighted * weighted / 15.;
                        -0.5 * c / (width * width) * (gate_cubic - drain_cubic)
                    } else {
                        -gate * 0.5
                    };
                    for (law, expected) in laws.iter().zip([gate, bulk, source]) {
                        close(value_at(&law.value.value, time), expected, 3e-16 * c * u);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn smoothing_retains_full_trajectory_and_local_partials() -> SpiceResult<()> {
        type Pair = Differential<2>;
        let delta = 0.01;
        for (saturation, drain, ds, dd) in [
            (0.5, 0., 0.01, 0.02),
            (0.5, 0.1, 0.01, -0.02),
            (0.5, 0.5, -0.01, 0.02),
            (0.5, 1.2, 0.01, 0.02),
            (1e-8, 1., 1e-9, 0.01),
            (1., 1e-18, 0.01, 1e-19),
        ] {
            let sat = Pair::variable(0, Jet::affine(ORDER, saturation, ds))?;
            let vds = Pair::variable(1, Jet::affine(ORDER, drain, dd))?;
            let law = smooth_drain(sat, vds, delta)?.evaluate()?;
            for (index, partial) in [&law.saturation_partial, &law.drain_partial]
                .into_iter()
                .enumerate()
            {
                let gradient = law.effective.gradient[index].as_ref().unwrap();
                for (&actual, &expected) in gradient
                    .coefficients()
                    .iter()
                    .zip(partial.value.coefficients())
                {
                    close(actual, expected, 3e-15);
                }
            }
            let reconstructed = law.effective.value.clone().add(&law.drain_excess.value);
            let reference = Jet::affine(ORDER, drain, dd);
            for (&actual, &expected) in reconstructed
                .coefficients()
                .iter()
                .zip(reference.coefficients())
            {
                close(actual, expected, 3e-15);
            }
            for time in [0.01, 0.02] {
                let reference =
                    smooth_drain(ds.mul_add(time, saturation), dd.mul_add(time, drain), delta)?
                        .evaluate()?;
                close(
                    value_at(&law.effective.value, time),
                    reference.effective,
                    2e-24,
                );
                close(
                    value_at(&law.drain_excess.value, time),
                    reference.drain_excess,
                    2e-24,
                );
            }
        }
        Ok(())
    }

    #[test]
    fn local_drain_projection_matches_implicit_gaps_and_physical_germs() -> SpiceResult<()> {
        type Pair = Differential<2>;
        for (sat, drain, delta) in [
            (0.5, 0., 0.01),
            (0.5, 0.1, 0.01),
            (0.5, 0.5, 0.01),
            (0.5, 1.2, 0.01),
            (1e-8, 1., 0.01),
            (1., 1e-18, 0.01),
            (1e8, 1e-8, 0.01),
            (1e-8, 1e8, 0.01),
        ] {
            let scalar = smooth_local_drain(
                Local::new(sat, [1., 0.]),
                Local::new(drain, [0., 1.]),
                delta,
            )?;
            let (y, gap) = scalar.effective_and_excess()?;
            let only_y = scalar.effective()?;
            let independent = smooth_drain(sat, drain, delta)?.evaluate()?;
            assert_eq!(y.value.to_bits(), independent.effective.to_bits());
            assert_eq!(gap.value.to_bits(), independent.drain_excess.to_bits());
            assert_eq!(only_y.value.to_bits(), y.value.to_bits());
            for (i, expected) in [independent.saturation_partial, independent.drain_partial]
                .into_iter()
                .enumerate()
            {
                close(y.partials[i], expected, 1e-300);
                close(only_y.partials[i], expected, 1e-300);
                close(
                    y.partials[i] + gap.partials[i],
                    f64::from(u8::from(i == 1)),
                    2e-15,
                );
            }
            let sat = Pair::variable(0, Jet::affine(ORDER, sat, sat * 0.001))?;
            let drain = Pair::variable(1, Jet::affine(ORDER, drain, drain * 0.002))?;
            let reference = smooth_drain(sat.clone(), drain.clone(), delta)?.evaluate()?;
            let local = smooth_local_drain(
                Local::new(sat, [1., 0.]),
                Local::new(drain, [0., 1.]),
                delta,
            )?;
            let (y, gap) = local.effective_and_excess()?;
            assert_eq!(
                y.value.value.coefficients(),
                reference.effective.value.coefficients()
            );
            assert_eq!(
                gap.value.value.coefficients(),
                reference.drain_excess.value.coefficients()
            );
            for (actual, expected) in y.partials.into_iter().zip([
                reference.saturation_partial.primal(),
                reference.drain_partial.primal(),
            ]) {
                close(actual, expected, 1e-300);
            }
        }
        Ok(())
    }

    #[test]
    fn zero_width_drain_selects_one_sided_minimum_without_singular_root() -> SpiceResult<()> {
        type Pair = Differential<2>;
        for (sat, drain, slopes) in [
            (0., 0., [0.5, 0.5]),
            (1., 1., [0.5, 0.5]),
            (1., 2., [1., 0.]),
            (2., 1., [0., 1.]),
            (1e-200, 2e-200, [1., 0.]),
        ] {
            let sat: Real = sat;
            let (y, gap) =
                smooth_local_drain(Local::new(sat, [1., 0.]), Local::new(drain, [0., 1.]), 0.)?
                    .effective_and_excess()?;
            close(y.value, sat.min(drain), 1e-300);
            close(gap.value, (drain - sat).max(0.), 1e-300);
            assert_eq!(y.partials.map(Real::to_bits), slopes.map(Real::to_bits));
            for (i, partial) in gap.partials.into_iter().enumerate() {
                close(partial, Real::from(u8::from(i == 1)) - slopes[i], 1e-300);
            }
        }
        for (sat_rate, drain_rate, slopes) in [
            (0.25, 0.5, [1., 0.]),
            (0.5, 0.25, [0., 1.]),
            (0.25, 0.25, [0.5, 0.5]),
        ] {
            let sat = Pair::variable(0, Jet::affine(ORDER, 1., sat_rate))?;
            let drain = Pair::variable(1, Jet::affine(ORDER, 1., drain_rate))?;
            let (y, gap) =
                smooth_local_drain(Local::new(sat, [1., 0.]), Local::new(drain, [0., 1.]), 0.)?
                    .effective_and_excess()?;
            close(
                y.value.value.coefficients()[1],
                Real::min(sat_rate, drain_rate),
                1e-300,
            );
            close(
                gap.value.value.coefficients()[1],
                (drain_rate - sat_rate).max(0.),
                1e-300,
            );
            assert_eq!(y.partials.map(Real::to_bits), slopes.map(Real::to_bits));
            for (i, gradient) in y.value.gradient.iter().enumerate() {
                let actual = gradient.as_ref().map_or(0., Jet::value);
                close(actual, slopes[i], 1e-300);
            }
        }
        Ok(())
    }

    #[test]
    fn smooth_positive_and_depletion_share_local_derivatives() -> SpiceResult<()> {
        for (bias, rate, width) in [
            (-1e12, 1e10, 0.0025),
            (-0.5, 0.01, 0.0025),
            (0., 0.01, 0.0025),
            (0., -0.01, 0.),
            (0., 0.01, 0.),
            (0.5, -0.01, 0.),
        ] {
            let (value, slope) = smooth_positive(variable(bias, rate)?, width)?;
            for (index, &expected) in slope.value.coefficients().iter().enumerate() {
                let actual = value.gradient[0]
                    .as_ref()
                    .map_or(0., |gradient| gradient.coefficients()[index]);
                close(actual, expected, 1e-300);
            }
            let sample = 0.02;
            let (reference, _) = smooth_positive(rate.mul_add(sample, bias), width)?;
            close(value_at(&value.value, sample), reference, 1e-24);
        }
        for (bias, rate) in [
            (-0.2, 0.01),
            (0., -0.01),
            (0., 0.01),
            (1e-30, 1e-31),
            (0.1, -0.01),
        ] {
            let (charge, slope) = depletion_charge(0.4, variable(bias, rate)?)?;
            check_charge_gradient(&charge, &slope);
            let sample = 0.02;
            let (reference, _) = depletion_charge(0.4, rate.mul_add(sample, bias))?;
            close(value_at(&charge.value, sample), reference, 1e-40);
        }
        Ok(())
    }

    #[test]
    fn poly_depletion_preserves_local_curvature_and_one_sided_threshold() -> SpiceResult<()> {
        const PHI: Real = 0.9;
        const DOPING: Real = 2e19;
        const EPS: Real = 1.03594e-10;
        const COX: Real = 0.0115;
        for electron_charge in [1.602_19e-19, 1.602_176_620_8e-19] {
            let evaluate =
                |voltage| poly_depletion(voltage, PHI, DOPING, EPS, COX, electron_charge);
            let scalar = |voltage| poly_depletion(voltage, PHI, DOPING, EPS, COX, electron_charge);
            for (bias, rate) in [
                (0.7, 0.02),
                (PHI, -0.02),
                (PHI, 0.02),
                (1.5, 0.02),
                (2., -0.02),
            ] {
                let (effective, slope) = evaluate(variable(bias, rate)?)?;
                let (value, derivative) = scalar(bias)?;
                close(effective.value.value(), value, 2e-15);
                close(slope.value.value(), derivative, 2e-15);
                let gradient = effective.gradient[0].as_ref().unwrap();
                for (&actual, &expected) in gradient
                    .coefficients()
                    .iter()
                    .zip(slope.value.coefficients())
                {
                    close(actual, expected, 2e-15);
                }
                let time = 0.03;
                let (expected, expected_slope) = scalar(rate.mul_add(time, bias))?;
                close(value_at(&effective.value, time), expected, 2e-15);
                close(value_at(&slope.value, time), expected_slope, 2e-15);
                if bias.to_bits() == PHI.to_bits() {
                    let scale = 1e6 * electron_charge * EPS * DOPING / (COX * COX);
                    let expected = if rate > 0. {
                        -0.5 * rate * rate / scale * (0.5 + 0.5 * 1.07 / 1.17)
                    } else {
                        0.
                    };
                    close(effective.value.coefficients()[2], expected, 1e-18);
                }
            }
        }
        Ok(())
    }
}
