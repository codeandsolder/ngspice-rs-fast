//! Stack-only first partials in an independently chosen local basis.
//! The value may itself be a physical Taylor germ. The auxiliary partials
//! then retain the reference Newton stamp's local coordinate convention
//! without allocating another series or replacing the physical derivative.

use super::{Constitutive, Local, reference_product};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering;

impl<S: Constitutive, const N: usize> Local<S, N> {
    #[inline]
    pub(crate) const fn new(value: S, partials: [Real; N]) -> Self {
        Self { value, partials }
    }

    #[inline]
    fn lifted(self, value: S, slope: Real) -> Self {
        Self::new(
            value,
            self.partials.map(|p| if p == 0. { 0. } else { p * slope }),
        )
    }
}

impl<S: Constitutive, const N: usize> Constitutive for Local<S, N> {
    type BranchScope = S::BranchScope;
    #[inline]
    fn branch_scope(&self, ordinal: usize) -> Self::BranchScope {
        self.value.branch_scope(ordinal)
    }
    #[inline]
    fn constant(&self, value: Real) -> Self {
        Self::new(self.value.constant(value), [0.; N])
    }

    #[inline]
    fn primal(&self) -> Real {
        self.value.primal()
    }

    #[inline]
    fn compare(&self, boundary: Real) -> Option<Ordering> {
        self.value.compare(boundary)
    }

    #[inline]
    fn add(self, rhs: &Self) -> Self {
        Self::new(
            self.value.add(&rhs.value),
            std::array::from_fn(|i| self.partials[i] + rhs.partials[i]),
        )
    }

    #[inline]
    fn midpoint(self, rhs: &Self) -> Self {
        Self::new(
            self.value.midpoint(&rhs.value),
            std::array::from_fn(|i| self.partials[i].midpoint(rhs.partials[i])),
        )
    }

    #[inline]
    fn multiply(self, rhs: &Self) -> Self {
        let left = self.primal();
        let right = rhs.primal();
        let partials = std::array::from_fn(|i| {
            reference_product(self.partials[i], right, rhs.partials[i] * left)
        });
        Self::new(self.value.multiply(&rhs.value), partials)
    }

    #[inline]
    fn divide(self, rhs: &Self) -> SpiceResult<Self> {
        let right = rhs.primal();
        let value = self.value.divide(&rhs.value)?;
        let result = value.primal();
        let partials =
            std::array::from_fn(|i| (-result).mul_add(rhs.partials[i], self.partials[i]) / right);
        Ok(Self::new(value, partials))
    }

    #[inline]
    fn divide_constant(self, denominator: Real) -> SpiceResult<Self> {
        let value = self.value.divide_constant(denominator)?;
        // An invalid primal makes the old quotient rule indeterminate too.
        let primal = value.primal();
        let partials = if !primal.is_finite() {
            [Real::NAN; N]
        } else if primal.is_sign_negative() {
            // The general quotient fuses (-primal) * +0 with the
            // incoming partial. Its positive zero changes an incoming
            // negative zero to positive zero before division.
            self.partials.map(|partial| (partial + 0.) / denominator)
        } else {
            // Adding negative zero preserves the incoming partial's sign.
            self.partials.map(|partial| partial / denominator)
        };
        Ok(Self::new(value, partials))
    }

    #[inline]
    fn scaled_reciprocal(&self, numerator: Real) -> SpiceResult<Self> {
        let value = self.value.scaled_reciprocal(numerator)?;
        let primal = value.primal();
        let denominator = self.primal();
        let partials = self
            .partials
            .map(|partial| reference_product(-primal, partial, 0.) / denominator);
        Ok(Self::new(value, partials))
    }

    #[inline]
    fn scale(self, factor: Real) -> Self {
        Self::new(self.value.scale(factor), self.partials.map(|p| p * factor))
    }

    #[inline]
    fn offset(self, value: Real) -> Self {
        Self::new(self.value.offset(value), self.partials)
    }

    #[inline]
    fn mul_add(self, rhs: &Self, add: &Self) -> Self {
        let left = self.primal();
        let right = rhs.primal();
        let partials = std::array::from_fn(|i| {
            reference_product(
                self.partials[i],
                right,
                reference_product(rhs.partials[i], left, add.partials[i]),
            )
        });
        Self::new(self.value.mul_add(&rhs.value, &add.value), partials)
    }

    #[inline]
    fn sqrt(self) -> SpiceResult<Self> {
        let value = self.value.clone().sqrt()?;
        let slope = 0.5 / value.primal();
        Ok(self.lifted(value, slope))
    }

    #[inline]
    fn exp(self) -> Self {
        let value = self.value.clone().exp();
        let slope = value.primal();
        self.lifted(value, slope)
    }

    #[inline]
    fn exp_with_primal(self, value: Real) -> Self {
        let law = self.value.clone().exp_with_primal(value);
        self.lifted(law, value)
    }

    #[inline]
    fn compose_derivative(self, value: Real, slope: &Self) -> Self {
        let law = self.value.clone().compose_derivative(value, &slope.value);
        self.lifted(law, slope.primal())
    }

    #[inline]
    fn with_partials<const M: usize>(self, inputs: [&Self; M], partials: [&Self; M]) -> Self {
        let gradient = std::array::from_fn(|i| {
            inputs
                .iter()
                .zip(partials)
                .fold(0., |sum, (input, partial)| {
                    reference_product(partial.primal(), input.partials[i], sum)
                })
        });
        let value = self
            .value
            .with_partials(inputs.map(|v| &v.value), partials.map(|v| &v.value));
        Self::new(value, gradient)
    }

    #[inline]
    fn exp_m1(self) -> Self {
        let slope = self.primal().exp();
        let value = self.value.clone().exp_m1();
        self.lifted(value, slope)
    }

    #[inline]
    fn ln_1p(self) -> SpiceResult<Self> {
        let slope = (1. + self.primal()).recip();
        let value = self.value.clone().ln_1p()?;
        Ok(self.lifted(value, slope))
    }

    #[inline]
    fn ln(self) -> SpiceResult<Self> {
        let slope = self.primal().recip();
        let value = self.value.clone().ln()?;
        Ok(self.lifted(value, slope))
    }
}

#[cfg(test)]
mod tests {
    use super::{Constitutive, Local, Real, SpiceResult};

    #[test]
    fn constant_quotient_preserves_general_quotient_bits() -> SpiceResult<()> {
        let values = [
            0.,
            -0.,
            1.,
            -1.,
            Real::MAX,
            -Real::MAX,
            Real::MIN_POSITIVE,
            -Real::MIN_POSITIVE,
            Real::from_bits(1),
            -Real::from_bits(1),
            Real::INFINITY,
            Real::NEG_INFINITY,
            Real::NAN,
        ];
        let same = |a: Real, b: Real| a.is_nan() && b.is_nan() || a.to_bits() == b.to_bits();
        for numerator in values {
            for denominator in values {
                for partial in values {
                    let input = Local::new(numerator, [-0., 0., partial]);
                    let general = input.clone().divide(&input.constant(denominator))?;
                    let direct = input.divide_constant(denominator)?;
                    assert!(
                        same(direct.value, general.value),
                        "{numerator:e}/{denominator:e}"
                    );
                    for (a, b) in direct.partials.into_iter().zip(general.partials) {
                        assert!(
                            same(a, b),
                            "{numerator:e}/{denominator:e}, {partial:e}: {a:?} != {b:?}"
                        );
                    }
                }
            }
        }
        Ok(())
    }
}
