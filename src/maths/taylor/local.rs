//! Stack-only first partials in an independently chosen local basis.
//! The value may itself be a physical Taylor germ. The auxiliary partials
//! then retain the reference Newton stamp's local coordinate convention
//! without allocating another series or replacing the physical derivative.

use super::{Constitutive, Local};
use crate::primitives::{Real, SpiceResult, conditioned_product_sum};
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
            conditioned_product_sum([(self.partials[i], right), (rhs.partials[i], left)])
        });
        Self::new(self.value.multiply(&rhs.value), partials)
    }

    #[inline]
    fn divide(self, rhs: &Self) -> SpiceResult<Self> {
        let right = rhs.primal();
        let value = self.value.divide(&rhs.value)?;
        let result = value.primal();
        let partials = std::array::from_fn(|i| {
            conditioned_product_sum([(-result, rhs.partials[i]), (self.partials[i], 1.)]) / right
        });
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
            conditioned_product_sum([
                (self.partials[i], right),
                (rhs.partials[i], left),
                (add.partials[i], 1.),
            ])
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
            conditioned_product_sum::<M>(std::array::from_fn(|j| {
                (partials[j].primal(), inputs[j].partials[i])
            }))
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
    use super::*;

    #[test]
    fn product_rules_recover_small_derivatives_and_overflowing_products() -> SpiceResult<()> {
        let epsilon = Real::EPSILON;
        let x = Local::new(1. + epsilon, [-1., 1e308]);
        let y = Local::new(1., [1. - epsilon, 0.]);
        let product = x.clone().multiply(&y);
        assert_eq!(product.partials, [-epsilon * epsilon, 1e308]);

        let quotient = Local::new(1. + epsilon, [1.]).divide(&Local::new(1., [1. - epsilon]))?;
        assert_eq!(quotient.partials, [epsilon * epsilon]);

        let x = Local::new(1., [1e16, 1e308]);
        let y = Local::new(1., [1., -1e308]);
        let add = Local::new(0., [-1e16, 1.]);
        let result = x.mul_add(&y, &add);
        assert_eq!(result.partials, [1., 1.]);

        let product = Local::new(2., [1e308]).multiply(&Local::new(2., [-1e308]));
        assert_eq!(product.partials, [0.]);

        let inputs = [
            Local::new(1., [1e16]),
            Local::new(2., [1.]),
            Local::new(3., [-1e16]),
        ];
        let slope = Local::new(1., [0.]);
        let output =
            Local::new(6., [0.]).with_partials([&inputs[0], &inputs[1], &inputs[2]], [&slope; 3]);
        assert_eq!(output.partials, [1.]);
        Ok(())
    }
}
