//! Stack-only first partials in an independently chosen local basis.
//! The value may itself be a physical Taylor germ. The auxiliary partials
//! then retain the reference Newton stamp's local coordinate convention
//! without allocating another series or replacing the physical derivative.

use super::{Constitutive, Local, reference_product};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering;

/// Reuse a single rounded reciprocal for ordinary finite denominators.
/// Subnormal reciprocals or reciprocal overflow would lose range even
/// when the individual quotient is representable, so divide directly there.
#[inline]
fn divide_partials<const N: usize>(numerators: [Real; N], denominator: Real) -> [Real; N] {
    let inverse = denominator.recip();
    if inverse.is_normal() {
        numerators.map(|n| {
            let quotient = n * inverse;
            if quotient.is_normal() || n == 0. {
                quotient
            } else {
                n / denominator
            }
        })
    } else {
        numerators.map(|n| n / denominator)
    }
}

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
            reference_product(self.partials[i], right, rhs.partials[i] * left)
        });
        Self::new(self.value.multiply(&rhs.value), partials)
    }

    #[inline]
    fn divide(self, rhs: &Self) -> SpiceResult<Self> {
        let right = rhs.primal();
        let value = self.value.divide(&rhs.value)?;
        let result = value.primal();
        let numerator: [Real; N] =
            std::array::from_fn(|i| (-result).mul_add(rhs.partials[i], self.partials[i]));
        let partials = divide_partials(numerator, right);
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
    use super::*;

    #[test]
    fn shared_reciprocal_retains_quotient_range() {
        let values = [
            0.,
            -0.,
            Real::from_bits(1),
            -Real::from_bits(1),
            Real::MIN_POSITIVE,
            -Real::MIN_POSITIVE,
            0.3,
            -0.3,
            1.,
            -1.,
            1. + Real::EPSILON,
            2.,
            1e-200,
            1e200,
            Real::MAX,
            -Real::MAX,
            Real::INFINITY,
            Real::NEG_INFINITY,
            Real::NAN,
        ];
        for denominator in values {
            let actual = divide_partials(values, denominator);
            for (numerator, quotient) in values.into_iter().zip(actual) {
                let expected = numerator / denominator;
                if expected.is_nan() {
                    assert!(quotient.is_nan());
                } else if expected.is_normal() && quotient.is_normal() {
                    assert!(expected.to_bits().abs_diff(quotient.to_bits()) <= 2);
                } else {
                    assert_eq!(expected.to_bits(), quotient.to_bits());
                }
            }
        }
    }
}
