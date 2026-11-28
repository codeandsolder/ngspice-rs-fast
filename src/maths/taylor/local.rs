//! Stack-only first partials in an independently chosen local basis.
//! The value may itself be a physical Taylor germ. The auxiliary partials
//! then retain the reference Newton stamp's local coordinate convention
//! without allocating another series or replacing the physical derivative.

use super::{Constitutive, Local, accumulate, project_partials};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering;

impl<S: Constitutive, const N: usize> Local<S, N> {
    #[inline]
    pub(crate) const fn new(value: S, partials: [Real; N]) -> Self {
        Self { value, partials }
    }

    /// Reuse a constitutive value and its analytic local slope instead of
    /// differentiating the intermediate slope calculation a second time.
    #[inline]
    pub(crate) fn map_unary(self, law: impl FnOnce(S) -> SpiceResult<(S, S)>) -> SpiceResult<Self> {
        let (value, slope) = law(self.value)?;
        let slope = slope.primal();
        Ok(Self::new(
            value,
            self.partials.map(|p| if p == 0. { 0. } else { p * slope }),
        ))
    }

    /// The two-coordinate form uses the same sparse Jacobian projection.
    #[inline]
    pub(crate) fn map_binary(
        &self,
        rhs: &Self,
        law: impl FnOnce(&S, &S) -> SpiceResult<(S, S, S)>,
    ) -> SpiceResult<Self> {
        let (value, left, right) = law(&self.value, &rhs.value)?;
        Ok(Self::new(
            value,
            project_partials(
                [left.primal(), right.primal()],
                &[self.partials, rhs.partials],
            ),
        ))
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
        let partials =
            std::array::from_fn(|i| accumulate(self.partials[i], right, rhs.partials[i] * left));
        Self::new(self.value.multiply(&rhs.value), partials)
    }

    #[inline]
    fn divide(self, rhs: &Self) -> SpiceResult<Self> {
        let right = rhs.primal();
        let value = self.value.divide(&rhs.value)?;
        let result = value.primal();
        let partials =
            std::array::from_fn(|i| accumulate(-result, rhs.partials[i], self.partials[i]) / right);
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
            accumulate(
                self.partials[i],
                right,
                accumulate(rhs.partials[i], left, add.partials[i]),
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
        let gradient = project_partials(
            partials.map(Constitutive::primal),
            &inputs.map(|input| input.partials),
        );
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
    fn sparse_accumulation_preserves_fused_ieee_results() {
        let values = [
            0.,
            -0.,
            Real::from_bits(1),
            -Real::from_bits(1),
            Real::MIN_POSITIVE,
            -Real::MIN_POSITIVE,
            1. - Real::EPSILON,
            -1.,
            1.,
            1. + Real::EPSILON,
            2.,
            Real::MAX,
            -Real::MAX,
            Real::INFINITY,
            Real::NEG_INFINITY,
            Real::NAN,
        ];
        for a in values {
            for b in values {
                for sum in values {
                    let actual = accumulate(a, b, sum);
                    let expected = a.mul_add(b, sum);
                    assert!(
                        (actual.is_nan() && expected.is_nan())
                            || actual.to_bits() == expected.to_bits(),
                        "{a:e} * {b:e} + {sum:e}: {actual:e} != {expected:e}"
                    );
                }
            }
        }
        let slopes = [1., -3., Real::EPSILON, 4.];
        let coordinates = [[0., 1., 0.], [1., 0., 0.], [1., 0., 2.], [0., 0., 2.]];
        let expected = std::array::from_fn(|i| {
            slopes
                .iter()
                .zip(coordinates)
                .fold(0., |sum, (&slope, row)| slope.mul_add(row[i], sum))
        });
        assert_eq!(project_partials(slopes, &coordinates), expected);
    }
}
