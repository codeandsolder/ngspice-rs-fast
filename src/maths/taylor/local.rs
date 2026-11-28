//! Stack-only first partials in an independently chosen local basis.
//! The value may itself be a physical Taylor germ. The auxiliary partials
//! then retain the reference Newton stamp's local coordinate convention
//! without allocating another series or replacing the physical derivative.

use super::{Constitutive, Local};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering;

/// A zero addend needs no fused dispatch; a zero product with a finite
/// other factor is equally exact. Retain the fused operation for two
/// active contributions, including cancellation.
#[inline]
fn accumulate(a: Real, b: Real, sum: Real) -> Real {
    if sum == 0. {
        let product = a * b;
        // Exact zero products preserve the addition's signed-zero rule;
        // nonzero factors may instead have rounded a tiny value to zero.
        if a == 0. || b == 0. {
            product + sum
        } else {
            product
        }
    } else if (a == 0. && b.is_finite()) || (b == 0. && a.is_finite()) {
        sum
    } else {
        a.mul_add(b, sum)
    }
}

/// Project an analytic local Jacobian into the outer coordinate basis.
/// Sparse inactive coordinates do not need a fused multiply-add call.
#[inline]
pub fn project_partials<const M: usize, const N: usize>(
    slopes: [Real; M],
    coordinates: &[[Real; N]; M],
) -> [Real; N] {
    let mut result = [0.; N];
    for (slope, direction) in slopes.into_iter().zip(coordinates) {
        for (sum, &partial) in result.iter_mut().zip(direction) {
            *sum = accumulate(slope, partial, *sum);
        }
    }
    result
}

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
        self,
        rhs: Self,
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
