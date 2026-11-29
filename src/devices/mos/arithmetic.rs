//! Arithmetic shared by scalar classic-MOS value equations and exact germs.
//! Keep the C scalar evaluation order; the differential specialization
//! propagates exact partials rather than the historical C Jacobian.
use crate::maths::taylor::differential::Differential;
use crate::primitives::{Real, SpiceError};
use std::convert::Infallible;

pub(in crate::devices) trait Value: Clone {
    type Error;
    fn point(&self) -> Real;
    fn constant(&self, value: Real) -> Self;
    fn plus(&self, rhs: &Self) -> Self;
    fn times(&self, rhs: &Self) -> Self;
    fn scaled(&self, factor: Real) -> Self;
    fn divided_by(&self, divisor: Real) -> Self;
    fn ratio(&self, rhs: &Self) -> Result<Self, Self::Error>;
    fn root(&self) -> Result<Self, Self::Error>;
    /// Positive-base power in the reference log/exp order.
    fn positive_power(&self, exponent: Real) -> Result<Self, Self::Error>;
    fn offset(&self, offset: Real) -> Self;
    fn scaled_add(&self, scale: Real, rhs: &Self) -> Self;
    fn scaled_product_add(&self, rhs: &Self, offset: Real) -> Self;
    fn minus(&self, rhs: &Self) -> Self {
        self.plus(&rhs.scaled(-1.))
    }
}

impl Value for Real {
    type Error = Infallible;
    fn point(&self) -> Real {
        *self
    }
    fn constant(&self, value: Real) -> Self {
        value
    }
    fn plus(&self, rhs: &Self) -> Self {
        self + rhs
    }
    fn times(&self, rhs: &Self) -> Self {
        self * rhs
    }
    fn scaled(&self, factor: Real) -> Self {
        self * factor
    }
    fn divided_by(&self, divisor: Real) -> Self {
        self / divisor
    }
    fn ratio(&self, rhs: &Self) -> Result<Self, Self::Error> {
        Ok(self / rhs)
    }
    fn root(&self) -> Result<Self, Self::Error> {
        Ok(self.sqrt())
    }
    fn positive_power(&self, exponent: Real) -> Result<Self, Self::Error> {
        Ok((self.ln() * exponent).exp())
    }
    fn offset(&self, offset: Real) -> Self {
        self + offset
    }
    fn scaled_add(&self, scale: Real, rhs: &Self) -> Self {
        self.mul_add(scale, *rhs)
    }
    fn scaled_product_add(&self, rhs: &Self, offset: Real) -> Self {
        self.mul_add(*rhs, offset)
    }
}

impl<const N: usize> Value for Differential<N> {
    type Error = SpiceError;
    fn point(&self) -> Real {
        self.value.value()
    }
    fn constant(&self, value: Real) -> Self {
        Self::constant(self.value.order(), value)
    }
    fn plus(&self, rhs: &Self) -> Self {
        self.clone().add(rhs)
    }
    fn times(&self, rhs: &Self) -> Self {
        self.clone().multiply(rhs)
    }
    fn scaled(&self, factor: Real) -> Self {
        self.clone().scale(factor)
    }
    fn divided_by(&self, divisor: Real) -> Self {
        let mut result = self.clone().scale(divisor.recip());
        result.value = result.value.with_value(self.value.value() / divisor);
        result
    }
    fn ratio(&self, rhs: &Self) -> Result<Self, Self::Error> {
        self.clone().divide(rhs)
    }
    fn root(&self) -> Result<Self, Self::Error> {
        self.clone().sqrt()
    }
    fn positive_power(&self, exponent: Real) -> Result<Self, Self::Error> {
        let mut result = self.clone().power(exponent)?;
        if self.value.value() > 0. {
            result.value = result
                .value
                .with_value((self.value.value().ln() * exponent).exp());
        }
        Ok(result)
    }
    fn offset(&self, offset: Real) -> Self {
        self.clone().offset(offset)
    }
    fn scaled_add(&self, scale: Real, rhs: &Self) -> Self {
        let mut result = self.clone().scale(scale).add(rhs);
        result.value = result
            .value
            .with_value(self.value.value().mul_add(scale, rhs.value.value()));
        result
    }
    fn scaled_product_add(&self, rhs: &Self, offset: Real) -> Self {
        let mut result = self.clone().multiply(rhs).offset(offset);
        result.value = result
            .value
            .with_value(self.value.value().mul_add(rhs.value.value(), offset));
        result
    }
}

/// The common level-1/6 body factor, with explicit one-sided branch selection.
pub(in crate::devices) fn classic_body<T: Value>(
    body: &T,
    phi: Real,
    mut guard: impl FnMut(usize, &T, Real, std::cmp::Ordering) -> Result<bool, T::Error>,
) -> Result<T, T::Error> {
    use std::cmp::Ordering::{Greater, Less};
    if guard(0, body, 0., Greater)? {
        let root = phi.sqrt();
        let factor = body.constant(root).minus(&body.divided_by(root + root));
        if guard(1, &factor, 0., Less)? {
            Ok(body.constant(0.))
        } else {
            Ok(factor)
        }
    } else {
        body.constant(phi).minus(body).root()
    }
}
