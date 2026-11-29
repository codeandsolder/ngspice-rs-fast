//! Arithmetic shared by scalar classic-MOS value equations and exact germs.
//! Keep the C scalar evaluation order; the differential specialization
//! propagates exact partials rather than the historical C Jacobian.
use crate::maths::taylor::differential::Differential;
use crate::primitives::{Real, SpiceError};
use std::convert::Infallible;

pub(in crate::devices) trait Value: Clone {
    type Error;
    fn constant(&self, value: Real) -> Self;
    fn plus(&self, rhs: &Self) -> Self;
    fn times(&self, rhs: &Self) -> Self;
    fn scaled(&self, factor: Real) -> Self;
    fn divided_by(&self, divisor: Real) -> Self;
    fn ratio(&self, rhs: &Self) -> Result<Self, Self::Error>;
    fn root(&self) -> Result<Self, Self::Error>;
    fn offset(&self, offset: Real) -> Self;
    fn scaled_add(&self, scale: Real, rhs: &Self) -> Self;
    fn minus(&self, rhs: &Self) -> Self {
        self.plus(&rhs.scaled(-1.))
    }
}

impl Value for Real {
    type Error = Infallible;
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
    fn offset(&self, offset: Real) -> Self {
        self + offset
    }
    fn scaled_add(&self, scale: Real, rhs: &Self) -> Self {
        self.mul_add(scale, *rhs)
    }
}

impl<const N: usize> Value for Differential<N> {
    type Error = SpiceError;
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
}
