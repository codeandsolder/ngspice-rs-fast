//! Arithmetic shared by scalar classic-MOS value equations and exact germs.
//! Keep the C scalar evaluation order; the differential specialization
//! propagates exact partials rather than the historical C Jacobian.
use crate::maths::taylor::differential::Differential;
use crate::primitives::{Real, SpiceError};
use std::convert::Infallible;

pub(in crate::devices) trait Value: Clone {
    type Error;
    fn point(&self) -> Real;
    fn is_zero(&self) -> bool;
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
    fn product_add(&self, rhs: &Self, sum: &Self) -> Self;
    fn exponential(&self) -> Self;
    fn exp_minus_one(&self) -> Self;
    fn logarithm(&self) -> Result<Self, Self::Error>;
    fn logarithm_one_plus(&self) -> Result<Self, Self::Error>;
    fn power(&self, exponent: Real) -> Result<Self, Self::Error>;
    fn variable_power(&self, exponent: &Self) -> Result<Self, Self::Error>;
    /// Exponential with a separate amplitude, avoiding intermediate overflow.
    fn scaled_exponential(&self, amplitude: Real) -> Self;
    fn exponential_current(&self, amplitude: Real) -> (Self, Real);
    fn simple_root(seed: Real, coefficients: &[Self]) -> Result<Self, Self::Error>;
    fn midpoint(&self, rhs: &Self) -> Self;
    fn hypot(&self, rhs: &Self) -> Result<Self, Self::Error>;
    /// sqrt(self² + radicand), without requiring an analytic sqrt of the
    /// radicand itself (which may vanish at a branch boundary).
    fn hypot_root(&self, radicand: &Self) -> Result<Self, Self::Error>;
    fn minus(&self, rhs: &Self) -> Self {
        self.plus(&rhs.scaled(-1.))
    }
}

impl Value for Real {
    type Error = Infallible;
    fn point(&self) -> Real {
        *self
    }
    fn is_zero(&self) -> bool {
        *self == 0.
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
    fn product_add(&self, rhs: &Self, sum: &Self) -> Self {
        self.mul_add(*rhs, *sum)
    }
    fn simple_root(seed: Real, _coefficients: &[Self]) -> Result<Self, Self::Error> {
        Ok(seed)
    }
    fn exponential(&self) -> Self {
        self.exp()
    }
    fn exp_minus_one(&self) -> Self {
        self.exp_m1()
    }
    fn logarithm(&self) -> Result<Self, Self::Error> {
        Ok(self.ln())
    }
    fn logarithm_one_plus(&self) -> Result<Self, Self::Error> {
        Ok(self.ln_1p())
    }
    fn power(&self, exponent: Real) -> Result<Self, Self::Error> {
        Ok(self.powf(exponent))
    }
    fn variable_power(&self, exponent: &Self) -> Result<Self, Self::Error> {
        Ok(self.powf(*exponent))
    }
    fn scaled_exponential(&self, amplitude: Real) -> Self {
        if amplitude == 0. {
            return 0.;
        }
        let exp = self.exp();
        if exp.is_normal() {
            amplitude * exp
        } else {
            let half = (0.5 * self).exp();
            if half.is_normal() {
                (amplitude * half) * half
            } else {
                amplitude.signum() * (amplitude.abs().ln() + self).exp()
            }
        }
    }
    fn exponential_current(&self, amplitude: Real) -> (Self, Real) {
        if amplitude == 0. {
            return (0., 0.);
        }
        crate::devices::nonlinear::exponential_junction_at_argument(*self, 1., amplitude)
    }
    fn midpoint(&self, rhs: &Self) -> Self {
        Self::midpoint(*self, *rhs)
    }
    fn hypot(&self, rhs: &Self) -> Result<Self, Self::Error> {
        Ok(Self::hypot(*self, *rhs))
    }
    fn hypot_root(&self, radicand: &Self) -> Result<Self, Self::Error> {
        Ok(Self::hypot(*self, radicand.sqrt()))
    }
}

impl<const N: usize> Value for Differential<N> {
    type Error = SpiceError;
    fn point(&self) -> Real {
        self.value.value()
    }
    fn is_zero(&self) -> bool {
        // A truncated zero gradient is not proof of structural zero.
        self.value.is_constant() && self.point() == 0. && self.gradient.iter().all(Option::is_none)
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
        if self.is_zero() {
            Ok(self.constant(0.))
        } else {
            self.clone().sqrt()
        }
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
    fn product_add(&self, rhs: &Self, sum: &Self) -> Self {
        let mut result = self.clone().multiply(rhs).add(sum);
        result.value = result
            .value
            .with_value(self.point().mul_add(rhs.point(), sum.point()));
        result
    }
    fn simple_root(seed: Real, coefficients: &[Self]) -> Result<Self, Self::Error> {
        crate::maths::taylor::implicit::simple_root(seed, coefficients)
    }
    fn exponential(&self) -> Self {
        self.clone().exp()
    }
    fn exp_minus_one(&self) -> Self {
        let exp = self.value.exp();
        let value = exp.clone().with_value(self.point().exp_m1());
        self.clone().lift(value, &exp)
    }
    fn logarithm(&self) -> Result<Self, Self::Error> {
        let value = self.value.ln()?;
        let slope = self.value.reciprocal()?;
        Ok(self.clone().lift(value, &slope))
    }
    fn logarithm_one_plus(&self) -> Result<Self, Self::Error> {
        let slope = self.value.clone().offset(1.).reciprocal()?;
        let value = self.value.compose_derivative(self.point().ln_1p(), &slope);
        Ok(self.clone().lift(value, &slope))
    }
    fn power(&self, exponent: Real) -> Result<Self, Self::Error> {
        let mut result = self.clone().power(exponent)?;
        result.value = result.value.with_value(self.point().powf(exponent));
        Ok(result)
    }
    fn variable_power(&self, exponent: &Self) -> Result<Self, Self::Error> {
        // A varying exponent requires the logarithmic branch. At zero base
        // that is not an ordinary multivariate Taylor germ; constant integer
        // exponents retain the polynomial continuation instead.
        if exponent.value.is_constant() && exponent.gradient.iter().all(Option::is_none) {
            return Value::power(self, exponent.point());
        }
        let slope = self.value.reciprocal()?;
        let log = self.clone().lift(self.value.ln()?, &slope);
        let mut result = log.times(exponent).exponential();
        result.value = result.value.with_value(self.point().powf(exponent.point()));
        Ok(result)
    }
    fn scaled_exponential(&self, amplitude: Real) -> Self {
        if amplitude == 0. {
            return self.constant(0.);
        }
        let value = self
            .value
            .exp_with_value(self.point().scaled_exponential(amplitude));
        self.clone().lift(value.clone(), &value)
    }
    fn exponential_current(&self, amplitude: Real) -> (Self, Real) {
        if amplitude == 0. {
            return (self.constant(0.), 0.);
        }
        let (current, slope) = self.point().exponential_current(amplitude);
        let slope_jet = self.value.exp_with_value(slope);
        (
            self.clone()
                .lift(slope_jet.clone().with_value(current), &slope_jet),
            slope,
        )
    }
    fn midpoint(&self, rhs: &Self) -> Self {
        let mut result = self.clone().scale(0.5).add(&rhs.clone().scale(0.5));
        result.value = result
            .value
            .with_value(Real::midpoint(self.point(), rhs.point()));
        result
    }
    fn hypot(&self, rhs: &Self) -> Result<Self, Self::Error> {
        let scale = self
            .point()
            .abs()
            .max(rhs.point().abs())
            .max(Real::MIN_POSITIVE);
        let lhs = self.divided_by(scale);
        let rhs_scaled = rhs.divided_by(scale);
        let mut result = lhs
            .times(&lhs)
            .plus(&rhs_scaled.times(&rhs_scaled))
            .root()?
            .scaled(scale);
        result.value = result.value.with_value(self.point().hypot(rhs.point()));
        Ok(result)
    }
    fn hypot_root(&self, radicand: &Self) -> Result<Self, Self::Error> {
        let scale = self
            .point()
            .abs()
            .max(radicand.point().abs().sqrt())
            .max(Real::MIN_POSITIVE);
        let lhs = self.divided_by(scale);
        let scaled_radicand = radicand.divided_by(scale).divided_by(scale);
        let mut result = lhs.times(&lhs).plus(&scaled_radicand).root()?.scaled(scale);
        result.value = result
            .value
            .with_value(self.point().hypot(radicand.point().sqrt()));
        Ok(result)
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
