//! Truncated Taylor coefficients in a dimensionless local time coordinate.
//!
//! Coefficient k is the k-th derivative divided by k!, multiplied by the
//! physical time scale to the k-th power. Products and elementary functions
//! use coefficient recurrences, not differences of nearly equal samples.

mod arithmetic;
pub mod differential;
pub(crate) mod implicit;
mod local;

use crate::primitives::{Real, SpiceError, SpiceResult};
use differential::Differential;
use std::cell::RefCell;
use std::panic::Location;

/// Shared physical constitutive arithmetic for scalar and differential jets.
/// The first partial and every time coefficient follow the same value law.
pub(crate) trait Constitutive: Clone {
    type BranchScope;
    /// Enter a structural invocation, independent of which branches execute.
    #[track_caller]
    fn branch_scope(&self, ordinal: usize) -> Self::BranchScope;
    fn constant(&self, value: Real) -> Self;
    fn primal(&self) -> Real;
    #[track_caller]
    fn compare(&self, boundary: Real) -> Option<std::cmp::Ordering>;
    fn add(self, rhs: &Self) -> Self;
    fn midpoint(self, rhs: &Self) -> Self;
    fn multiply(self, rhs: &Self) -> Self;
    fn divide(self, rhs: &Self) -> SpiceResult<Self>;
    /// Division by a model/geometry constant, not an independent bias.
    fn divide_constant(self, denominator: Real) -> SpiceResult<Self> {
        let denominator = self.constant(denominator);
        self.divide(&denominator)
    }
    /// Constant numerator divided by the active constitutive coordinate.
    fn scaled_reciprocal(&self, numerator: Real) -> SpiceResult<Self> {
        self.constant(numerator).divide(self)
    }

    fn scale(self, factor: Real) -> Self;
    fn offset(self, value: Real) -> Self;
    fn mul_add(self, rhs: &Self, add: &Self) -> Self;
    fn sqrt(self) -> SpiceResult<Self>;
    fn exp(self) -> Self;
    fn exp_with_primal(self, value: Real) -> Self;
    fn compose_derivative(self, value: Real, slope: &Self) -> Self;
    /// Lift an analytic multivariate law from its primal and local partial
    /// series, without subtracting nearly equal intermediate derivatives.
    fn with_partials<const N: usize>(self, inputs: [&Self; N], partials: [&Self; N]) -> Self;
    fn exp_m1(self) -> Self;
    fn ln_1p(self) -> SpiceResult<Self>;
    fn ln(self) -> SpiceResult<Self>;
}

/// A static invocation site and structural operand ordinal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct BranchInvocation {
    location: &'static Location<'static>,
    ordinal: usize,
}

/// Exact comparison identity, including its enclosing helper invocations.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(crate) struct BranchSite {
    location: &'static Location<'static>,
    invocations: Box<[BranchInvocation]>,
}

/// An actual bias-dependent branch comparison in a constitutive evaluation.
pub(crate) struct BranchComparison {
    pub(crate) site: BranchSite,
    pub(crate) argument: Jet,
    pub(crate) boundary: Real,
}

#[derive(Default)]
pub(crate) struct BranchCapture {
    comparisons: Vec<BranchComparison>,
    invocations: Vec<BranchInvocation>,
}

impl BranchCapture {
    pub(crate) fn finish(self) -> SpiceResult<Vec<BranchComparison>> {
        let mut sites = std::collections::HashSet::with_capacity(self.comparisons.len());
        for comparison in &self.comparisons {
            if !sites.insert(&comparison.site) {
                return Err(SpiceError::circuit(format!(
                    "duplicate constitutive branch identity: {:?}",
                    comparison.site
                )));
            }
        }
        Ok(self.comparisons)
    }
}

/// Restores the caller's scope on every return path, including errors.
pub(crate) struct BranchScope<'a> {
    trace: Option<&'a RefCell<BranchCapture>>,
    depth: usize,
}

impl Drop for BranchScope<'_> {
    fn drop(&mut self) {
        if let Some(trace) = self.trace {
            trace.borrow_mut().invocations.truncate(self.depth);
        }
    }
}

/// Bind a helper call to its lexical call site. The seed is borrowed
/// only while entering the scope and can subsequently be moved.
macro_rules! branch_call {
    ($seed:expr, $call:expr) => {{
        let _scope = $seed.branch_scope(0);
        $call
    }};
}
pub(crate) use branch_call;

/// Differential arithmetic with a disposable branch observer. The scalar
/// arithmetic and ordinary jet arithmetic retain their existing layouts.
/// Numerical rationalization uses `primal()`, which does not record an event.
#[derive(Clone)]
pub(crate) struct ObservedDifferential<'a, const N: usize> {
    pub(crate) inner: Differential<N>,
    trace: Option<&'a RefCell<BranchCapture>>,
}

/// Accumulate ordinary reference-local derivative product rules in their
/// original arithmetic order. Generic x86-64 must not invoke a software
/// FMA for every product term. The physical constitutive values and jets,
/// and cancellation-sensitive quotient derivatives, retain explicit fusion.
#[inline]
pub(crate) fn reference_product(a: Real, b: Real, sum: Real) -> Real {
    if cfg!(any(target_feature = "fma", target_arch = "aarch64")) {
        a.mul_add(b, sum)
    } else {
        let product = a * b;
        product + sum
    }
}

/// Stack-only first partials in an independently chosen local basis.
#[derive(Clone)]
pub(crate) struct Local<S, const N: usize> {
    pub(crate) value: S,
    pub(crate) partials: [Real; N],
}

/// The resource ceiling for a single local Taylor expansion.
pub const MAX_ORDER: usize = 64;

#[derive(Debug, Clone)]
pub(crate) struct Jet {
    coefficients: Vec<Real>,
}

impl Jet {
    pub(crate) fn constant(order: usize, value: Real) -> Self {
        let mut coefficients = vec![0.; order + 1];
        coefficients[0] = value;
        Self { coefficients }
    }

    pub(crate) fn affine(order: usize, value: Real, slope: Real) -> Self {
        let mut jet = Self::constant(order, value);
        if order != 0 {
            jet.coefficients[1] = slope;
        }
        jet
    }

    pub(crate) fn from_coefficients(coefficients: Vec<Real>) -> SpiceResult<Self> {
        if coefficients.is_empty() || coefficients.len() > MAX_ORDER + 1 {
            return Err(SpiceError::circuit("invalid local Taylor order"));
        }
        let jet = Self { coefficients };
        jet.check()?;
        Ok(jet)
    }

    pub(crate) fn coefficients(&self) -> &[Real] {
        &self.coefficients
    }

    pub(crate) fn value(&self) -> Real {
        self.coefficients[0]
    }

    pub(crate) const fn order(&self) -> usize {
        self.coefficients.len() - 1
    }

    pub(crate) fn is_constant(&self) -> bool {
        self.coefficients[1..].iter().all(|&value| value == 0.)
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.coefficients.iter().all(|&value| value == 0.)
    }

    /// Compare the local right-hand germ to a scalar boundary without
    /// perturbing the constant value (which might be one ulp from the knot).
    pub(crate) fn compare(&self, boundary: Real) -> Option<std::cmp::Ordering> {
        let constant = self.value().partial_cmp(&boundary)?;
        if constant != std::cmp::Ordering::Equal {
            return Some(constant);
        }
        Some(self.direction())
    }

    pub(crate) fn direction(&self) -> std::cmp::Ordering {
        self.coefficients[1..]
            .iter()
            .find(|&&value| value != 0.)
            .map_or(std::cmp::Ordering::Equal, |value| value.total_cmp(&0.))
    }

    /// Sign on the right-hand germ, including a zero constant coefficient.
    pub(crate) fn sign(&self) -> std::cmp::Ordering {
        self.compare(0.).unwrap_or(std::cmp::Ordering::Equal)
    }

    pub(crate) fn check(&self) -> SpiceResult<()> {
        if self.coefficients.iter().any(|value| !value.is_finite()) {
            Err(SpiceError::circuit("nonfinite local Taylor coefficients"))
        } else {
            Ok(())
        }
    }

    pub(crate) fn scale(mut self, factor: Real) -> Self {
        for value in &mut self.coefficients {
            *value *= factor;
        }
        self
    }

    pub(crate) fn offset(mut self, value: Real) -> Self {
        self.coefficients[0] += value;
        self
    }

    pub(crate) fn add(mut self, rhs: &Self) -> Self {
        for (a, b) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *a += b;
        }
        self
    }

    pub(crate) fn multiply(&self, rhs: &Self) -> Self {
        if self.is_constant() {
            return rhs.clone().scale(self.value());
        }
        if rhs.is_constant() {
            return self.clone().scale(rhs.value());
        }
        let order = self.coefficients.len() - 1;
        let mut product = Self::constant(order, 0.);
        for (n, coefficient) in product.coefficients.iter_mut().enumerate() {
            *coefficient = self.coefficients[..=n]
                .iter()
                .zip(rhs.coefficients[..=n].iter().rev())
                .fold(0., |sum, (a, b)| a.mul_add(*b, sum));
        }
        product
    }

    /// Formal division, with a nonzero constant denominator.
    pub(crate) fn divide(&self, rhs: &Self) -> SpiceResult<Self> {
        let leading = rhs.value();
        if leading == 0. {
            return Err(SpiceError::circuit("singular Taylor denominator"));
        }
        let mut result = Self::constant(self.order(), 0.);
        for n in 0..=self.order() {
            let numerator = rhs.coefficients[1..=n]
                .iter()
                .zip(result.coefficients[..n].iter().rev())
                .fold(self.coefficients[n], |sum, (a, b)| (-a).mul_add(*b, sum));
            result.coefficients[n] = numerator / leading;
        }
        result.check()?;
        Ok(result)
    }

    pub(crate) fn reciprocal(&self) -> SpiceResult<Self> {
        Self::constant(self.order(), 1.).divide(self)
    }

    /// Integrate the chain rule from a supplied outer value and slope jet.
    pub(crate) fn compose_derivative(&self, value: Real, slope: &Self) -> Self {
        let mut result = Self::constant(self.order(), value);
        for n in 1..=self.order() {
            let mut degree = 0.;
            let integral = self.coefficients[1..=n]
                .iter()
                .zip(slope.coefficients[..n].iter().rev())
                .fold(0., |sum, (x, d)| {
                    degree += 1.;
                    (degree * x).mul_add(*d, sum)
                });
            result.coefficients[n] = integral / degree;
        }
        result
    }

    pub(crate) fn ln(&self) -> SpiceResult<Self> {
        if self.value() <= 0. {
            return Err(SpiceError::circuit(
                "logarithm has no regular Taylor expansion at this value",
            ));
        }
        Ok(self.compose_derivative(self.value().ln(), &self.reciprocal()?))
    }

    /// Integer powers at zero need no logarithm or singular derivative.
    pub(crate) fn integer_power(&self, exponent: i64) -> SpiceResult<Self> {
        let mut remaining = exponent.unsigned_abs();
        let mut base = if exponent < 0 {
            self.reciprocal()?
        } else {
            self.clone()
        };
        let mut result = Self::constant(self.order(), 1.);
        while remaining != 0 {
            if remaining & 1 != 0 {
                result = result.multiply(&base);
            }
            remaining >>= 1;
            if remaining != 0 {
                base = base.multiply(&base);
            }
        }
        result.check()?;
        Ok(result)
    }

    pub(crate) fn power(&self, exponent: &Self) -> SpiceResult<Self> {
        if exponent.is_constant()
            && let Some(integer) =
                crate::primitives::numeric::exact_signed_integer::<i64>(exponent.value())
        {
            return self.integer_power(integer);
        }
        let result = self.ln()?.multiply(exponent).exp();
        result.check()?;
        Ok(result)
    }

    pub(crate) fn sqrt(&self) -> SpiceResult<Self> {
        if self.value() < 0. {
            return Err(SpiceError::circuit("negative Taylor square root"));
        }
        if self.value() == 0. {
            if self.is_constant() {
                return Ok(self.clone());
            }
            // At a zero root the missing higher coefficients of the input
            // can affect even the retained output order. Do not manufacture
            // an analytic jet by assuming uncomputed coefficients vanish.
            return Err(SpiceError::circuit(
                "square root at a singular Taylor expansion point",
            ));
        }
        let root = self.value().sqrt();
        let mut result = Self::constant(self.order(), root);
        for n in 1..=self.order() {
            let remainder = result.coefficients[1..n]
                .iter()
                .zip(result.coefficients[1..n].iter().rev())
                .fold(self.coefficients[n], |sum, (a, b)| (-a).mul_add(*b, sum));
            result.coefficients[n] = (remainder / root) * 0.5;
        }
        result.check()?;
        Ok(result)
    }

    /// From `y' = x' y`, `n y_n = sum_(k=1..n) k x_k y_(n-k)`.
    pub(crate) fn exp(&self) -> Self {
        self.exp_with_value(self.value().exp())
    }

    /// Lift a scaled exponential using an already computed constant term.
    /// This avoids an overflowing unscaled exponential or a rounded-away
    /// prefactor. The supplied value must equal the scaled exponential.
    pub(crate) fn exp_with_value(&self, value: Real) -> Self {
        let mut result = Self::constant(self.order(), value);
        for n in 1..result.coefficients.len() {
            let mut weight = 0.;
            let sum = self.coefficients[1..=n]
                .iter()
                .zip(result.coefficients[..n].iter().rev())
                .fold(0., |sum, (x, y)| {
                    weight += 1.;
                    (weight * x).mul_add(*y, sum)
                });
            result.coefficients[n] = sum / weight;
        }
        result
    }

    /// Coupled recurrences from s' = x' c and c' = -x' s.
    pub(crate) fn sin_cos(&self) -> (Self, Self) {
        let (sin, cos) = self.value().sin_cos();
        self.trig_pair(sin, cos, -1.)
    }

    pub(crate) fn sinh_cosh(&self) -> (Self, Self) {
        self.trig_pair(self.value().sinh(), self.value().cosh(), 1.)
    }

    fn trig_pair(&self, first: Real, second: Real, sign: Real) -> (Self, Self) {
        let order = self.order();
        let mut s = Self::constant(order, first);
        let mut c = Self::constant(order, second);
        for n in 1..=order {
            let mut sv = 0.;
            let mut cv = 0.;
            let mut weight = 0.;
            for (&x, (&sn, &cn)) in self.coefficients[1..=n].iter().zip(
                s.coefficients[..n]
                    .iter()
                    .rev()
                    .zip(c.coefficients[..n].iter().rev()),
            ) {
                // The iterator covers consecutive Taylor degrees starting at 1.
                weight += 1.;
                let derivative = weight * x;
                sv = derivative.mul_add(cn, sv);
                cv = (sign * derivative).mul_add(sn, cv);
            }
            s.coefficients[n] = sv / weight;
            c.coefficients[n] = cv / weight;
        }
        (s, c)
    }

    /// The hyperbolic tangent recurrence avoids large exp intermediates.
    pub(crate) fn tanh(&self) -> Self {
        let mut result = Self::constant(self.order(), self.value().tanh());
        let mut slope = vec![0.; self.order()];
        for n in 1..=self.order() {
            let degree = n - 1;
            let square = result.coefficients[..=degree]
                .iter()
                .zip(result.coefficients[..=degree].iter().rev())
                .fold(0., |sum, (a, b)| a.mul_add(*b, sum));
            slope[degree] = if degree == 0 { 1. - square } else { -square };
            let mut weight = 0.;
            let derivative = self.coefficients[1..=n]
                .iter()
                .zip(slope[..n].iter().rev())
                .fold(0., |sum, (a, b)| {
                    weight += 1.;
                    (weight * a).mul_add(*b, sum)
                });
            result.coefficients[n] = derivative / weight;
        }
        result
    }

    pub(crate) fn with_value(mut self, value: Real) -> Self {
        self.coefficients[0] = value;
        self
    }

    pub(crate) fn finish(self) -> SpiceResult<Vec<Real>> {
        self.check()?;
        Ok(self.coefficients)
    }
}
