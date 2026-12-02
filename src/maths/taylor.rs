//! Truncated Taylor coefficients in a dimensionless local time coordinate.
//!
//! Coefficient k is the k-th derivative divided by k!, multiplied by the
//! physical time scale to the k-th power. Products and elementary functions
//! use coefficient recurrences, not differences of nearly equal samples.

mod arithmetic;
pub mod differential;
pub(crate) mod implicit;
mod local;
mod storage;
/// Scratch retention belongs to an evaluator, not a process-wide cache.
#[derive(Default)]
pub(crate) struct CoefficientWorkspace {
    owner: storage::Owner,
}
use storage::Coefficients;
#[cfg(test)]
mod tests;

use crate::primitives::{Real, SpiceError, SpiceResult};
use differential::Differential;
use model_kernel_api::taylor::coefficients;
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
pub use model_kernel_api::taylor::MAX_ORDER;

#[derive(Debug, Clone)]
pub(crate) struct Jet {
    // The full requested order remains visible to MNA scatter and history.
    // Only the active prefix participates in arithmetic. Padding created by
    // a known constant/affine law is absent, not a series of IEEE operands.
    coefficients: Coefficients,
    active_len: usize,
}

impl Jet {
    pub(crate) fn constant(order: usize, value: Real) -> Self {
        let mut coefficients = Coefficients::zeroed(order + 1);
        coefficients[0] = value;
        Self {
            coefficients,
            active_len: 1,
        }
    }

    pub(crate) fn affine(order: usize, value: Real, slope: Real) -> Self {
        let mut jet = Self::constant(order, value);
        if order != 0 {
            jet.coefficients[1] = slope;
            jet.active_len = 2;
        }
        jet
    }

    pub(crate) fn from_coefficients(
        coefficients: impl IntoIterator<Item = Real, IntoIter: ExactSizeIterator>,
    ) -> SpiceResult<Self> {
        let coefficients = coefficients.into_iter();
        let len = coefficients.len();
        if len == 0 || len > MAX_ORDER + 1 {
            return Err(SpiceError::circuit("invalid local Taylor order"));
        }
        let mut storage = Coefficients::zeroed(len);
        for (slot, value) in storage.iter_mut().zip(coefficients) {
            *slot = value;
        }
        let jet = Self {
            active_len: len,
            coefficients: storage,
        };
        jet.check()?;
        Ok(jet)
    }

    pub(crate) fn coefficients(&self) -> &[Real] {
        &self.coefficients
    }

    fn active(&self) -> &[Real] {
        &self.coefficients[..self.active_len]
    }

    fn resize_order(&mut self, order: usize) {
        self.coefficients.resize(order + 1);
        self.active_len = self.active_len.min(order + 1);
    }

    const fn nonlinear_len(&self) -> usize {
        if self.active_len == 1 {
            1
        } else {
            self.coefficients.len()
        }
    }

    fn product_len(&self, rhs: &Self, order: usize) -> usize {
        (self.active_len + rhs.active_len - 1).min(order + 1)
    }

    pub(crate) fn value(&self) -> Real {
        self.coefficients[0]
    }

    pub(crate) const fn order(&self) -> usize {
        self.coefficients.len() - 1
    }

    pub(crate) fn is_constant(&self) -> bool {
        self.active()[1..].iter().all(|&value| value == 0.)
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.active().iter().all(|&value| value == 0.)
    }

    /// Compare the local right-hand germ to a scalar boundary without
    /// perturbing the constant value (which might be one ulp from the knot).
    pub(crate) fn compare(&self, boundary: Real) -> Option<std::cmp::Ordering> {
        coefficients::compare(self.active(), boundary)
    }

    pub(crate) fn direction(&self) -> std::cmp::Ordering {
        self.compare(self.value())
            .unwrap_or(std::cmp::Ordering::Equal)
    }

    /// Sign on the right-hand germ, including a zero constant coefficient.
    pub(crate) fn sign(&self) -> std::cmp::Ordering {
        self.compare(0.).unwrap_or(std::cmp::Ordering::Equal)
    }

    pub(crate) fn check(&self) -> SpiceResult<()> {
        if self.active().iter().any(|value| !value.is_finite()) {
            Err(SpiceError::circuit("nonfinite local Taylor coefficients"))
        } else {
            Ok(())
        }
    }

    pub(crate) fn scale(mut self, factor: Real) -> Self {
        for value in &mut self.coefficients[..self.active_len] {
            *value *= factor;
        }
        self
    }

    pub(crate) fn offset(mut self, value: Real) -> Self {
        self.coefficients[0] += value;
        self
    }

    /// Keep the requested germ order independently of operand degree.
    fn combine(mut self, rhs: &Self, operation: impl Fn(Real, Real) -> Real) -> Self {
        self.resize_order(self.order().max(rhs.order()));
        self.active_len = self.active_len.max(rhs.active_len);
        for (index, value) in self.coefficients[..self.active_len].iter_mut().enumerate() {
            *value = operation(*value, rhs.active().get(index).copied().unwrap_or(0.));
        }
        self
    }

    pub(crate) fn add(self, rhs: &Self) -> Self {
        self.combine(rhs, std::ops::Add::add)
    }

    pub(crate) fn midpoint(self, rhs: &Self) -> Self {
        self.combine(rhs, Real::midpoint)
    }

    /// The common kernels never allocate. Native jets retain the requested
    /// storage, but evaluate only the active prefix, including explicit zeros.
    /// Infallible arithmetic
    /// propagates an invalid shape as a nonfinite germ for the trial boundary.
    fn computed(
        order: usize,
        active_len: usize,
        evaluate: impl FnOnce(&mut [Real]) -> model_kernel_api::Result<()>,
    ) -> Self {
        let mut result = Self::constant(order, 0.);
        result.active_len = active_len;
        if evaluate(&mut result.coefficients[..active_len]).is_err() {
            result.coefficients[0] = Real::NAN;
        }
        result
    }

    fn computed_checked(
        order: usize,
        active_len: usize,
        evaluate: impl FnOnce(&mut [Real]) -> model_kernel_api::Result<()>,
    ) -> SpiceResult<Self> {
        let mut result = Self::constant(order, 0.);
        result.active_len = active_len;
        evaluate(&mut result.coefficients[..active_len])
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        result.check()?;
        Ok(result)
    }

    pub(crate) fn multiply(&self, rhs: &Self) -> Self {
        self.multiply_at_order(rhs, self.order().max(rhs.order()))
    }

    fn multiply_at_order(&self, rhs: &Self, order: usize) -> Self {
        Self::computed(order, self.product_len(rhs, order), |output| {
            coefficients::multiply(self.active(), rhs.active(), output)
        })
    }

    pub(crate) fn mul_add(&self, rhs: &Self, addend: &Self) -> Self {
        let order = self.order().max(rhs.order()).max(addend.order());
        let active_len = self.product_len(rhs, order).max(addend.active_len);
        Self::computed(order, active_len, |output| {
            coefficients::mul_add(self.active(), rhs.active(), addend.active(), output)
        })
    }

    /// Formal division, with a nonzero finite constant denominator.
    pub(crate) fn divide(&self, rhs: &Self) -> SpiceResult<Self> {
        let order = self.order().max(rhs.order());
        let active_len = if rhs.active_len == 1 {
            self.active_len
        } else {
            order + 1
        };
        Self::computed_checked(order, active_len, |output| {
            coefficients::divide(self.active(), rhs.active(), output)
        })
    }

    pub(crate) fn reciprocal(&self) -> SpiceResult<Self> {
        Self::computed_checked(self.order(), self.nonlinear_len(), |output| {
            coefficients::divide(&[1.], self.active(), output)
        })
    }

    /// Integrate the chain rule from a supplied outer value and slope jet.
    pub(crate) fn compose_derivative(&self, value: Real, slope: &Self) -> Self {
        self.compose_derivative_at_order(value, slope, self.order().max(slope.order()))
    }

    fn compose_derivative_at_order(&self, value: Real, slope: &Self, order: usize) -> Self {
        let active_len = if self.active_len == 1 {
            1
        } else {
            self.product_len(slope, order)
        };
        Self::computed(order, active_len, |output| {
            coefficients::compose_derivative(self.active(), value, slope.active(), output)
        })
    }

    pub(crate) fn ln(&self) -> SpiceResult<Self> {
        if self.value() <= 0. || !self.value().is_finite() {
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
        // Only unequal-order inputs require extending the base before its
        // nonlinear expansion. Equal-order circuit evaluations do not clone
        // a temporary padded base just to take its logarithm.
        let mut expanded;
        let base = if self.order() < exponent.order() {
            expanded = self.clone();
            expanded.resize_order(exponent.order());
            &expanded
        } else {
            self
        };
        if exponent.is_constant()
            && let Some(integer) =
                crate::primitives::numeric::exact_signed_integer::<i64>(exponent.value())
        {
            return base.integer_power(integer);
        }
        let result = base.ln()?.multiply(exponent).exp();
        result.check()?;
        Ok(result)
    }

    pub(crate) fn sqrt(&self) -> SpiceResult<Self> {
        Self::computed_checked(self.order(), self.nonlinear_len(), |output| {
            coefficients::sqrt(self.active(), output)
        })
    }

    /// From `y' = x' y`, `n y_n = sum_(k=1..n) k x_k y_(n-k)`.
    pub(crate) fn exp(&self) -> Self {
        self.exp_with_value(self.value().exp())
    }

    /// Lift a scaled exponential using an already computed constant term.
    /// This avoids an overflowing unscaled exponential or a rounded-away
    /// prefactor. The supplied value must equal the scaled exponential.
    pub(crate) fn exp_with_value(&self, value: Real) -> Self {
        Self::computed(self.order(), self.nonlinear_len(), |output| {
            coefficients::exp_with_value(self.active(), value, output)
        })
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
        let active_len = self.nonlinear_len();
        s.active_len = active_len;
        c.active_len = active_len;
        for (n, degree) in (1..active_len).zip(1_u32..) {
            let mut sv = 0.;
            let mut cv = 0.;
            let mut weight = 0.;
            for (&x, (&sn, &cn)) in self.active()[1..=n.min(self.active_len - 1)].iter().zip(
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
            s.coefficients[n] = sv / f64::from(degree);
            c.coefficients[n] = cv / f64::from(degree);
        }
        (s, c)
    }

    /// The common recurrence preserves the derivative in saturated tails
    /// even when the rounded primal is exactly one or minus one.
    pub(crate) fn tanh(&self) -> Self {
        let active_len = self.nonlinear_len();
        let mut slope = [0.; MAX_ORDER];
        Self::computed(self.order(), active_len, |output| {
            coefficients::tanh(self.active(), output, &mut slope[..active_len - 1])
        })
    }

    /// The partial is the complete germ of 1-y², with its constant evaluated
    /// by the shared saturation-safe recurrence, not by subtracting rounded
    /// values. Only two coefficients are needed for that independent primal.
    pub(crate) fn tanh_slope(&self, value: &Self) -> SpiceResult<Self> {
        let mut witness = [0.; 2];
        let mut slope = [0.];
        coefficients::tanh(&[self.value(), 1.], &mut witness, &mut slope)
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        Ok(value.multiply(value).scale(-1.).with_value(slope[0]))
    }

    pub(crate) fn with_value(mut self, value: Real) -> Self {
        self.coefficients[0] = value;
        self
    }

    pub(crate) fn finish(self) -> SpiceResult<Vec<Real>> {
        self.check()?;
        Ok(self.coefficients.into_vec())
    }
}
