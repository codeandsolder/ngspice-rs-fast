//! Independently rounded binary64 arithmetic for numerical reference witnesses.
//!
//! The reference simulator is qualified without floating-point contraction.
//! These operations deliberately retain the two original rounding boundaries;
//! a fused multiply-add is not an equivalent reference operation.

/// Separately rounded multiplication, including when accumulated by the caller.
#[must_use = "the independently rounded product is the reference value"]
pub const fn product(left: f64, right: f64) -> f64 {
    left * right
}

/// Separately rounded product followed by addition.
#[must_use = "the reference result must be consumed"]
pub const fn product_add(left: f64, right: f64, addend: f64) -> f64 {
    let product = product(left, right);
    product + addend
}

/// Addition to a separately rounded product, retaining operand order.
#[must_use = "the reference result must be consumed"]
pub const fn add_product(addend: f64, left: f64, right: f64) -> f64 {
    let product = product(left, right);
    addend + product
}

/// Separately rounded product followed by subtraction.
#[must_use = "the reference result must be consumed"]
pub const fn product_sub(left: f64, right: f64, subtrahend: f64) -> f64 {
    let product = product(left, right);
    product - subtrahend
}

/// Subtract a separately rounded product from the first operand.
#[must_use = "the reference result must be consumed"]
pub const fn sub_product(minuend: f64, left: f64, right: f64) -> f64 {
    let product = product(left, right);
    minuend - product
}

/// Square using the reference expression's original integer power operation.
#[must_use = "the reference square must be consumed"]
pub fn square(value: f64) -> f64 {
    value.powi(2)
}

/// Exact IEEE comparison, including equality of signed zero and unordered NaNs.
#[must_use = "the reference comparison must be checked"]
pub fn equal(left: f64, right: f64) -> bool {
    left.partial_cmp(&right) == Some(std::cmp::Ordering::Equal)
}

/// Convert a fixture integer to binary64 without silently losing precision.
///
/// Returns `None` if the integer exceeds the contiguous exactly representable
/// range. Reference grids must not alias adjacent integer indices.
#[must_use = "an out-of-range reference index must be handled"]
#[expect(
    clippy::cast_precision_loss,
    reason = "the integer is checked against the exact binary64 range"
)]
pub fn exact_integer<T: TryInto<i128>>(value: T) -> Option<f64> {
    const MAX_EXACT: i128 = 1 << f64::MANTISSA_DIGITS;

    let integer = value.try_into().ok()?;

    if (-MAX_EXACT..=MAX_EXACT).contains(&integer) {
        Some(integer as f64)
    } else {
        None
    }
}

/// Compute the reference exponential and subtraction as separate operations.
#[must_use = "the unfused exponential difference is the reference value"]
pub fn exp_delta(value: f64) -> f64 {
    let exponential = value.exp();
    exponential - 1.0
}

/// Compute a logarithm after independently rounding the sum.
#[must_use = "the reference logarithm must be consumed"]
pub fn log_sum(left: f64, right: f64) -> f64 {
    let sum = left + right;
    sum.ln()
}

/// Square root of an independently rounded sum (e.g. reference squares).
#[must_use = "the reference square root must be consumed"]
pub fn root_sum(left: f64, right: f64) -> f64 {
    let sum = left + right;
    sum.sqrt()
}

/// Keep the reference libm power operation even for integral exponents.
#[must_use = "the reference power must be consumed"]
pub fn power(base: f64, exponent: f64) -> f64 {
    base.powf(exponent)
}

/// Convert a nonnegative integral reference grid count without saturation.
#[must_use = "invalid grid counts must be handled"]
#[expect(
    clippy::cast_possible_truncation,
    reason = "finite integral counts are range checked before conversion"
)]
#[expect(
    clippy::cast_sign_loss,
    reason = "the count is checked to be nonnegative"
)]
pub fn grid_count(value: f64) -> Option<usize> {
    const MAX_EXACT: f64 = 9_007_199_254_740_992.0;
    if !(0.0..=MAX_EXACT).contains(&value) || value.fract() != 0.0 {
        return None;
    }
    usize::try_from(value as u64).ok()
}

/// Truncate a finite reference quotient, rejecting values outside i32.
#[must_use = "invalid reference quotients must be handled"]
#[expect(
    clippy::cast_possible_truncation,
    reason = "truncation is intentional and the truncated quotient is range checked"
)]
pub fn truncated_i32(value: f64) -> Option<i32> {
    let integer = value.trunc();
    if (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&integer) {
        Some(integer as i32)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arithmetic_preserves_separate_rounding_and_operand_order() {
        let a = 1.0 + f64::EPSILON;
        let b = 1.0 - f64::EPSILON;
        assert_eq!(product_add(a, b, -1.0).to_bits(), 0.0_f64.to_bits());
        assert_ne!(a.mul_add(b, -1.0).to_bits(), 0.0_f64.to_bits());
        assert_eq!(add_product(-1.0, a, b).to_bits(), 0.0_f64.to_bits());
        assert_eq!(product_sub(a, b, 1.0).to_bits(), 0.0_f64.to_bits());
        assert_eq!(sub_product(1.0, a, b).to_bits(), 0.0_f64.to_bits());
        assert!(equal(0.0, -0.0));
        assert!(!equal(f64::NAN, f64::NAN));
    }

    #[test]
    fn integer_reference_grid_rejects_loss_of_precision() {
        assert_eq!(exact_integer(1_u64 << 53), Some(9_007_199_254_740_992.0));
        assert_eq!(exact_integer((1_u64 << 53) + 1), None);
        assert_eq!(exact_integer(-3_i32), Some(-3.0));
        assert_eq!(exact_integer(u128::MAX), None);
    }

    #[test]
    fn checked_grid_conversions_reject_invalid_values() {
        assert_eq!(grid_count(32.0), Some(32));
        assert_eq!(grid_count(0.0), Some(0));
        for value in [-1.0, 0.5, f64::INFINITY, f64::NAN] {
            assert_eq!(grid_count(value), None);
        }
        assert_eq!(truncated_i32(-3.9), Some(-3));
        assert_eq!(truncated_i32(f64::from(i32::MAX) + 1.0), None);
        assert_eq!(truncated_i32(f64::NAN), None);
    }
}
