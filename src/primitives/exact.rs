//! Exact finite binary64 product sums, with bounded exponent storage.
use super::numeric::{scale_power, split_power};
use super::{ExactSum, Real};
use std::cmp::Ordering;

/// A number represented outside the native binary64 exponent range.
#[derive(Clone, Copy)]
pub(super) struct ScaledNumber {
    pub(super) mantissa: Real,
    pub(super) exponent: i32,
}

impl ScaledNumber {
    pub(super) fn divide(self, rhs: Self) -> Real {
        scale_power(self.mantissa / rhs.mantissa, self.exponent - rhs.exponent)
    }
}

/// The exact integer significand (including its sign) and unit exponent.
#[derive(Clone, Copy)]
struct ExactTerm {
    significand: i128,
    exponent: i32,
}

impl ExactTerm {
    fn from_real(value: Real) -> Self {
        let bits = value.to_bits();
        let biased = i32::try_from((bits >> 52) & 0x7ff).unwrap_or_default();
        let fraction = bits & 0x000f_ffff_ffff_ffff;
        let magnitude = i128::from(if biased == 0 {
            fraction
        } else {
            fraction | (1 << 52)
        });
        Self {
            significand: if value.is_sign_negative() {
                -magnitude
            } else {
                magnitude
            },
            exponent: biased.max(1) - 1075,
        }
    }

    const fn product(self, other: Self) -> Self {
        Self {
            significand: self.significand * other.significand,
            exponent: self.exponent + other.exponent,
        }
    }
}

/// Exact integer alignment for finite products whose actual significands
/// fit in a signed word. Removing zero low bits permits a much wider
/// exponent span for products with integer or power-of-two factors.
fn aligned_sum<const N: usize>(mut terms: [ExactTerm; N]) -> Option<(i128, i32)> {
    let mut min = i32::MAX;
    for term in &mut terms {
        if term.significand != 0 {
            let zeros = term.significand.trailing_zeros();
            term.significand >>= zeros;
            term.exponent += i32::try_from(zeros).ok()?;
            min = min.min(term.exponent);
        }
    }
    if min == i32::MAX {
        return Some((0, 0));
    }
    let mut sum = 0_i128;
    for term in terms {
        if term.significand == 0 {
            continue;
        }
        let shift = u32::try_from(term.exponent - min).ok()?;
        // Reserve the sign bit before shifting; checked_add also bounds
        // intermediate partial sums, not just the final cancellation.
        if shift >= term.significand.unsigned_abs().leading_zeros() {
            return None;
        }
        sum = sum.checked_add(term.significand << shift)?;
    }
    Some((sum, min))
}

/// Align the exact finite products in one signed word whenever possible.
/// Four 106-bit significands with a span of at most 19 bits fit directly;
/// for other sets, exploit the actual significand widths and low zeros.
fn compact_sum<const N: usize>(terms: &[ExactTerm; N]) -> Option<(i128, i32)> {
    let mut min = i32::MAX;
    let mut max = i32::MIN;
    for term in terms.iter().filter(|term| term.significand != 0) {
        min = min.min(term.exponent);
        max = max.max(term.exponent);
    }
    if min > max {
        return Some((0, 0));
    }
    if N <= 4 && max - min <= 19 {
        let sum = terms
            .iter()
            .filter(|term| term.significand != 0)
            .map(|term| term.significand << (term.exponent - min))
            .sum::<i128>();
        return Some((sum, min));
    }
    aligned_sum(*terms)
}

/// Exact sum before normalization for callers that require a scaled
/// intermediate even outside the native binary64 exponent range.
#[cold]
pub(super) fn exact_product_sum<const N: usize>(pairs: [(Real, Real); N]) -> ScaledNumber {
    let terms = pairs.map(|(a, b)| ExactTerm::from_real(a).product(ExactTerm::from_real(b)));
    if let Some((sum, exponent)) = compact_sum(&terms) {
        return scaled_integer(sum, exponent);
    }
    let mut sum = ExactSum::new();
    for term in terms {
        sum.add(term);
    }
    sum.magnitude().scaled()
}

/// Pack an already correctly rounded integer significand and unit exponent.
fn pack_rounded(mut mantissa: u64, mut exponent: i32, negative: bool) -> Real {
    let sign = u64::from(negative) << 63;
    if mantissa == 0 {
        return Real::from_bits(sign);
    }
    if mantissa == 1_u64 << 53 {
        mantissa >>= 1;
        exponent += 1;
    }
    let top = i32::try_from(mantissa.ilog2()).unwrap_or_default();
    let binade = exponent + top;
    let bits = if binade > 1023 {
        0x7ff_u64 << 52
    } else if binade < -1022 {
        mantissa << (exponent + 1074)
    } else {
        (u64::try_from(binade + 1023).unwrap_or_default() << 52)
            | ((mantissa << (52 - top)) & ((1_u64 << 52) - 1))
    };
    Real::from_bits(sign | bits)
}

/// Round a compact signed dyadic directly to binary64. Choose the final
/// subnormal unit before discarding bits, rather than first rounding a
/// normalized mantissa and subsequently rounding it a second time.
fn round_integer(sum: i128, exponent: i32) -> Real {
    if sum == 0 {
        return 0.;
    }
    let magnitude = sum.unsigned_abs();
    let high = i32::try_from(magnitude.ilog2()).unwrap_or_default();
    let shift = u32::try_from((high - 52).max(-1074 - exponent).max(0)).unwrap_or_default();
    if shift >= u128::BITS {
        // A signed i128 magnitude cannot exceed the half-unit in this case.
        return pack_rounded(0, 0, sum < 0);
    }
    let mut retained = magnitude >> shift;
    if shift != 0 {
        let halfway = 1_u128 << (shift - 1);
        let remainder = magnitude & ((1_u128 << shift) - 1);
        if remainder > halfway || (remainder == halfway && retained & 1 != 0) {
            retained += 1;
        }
    }
    pack_rounded(
        u64::try_from(retained).unwrap_or_default(),
        exponent + shift.cast_signed(),
        sum < 0,
    )
}

fn scaled_integer(sum: i128, exponent: i32) -> ScaledNumber {
    if sum == 0 {
        return ScaledNumber {
            mantissa: 0.,
            exponent: 0,
        };
    }
    // Round at unit exponent first: an i128 always lies in the finite
    // normal binary64 range, so normalization cannot introduce another rounding.
    let (mantissa, shift) = split_power(round_integer(sum, 0));
    ScaledNumber {
        mantissa,
        exponent: exponent + shift,
    }
}

/// Evaluate a quotient of exact signed binary64 products by an exact signed
/// sum of binary64 values. The product and value accumulators intentionally
/// share the same 68-limb arithmetic; the latter stores units of 2^-1074,
/// while the former stores units of 2^-2148.
#[cold]
#[expect(
    clippy::redundant_pub_crate,
    reason = "crate-scoped re-export is necessary while unreachable_pub prohibits public visibility"
)]
pub(crate) fn rounded_product_ratio<const N: usize, const D: usize>(
    products: [(Real, Real, bool); N],
    values: [(Real, bool); D],
) -> Real {
    let mut numerator = ExactSum::new();
    for (a, b, minus) in products {
        let mut term = ExactTerm::from_real(a).product(ExactTerm::from_real(b));
        if minus {
            term.significand = -term.significand;
        }
        numerator.add(term);
    }
    let mut denominator = ExactSum::new();
    for (value, minus) in values {
        let mut term = ExactTerm::from_real(value);
        term.exponent -= 1074;
        if minus {
            term.significand = -term.significand;
        }
        denominator.add(term);
    }
    let numerator = numerator.magnitude();
    let denominator = denominator.magnitude();
    numerator.round_ratio(&denominator)
}

/// If subtraction is exact, return its finite positive binary64 result.
/// Knuth's error-free `TwoSum` of `to + (-from)` detects a nonzero residual
/// without allocating an arbitrary-precision accumulator on ordinary grids.
fn exact_difference(from: Real, to: Real) -> Option<Real> {
    let rounded = to - from;
    if !rounded.is_finite() || rounded <= 0. {
        return None;
    }
    let negative_from = -from;
    let right_virtual = rounded - to;
    let residual = (to - (rounded - right_virtual)) + (negative_from - right_virtual);
    (residual == 0.).then_some(rounded)
}

/// Positive axis interval as a normalized mantissa/exponent pair. An exact
/// large-coordinate sum is used when the rounded difference loses bits or
/// overflows. This geometry feeds RMS without squaring an enormous width.
#[expect(
    clippy::redundant_pub_crate,
    reason = "re-exported crate-wide from the private exact primitives module"
)]
pub(crate) fn positive_axis_span(from: Real, to: Real) -> (Real, i32) {
    exact_difference(from, to).map_or_else(|| wide_axis_span(from, to), split_power)
}

#[cold]
fn wide_axis_span(from: Real, to: Real) -> (Real, i32) {
    let mut difference = ExactSum::new();
    difference.add(ExactTerm::from_real(to));
    difference.add(ExactTerm::from_real(-from));
    let exact = difference.magnitude().scaled();
    (exact.mantissa, exact.exponent)
}

// Product unit -2148, maximum product exponent <2048, panel weights
// fit in u8, and at most 4 * usize::MAX terms. 68 limbs cover the entire
// range and sign, including all intermediate partial sums.
pub(super) const LIMBS: usize = 68;
const MIN_EXP: i32 = -2148;

fn halves(value: u128) -> (u64, u64) {
    let bytes = value.to_le_bytes();
    (
        u64::from_le_bytes(*bytes.first_chunk::<8>().unwrap_or(&[0; 8])),
        u64::from_le_bytes(*bytes.last_chunk::<8>().unwrap_or(&[0; 8])),
    )
}

impl ExactSum {
    pub(crate) const fn new() -> Self {
        Self {
            bins: [0; LIMBS],
            terms: 0,
        }
    }

    fn normalize(&mut self) {
        for i in 0..LIMBS - 1 {
            let carry = self.bins[i] >> 64;
            self.bins[i] = i128::from(halves(self.bins[i].cast_unsigned()).0);
            self.bins[i + 1] += carry;
        }
    }

    /// Insert one exact signed finite binary64 product, without forming a
    /// potentially overflowing binary64 intermediate. Used by explicitly
    /// requested original-unit solver residual diagnostics.
    pub(crate) fn add_product(&mut self, lhs: Real, rhs: Real) {
        self.add(ExactTerm::from_real(lhs).product(ExactTerm::from_real(rhs)));
    }

    /// Round the full signed product sum once, including recoverable
    /// cancellation across otherwise overflowing or subnormal products.
    pub(crate) fn rounded_sum(&self) -> Real {
        // The even divisor lets the same exact quotient routine inspect
        // the discarded bits at a binary64 midpoint. Compensate its factor
        // of two in the unit exponent.
        Self {
            bins: self.bins,
            terms: self.terms,
        }
        .magnitude()
        .rounded(2, MIN_EXP + 1)
    }

    /// Round a finite product sum using exact compact alignment when its
    /// significands fit, otherwise the same full accumulator as streaming
    /// contributions. The caller must validate that every operand is finite.
    pub(crate) fn rounded_products<const N: usize>(pairs: [(Real, Real); N]) -> Real {
        Self::rounded_terms(
            pairs.map(|(a, b)| ExactTerm::from_real(a).product(ExactTerm::from_real(b))),
        )
    }

    /// Sum finite values without decomposing a redundant multiplication by
    /// one. The same compact/wide path rounds once at the target precision.
    pub(crate) fn rounded_values<const N: usize>(values: [Real; N]) -> Real {
        Self::rounded_terms(values.map(ExactTerm::from_real))
    }

    fn rounded_terms<const N: usize>(terms: [ExactTerm; N]) -> Real {
        if let Some((sum, exponent)) = compact_sum(&terms) {
            return round_integer(sum, exponent);
        }
        let mut sum = Self::new();
        for term in terms {
            sum.add(term);
        }
        sum.magnitude().rounded(2, MIN_EXP + 1)
    }

    /// Compare complete accumulators before rounding. In particular,
    /// two different weighted products can both round to zero.
    pub(crate) fn exact_cmp(&self, other: &Self) -> Ordering {
        let mut difference = self.clone();
        for (lhs, rhs) in difference.bins.iter_mut().zip(other.bins) {
            *lhs -= rhs;
        }
        difference.normalize();
        if difference.bins[LIMBS - 1] < 0 {
            Ordering::Less
        } else if difference.bins.iter().all(|&bin| bin == 0) {
            Ordering::Equal
        } else {
            Ordering::Greater
        }
    }

    /// The absolute quotient of two superaccumulators. The components are
    /// rounded independently into binary mantissas and their physical
    /// exponents remain separate until the final dimensionless division.
    /// A tiny finite ratio is permitted to underflow; the opposite overflow
    /// is meaningful (the requested error is genuinely unbounded).
    pub(crate) fn magnitude_ratio(&self, denominator: &Self) -> Real {
        let numerator = Self {
            bins: self.bins,
            terms: self.terms,
        }
        .magnitude()
        .scaled();
        let denominator = Self {
            bins: denominator.bins,
            terms: denominator.terms,
        }
        .magnitude()
        .scaled();
        if denominator.mantissa == 0. {
            return if numerator.mantissa == 0. {
                0.
            } else {
                Real::INFINITY
            };
        }
        numerator.divide(denominator).abs()
    }

    fn add(&mut self, term: ExactTerm) {
        self.add_unsigned(
            term.significand.unsigned_abs(),
            term.exponent,
            term.significand < 0,
        );
    }

    fn add_unsigned(&mut self, magnitude: u128, exponent: i32, negative: bool) {
        if magnitude == 0 {
            return;
        }
        let shift = usize::try_from(exponent - MIN_EXP).unwrap_or_default();
        let index = shift / 64;
        let offset = shift % 64;
        let (lo, hi) = halves(magnitude);
        let sign = if negative { -1 } else { 1 };
        self.bins[index] += i128::from(lo << offset) * sign;
        if offset == 0 {
            self.bins[index + 1] += i128::from(hi) * sign;
        } else {
            self.bins[index + 1] += i128::from((lo >> (64 - offset)) | (hi << offset)) * sign;
            self.bins[index + 2] += i128::from(hi >> (64 - offset)) * sign;
        }
        // Each term contributes at most one u64 per bin. Normalize before
        // more than 2^32 terms accumulate, far inside signed i128 capacity.
        self.terms = self.terms.wrapping_add(1);
        if self.terms == 0 {
            self.normalize();
        }
    }

    /// Add the weighted sum of samples times a common finite span. Group
    /// only when the aligned numerator times a 53-bit span fits u128;
    /// otherwise insert each exact weighted product in the same bins.
    pub(crate) fn add_weighted<const N: usize>(
        &mut self,
        span: Real,
        samples: [Real; N],
        weights: [u8; N],
    ) {
        let span = ExactTerm::from_real(span);
        let mut terms = samples.map(ExactTerm::from_real);
        let mut min = i32::MAX;
        let mut max = i32::MIN;
        let mut weight_sum = 0_u8;
        for (term, weight) in terms.iter_mut().zip(weights) {
            term.significand *= i128::from(weight);
            if term.significand != 0 {
                min = min.min(term.exponent);
                max = max.max(term.exponent);
                weight_sum = weight_sum.saturating_add(weight);
            }
        }
        if min > max || span.significand == 0 {
            return;
        }
        if max - min <= 17 && weight_sum <= 24 {
            let sum: i128 = terms
                .iter()
                .filter(|term| term.significand != 0)
                .map(|term| term.significand << (term.exponent - min))
                .sum();
            self.add_unsigned(
                sum.unsigned_abs() * span.significand.unsigned_abs(),
                min + span.exponent,
                (sum < 0) != (span.significand < 0),
            );
        } else {
            for term in terms {
                self.add(term.product(span));
            }
        }
    }

    fn magnitude(mut self) -> Magnitude {
        self.normalize();
        let negative = self.bins[LIMBS - 1] < 0;
        let mut words = self.bins.map(|bin| halves(bin.cast_unsigned()).0);
        if negative {
            let mut carry = true;
            for word in &mut words {
                (*word, carry) = (!*word).overflowing_add(u64::from(carry));
            }
        }
        Magnitude { words, negative }
    }

    /// Add one panel with the *exact* binary64 endpoint difference. Fast-path
    /// subtraction only when its full rounding residual is zero; otherwise
    /// insert the positive and negative endpoint products separately. This
    /// prevents any mismatched sum of rounded panel widths and window width.
    pub(crate) fn add_axis_panel<const N: usize>(
        &mut self,
        from: Real,
        to: Real,
        samples: [Real; N],
        weights: [u8; N],
    ) {
        if let Some(exact) = exact_difference(from, to) {
            self.add_weighted(exact, samples, weights);
        } else {
            self.add_weighted(to, samples, weights);
            self.add_weighted(-from, samples, weights);
        }
    }

    /// Correctly round the mean of the exact weighted panel numerators,
    /// divided by 24 times the exact coordinate interval, even when the
    /// physical width overflows binary64 or the panel widths round apart.
    pub(crate) fn panel_ratio_axis(self, from: Real, to: Real) -> Real {
        if !(from.is_finite() && to.is_finite() && to > from) {
            return Real::NAN;
        }
        // Match rounded_product_ratio's unit convention: numerator product
        // bins are 2^-2148; denominator finite-value bins are 2^-1074.
        let mut denominator = Self::new();
        for value in [to, -from] {
            let mut term = ExactTerm::from_real(value);
            term.significand *= 24;
            term.exponent -= 1074;
            denominator.add(term);
        }
        self.magnitude().round_ratio(&denominator.magnitude())
    }

    /// Final integral or normalized mean, rounded once after the exact
    /// weighted sum is divided by 24 times a positive finite divisor.
    pub(crate) fn panel_result(self, divisor: Real) -> Real {
        if !divisor.is_finite() || divisor <= 0. {
            return Real::NAN;
        }
        let divisor = ExactTerm::from_real(divisor);
        let denominator = 24 * u64::try_from(divisor.significand).unwrap_or_default();
        self.magnitude()
            .rounded(denominator, MIN_EXP - divisor.exponent)
    }
}

struct Magnitude {
    words: [u64; LIMBS],
    negative: bool,
}

impl Magnitude {
    fn shifted_word(&self, shift: usize) -> u64 {
        let offset = shift % 64;
        let low = self.words.get(shift / 64).copied().unwrap_or_default() >> offset;
        if offset == 0 {
            low
        } else {
            low | (self.words.get(shift / 64 + 1).copied().unwrap_or_default() << (64 - offset))
        }
    }

    fn sticky_below(&self, shift: usize) -> bool {
        let full = (shift / 64).min(LIMBS);
        let offset = shift % 64;
        self.words[..full].iter().any(|&word| word != 0)
            || (offset != 0
                && self
                    .words
                    .get(full)
                    .is_some_and(|word| word & ((1_u64 << offset) - 1) != 0))
    }

    fn highest_bit(&self) -> Option<usize> {
        self.words.iter().rposition(|&word| word != 0).map(|index| {
            index * 64 + usize::try_from(self.words[index].ilog2()).unwrap_or_default()
        })
    }

    fn rounded(&self, denominator: u64, scale: i32) -> Real {
        let Some(high) = self.highest_bit() else {
            return 0.;
        };
        let high = i32::try_from(high).unwrap_or_default();
        let delta = high - i32::try_from(denominator.ilog2()).unwrap_or_default();
        let quotient_exp = if delta >= 0
            && self.shifted_word(usize::try_from(delta).unwrap_or_default()) < denominator
        {
            delta - 1
        } else {
            delta
        };
        let shift =
            usize::try_from((quotient_exp - 52).max(-1074 - scale).max(0)).unwrap_or_default();
        // At most 53 quotient bits and 58 denominator bits are retained.
        let retained = u128::from(self.shifted_word(shift))
            | (u128::from(self.shifted_word(shift + 64)) << 64);
        let denom = u128::from(denominator);
        let mut mantissa = u64::try_from(retained / denom).unwrap_or_default();
        let remainder = retained % denom;
        let halfway = denom / 2;
        // The denominator is even, so the discarded fractional numerator
        // can influence nearest-even rounding only at an exact midpoint.
        if remainder > halfway
            || (remainder == halfway && (mantissa & 1 != 0 || self.sticky_below(shift)))
        {
            mantissa += 1;
        }
        pack_rounded(
            mantissa,
            scale + i32::try_from(shift).unwrap_or_default(),
            self.negative,
        )
    }

    fn compare(&self, other: &Self) -> Ordering {
        self.words.iter().rev().cmp(other.words.iter().rev())
    }

    fn subtract(&mut self, other: &Self) {
        let mut borrow = false;
        for (left, right) in self.words.iter_mut().zip(other.words) {
            let (difference, first) = left.overflowing_sub(right);
            let (difference, second) = difference.overflowing_sub(u64::from(borrow));
            *left = difference;
            borrow = first || second;
        }
        debug_assert!(!borrow, "exact remainder is nonnegative");
    }

    fn add_word(&mut self, mut index: usize, mut value: u64) {
        while value != 0 {
            let (sum, carry) = self.words[index].overflowing_add(value);
            self.words[index] = sum;
            value = u64::from(carry);
            index += 1;
        }
    }

    fn add_shifted_product(&mut self, product: u128, shift: usize) {
        let index = shift / 64;
        let offset = shift % 64;
        let (lo, hi) = halves(product);
        self.add_word(index, lo << offset);
        if offset == 0 {
            self.add_word(index + 1, hi);
        } else {
            self.add_word(index + 1, (lo >> (64 - offset)) | (hi << offset));
            self.add_word(index + 2, hi >> (64 - offset));
        }
    }

    fn mul_shifted(&self, multiplier: u64, shift: usize) -> Self {
        let mut result = Self {
            words: [0; LIMBS],
            negative: false,
        };
        if multiplier != 0 {
            for (index, &word) in self.words.iter().enumerate() {
                if word != 0 {
                    result.add_shifted_product(
                        u128::from(word) * u128::from(multiplier),
                        index * 64 + shift,
                    );
                }
            }
        }
        result
    }

    /// Round the ratio once, preserving a contribution that would disappear
    /// if a tiny fraction were rounded before multiplication by a large span.
    /// A denominator leading-word quotient estimate overstates by at most one:
    /// the discarded denominator fraction is <2^-63 relative to its head,
    /// and the retained quotient has at most 53 bits.
    fn round_ratio(mut self, denominator: &Self) -> Real {
        let sign = u64::from(self.negative != denominator.negative) << 63;
        let (Some(n), Some(d)) = (self.highest_bit(), denominator.highest_bit()) else {
            return Real::from_bits(sign);
        };
        let delta = i32::try_from(n).unwrap_or_default() - i32::try_from(d).unwrap_or_default();
        // The numerator is in 2^-2148 units and the denominator in 2^-1074
        // units. Values too small for half a subnormal or too large for
        // finite binary64 do not require a wide quotient.
        if delta < -1 {
            return Real::from_bits(sign);
        }
        if delta > 2100 {
            return Real::from_bits(sign | (0x7ff_u64 << 52));
        }
        let exponent = if delta >= 0
            && self.compare(&denominator.mul_shifted(1, usize::try_from(delta).unwrap_or_default()))
                == Ordering::Less
        {
            delta - 1
        } else {
            delta
        };
        let shift = usize::try_from((exponent - 52).max(0)).unwrap_or_default();
        let scaled_denominator = denominator.mul_shifted(1, shift);
        let mut mantissa = 0_u64;
        if exponent >= 0 {
            let head_shift = d.saturating_sub(63);
            let head = denominator.shifted_word(head_shift);
            let start = head_shift + shift;
            let leading_numerator = u128::from(self.shifted_word(start))
                | (u128::from(self.shifted_word(start + 64)) << 64);
            mantissa = u64::try_from(leading_numerator / u128::from(head)).unwrap_or_default();
            let mut product = denominator.mul_shifted(mantissa, shift);
            if product.compare(&self) == Ordering::Greater {
                mantissa -= 1;
                product.subtract(&scaled_denominator);
            }
            self.subtract(&product);
        }
        match self.mul_shifted(2, 0).compare(&scaled_denominator) {
            Ordering::Greater => mantissa += 1,
            Ordering::Equal if mantissa & 1 != 0 => mantissa += 1,
            _ => {}
        }
        pack_rounded(
            mantissa,
            -1074 + i32::try_from(shift).unwrap_or_default(),
            self.negative != denominator.negative,
        )
    }

    fn scaled(&self) -> ScaledNumber {
        let Some(high_bit) = self.highest_bit() else {
            return ScaledNumber {
                mantissa: 0.,
                exponent: 0,
            };
        };
        let exponent = i32::try_from(high_bit).unwrap_or_default() + MIN_EXP;
        let shift = high_bit.saturating_sub(52);
        let mut significand = self.shifted_word(shift);
        if high_bit < 52 {
            significand <<= 52 - high_bit;
        } else if shift != 0 {
            let halfway = shift - 1;
            let halfway_set = self.shifted_word(halfway) & 1 != 0;
            significand +=
                u64::from(halfway_set && (self.sticky_below(halfway) || significand & 1 != 0));
        }
        // Adding rather than masking also handles a significand rounded to 2.
        let mantissa = Real::from_bits((1022_u64 << 52) + significand);
        ScaledNumber {
            mantissa: if self.negative { -mantissa } else { mantissa },
            exponent,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::ExactSum;
    use crate::primitives::Real;

    #[test]
    fn exact_quotient_retains_signed_scale_and_small_results() {
        use super::rounded_product_ratio;
        let tiny = Real::from_bits(1);
        let root = rounded_product_ratio(
            [
                (0., 1e308, false),
                (0., 0., true),
                (1e308, 0., false),
                (1e308, -tiny, true),
            ],
            [(1e308, false), (-tiny, true)],
        );
        assert_eq!(root.to_bits(), tiny.to_bits());
        let halfway = rounded_product_ratio([(1., 1., false)], [(2., false)]);
        assert_eq!(halfway, 0.5);
        let negative = rounded_product_ratio([(-1., 1., false)], [(2., false)]);
        assert_eq!(negative, -0.5);
    }

    #[test]
    fn exact_ratio_reproduces_independently_rounded_power_of_two_ratios() {
        use super::rounded_product_ratio;
        for exponent in -1074..=1021 {
            let bits = if exponent < -1022 {
                1_u64 << (exponent + 1074)
            } else {
                u64::try_from(exponent + 1023).unwrap() << 52
            };
            let p = Real::from_bits(bits);
            // Both values are exactly represented. Ordinary float products
            // would overflow for high p or underflow for low p, but the
            // mathematical ratio is the correctly rounded native p / 3.
            let ratio = rounded_product_ratio([(p, p, false)], [(3. * p, false)]);
            assert_eq!(ratio.to_bits(), (p / 3.).to_bits(), "exponent {exponent}");
        }
        // A remainder exactly halfway between subnormal quanta rounds to
        // the even bit, not toward the endpoint used for interpolation.
        let tiny = Real::from_bits(1);
        assert_eq!(
            rounded_product_ratio([(tiny, 1., false)], [(2., false)]).to_bits(),
            0_f64.to_bits()
        );
        assert_eq!(
            rounded_product_ratio([(Real::from_bits(3), 1., false)], [(2., false)]).to_bits(),
            Real::from_bits(2).to_bits()
        );
    }

    #[test]
    fn exact_signed_sum_rounds_boundary_values_and_cancellation() {
        let tiny = Real::from_bits(1);
        for value in [0., tiny, -tiny, 1., -1., Real::MAX, -Real::MAX] {
            let mut total = ExactSum::new();
            total.add_product(value, 1.);
            assert_eq!(total.rounded_sum().to_bits(), value.to_bits(), "{value:e}");
        }
        let mut total = ExactSum::new();
        total.add_product(Real::MAX, 2.);
        total.add_product(-Real::MAX, 1.);
        assert_eq!(total.rounded_sum(), Real::MAX);
        total.add_product(-Real::MAX, 1.);
        assert_eq!(total.rounded_sum(), 0.);
        total.add_product(-Real::MAX, 3.);
        assert_eq!(total.rounded_sum(), Real::NEG_INFINITY);
        let mut tie = ExactSum::new();
        tie.add_product(1., 1.);
        tie.add_product(2_f64.powi(-53), 1.);
        assert_eq!(tie.rounded_sum(), 1.);
        tie.add_product(2_f64.powi(-53), 1.);
        assert_eq!(tie.rounded_sum(), 1. + f64::EPSILON);
    }

    #[test]
    fn compact_scaled_integer_rounds_ties_and_carry_once() {
        use super::scaled_integer;
        let binade = 1_i128 << 100;
        let halfway = 1_i128 << 47;
        let ulp = halfway << 1;
        for (sum, expected_bits) in [
            (binade + halfway - 1, 0),
            (binade + halfway, 0),
            (binade + halfway + 1, 1),
            (binade + ulp + halfway, 2),
        ] {
            for sign in [1, -1] {
                let scaled = scaled_integer(sign * sum, -200);
                assert_eq!(
                    scaled.mantissa.to_bits(),
                    1_f64.to_bits() | expected_bits | (u64::from(sign < 0) << 63)
                );
                assert_eq!(scaled.exponent, -100);
            }
        }
        let max = scaled_integer(i128::MAX, 0);
        assert_eq!((max.mantissa, max.exponent), (1., 127));
        let min = scaled_integer(i128::MIN, 0);
        assert_eq!((min.mantissa, min.exponent), (-1., 127));
        let zero = scaled_integer(0, 1000);
        assert_eq!((zero.mantissa, zero.exponent), (0., 0));
    }

    #[test]
    fn product_sums_round_once_at_subnormal_midpoints() {
        let tiny = Real::from_bits(1);
        let perturbation = 2_f64.powi(-54);
        for sign in [1., -1.] {
            for (multiple, delta, expected) in [
                (0.5, 1., 1),
                (0.5, -1., 0),
                (1.5, 1., 2),
                (1.5, -1., 1),
                (2.5, 1., 3),
                (2.5, -1., 2),
            ] {
                let terms = [(sign * tiny, multiple), (sign * delta * tiny, perturbation)];
                let bits = (if sign < 0. { 1_u64 << 63 } else { 0 }) | expected;
                assert_eq!(ExactSum::rounded_products(terms).to_bits(), bits);
                let mut total = ExactSum::new();
                for (a, b) in terms {
                    total.add_product(a, b);
                }
                assert_eq!(total.rounded_sum().to_bits(), bits);
                // Force the wide path through cancellation at a distant exponent.
                let wide = [
                    (Real::MAX, Real::MAX),
                    (-Real::MAX, Real::MAX),
                    terms[0],
                    terms[1],
                ];
                assert_eq!(ExactSum::rounded_products(wide).to_bits(), bits);
            }
        }
    }

    #[test]
    fn compact_product_sums_match_full_accumulator() {
        let check = |terms: [(Real, Real); 8]| {
            let mut full = ExactSum::new();
            for (a, b) in terms {
                full.add_product(a, b);
            }
            assert_eq!(
                ExactSum::rounded_products(terms).to_bits(),
                full.rounded_sum().to_bits(),
                "{terms:?}"
            );
            assert_eq!(
                ExactSum::rounded_products(terms).to_bits(),
                super::rounded_product_ratio(terms.map(|(a, b)| (a, b, false)), [(1., false)])
                    .to_bits(),
                "exact ratio: {terms:?}"
            );
        };
        check([
            (1e16, 1.),
            (1., 1.),
            (-1e16, 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
        ]);
        check([
            (Real::MAX, 2.),
            (-Real::MAX, 2.),
            (Real::from_bits(1), 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
            (0., 1.),
        ]);
        check([(Real::MAX, Real::MAX); 8]);
        let mut state = 0x7d13_61a9_4a5b_2171_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for spread in [0_u64, 4, 20, 64, 1024, 2047] {
            for _ in 0..1024 {
                let base = next() % (2047 - spread.min(2046));
                let terms = std::array::from_fn(|_| {
                    let bits = next();
                    let exponent = (base + next() % (spread + 1)).min(2046);
                    let a = Real::from_bits((bits & 0x800f_ffff_ffff_ffff) | (exponent << 52));
                    let b = if next() & 1 == 0 {
                        1.
                    } else {
                        Real::from_bits((next() & 0x800f_ffff_ffff_ffff) | (1023_u64 << 52))
                    };
                    (a, b)
                });
                check(terms);
            }
        }
    }

    #[test]
    fn normalized_constants_cover_binary64_exponents_and_span_scales() {
        for exponent in -1074..=1023 {
            let bits = if exponent < -1022 {
                1_u64 << (exponent + 1074)
            } else {
                u64::try_from(exponent + 1023).unwrap() << 52
            };
            let ordinate = Real::from_bits(bits);
            for span in [Real::from_bits(1), 1e-100, 1., 1e100, Real::MAX] {
                for sign in [-1., 1.] {
                    let value = sign * ordinate;
                    let mut sum = ExactSum::new();
                    sum.add_weighted(span, [value; 4], [3, 9, 9, 3]);
                    assert_eq!(sum.panel_result(span).to_bits(), value.to_bits());
                }
            }
        }
    }

    #[test]
    fn weighted_products_round_exact_midpoints_and_sticky_residuals() {
        let tiny = Real::from_bits(1);
        for (value, expected) in [(tiny, 0.), (Real::from_bits(3), Real::from_bits(2))] {
            let mut sum = ExactSum::new();
            sum.add_weighted(1., [value, 0.], [12, 12]);
            assert_eq!(sum.panel_result(1.).to_bits(), expected.to_bits());
        }
        let half_ulp = Real::EPSILON / 2.;
        for (tail, expected) in [(0., 1.), (tiny, 1_f64.next_up()), (-tiny, 1.)] {
            let mut sum = ExactSum::new();
            sum.add_weighted(1., [1.], [24]);
            sum.add_weighted(1., [half_ulp], [24]);
            sum.add_weighted(tiny, [tail], [24]);
            assert_eq!(sum.panel_result(1.).to_bits(), expected.to_bits());
        }
        // Differing exponents require the individual-product path rather
        // than grouping. The two huge products cancel before the residual
        // (3/4 of the minimum subnormal) rounds up to one subnormal.
        let mut sum = ExactSum::new();
        sum.add_weighted(1., [Real::MAX, tiny, tiny, -Real::MAX], [3, 9, 9, 3]);
        assert_eq!(sum.panel_result(1.).to_bits(), tiny.to_bits());
    }
}
