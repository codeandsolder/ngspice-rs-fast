//! Branch observations of the executed compiled physical expression graph.
//! A predicted Taylor root is a probe hint, never proof of an event.

use super::{BranchTrace, Guard, GuardSite, LocalGuard, Region};
use crate::maths::taylor::{BranchComparison, Jet};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::cmp::Ordering;

const MAX_GUARD_COEFFICIENTS: usize = 8_388_608;
// Aggregate arithmetic budget for one trace prediction, independent of the
// number of guards. Charge quadratic Bernstein conversion/subdivision work.
const MAX_ROOT_WORK: usize = 64 * 1024 * 1024;

struct RootWork(usize);

impl RootWork {
    fn charge(&mut self, operations: usize) -> SpiceResult<()> {
        self.0 = self.0.checked_sub(operations).ok_or_else(|| {
            SpiceError::circuit("physical branch root prediction budget exhausted")
        })?;
        Ok(())
    }
}

impl LocalGuard {
    pub(crate) fn sign(slot: usize, operand: u8, argument: Jet, boundary: Real) -> Self {
        Self {
            site: GuardSite::Indexed(slot),
            operand,
            region: Region::Sign(argument.compare(boundary).unwrap_or(Ordering::Equal)),
            argument,
            boundaries: [Some(boundary), None],
        }
    }

    /// Record a shared-kernel comparison by its source site rather than
    /// its ordinal among unrelated active comparisons.
    pub(crate) fn from_constitutive(comparison: BranchComparison) -> Self {
        Self {
            site: GuardSite::Constitutive(comparison.site),
            operand: 0,
            region: Region::Sign(
                comparison
                    .argument
                    .compare(comparison.boundary)
                    .unwrap_or(Ordering::Equal),
            ),
            argument: comparison.argument,
            boundaries: [Some(comparison.boundary), None],
        }
    }

    /// Record the actual binary constitutive decision, including which
    /// side owns an exactly stationary boundary.
    pub(crate) fn comparison(slot: usize, argument: Jet, boundary: Real, selected: bool) -> Self {
        Self {
            site: GuardSite::Indexed(slot),
            operand: 0,
            region: Region::Discrete(u64::from(selected)),
            argument,
            boundaries: [Some(boundary), None],
        }
    }

    pub(crate) fn interval(slot: usize, argument: Jet, boundaries: &[Real]) -> Self {
        let index = boundaries
            .partition_point(|&boundary| argument.compare(boundary) != Some(Ordering::Less));
        Self {
            site: GuardSite::Indexed(slot),
            operand: 0,
            region: Region::Interval(index),
            argument,
            boundaries: [
                index
                    .checked_sub(1)
                    .and_then(|i| boundaries.get(i))
                    .copied(),
                boundaries.get(index).copied(),
            ],
        }
    }

    fn predicted_root(
        &self,
        horizon: Real,
        reverse: bool,
        work: &mut RootWork,
    ) -> SpiceResult<Option<Real>> {
        let mut earliest = None;
        for &boundary in self.boundaries.iter().flatten() {
            work.charge(self.argument.coefficients().len())?;
            let mut coefficients = self.argument.coefficients().to_vec();
            coefficients[0] -= boundary;
            if reverse {
                for coefficient in coefficients.iter_mut().skip(1).step_by(2) {
                    *coefficient = -*coefficient;
                }
            }
            if let Some(root) = first_root(&coefficients, earliest.unwrap_or(horizon), work)? {
                earliest = Some(root);
            }
        }
        Ok(earliest)
    }
}

impl BranchTrace {
    pub(crate) fn extend(
        &mut self,
        device: usize,
        guards: impl IntoIterator<Item = LocalGuard>,
    ) -> SpiceResult<()> {
        for local in guards {
            self.coefficients = self
                .coefficients
                .checked_add(local.argument.coefficients().len())
                .filter(|&count| count <= MAX_GUARD_COEFFICIENTS)
                .ok_or_else(|| SpiceError::circuit("physical branch guard resource limit"))?;
            self.guards
                .try_reserve(1)
                .map_err(|_| SpiceError::circuit("physical branch guard allocation failed"))?;
            self.guards.push(Guard { device, local });
        }
        Ok(())
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.guards.is_empty()
    }

    /// Trace order is the fixed device load order, then executed comparison order.
    /// Missing guards mean a formerly lazy branch is now active or vice versa.
    pub(crate) fn same_regions(&self, other: &Self) -> bool {
        self.guards.len() == other.guards.len()
            && self.guards.iter().zip(&other.guards).all(|(a, b)| {
                a.device == b.device
                    && a.local.site == b.local.site
                    && a.local.operand == b.local.operand
                    && a.local.region == b.local.region
            })
    }

    pub(crate) fn changed_device(&self, other: &Self) -> Option<usize> {
        for (a, b) in self.guards.iter().zip(&other.guards) {
            if a.device != b.device
                || a.local.site != b.local.site
                || a.local.operand != b.local.operand
                || a.local.region != b.local.region
            {
                return Some(a.device.min(b.device));
            }
        }
        if self.guards.len() == other.guards.len() {
            None
        } else {
            self.guards
                .get(other.guards.len())
                .or_else(|| other.guards.get(self.guards.len()))
                .map(|guard| guard.device)
        }
    }

    /// Earliest possible root of the local Taylor approximations, in seconds.
    /// The time scale is the one used to normalize the derivative array.
    pub(crate) fn predicted_offset(
        &self,
        duration: Real,
        scale: Real,
    ) -> SpiceResult<Option<Real>> {
        self.root_offset(duration, scale, false)
    }

    pub(crate) fn predicted_backward_offset(
        &self,
        duration: Real,
        scale: Real,
        already_left: bool,
    ) -> SpiceResult<Option<Real>> {
        self.root_offset(duration, scale, !already_left)
    }

    fn root_offset(&self, duration: Real, scale: Real, reverse: bool) -> SpiceResult<Option<Real>> {
        let mut work = RootWork(MAX_ROOT_WORK);
        let mut earliest = None;
        for guard in &self.guards {
            let horizon = earliest.unwrap_or(duration) / scale;
            let root = guard
                .local
                .predicted_root(horizon, reverse, &mut work)
                .map_err(|error| {
                    SpiceError::circuit(format!(
                        "physical branch guard device {} site {:?}: {error}",
                        guard.device, guard.local.site
                    ))
                })?;
            if let Some(root) = root {
                let offset = root * scale;
                if offset.is_finite() && offset > 0. && offset <= duration {
                    earliest = Some(offset);
                }
            }
        }
        Ok(earliest)
    }
}

/// First positive root of a Taylor polynomial over (0, horizon]. Strip
/// the root at the accepted origin; an event already crossed must not be
/// scheduled again. The coefficients are dimensionless local-time powers.
fn first_root(
    coefficients: &[Real],
    horizon: Real,
    work: &mut RootWork,
) -> SpiceResult<Option<Real>> {
    if !(horizon.is_finite() && horizon > 0.) {
        return Ok(None);
    }
    let Some(first) = coefficients.iter().position(|&value| value != 0.) else {
        return Ok(None);
    };
    let Some(last) = coefficients.iter().rposition(|&value| value != 0.) else {
        return Ok(None);
    };
    let coefficients = &coefficients[first..=last];
    match coefficients {
        [_] => return Ok(None),
        [a, b] => {
            let root = -a / b;
            return Ok((root > 0. && root <= horizon).then_some(root));
        }
        _ => {}
    }
    if coefficients.iter().all(|&value| value >= 0.)
        || coefficients.iter().all(|&value| value <= 0.)
    {
        return Ok(None);
    }
    work.charge(coefficients.len().saturating_mul(coefficients.len()))?;
    // Convert power coefficients on [0,1] to Bernstein coefficients.
    // Their convex hull encloses the polynomial, so intervals with one
    // strict sign need no subdivision. This is a hint from a truncated
    // local germ, not a bound on the actual nonlinear trajectory.
    let degree = coefficients.len() - 1;
    let mut power = 1.;
    let scaled = coefficients
        .iter()
        .map(|&value| {
            let result = if value == 0. { 0. } else { value * power };
            power *= horizon;
            result
        })
        .collect::<Vec<_>>();
    if scaled.iter().any(|value| !value.is_finite()) {
        return Ok(None);
    }
    let magnitude = scaled.iter().map(|value| value.abs()).fold(0., Real::max);
    if magnitude == 0. {
        return Ok(None);
    }
    let n = u32::try_from(degree)
        .map_err(|_| SpiceError::circuit("branch polynomial degree exceeds u32"))?;
    let mut bernstein = Vec::with_capacity(degree + 1);
    for i in 0..=n {
        let mut ratio = 1.;
        let mut sum = scaled[0] / magnitude;
        for k in 0..i {
            ratio *= Real::from(i - k) / Real::from(n - k);
            sum = ratio.mul_add(
                scaled[usize::try_from(k)
                    .map_err(|_| SpiceError::circuit("branch polynomial index overflow"))?
                    + 1]
                    / magnitude,
                sum,
            );
        }
        bernstein.push(sum);
    }
    Ok(isolate(bernstein, work)?.map(|fraction| fraction * horizon))
}

/// Left-first de Casteljau subdivision, bounded by both work and binary64
/// time resolution. No recursive call stack or unbounded root search.
fn isolate(coefficients: Vec<Real>, budget: &mut RootWork) -> SpiceResult<Option<Real>> {
    let mut pending = vec![(0., 1., coefficients)];
    for _ in 0..512 {
        let Some((lo, hi, coefficients)) = pending.pop() else {
            return Ok(None);
        };
        budget.charge(coefficients.len())?;
        let positive = coefficients.iter().any(|&value| value > 0.);
        let negative = coefficients.iter().any(|&value| value < 0.);
        if !(positive && negative) {
            if coefficients[coefficients.len() - 1] == 0. && hi > 0. {
                return Ok(Some(hi));
            }
            continue;
        }
        let mid = Real::midpoint(lo, hi);
        if hi - lo <= 8. * Real::EPSILON || mid <= lo || mid >= hi {
            return Ok(Some(mid));
        }
        let n = coefficients.len();
        budget.charge(n.saturating_mul(n))?;
        let mut work = coefficients;
        let mut left = Vec::with_capacity(n);
        let mut right = vec![0.; n];
        left.push(work[0]);
        right[n - 1] = work[n - 1];
        for k in 1..n {
            for i in 0..n - k {
                work[i] = Real::midpoint(work[i], work[i + 1]);
            }
            left.push(work[0]);
            right[n - k - 1] = work[n - k - 1];
        }
        pending.push((mid, hi, right));
        pending.push((lo, mid, left));
    }
    if pending.is_empty() {
        Ok(None)
    } else {
        Err(SpiceError::circuit(
            "physical branch Bernstein subdivision limit exhausted",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn root(coefficients: &[Real], horizon: Real) -> Option<Real> {
        first_root(coefficients, horizon, &mut RootWork(MAX_ROOT_WORK)).unwrap()
    }

    #[test]
    fn constitutive_sites_survive_local_arithmetic_and_inactive_predecessors() -> SpiceResult<()> {
        use crate::maths::taylor::{
            BranchCapture, Constitutive, Local, ObservedDifferential, differential::Differential,
        };
        use std::cell::RefCell;

        fn first<S: Constitutive>(value: &S) {
            assert_eq!(value.compare(0.), Some(Ordering::Greater));
        }

        fn second<S: Constitutive>(value: &S) {
            assert_eq!(value.compare(0.), Some(Ordering::Greater));
        }

        let collect = |include_first: bool, repeat_second: usize| {
            let comparisons = RefCell::new(BranchCapture::default());
            let value = Local::new(
                ObservedDifferential::new(Differential::<1>::constant(4, 1.), Some(&comparisons)),
                [1.],
            );
            if include_first {
                first(&value);
            }
            for ordinal in 0..repeat_second {
                let _scope = value.branch_scope(ordinal);
                second(&value);
            }
            comparisons
                .into_inner()
                .finish()
                .unwrap()
                .into_iter()
                .map(LocalGuard::from_constitutive)
                .collect::<Vec<_>>()
        };
        let with_first = collect(true, 2);
        let without_first = collect(false, 2);
        assert_ne!(with_first[0].site, with_first[1].site);
        assert_ne!(with_first[1].site, with_first[2].site);
        assert_eq!(with_first[1].site, without_first[0].site);
        assert_eq!(with_first[2].site, without_first[1].site);

        let mut a = BranchTrace::default();
        let mut b = BranchTrace::default();
        a.extend(0, collect(true, 0))?;
        b.extend(0, collect(false, 1))?;
        // Equal lengths, signs and boundaries do not identify the same
        // physical comparison when different constitutive sites execute.
        assert!(!a.same_regions(&b));
        assert_eq!(a.changed_device(&b), Some(0));
        Ok(())
    }

    #[test]
    fn shared_helper_identity_does_not_shift_when_an_operand_is_inactive() -> SpiceResult<()> {
        use crate::maths::taylor::{
            BranchCapture, Constitutive, Local, ObservedDifferential, differential::Differential,
        };
        use std::cell::RefCell;

        fn helper<S: Constitutive>(value: &S) {
            assert_eq!(value.compare(0.), Some(Ordering::Greater));
        }

        let collect = |active: [bool; 3]| -> SpiceResult<Vec<BranchComparison>> {
            let capture = RefCell::new(BranchCapture::default());
            let value = Local::new(
                ObservedDifferential::new(Differential::<1>::constant(4, 1.), Some(&capture)),
                [1.],
            );
            for (ordinal, active) in active.into_iter().enumerate() {
                if active {
                    let _scope = value.branch_scope(ordinal);
                    helper(&value);
                }
            }
            capture.into_inner().finish()
        };
        let all = collect([true, true, true])?;
        let last = collect([false, false, true])?;
        assert_eq!(all[2].site, last[0].site);
        assert_ne!(all[0].site, last[0].site);
        Ok(())
    }

    #[test]
    fn prediction_budget_is_explicit() {
        assert!(first_root(&[0.1875, -1., 1.], 1., &mut RootWork(1)).is_err());
    }

    #[test]
    fn local_roots_include_a_pair_hidden_by_equal_endpoint_signs() {
        let found = root(&[0.1875, -1., 1.], 1.).unwrap();
        assert!((found - 0.25).abs() < 1e-13);
        let found = root(&[0., 0., -0.75, 1.], 1.).unwrap();
        assert!((found - 0.75).abs() < 1e-13);
        assert!(root(&[1., 0., 1.], 1.).is_none());
        assert!(root(&[0., 1.], 1.).is_none());
        assert_eq!(root(&[-0.5, 1.], 1.), Some(0.5));
    }
}
