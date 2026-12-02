//! Causal timing uncertainty, separate from an unknown logical state.
//!
//! Delay variables are nonnegative, independently bounded except where
//! an explicit origin is shared. Fanout clones a window's expression;
//! reconvergence can cancel that common uncertainty before comparing
//! setup/hold intervals or the order of conflicting transitions.

use crate::primitives::{ClockGrid, ExactSum, Real, SpiceError, SpiceResult};
use std::collections::BTreeMap;
mod conditional;
mod feasibility;

pub use conditional::{
    Conditional, GuardStatus, Guarded, OrderCase, OrderPartition, TimingGuard, TimingRelation,
};
pub use feasibility::ProjectedInterval;
use std::sync::Arc;
mod constraints;
pub use constraints::{ApertureResult, Certainty, ConstraintResult};
mod delivery;
mod queue;
pub use queue::{EventDelta, GuardedFrontier, GuardedReduction, Scheduled, SymbolicQueue};
mod waveform;
mod waveform_execution;
pub use delivery::Arrival;
pub use waveform::{
    DriveTrace, GuardedWaveform, ProjectedDriveChange, WaveformProjection, WaveformRequest,
};
pub use waveform_execution::DeadlineEquality;

/// Delivery identity for resolved ports or drivers. A physical delta
/// group observes only the newest posted request per port, never an
/// intermediate value superseded in the same group.
#[derive(Clone, Debug)]
pub(crate) struct DeliveryHistory(Vec<Option<u64>>);

impl DeliveryHistory {
    pub(crate) fn new(ports: usize) -> Self {
        Self(vec![None; ports])
    }

    pub(crate) fn accept(&mut self, port: usize, sequence: u64) -> SpiceResult<bool> {
        let prior = self
            .0
            .get_mut(port)
            .ok_or_else(|| SpiceError::circuit("invalid symbolic delivery port"))?;
        if prior.is_some_and(|earlier| earlier >= sequence) {
            return Ok(false);
        }
        *prior = Some(sequence);
        Ok(true)
    }

    /// The symbolic queue supplies each group in increasing posting order.
    /// Traversing it backward applies each surviving port update once;
    /// previously delivered newer requests suppress overtaken arrivals.
    pub(crate) fn deliver<T>(
        &mut self,
        drives: &mut [crate::devices::code_model::Drive],
        events: &[Scheduled<T>],
        mut port: impl FnMut(&T) -> Option<(usize, crate::devices::code_model::Drive)>,
    ) -> SpiceResult<bool> {
        if self.0.len() != drives.len() {
            return Err(SpiceError::circuit(
                "symbolic delivery history dimension mismatch",
            ));
        }
        let mut changed = false;
        for event in events.iter().rev() {
            let Some((index, target)) = port(&event.payload) else {
                continue;
            };
            if !self.accept(index, event.sequence)? {
                continue;
            }
            changed |= std::mem::replace(&mut drives[index], target) != target;
        }
        Ok(changed)
    }
}

/// Identity of one uncertain delay variable. Reusing an identity expresses
/// the same normalized uncertainty, not another independent random draw.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Origin {
    scope: u64,
    sequence: u64,
}

impl Origin {
    /// Explicit shared identity assigned by a timing-event producer.
    #[must_use = "the identity establishes delay correlation"]
    pub const fn shared(identity: u64) -> Self {
        Self {
            scope: 0,
            sequence: identity,
        }
    }

    /// Allocate an independent delay variable, disjoint from explicitly
    /// assigned shared origins.
    ///
    /// # Errors
    /// Identity space exhausted.
    pub fn independent() -> SpiceResult<Self> {
        Ok(Self {
            scope: 1,
            sequence: super::external_identity()?,
        })
    }
}

/// A stream of independent native output-delay requests. The nth logical
/// request uses the same variable in every mutually exclusive realization
/// where that request is made. Observation/replay must not invent a fresh
/// uncertainty variable for the same physical request.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RequestOrigins(u64);

impl RequestOrigins {
    pub(crate) fn new() -> SpiceResult<Self> {
        let scope = super::external_identity()?
            .checked_add(2)
            .ok_or_else(|| SpiceError::circuit("native delay origin scope overflow"))?;
        Ok(Self(scope))
    }

    pub(crate) fn at(self, ordinal: u64, path: usize) -> SpiceResult<Origin> {
        const PATHS: u64 = 4;
        let path = u64::try_from(path)
            .ok()
            .filter(|&path| path < PATHS)
            .ok_or_else(|| SpiceError::circuit("invalid native delay origin path"))?;
        let sequence = ordinal
            .checked_mul(PATHS)
            .and_then(|base| base.checked_add(path))
            .ok_or_else(|| SpiceError::circuit("native delay origin sequence overflow"))?;
        Ok(Origin {
            scope: self.0,
            sequence,
        })
    }
}

/// Finite inclusive lower and upper time bounds, in seconds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    minimum: Real,
    maximum: Real,
}

impl Bounds {
    /// Construct finite ordered bounds. Relative times may be negative.
    ///
    /// # Errors
    /// Nonfinite or reversed bounds.
    pub fn new(minimum: Real, maximum: Real) -> SpiceResult<Self> {
        if !minimum.is_finite() || !maximum.is_finite() || minimum > maximum {
            return Err(SpiceError::circuit("invalid timing bounds"));
        }
        Ok(Self { minimum, maximum })
    }

    /// Earliest possible time, or least relative separation.
    #[must_use = "the bound is the earliest possible time"]
    pub const fn minimum(self) -> Real {
        self.minimum
    }

    /// Latest possible time, or greatest relative separation.
    #[must_use = "the bound is the latest possible time"]
    pub const fn maximum(self) -> Real {
        self.maximum
    }

    /// Whether this window has no timing uncertainty.
    #[must_use = "the result distinguishes exact and uncertain events"]
    pub fn is_exact(self) -> bool {
        self.minimum.partial_cmp(&self.maximum) == Some(core::cmp::Ordering::Equal)
    }
}

/// Nonnegative propagation interval, not a logic value or a slew rate.
#[derive(Clone, Copy, Debug)]
pub struct DelayWindow(Bounds, Option<ClockGrid>);

impl DelayWindow {
    /// Construct a finite nonnegative delay interval.
    ///
    /// # Errors
    /// Invalid or negative delay.
    pub fn new(minimum: Real, maximum: Real) -> SpiceResult<Self> {
        if minimum < 0. {
            return Err(SpiceError::circuit("negative timing delay"));
        }
        Ok(Self(Bounds::new(minimum, maximum)?, None))
    }

    pub(crate) fn with_grid(mut self, grid: Option<ClockGrid>) -> SpiceResult<Self> {
        if let Some(clock) = grid {
            clock.validate_duration(self.0.minimum)?;
            clock.validate_duration(self.0.maximum)?;
        }
        self.1 = grid;
        Ok(self)
    }

    pub(crate) const fn grid(self) -> Option<ClockGrid> {
        self.1
    }

    /// The inclusive propagation interval.
    #[must_use = "the bounds describe the propagation delay"]
    pub const fn bounds(self) -> Bounds {
        self.0
    }
}

/// An immutable causal arrival-time expression. Copying it at fanout
/// preserves the identity of every upstream uncertain delay.
#[derive(Clone)]
pub struct TimingWindow(Arc<Node>);

#[derive(Debug)]
struct Node {
    depth: usize,
    bounds: Bounds,
    expression: Expression,
}

impl std::fmt::Debug for TimingWindow {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("TimingWindow")
            .field("bounds", &self.0.bounds)
            .field("depth", &self.0.depth)
            .finish()
    }
}

// Release uniquely owned ancestry iteratively. Shared nodes remain alive
// until their last reference is removed; the final owner drains them too.
impl Drop for Node {
    fn drop(&mut self) {
        fn enqueue(expression: Expression, pending: &mut Vec<TimingWindow>) {
            match expression {
                Expression::Exact(_) => {}
                Expression::Delay { parent, .. } => pending.push(parent),
                Expression::Extremum { inputs, .. } => pending.extend(inputs),
            }
        }
        let mut pending = Vec::new();
        enqueue(
            std::mem::replace(&mut self.expression, Expression::Exact(0.)),
            &mut pending,
        );
        while let Some(window) = pending.pop() {
            if let Some(mut node) = Arc::into_inner(window.0) {
                enqueue(
                    std::mem::replace(&mut node.expression, Expression::Exact(0.)),
                    &mut pending,
                );
            }
        }
    }
}

#[derive(Debug)]
enum Expression {
    Exact(Real),
    Delay {
        parent: TimingWindow,
        delay: DelayWindow,
        origin: Origin,
    },
    Extremum {
        kind: Extremum,
        inputs: Vec<TimingWindow>,
    },
}

#[derive(Clone, Copy, Debug)]
enum Extremum {
    Earliest,
    Latest,
}

impl Extremum {
    const fn inverted(self) -> Self {
        match self {
            Self::Earliest => Self::Latest,
            Self::Latest => Self::Earliest,
        }
    }

    fn combine(self, a: Bounds, b: Bounds) -> Bounds {
        let op = match self {
            Self::Earliest => Real::min,
            Self::Latest => Real::max,
        };
        Bounds {
            minimum: op(a.minimum, b.minimum),
            maximum: op(a.maximum, b.maximum),
        }
    }
}

impl TimingWindow {
    /// An exact nonnegative physical event time.
    ///
    /// # Errors
    /// Negative or nonfinite time.
    pub fn exact(time: Real) -> SpiceResult<Self> {
        if time < 0. {
            return Err(SpiceError::circuit("negative timing event"));
        }
        Ok(Self(Arc::new(Node {
            depth: 0,
            bounds: Bounds::new(time, time)?,
            expression: Expression::Exact(time),
        })))
    }

    /// Propagate this arrival through another causal delay. Distinct
    /// origins are independent. Shared origins are correlated even if
    /// their minimum and maximum delays differ.
    ///
    /// # Errors
    /// Nonrepresentable physical arrival time.
    pub fn after(&self, delay: DelayWindow, origin: Origin) -> SpiceResult<Self> {
        let d = delay.bounds();
        if d.minimum == 0. && d.maximum == 0. {
            return Ok(self.clone());
        }
        if let Some(clock) = delay.grid()
            && d.is_exact()
            && self.0.bounds.is_exact()
        {
            return Self::exact(clock.deadline(self.0.bounds.minimum, d.minimum)?);
        }
        let bounds = Bounds::new(
            self.0.bounds.minimum + d.minimum,
            self.0.bounds.maximum + d.maximum,
        )?;
        if (d.minimum > 0.
            && bounds.minimum.partial_cmp(&self.0.bounds.minimum)
                == Some(core::cmp::Ordering::Equal))
            || (d.maximum > 0.
                && bounds.maximum.partial_cmp(&self.0.bounds.maximum)
                    == Some(core::cmp::Ordering::Equal))
            || ((!d.is_exact() || !self.0.bounds.is_exact()) && bounds.is_exact())
        {
            return Err(SpiceError::circuit(
                "timing ambiguity below physical time resolution",
            ));
        }
        if bounds.is_exact() {
            return Self::exact(bounds.minimum);
        }
        let bounds = {
            let add = |a: Real, b: Real, upper: bool| -> SpiceResult<Real> {
                let mut sum = ExactSum::new();
                sum.add_product(a, 1.);
                sum.add_product(b, 1.);
                round_outward(sum, upper)
            };
            Bounds::new(
                add(self.0.bounds.minimum, d.minimum, false)?,
                add(self.0.bounds.maximum, d.maximum, true)?,
            )?
        };
        Ok(Self(Arc::new(Node {
            depth: self
                .0
                .depth
                .checked_add(1)
                .ok_or_else(|| SpiceError::circuit("timing expression depth overflow"))?,
            bounds,
            expression: Expression::Delay {
                parent: self.clone(),
                delay,
                origin,
            },
        })))
    }

    /// Arrival at the earliest of the supplied causal inputs, as for a
    /// rising OR or falling AND. Preserve all origins at reconvergence.
    ///
    /// # Errors
    /// Empty input set.
    pub fn earliest(inputs: Vec<Self>) -> SpiceResult<Self> {
        Self::extremum(Extremum::Earliest, inputs)
    }

    /// Arrival at the latest of the supplied causal inputs, as for a
    /// rising AND or falling OR. Preserve all origins at reconvergence.
    ///
    /// # Errors
    /// Empty input set.
    pub fn latest(inputs: Vec<Self>) -> SpiceResult<Self> {
        Self::extremum(Extremum::Latest, inputs)
    }

    fn extremum(kind: Extremum, mut inputs: Vec<Self>) -> SpiceResult<Self> {
        let Some(first) = inputs.first() else {
            return Err(SpiceError::circuit("empty timing extremum"));
        };
        if inputs.len() == 1 {
            return Ok(inputs.remove(0));
        }
        let bounds = inputs.iter().skip(1).fold(first.bounds(), |old, input| {
            kind.combine(old, input.bounds())
        });
        Ok(Self(Arc::new(Node {
            depth: inputs
                .iter()
                .map(|input| input.0.depth)
                .max()
                .unwrap_or(0)
                .checked_add(1)
                .ok_or_else(|| SpiceError::circuit("timing expression depth overflow"))?,
            bounds,
            expression: Expression::Extremum { kind, inputs },
        })))
    }

    /// Whether both handles identify the same causal arrival expression.
    #[must_use = "identity distinguishes completion of a previously announced transition"]
    pub fn same_expression(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }

    /// Absolute arrival interval. Because all expressions are monotone in
    /// every delay variable, the two extrema are jointly attainable.
    #[must_use = "the bounds describe absolute arrival uncertainty"]
    pub fn bounds(&self) -> Bounds {
        self.0.bounds
    }

    /// Enclose the relative time `self - reference`, factoring common
    /// causal origins before taking a difference. Affine paths give exact
    /// relative bounds; min/max expressions yield sound enclosures, not
    /// necessarily tight ones. An explicit work budget bounds arbitrary
    /// reconvergent expression expansion without silently dropping terms.
    ///
    /// # Errors
    /// Work budget exhausted or nonfinite arithmetic.
    pub fn relative_to(&self, reference: &Self, mut budget: usize) -> SpiceResult<Bounds> {
        relative(self, reference, &mut budget)
    }
}

#[derive(Clone, Copy)]
struct Shift {
    delay: DelayWindow,
    origin: Origin,
}

/// A disposable comparison job. Offsets only contain delays *after* the
/// current expression; equal subexpressions cancel without traversing
/// their ancestors. No recursion through an adversarial circuit depth.
struct Compare<'a> {
    left: &'a TimingWindow,
    right: &'a TimingWindow,
    left_shifts: Vec<Shift>,
    right_shifts: Vec<Shift>,
}

enum Work<'a> {
    Compare(Compare<'a>),
    Combine { kind: Extremum, count: usize },
}

/// Fast path for a proven total preorder. Compare adjacent expressions
/// in absolute-bound order; transitivity establishes all other pairs.
/// Any uncertainty goes to the complete guarded partition.
pub(crate) fn proven_order(
    mut windows: Vec<(usize, &TimingWindow)>,
    budget: &mut usize,
) -> SpiceResult<Option<OrderCase>> {
    let n = windows.len();
    charge(
        budget,
        n.saturating_mul(
            usize::try_from(n.checked_ilog2().unwrap_or(0))
                .unwrap_or(usize::MAX)
                .saturating_add(1),
        ),
    )?;
    windows.sort_by(|(_, a), (_, b)| {
        let a = a.bounds();
        let b = b.bounds();
        a.minimum()
            .total_cmp(&b.minimum())
            .then_with(|| a.maximum().total_cmp(&b.maximum()))
    });
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut previous: Option<&TimingWindow> = None;
    for (index, window) in windows {
        if let (Some(prior), Some(group)) = (previous, groups.last_mut()) {
            let b = relative(window, prior, budget)?;
            if b.is_exact() && b.minimum() == 0. {
                group.push(index);
                continue;
            }
            if b.minimum() <= 0. {
                return Ok(None);
            }
        }
        groups.push(vec![index]);
        previous = Some(window);
    }
    for group in &mut groups {
        group.sort_unstable();
    }
    Ok(Some(OrderCase { groups }))
}

pub(super) fn charge(budget: &mut usize, work: usize) -> SpiceResult<()> {
    *budget = budget
        .checked_sub(work)
        .ok_or_else(|| SpiceError::circuit("timing uncertainty comparison work limit exceeded"))?;
    Ok(())
}

// The exact accumulator contains sums of binary64 numbers, so any
// nonzero residual is at least one smallest subnormal. Round outward
// only when the nearest representable result lies inside the interval.
fn round_outward(sum: ExactSum, upper: bool) -> SpiceResult<Real> {
    rounded_bound(sum, upper).map(|(value, _)| value)
}

// Return whether the outward endpoint equals the exact mathematical sum.
// An exact affine range is continuous and attains both endpoints.
fn rounded_bound(mut sum: ExactSum, upper: bool) -> SpiceResult<(Real, bool)> {
    let rounded = sum.rounded_sum();
    if !rounded.is_finite() {
        return Err(SpiceError::circuit(
            "timing comparison outside representable range",
        ));
    }
    sum.add_product(rounded, -1.);
    let residual = sum.rounded_sum();
    let bound = if upper && residual > 0. {
        rounded.next_up()
    } else if !upper && residual < 0. {
        rounded.next_down()
    } else {
        rounded
    };
    Ok((bound, residual == 0.))
}

#[derive(Clone, Copy)]
struct RelativeRange {
    bounds: Bounds,
    // Both endpoints are exactly representable and the image is the
    // complete interval, not merely an enclosure of extrema.
    attained: bool,
}

fn affine_difference(
    left: Real,
    right: Real,
    lhs: &[Shift],
    rhs: &[Shift],
    budget: &mut usize,
) -> SpiceResult<RelativeRange> {
    charge(budget, lhs.len().saturating_add(rhs.len()))?;
    // Each origin is one normalized variable in [0,1]. Subtract the
    // coefficients before bounding its contribution, including cases
    // where the same origin has a different range on each path.
    let mut origins = BTreeMap::<Origin, Vec<(Bounds, Real)>>::new();
    let mut lower = ExactSum::new();
    lower.add_product(left, 1.);
    lower.add_product(right, -1.);
    for (shifts, sign) in [(lhs, 1.), (rhs, -1.)] {
        for shift in shifts {
            let bounds = shift.delay.bounds();
            if bounds.is_exact() {
                lower.add_product(bounds.minimum, sign);
            } else {
                origins
                    .entry(shift.origin)
                    .or_default()
                    .push((bounds, sign));
            }
        }
    }
    let mut upper = lower.clone();
    for terms in origins.values() {
        let mut width = ExactSum::new();
        for &(bounds, sign) in terms {
            width.add_product(bounds.maximum, sign);
            width.add_product(bounds.minimum, -sign);
        }
        let increasing = width.rounded_sum() >= 0.;
        for &(bounds, sign) in terms {
            let (lo, hi) = if increasing {
                (bounds.minimum, bounds.maximum)
            } else {
                (bounds.maximum, bounds.minimum)
            };
            lower.add_product(lo, sign);
            upper.add_product(hi, sign);
        }
    }
    let (lo, lo_exact) = rounded_bound(lower, false)?;
    let (hi, hi_exact) = rounded_bound(upper, true)?;
    Ok(RelativeRange {
        bounds: Bounds::new(lo, hi)?,
        attained: lo_exact && hi_exact,
    })
}

fn relative(left: &TimingWindow, right: &TimingWindow, budget: &mut usize) -> SpiceResult<Bounds> {
    relative_range(left, right, budget).map(|range| range.bounds)
}

fn relative_range(
    left: &TimingWindow,
    right: &TimingWindow,
    budget: &mut usize,
) -> SpiceResult<RelativeRange> {
    let mut work = vec![Work::Compare(Compare {
        left,
        right,
        left_shifts: Vec::new(),
        right_shifts: Vec::new(),
    })];
    let mut results = Vec::<RelativeRange>::new();
    while let Some(task) = work.pop() {
        charge(budget, 1)?;
        match task {
            Work::Combine { kind, count } => {
                let start = results
                    .len()
                    .checked_sub(count)
                    .ok_or_else(|| SpiceError::circuit("invalid timing expression comparison"))?;
                let mut values = results.drain(start..);
                let first = values
                    .next()
                    .ok_or_else(|| SpiceError::circuit("empty timing comparison"))?;
                let bounds = values.fold(first.bounds, |a, b| kind.combine(a, b.bounds));
                results.push(RelativeRange {
                    bounds,
                    attained: false,
                });
            }
            Work::Compare(job) => evaluate_comparison(job, &mut work, &mut results, budget)?,
        }
    }
    match results.as_slice() {
        [result] => Ok(*result),
        _ => Err(SpiceError::circuit("invalid timing comparison result")),
    }
}

fn expand_extremum<'a>(
    job: &Compare<'a>,
    kind: Extremum,
    inputs: &'a [TimingWindow],
    left: bool,
    work: &mut Vec<Work<'a>>,
    budget: &mut usize,
) -> SpiceResult<()> {
    charge(
        budget,
        inputs.len().saturating_mul(
            1_usize
                .saturating_add(job.left_shifts.len())
                .saturating_add(job.right_shifts.len()),
        ),
    )?;
    work.push(Work::Combine {
        kind,
        count: inputs.len(),
    });
    for input in inputs {
        let (lhs, rhs) = if left {
            (input, job.right)
        } else {
            (job.left, input)
        };
        work.push(Work::Compare(Compare {
            left: lhs,
            right: rhs,
            left_shifts: job.left_shifts.clone(),
            right_shifts: job.right_shifts.clone(),
        }));
    }
    Ok(())
}

fn evaluate_comparison<'a>(
    mut job: Compare<'a>,
    work: &mut Vec<Work<'a>>,
    results: &mut Vec<RelativeRange>,
    budget: &mut usize,
) -> SpiceResult<()> {
    loop {
        charge(budget, 1)?;
        if Arc::ptr_eq(&job.left.0, &job.right.0) {
            results.push(affine_difference(
                0.,
                0.,
                &job.left_shifts,
                &job.right_shifts,
                budget,
            )?);
            return Ok(());
        }
        // Align chain depths before peeling delays so a shared
        // ancestor cancels even with a large absolute timestamp.
        if job.left.0.depth >= job.right.0.depth
            && let Expression::Delay {
                parent,
                delay,
                origin,
            } = &job.left.0.expression
        {
            job.left_shifts.push(Shift {
                delay: *delay,
                origin: *origin,
            });
            job.left = parent;
            continue;
        }
        match (&job.left.0.expression, &job.right.0.expression) {
            (
                Expression::Delay {
                    parent,
                    delay,
                    origin,
                },
                Expression::Exact(_) | Expression::Extremum { .. },
            ) => {
                job.left_shifts.push(Shift {
                    delay: *delay,
                    origin: *origin,
                });
                job.left = parent;
            }
            (
                _,
                Expression::Delay {
                    parent,
                    delay,
                    origin,
                },
            ) => {
                job.right_shifts.push(Shift {
                    delay: *delay,
                    origin: *origin,
                });
                job.right = parent;
            }
            (Expression::Exact(a), Expression::Exact(b)) => {
                results.push(affine_difference(
                    *a,
                    *b,
                    &job.left_shifts,
                    &job.right_shifts,
                    budget,
                )?);
                return Ok(());
            }
            (Expression::Extremum { kind, inputs }, _) => {
                expand_extremum(&job, *kind, inputs, true, work, budget)?;
                return Ok(());
            }
            (_, Expression::Extremum { kind, inputs }) => {
                expand_extremum(&job, kind.inverted(), inputs, false, work, budget)?;
                return Ok(());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconvergent_paths_cancel_common_timing_origin() -> SpiceResult<()> {
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(15., 30.)?, Origin::shared(0))?;
        let data = root.after(DelayWindow::new(10., 30.)?, Origin::shared(1))?;
        let clock = root.after(DelayWindow::new(40., 60.)?, Origin::shared(2))?;
        assert_eq!(data.bounds(), Bounds::new(25., 60.)?);
        assert_eq!(clock.bounds(), Bounds::new(55., 90.)?);
        assert_eq!(clock.relative_to(&data, 100)?, Bounds::new(10., 50.)?);
        assert_eq!(data.relative_to(&clock, 100)?, Bounds::new(-50., -10.)?);
        let unrelated =
            TimingWindow::exact(0.)?.after(DelayWindow::new(55., 90.)?, Origin::shared(3))?;
        assert_eq!(unrelated.relative_to(&data, 100)?, Bounds::new(-5., 65.)?);
        Ok(())
    }

    #[test]
    fn shared_origin_with_distinct_ranges_and_nested_extrema() -> SpiceResult<()> {
        let a = TimingWindow::exact(2.)?.after(DelayWindow::new(1., 4.)?, Origin::shared(7))?;
        let b = TimingWindow::exact(0.)?.after(DelayWindow::new(4., 8.)?, Origin::shared(7))?;
        assert_eq!(b.relative_to(&a, 100)?, Bounds::new(1., 2.)?);
        let first = TimingWindow::earliest(vec![a.clone(), b.clone()])?;
        let last = TimingWindow::latest(vec![a.clone(), b.clone()])?;
        assert_eq!(first.bounds(), a.bounds());
        assert_eq!(last.bounds(), b.bounds());
        assert_eq!(first.relative_to(&a, 100)?, Bounds::new(0., 0.)?);
        assert_eq!(last.relative_to(&b, 100)?, Bounds::new(0., 0.)?);
        let shifted = last.after(DelayWindow::new(1., 3.)?, Origin::shared(8))?;
        assert_eq!(shifted.relative_to(&last, 100)?, Bounds::new(1., 3.)?);
        assert!(shifted.relative_to(&first, 1).is_err());
        Ok(())
    }

    #[test]
    fn deep_shared_ancestry_cancels_with_constant_comparison_work() -> SpiceResult<()> {
        let mut root = TimingWindow::exact(1e12)?;
        for origin in 0..10_000 {
            root = root.after(DelayWindow::new(1., 2.)?, Origin::shared(origin))?;
        }
        let a = root.after(DelayWindow::new(1., 2.)?, Origin::shared(10_000))?;
        let b = root
            .after(DelayWindow::new(2., 4.)?, Origin::shared(10_001))?
            .after(DelayWindow::new(1., 1.)?, Origin::shared(10_002))?;
        assert_eq!(b.relative_to(&a, 20)?, Bounds::new(1., 4.)?);
        drop(root);
        drop(a);
        drop(b);
        Ok(())
    }

    #[test]
    fn extremum_relative_enclosure_contains_sampled_correlated_arrivals() -> SpiceResult<()> {
        let root = TimingWindow::exact(0.)?.after(DelayWindow::new(2., 7.)?, Origin::shared(1))?;
        let a = root.after(DelayWindow::new(1., 8.)?, Origin::shared(2))?;
        let b = root.after(DelayWindow::new(4., 5.)?, Origin::shared(3))?;
        let c = TimingWindow::exact(3.)?.after(DelayWindow::new(2., 7.)?, Origin::shared(2))?;
        let joined = TimingWindow::latest(vec![TimingWindow::earliest(vec![a, b])?, c.clone()])?;
        let bounds = joined.relative_to(&c, 1000)?;
        for x in [0., 0.25, 0.5, 0.75, 1.] {
            for y in [0., 0.25, 0.5, 0.75, 1.] {
                for z in [0., 0.25, 0.5, 0.75, 1.] {
                    let root = 5_f64.mul_add(x, 2.);
                    let a = 7_f64.mul_add(y, root + 1.);
                    let b = root + 4. + z;
                    let c = 5_f64.mul_add(y, 5.);
                    let actual = a.min(b).max(c) - c;
                    assert!(bounds.minimum() <= actual && actual <= bounds.maximum());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn separately_constructed_large_arrivals_cancel_without_losing_small_offsets() -> SpiceResult<()>
    {
        let a = TimingWindow::exact(1e16)?.after(DelayWindow::new(4., 8.)?, Origin::shared(1))?;
        let b = TimingWindow::exact(1e16)?.after(DelayWindow::new(5., 9.)?, Origin::shared(1))?;
        assert_eq!(b.relative_to(&a, 100)?, Bounds::new(1., 1.)?);
        Ok(())
    }

    #[test]
    fn invalid_or_subresolution_intervals_fail_explicitly() -> SpiceResult<()> {
        assert!(DelayWindow::new(-1., 1.).is_err());
        assert!(DelayWindow::new(2., 1.).is_err());
        assert!(TimingWindow::earliest(Vec::new()).is_err());
        let root = TimingWindow::exact(1.)?;
        assert!(
            root.after(DelayWindow::new(0., Real::EPSILON / 4.)?, Origin::shared(1))
                .is_err()
        );
        Ok(())
    }
}
