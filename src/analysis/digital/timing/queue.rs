//! Symbolic event queue. A branch selects its next physical event
//! group without choosing a scalar delay realization. Events tied at
//! one physical time are processed by delta group, then posting order.
//! Only feasible guards survive, so subsequent cancellation and state
//! changes take place in the same joint timing domain.

use super::{GuardStatus, Guarded, TimingGuard, TimingRelation, TimingWindow, charge};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// Delta ordering for a physical request.
///
/// A propagated request starts at delta zero if its physical delay is positive; if that delay is
/// exactly zero, it follows the causative group. The latter decision
/// is made under a timing guard, not from an interval endpoint.
#[derive(Clone, Debug)]
pub enum EventDelta {
    /// Explicit same-time delta group.
    Fixed(usize),
    /// Delta depends on whether the physical arrival equals its cause.
    Propagated {
        /// Physical event that requests this delivery.
        cause: TimingWindow,
        /// Delta group of the causative event.
        parent_delta: usize,
    },
}

#[derive(Clone, Debug)]
/// A pending or delivered symbolic event.
pub struct Scheduled<T> {
    /// Physical arrival expression.
    pub time: TimingWindow,
    /// Physical or propagated delta ordering.
    pub delta: EventDelta,
    /// Posting order within the branch.
    pub sequence: u64,
    /// User-defined event payload.
    pub payload: T,
}

#[derive(Clone, Debug)]
/// Pending events of one feasible symbolic branch.
pub struct SymbolicQueue<T> {
    events: Vec<Scheduled<T>>,
    sequence: u64,
}

impl<T> Default for SymbolicQueue<T> {
    fn default() -> Self {
        Self {
            events: Vec::new(),
            sequence: 0,
        }
    }
}

impl<T> SymbolicQueue<T> {
    /// Schedule a branch-local request. The executor checks causal
    /// ordering against its last settled group before delivery.
    ///
    /// # Errors
    /// Posting sequence exhaustion.
    pub fn post(&mut self, time: TimingWindow, delta: EventDelta, payload: T) -> SpiceResult<u64> {
        let sequence = self.sequence;
        self.sequence = sequence
            .checked_add(1)
            .ok_or_else(|| SpiceError::circuit("symbolic event sequence overflow"))?;
        self.events.push(Scheduled {
            time,
            delta,
            sequence,
            payload,
        });
        Ok(sequence)
    }

    /// Remove requests matching the predicate from this branch.
    pub fn cancel(&mut self, mut matches: impl FnMut(&T) -> bool) {
        self.events.retain(|event| !matches(&event.payload));
    }

    /// Whether this branch has no pending events.
    #[must_use = "the result describes pending event work"]
    pub const fn is_empty(&self) -> bool {
        self.events.is_empty()
    }
}

#[derive(Clone, Debug)]
pub(super) struct DueGroup<T> {
    pub(super) time: TimingWindow,
    pub(super) delta: usize,
    pub(super) events: Vec<Scheduled<T>>,
    pub(super) remaining: SymbolicQueue<T>,
}

impl<T: Clone> SymbolicQueue<T> {
    /// Settle a finite symbolic event program to completion, retaining
    /// the complete joint partition of its model state. This uses the
    /// same reducer and queue as incremental observation.
    ///
    /// # Errors
    /// Noncausal events, exhausted work, or reducer failure.
    pub fn settle<S: Clone>(
        self,
        initial: S,
        budget: &mut usize,
        evaluate: impl FnMut(
            &TimingWindow,
            usize,
            &[Scheduled<T>],
            &mut GuardedReduction<T, S>,
            &mut usize,
        ) -> SpiceResult<()>,
    ) -> SpiceResult<Guarded<S>> {
        Guarded::from_partitioned(execute(
            TimingGuard::default(),
            self,
            initial,
            budget,
            evaluate,
        )?)
    }

    /// Select only the next feasible event group. Partition first by
    /// physical time, then by delta among events tied at that time.
    /// An event beyond an observation horizon does not require resolving
    /// its possibly ambiguous delta group yet.
    #[cfg(test)]
    fn split_next(
        &self,
        condition: &TimingGuard,
        budget: &mut usize,
    ) -> SpiceResult<Vec<(TimingGuard, DueGroup<T>)>> {
        self.split_ready(condition, None, budget)
    }

    /// Find a globally proven earliest simultaneous group without
    /// enumerating impossible pivots. Conditional ties still go to
    /// the complete joint ordering algorithm.
    fn proven_first(&self, budget: &mut usize) -> SpiceResult<Option<Vec<usize>>> {
        let Some((pivot, first)) = self.events.iter().enumerate().min_by(|(_, a), (_, b)| {
            a.time
                .bounds()
                .minimum()
                .total_cmp(&b.time.bounds().minimum())
                .then_with(|| {
                    a.time
                        .bounds()
                        .maximum()
                        .total_cmp(&b.time.bounds().maximum())
                })
        }) else {
            return Ok(None);
        };
        charge(budget, self.events.len())?;
        let mut members = Vec::new();
        for (index, event) in self.events.iter().enumerate() {
            if index == pivot || event.time.same_expression(&first.time) {
                members.push(index);
            } else if event.time.bounds().minimum() <= first.time.bounds().maximum() {
                let separation = super::relative(&event.time, &first.time, budget)?;
                if separation.is_exact() && separation.minimum() == 0. {
                    members.push(index);
                } else if separation.minimum() <= 0. {
                    return Ok(None);
                }
            }
        }
        Ok(Some(members))
    }

    fn split_ready(
        &self,
        condition: &TimingGuard,
        horizon: Option<&TimingWindow>,
        budget: &mut usize,
    ) -> SpiceResult<Vec<(TimingGuard, DueGroup<T>)>> {
        if let Some(members) = self.proven_first(budget)? {
            let mut first = condition.clone();
            if let Some(horizon) = horizon {
                let time = &self.events[members[0]].time;
                first = first.and(TimingGuard::compare(
                    time.clone(),
                    horizon.clone(),
                    TimingRelation::NoLater,
                ));
                if first.status_with_budget(budget)? == GuardStatus::Impossible {
                    return Ok(Vec::new());
                }
            }
            let mut branches = Vec::new();
            self.resolve_tied_deltas(first, &members, &mut branches, budget)?;
            return Ok(branches);
        }
        let mut branches = Vec::new();
        for (pivot_index, pivot) in self.events.iter().enumerate() {
            charge(budget, self.events.len())?;
            let mut first = condition.clone();
            if let Some(horizon) = horizon {
                first = first.and(TimingGuard::compare(
                    pivot.time.clone(),
                    horizon.clone(),
                    TimingRelation::NoLater,
                ));
            }
            // Posting order chooses a unique representative of the
            // earliest physical time, independently of delta.
            for (index, event) in self.events.iter().enumerate() {
                if index == pivot_index {
                    continue;
                }
                first = first.and(TimingGuard::compare(
                    pivot.time.clone(),
                    event.time.clone(),
                    if index < pivot_index {
                        TimingRelation::Before
                    } else {
                        TimingRelation::NoLater
                    },
                ));
            }
            if first.status_with_budget(budget)? == GuardStatus::Impossible {
                continue;
            }
            let mut groups = vec![(first, vec![pivot_index])];
            for (index, event) in self.events.iter().enumerate().skip(pivot_index + 1) {
                let mut next = Vec::new();
                for (guard, members) in groups {
                    for (relation, join) in [
                        (TimingRelation::Coincident, true),
                        (TimingRelation::Before, false),
                    ] {
                        charge(budget, members.len().saturating_add(1))?;
                        let guard = guard.clone().and(TimingGuard::compare(
                            pivot.time.clone(),
                            event.time.clone(),
                            relation,
                        ));
                        if guard.status_with_budget(budget)? != GuardStatus::Impossible {
                            let mut members = members.clone();
                            if join {
                                members.push(index);
                            }
                            next.push((guard, members));
                        }
                    }
                }
                groups = next;
            }
            for (guard, members) in groups {
                self.resolve_tied_deltas(guard, &members, &mut branches, budget)?;
            }
        }
        if branches.is_empty() && horizon.is_none() && !self.events.is_empty() {
            return Err(SpiceError::circuit(
                "symbolic queue has no feasible next group",
            ));
        }
        Ok(branches)
    }

    fn quiet_guard(
        &self,
        condition: &TimingGuard,
        horizon: &TimingWindow,
        budget: &mut usize,
    ) -> SpiceResult<Option<TimingGuard>> {
        let mut quiet = condition.clone();
        charge(budget, self.events.len())?;
        for event in &self.events {
            quiet = quiet.and(TimingGuard::compare(
                event.time.clone(),
                horizon.clone(),
                TimingRelation::After,
            ));
        }
        Ok((quiet.status_with_budget(budget)? != GuardStatus::Impossible).then_some(quiet))
    }

    fn resolve_tied_deltas(
        &self,
        guard: TimingGuard,
        members: &[usize],
        output: &mut Vec<(TimingGuard, DueGroup<T>)>,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        // Only tied events need their deltas fixed. Keep their resolved
        // delta on the remaining queue if another event wins this group.
        let mut partial = vec![(guard, Vec::<usize>::new())];
        for &index in members {
            let event = &self.events[index];
            let mut next = Vec::new();
            for (guard, mut deltas) in partial {
                charge(budget, deltas.len().saturating_add(1))?;
                match &event.delta {
                    EventDelta::Fixed(delta) => {
                        deltas.push(*delta);
                        next.push((guard, deltas));
                    }
                    EventDelta::Propagated {
                        cause,
                        parent_delta,
                    } => {
                        let invalid = guard.clone().and(TimingGuard::compare(
                            event.time.clone(),
                            cause.clone(),
                            TimingRelation::Before,
                        ));
                        if invalid.status_with_budget(budget)? != GuardStatus::Impossible {
                            return Err(SpiceError::circuit("symbolic event precedes its cause"));
                        }
                        for relation in [TimingRelation::Coincident, TimingRelation::After] {
                            let branch = guard.clone().and(TimingGuard::compare(
                                event.time.clone(),
                                cause.clone(),
                                relation,
                            ));
                            if branch.status_with_budget(budget)? != GuardStatus::Impossible {
                                let delta = if relation == TimingRelation::Coincident {
                                    parent_delta.checked_add(1).ok_or_else(|| {
                                        SpiceError::circuit("symbolic delta overflow")
                                    })?
                                } else {
                                    0
                                };
                                let mut deltas = deltas.clone();
                                deltas.push(delta);
                                next.push((branch, deltas));
                            }
                        }
                    }
                }
            }
            partial = next;
        }
        for (guard, deltas) in partial {
            charge(budget, self.events.len().saturating_add(members.len()))?;
            let delta = *deltas
                .iter()
                .min()
                .ok_or_else(|| SpiceError::circuit("empty symbolic physical event group"))?;
            let mut events = Vec::new();
            let mut remaining = Self {
                events: Vec::new(),
                sequence: self.sequence,
            };
            let mut tied = members.iter().zip(deltas).peekable();
            for (index, event) in self.events.iter().enumerate() {
                let mut event = event.clone();
                if let Some((member, fixed)) = tied.peek().copied()
                    && *member == index
                {
                    tied.next();
                    event.delta = EventDelta::Fixed(fixed);
                    if fixed == delta {
                        events.push(event);
                        continue;
                    }
                }
                remaining.events.push(event);
            }
            let time = events
                .first()
                .ok_or_else(|| SpiceError::circuit("empty symbolic delta group"))?
                .time
                .clone();
            output.push((
                guard,
                DueGroup {
                    time,
                    delta,
                    events,
                    remaining,
                },
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
struct FrontierBranch<T, S> {
    queue: SymbolicQueue<T>,
    state: S,
    cursor: Option<(TimingWindow, usize)>,
}

/// Mutable state and pending requests of a single feasible reduction.
#[derive(Clone, Debug)]
struct ReductionBranch<T, S> {
    queue: SymbolicQueue<T>,
    state: S,
}

/// Branch-local effects of one physical event group.
///
/// Model decisions may
/// refine the incoming timing guard before applying any state changes.
/// Every effect retains the complete joint domain, including the guard
/// selected by the event queue.
#[derive(Debug)]
pub struct GuardedReduction<T, S> {
    branches: Vec<(TimingGuard, ReductionBranch<T, S>)>,
}

impl<T: Clone, S: Clone> GuardedReduction<T, S> {
    /// Apply an operation to every currently feasible branch.
    ///
    /// # Errors
    /// The operation fails or the shared work budget is exhausted.
    pub fn apply(
        &mut self,
        budget: &mut usize,
        mut operation: impl FnMut(
            &TimingGuard,
            &mut SymbolicQueue<T>,
            &mut S,
            &mut usize,
        ) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for (guard, branch) in &mut self.branches {
            charge(budget, 1)?;
            operation(guard, &mut branch.queue, &mut branch.state, budget)?;
        }
        Ok(())
    }

    /// Inspect branch-local state after the preceding reduction effects.
    pub fn states(&self) -> impl Iterator<Item = &S> {
        self.branches.iter().map(|(_, branch)| &branch.state)
    }

    /// Split each current branch by a state-dependent conjunction and
    /// apply the corresponding effects only in feasible realizations.
    /// Unlike checking a marginal interval, this keeps decisions and
    /// subsequent state/queue effects in the same delay-origin domain.
    /// A branch with no applicable predicate is preserved unchanged.
    ///
    /// # Errors
    /// Invalid predicate, infeasible work budget, or effect failure.
    pub fn split(
        &mut self,
        budget: &mut usize,
        mut predicate: impl FnMut(&S) -> SpiceResult<Option<TimingGuard>>,
        mut operation: impl FnMut(
            &TimingGuard,
            bool,
            &mut SymbolicQueue<T>,
            &mut S,
            &mut usize,
        ) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let mut next = Vec::new();
        for (guard, branch) in &self.branches {
            let Some(predicate) = predicate(&branch.state)? else {
                next.push((guard.clone(), branch.clone()));
                continue;
            };
            for (guard, selected) in guard.clone().split(&predicate, budget)? {
                charge(budget, 1)?;
                let mut branch = branch.clone();
                operation(
                    &guard,
                    selected,
                    &mut branch.queue,
                    &mut branch.state,
                    budget,
                )?;
                next.push((guard, branch));
            }
        }
        self.branches = next;
        Ok(())
    }
}

/// Incremental symbolic execution at representable observation times.
///
/// A frontier is a complete partition of state and pending events under
/// shared timing guards, not independent distributions of each net.
/// Clone a frontier for a speculative transient step; a failed advance
/// does not publish partially evaluated branches.
#[derive(Clone, Debug)]
pub struct GuardedFrontier<T, S> {
    time: Real,
    branches: Guarded<FrontierBranch<T, S>>,
}

impl<T: Clone, S: Clone> GuardedFrontier<T, S> {
    /// Start with an unconditional state and an empty pending queue.
    #[must_use = "the frontier owns transactional symbolic state"]
    pub fn new(state: S) -> Self {
        Self {
            time: 0.,
            branches: Guarded::unconditional(FrontierBranch {
                queue: SymbolicQueue::default(),
                state,
                cursor: None,
            }),
        }
    }

    /// The last accepted observation time.
    #[must_use = "the observation is the scheduling lower bound"]
    pub const fn time(&self) -> Real {
        self.time
    }

    pub(crate) fn next_lower_bound(&self) -> Option<Real> {
        self.branches
            .branches()
            .flat_map(|(_, branch)| &branch.queue.events)
            .map(|event| event.time.bounds().minimum())
            .min_by(Real::total_cmp)
            .map(|time| time.max(self.time))
    }

    pub(crate) fn any_pending(&self, matches: impl Fn(&T) -> bool) -> bool {
        self.branches.branches().any(|(_, branch)| {
            branch
                .queue
                .events
                .iter()
                .any(|event| matches(&event.payload))
        })
    }

    pub(in crate::analysis::digital) fn is_quiet(&self) -> bool {
        self.branches
            .branches()
            .all(|(_, branch)| branch.queue.is_empty())
    }

    /// A complete partition with uniform future state no longer needs
    /// its past timing guards. This is a semantic reduction, not a
    /// projection of different states into one uncertain logic value.
    /// The caller compares all live state, excluding delivery bookkeeping
    /// which can be reset only when the queue is empty.
    pub(in crate::analysis::digital) fn collapse_quiet(
        &mut self,
        equivalent: impl Fn(&S, &S) -> SpiceResult<bool>,
        reset: impl FnOnce(&mut S) -> SpiceResult<()>,
    ) -> SpiceResult<bool> {
        let mut branches = self.branches.branches();
        if self.branches.branches().nth(1).is_none() {
            return Ok(false);
        }
        let Some((_, first)) = branches.next() else {
            return Err(SpiceError::circuit("empty guarded frontier"));
        };
        let settled = |branch: &FrontierBranch<T, S>| {
            branch.queue.is_empty()
                && branch
                    .cursor
                    .as_ref()
                    .is_none_or(|(time, _)| time.bounds().maximum() < self.time)
        };
        if !settled(first) {
            return Ok(false);
        }
        for (_, branch) in branches {
            if !settled(branch) || !equivalent(&first.state, &branch.state)? {
                return Ok(false);
            }
        }
        let mut state = first.state.clone();
        reset(&mut state)?;
        self.branches = Guarded::unconditional(FrontierBranch {
            queue: SymbolicQueue::default(),
            state,
            cursor: None,
        });
        Ok(true)
    }

    /// Read the feasible guarded states at the accepted observation.
    pub fn states(&self) -> impl Iterator<Item = (&TimingGuard, &S)> {
        self.branches
            .branches()
            .map(|(guard, branch)| (guard, &branch.state))
    }

    /// Project the settled branch state without losing its joint guard.
    ///
    /// # Errors
    /// The observation transform fails.
    pub fn map_states<U>(
        &self,
        mut transform: impl FnMut(&S) -> SpiceResult<U>,
    ) -> SpiceResult<Guarded<U>> {
        self.branches.try_map(|branch| transform(&branch.state))
    }

    /// Update branch-local observation bookkeeping without changing
    /// the feasible partition or pending events.
    ///
    /// # Errors
    /// State transformation failure; the frontier is unchanged.
    pub fn edit_states(
        &mut self,
        mut edit: impl FnMut(&mut S) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        self.branches = self.branches.try_map(|branch| {
            let mut next = branch.clone();
            edit(&mut next.state)?;
            Ok(next)
        })?;
        Ok(())
    }

    /// Cancel an identified external request only if it remains pending
    /// in every feasible branch. A partially delivered request cannot be
    /// retroactively cancelled in just the branches where it is still due.
    /// Returns false without changing the frontier in that case.
    ///
    /// # Errors
    /// Failure to construct the transactional branch partition.
    pub fn cancel_pending(&mut self, matches: impl Fn(&T) -> bool) -> SpiceResult<bool> {
        let mut all_pending = true;
        let next = self.branches.try_map(|branch| {
            let mut branch = branch.clone();
            let before = branch.queue.events.len();
            branch.queue.cancel(&matches);
            all_pending &= before != branch.queue.events.len();
            Ok(branch)
        })?;
        if all_pending {
            self.branches = next;
        }
        Ok(all_pending)
    }

    /// Announce an external event. A request at the current observation
    /// follows any already settled equal-time group; a future request
    /// starts at delta zero. The same payload and timing expression are
    /// shared by every branch.
    ///
    /// # Errors
    /// A feasible request precedes the accepted observation, sequence
    /// space is exhausted, or the exact work budget is exceeded.
    pub fn announce(
        &mut self,
        time: &TimingWindow,
        payload: T,
        mut budget: usize,
    ) -> SpiceResult<()> {
        let observation = TimingWindow::exact(self.time)?;
        let mut branches = Vec::new();
        for (guard, branch) in self.branches.branches() {
            charge(&mut budget, 1)?;
            let invalid = guard.clone().and(TimingGuard::compare(
                time.clone(),
                observation.clone(),
                TimingRelation::Before,
            ));
            if invalid.status_with_budget(&mut budget)? != GuardStatus::Impossible {
                return Err(SpiceError::circuit(
                    "symbolic announcement precedes observation",
                ));
            }
            let mut branch = branch.clone();
            let delta =
                branch
                    .cursor
                    .as_ref()
                    .map_or(EventDelta::Fixed(0), |(cause, parent_delta)| {
                        EventDelta::Propagated {
                            cause: cause.clone(),
                            parent_delta: *parent_delta,
                        }
                    });
            branch.queue.post(time.clone(), delta, payload.clone())?;
            branches.push((guard.clone(), branch));
        }
        self.branches = Guarded::from_partitioned(branches)?;
        Ok(())
    }

    /// Settle all events up to and including the observation, preserving
    /// events strictly later than it. The reducer must keep all mutable
    /// simulation state in its branch payload and queue.
    ///
    /// # Errors
    /// Backward/invalid observation, noncausal reducer, exhausted work
    /// or delta-cycle limit, or reducer failure. State and observation
    /// time remain unchanged on failure.
    pub fn advance_to(
        &mut self,
        time: Real,
        mut budget: usize,
        delta_limit: usize,
        mut evaluate: impl FnMut(
            &TimingWindow,
            usize,
            &[Scheduled<T>],
            &mut GuardedReduction<T, S>,
            &mut usize,
        ) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        if time < self.time {
            return Err(SpiceError::circuit("symbolic time cannot run backwards"));
        }
        let horizon = TimingWindow::exact(time)?;
        let pending = self
            .branches
            .branches()
            .map(|(guard, branch)| (guard.clone(), branch.clone()))
            .collect();
        let finished = run(
            pending,
            Some(&horizon),
            delta_limit,
            &mut budget,
            &mut evaluate,
        )?;
        self.branches = Guarded::from_partitioned(finished)?;
        self.time = time;
        Ok(())
    }
}

fn run<T: Clone, S: Clone>(
    mut pending: Vec<(TimingGuard, FrontierBranch<T, S>)>,
    horizon: Option<&TimingWindow>,
    delta_limit: usize,
    budget: &mut usize,
    evaluate: &mut impl FnMut(
        &TimingWindow,
        usize,
        &[Scheduled<T>],
        &mut GuardedReduction<T, S>,
        &mut usize,
    ) -> SpiceResult<()>,
) -> SpiceResult<Vec<(TimingGuard, FrontierBranch<T, S>)>> {
    let mut finished = Vec::new();
    while let Some((guard, branch)) = pending.pop() {
        charge(budget, 1)?;
        if branch.queue.is_empty() {
            finished.push((guard, branch));
            continue;
        }
        if let Some(horizon) = horizon
            && let Some(quiet) = branch.queue.quiet_guard(&guard, horizon, budget)?
        {
            finished.push((quiet, branch.clone()));
        }
        for (guard, group) in branch.queue.split_ready(&guard, horizon, budget)? {
            if group.delta >= delta_limit {
                return Err(SpiceError::circuit("symbolic delta-cycle limit exceeded"));
            }
            if let Some((prior, delta)) = &branch.cursor {
                let invalid = guard.clone().and(TimingGuard::compare(
                    group.time.clone(),
                    prior.clone(),
                    if group.delta <= *delta {
                        TimingRelation::NoLater
                    } else {
                        TimingRelation::Before
                    },
                ));
                if invalid.status_with_budget(budget)? != GuardStatus::Impossible {
                    return Err(SpiceError::circuit("symbolic event group is noncausal"));
                }
            }
            let mut reduction = GuardedReduction {
                branches: vec![(
                    guard,
                    ReductionBranch {
                        state: branch.state.clone(),
                        queue: group.remaining,
                    },
                )],
            };
            evaluate(
                &group.time,
                group.delta,
                &group.events,
                &mut reduction,
                budget,
            )?;
            pending.extend(reduction.branches.into_iter().map(|(guard, result)| {
                (
                    guard,
                    FrontierBranch {
                        queue: result.queue,
                        state: result.state,
                        cursor: Some((group.time.clone(), group.delta)),
                    },
                )
            }));
        }
    }
    Ok(finished)
}

/// Process the queue to completion with a transactional state reducer.
/// A reducer may post new symbolic events or cancel pending events.
/// Each branch receives its own state and queue; the exact shared guard
/// accompanies it through every subsequent event group.
pub(super) fn execute<T: Clone, S: Clone>(
    condition: TimingGuard,
    queue: SymbolicQueue<T>,
    initial: S,
    budget: &mut usize,
    mut evaluate: impl FnMut(
        &TimingWindow,
        usize,
        &[Scheduled<T>],
        &mut GuardedReduction<T, S>,
        &mut usize,
    ) -> SpiceResult<()>,
) -> SpiceResult<Vec<(TimingGuard, S)>> {
    Ok(run(
        vec![(
            condition,
            FrontierBranch {
                queue,
                state: initial,
                cursor: None,
            },
        )],
        None,
        usize::MAX,
        budget,
        &mut evaluate,
    )?
    .into_iter()
    .map(|(guard, branch)| (guard, branch.state))
    .collect())
}

#[cfg(test)]
mod tests {
    use super::super::{DelayWindow, Origin};
    use super::*;
    use std::collections::BTreeMap;

    #[test]
    fn exact_next_groups_preserve_equal_time_delta_order() -> SpiceResult<()> {
        let u = Origin::shared(0);
        let a = TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, u)?;
        let b = TimingWindow::exact(2.)?;
        let mut q = SymbolicQueue::default();
        q.post(a, EventDelta::Fixed(0), 'a')?;
        q.post(b.clone(), EventDelta::Fixed(0), 'b')?;
        q.post(b, EventDelta::Fixed(1), 'c')?;
        let result = Guarded::from_partitioned(execute(
            TimingGuard::default(),
            q,
            Vec::<Vec<char>>::new(),
            &mut 1_000_000,
            |_, _, events, reduction, budget| {
                reduction.apply(budget, |_, _, state, _| {
                    state.push(events.iter().map(|event| event.payload).collect());
                    Ok(())
                })
            },
        )?)?;
        for (value, expected) in [
            (0., vec![vec!['a'], vec!['b'], vec!['c']]),
            (0.5, vec![vec!['a', 'b'], vec!['c']]),
            (1., vec![vec!['b'], vec!['c'], vec!['a']]),
        ] {
            assert_eq!(
                result.realize(&BTreeMap::from([(u, value)]), 100_000)?,
                &expected
            );
        }
        Ok(())
    }

    #[test]
    fn cancellation_occurs_only_in_the_branch_where_input_precedes_deadline() -> SpiceResult<()> {
        #[derive(Clone, Copy, Debug, Eq, PartialEq)]
        enum Event {
            Input,
            Deadline,
        }
        let u = Origin::shared(0);
        let input = TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, u)?;
        let deadline = TimingWindow::exact(2.)?;
        let mut q = SymbolicQueue::default();
        q.post(deadline, EventDelta::Fixed(0), Event::Deadline)?;
        q.post(input, EventDelta::Fixed(1), Event::Input)?;
        let result = Guarded::from_partitioned(execute(
            TimingGuard::default(),
            q,
            false,
            &mut 1_000_000,
            |_, _, events, reduction, budget| {
                reduction.apply(budget, |_, queue, state, _| {
                    for event in events {
                        match event.payload {
                            Event::Deadline => *state = true,
                            Event::Input => queue.cancel(|event| *event == Event::Deadline),
                        }
                    }
                    Ok(())
                })
            },
        )?)?;
        for (fraction, expected) in [(0., false), (0.5, true), (1., true)] {
            assert_eq!(
                *result.realize(&BTreeMap::<Origin, Real>::from([(u, fraction)]), 100_000)?,
                expected
            );
        }
        Ok(())
    }
    #[test]
    fn zero_delay_realization_uses_causal_delta_positive_delay_uses_zero() -> SpiceResult<()> {
        let u = Origin::shared(0);
        let cause = TimingWindow::exact(10.)?;
        let arrival = cause.after(DelayWindow::new(0., 2.)?, u)?;
        let mut q = SymbolicQueue::default();
        q.post(cause.clone(), EventDelta::Fixed(2), 'a')?;
        q.post(
            arrival,
            EventDelta::Propagated {
                cause,
                parent_delta: 2,
            },
            'b',
        )?;
        q.post(TimingWindow::exact(12.)?, EventDelta::Fixed(0), 'c')?;
        let result = Guarded::from_partitioned(execute(
            TimingGuard::default(),
            q,
            Vec::new(),
            &mut 1_000_000,
            |_, delta, events, reduction, budget| {
                reduction.apply(budget, |_, _, state, _| {
                    state.push((
                        delta,
                        events.iter().map(|event| event.payload).collect::<Vec<_>>(),
                    ));
                    Ok(())
                })
            },
        )?)?;
        assert_eq!(
            result.realize(&BTreeMap::from([(u, 0.)]), 100_000)?,
            &[(2, vec!['a']), (3, vec!['b']), (0, vec!['c'])]
        );
        assert_eq!(
            result.realize(&BTreeMap::from([(u, 1.)]), 100_000)?,
            &[(2, vec!['a']), (0, vec!['b', 'c'])]
        );
        Ok(())
    }
    #[test]
    fn propagated_delta_rejects_feasible_noncausal_arrival() -> SpiceResult<()> {
        let cause = TimingWindow::exact(2.)?;
        let arrival =
            TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, Origin::shared(0))?;
        let mut queue = SymbolicQueue::default();
        queue.post(
            arrival,
            EventDelta::Propagated {
                cause,
                parent_delta: 0,
            },
            (),
        )?;
        let error = queue
            .split_next(&TimingGuard::default(), &mut 1_000_000)
            .expect_err("a feasible noncausal branch must not silently disappear");
        assert!(error.to_string().contains("precedes its cause"));
        Ok(())
    }

    #[test]
    fn positive_delay_does_not_increment_parent_delta() -> SpiceResult<()> {
        let mut queue = SymbolicQueue::default();
        queue.post(
            TimingWindow::exact(2.)?,
            EventDelta::Propagated {
                cause: TimingWindow::exact(1.)?,
                parent_delta: usize::MAX,
            },
            (),
        )?;
        let groups = queue.split_next(&TimingGuard::default(), &mut 100_000)?;
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].1.delta, 0);
        Ok(())
    }
    #[test]
    fn frontier_preserves_pending_events_across_observations_and_late_announcements()
    -> SpiceResult<()> {
        let u = Origin::shared(0);
        let mut frontier = GuardedFrontier::new(Vec::<(char, usize)>::new());
        frontier.announce(
            &TimingWindow::exact(1.)?.after(DelayWindow::new(0., 2.)?, u)?,
            'a',
            100_000,
        )?;
        let reduce = |_: &TimingWindow,
                      delta: usize,
                      events: &[Scheduled<char>],
                      reduction: &mut GuardedReduction<char, Vec<(char, usize)>>,
                      budget: &mut usize| {
            reduction.apply(budget, |_, _, state, _| {
                state.extend(events.iter().map(|event| (event.payload, delta)));
                Ok(())
            })
        };
        frontier.advance_to(2., 1_000_000, 32, reduce)?;
        assert_eq!(frontier.time(), 2.);
        let at_two = frontier.map_states(|state| Ok(state.clone()))?;
        for (value, expected) in [(0., vec![('a', 0)]), (0.5, vec![('a', 0)]), (1., vec![])] {
            assert_eq!(
                at_two.realize(&BTreeMap::from([(u, value)]), 100_000)?,
                &expected
            );
        }
        // A newly announced external event at a settled observation
        // belongs to the next delta only where a prior group occurred
        // at that exact observation, rather than at an earlier time.
        frontier.announce(&TimingWindow::exact(2.)?, 'b', 100_000)?;
        frontier.advance_to(4., 1_000_000, 32, reduce)?;
        let finished = frontier.map_states(|state| Ok(state.clone()))?;
        for (value, expected) in [
            (0., vec![('a', 0), ('b', 0)]),
            (0.5, vec![('a', 0), ('b', 1)]),
            (1., vec![('b', 0), ('a', 0)]),
        ] {
            assert_eq!(
                finished.realize(&BTreeMap::from([(u, value)]), 100_000)?,
                &expected
            );
        }
        Ok(())
    }

    #[test]
    fn frontier_rejects_noncausal_reducer_and_rolls_back() -> SpiceResult<()> {
        let mut frontier = GuardedFrontier::new(0);
        frontier.announce(&TimingWindow::exact(1.)?, (), 100_000)?;
        let error = frontier
            .advance_to(2., 100_000, 32, |time, _, _, reduction, budget| {
                reduction.apply(budget, |_, queue, state, _| {
                    *state += 1;
                    queue.post(time.clone(), EventDelta::Fixed(0), ())?;
                    Ok(())
                })
            })
            .expect_err("a reducer may not repeat an already settled group");
        assert!(error.to_string().contains("noncausal"));
        assert_eq!(frontier.time(), 0.);
        assert!(frontier.states().all(|(_, state)| *state == 0));
        frontier.advance_to(2., 100_000, 32, |_, _, _, reduction, budget| {
            reduction.apply(budget, |_, _, state, _| {
                *state += 1;
                Ok(())
            })
        })?;
        assert!(frontier.states().all(|(_, state)| *state == 1));
        assert!(
            frontier
                .announce(&TimingWindow::exact(1.)?, (), 100_000)
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn quiet_horizon_does_not_partition_future_delta_uncertainty() -> SpiceResult<()> {
        let mut frontier = GuardedFrontier::new(());
        frontier.announce(&TimingWindow::exact(1.)?, (), 100_000)?;
        let u = Origin::shared(0);
        frontier.advance_to(1., 100_000, 32, |time, delta, _, reduction, budget| {
            reduction.apply(budget, |_, queue, (), _| {
                let future = time.after(DelayWindow::new(10., 11.)?, u)?;
                queue.post(
                    future,
                    EventDelta::Propagated {
                        cause: TimingWindow::exact(11.)?,
                        parent_delta: delta,
                    },
                    (),
                )?;
                Ok(())
            })
        })?;
        frontier.advance_to(5., 100_000, 32, |_, _, _, _, _| {
            Err(SpiceError::circuit("future event must not execute"))
        })?;
        assert_eq!(frontier.states().count(), 1);
        Ok(())
    }

    #[test]
    fn model_predicates_refine_queue_and_state_in_the_same_domain() -> SpiceResult<()> {
        let u = Origin::shared(0);
        let arrival = TimingWindow::exact(1.)?.after(DelayWindow::new(0., 2.)?, u)?;
        let clock = TimingWindow::exact(3.)?;
        let mut frontier = GuardedFrontier::new(Vec::<char>::new());
        frontier.announce(&arrival, 'd', 100_000)?;
        frontier.announce(&clock, 'c', 100_000)?;
        let reduce = |time: &TimingWindow,
                      delta: usize,
                      events: &[Scheduled<char>],
                      reduction: &mut GuardedReduction<char, Vec<char>>,
                      budget: &mut usize| {
            reduction.apply(budget, |_, _, state, _| {
                state.extend(events.iter().map(|event| event.payload));
                Ok(())
            })?;
            if events.iter().any(|e| e.payload == 'c') {
                reduction.split(
                    budget,
                    |_| {
                        TimingGuard::separation(
                            clock.clone(),
                            arrival.clone(),
                            TimingRelation::Before,
                            1.,
                        )
                        .map(Some)
                    },
                    |_, violation, queue, state, _| {
                        if violation {
                            state.push('x');
                            queue.post(
                                time.after(DelayWindow::new(1., 1.)?, Origin::independent()?)?,
                                EventDelta::Propagated {
                                    cause: time.clone(),
                                    parent_delta: delta,
                                },
                                'p',
                            )?;
                        }
                        Ok(())
                    },
                )?;
                // This comparison is already implied by the queue's guard.
                // Effects in the impossible branch must not run.
                reduction.split(
                    budget,
                    |_| {
                        Ok(Some(TimingGuard::compare(
                            arrival.clone(),
                            clock.clone(),
                            TimingRelation::NoLater,
                        )))
                    },
                    |_, valid, _, _, _| {
                        if !valid {
                            return Err(SpiceError::circuit("infeasible model effect"));
                        }
                        Ok(())
                    },
                )?;
            }
            Ok(())
        };
        frontier.advance_to(3., 1_000_000, 32, reduce)?;
        let before = frontier.clone();
        let err = frontier.advance_to(4., 1_000_000, 32, |_, _, _, reduction, budget| {
            reduction.apply(budget, |_, _, state, _| {
                state.push('!');
                Err(SpiceError::circuit("branch-local failure"))
            })
        });
        assert!(err.is_err());
        assert_eq!(frontier.time(), before.time());
        frontier.advance_to(4., 1_000_000, 32, reduce)?;
        let final_state = Guarded::from_partitioned(
            frontier
                .states()
                .map(|(g, s)| (g.clone(), s.clone()))
                .collect(),
        )?;
        for (fraction, expected) in [
            (0., vec!['d', 'c']),
            (0.5, vec!['d', 'c']),
            (0.75, vec!['d', 'c', 'x', 'p']),
            (1., vec!['d', 'c', 'x', 'p']),
        ] {
            assert_eq!(
                final_state.realize(&BTreeMap::from([(u, fraction)]), 100_000)?,
                &expected
            );
        }
        Ok(())
    }

    #[test]
    fn proven_first_handles_many_correlated_events_without_order_enumeration() -> SpiceResult<()> {
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(1., 100.)?, Origin::shared(0))?;
        let mut queue = SymbolicQueue::default();
        for index in (0..32_u32).rev() {
            let offset = f64::from(index);
            queue.post(
                root.after(DelayWindow::new(offset, offset)?, Origin::shared(1))?,
                EventDelta::Fixed(0),
                index,
            )?;
        }
        let result = queue.settle(
            Vec::new(),
            &mut 100_000,
            |_, _, events, reduction, budget| {
                reduction.apply(budget, |_, _, state, _| {
                    state.extend(events.iter().map(|event| event.payload));
                    Ok(())
                })
            },
        )?;
        let expected = (0..32_u32).collect::<Vec<_>>();
        assert_eq!(result.branches().count(), 1);
        assert!(result.branches().all(|(_, state)| *state == expected));
        Ok(())
    }

    #[test]
    fn cancellation_of_external_request_is_atomic_across_realizations() -> SpiceResult<()> {
        let origin = Origin::shared(0);
        let mut frontier = GuardedFrontier::new(Vec::<char>::new());
        frontier.announce(
            &TimingWindow::exact(1.)?.after(DelayWindow::new(0., 2.)?, origin)?,
            'a',
            100_000,
        )?;
        frontier.announce(&TimingWindow::exact(4.)?, 'b', 100_000)?;
        let reduce = |_: &TimingWindow,
                      _: usize,
                      events: &[Scheduled<char>],
                      reduction: &mut GuardedReduction<char, Vec<char>>,
                      budget: &mut usize| {
            reduction.apply(budget, |_, _, state, _| {
                state.extend(events.iter().map(|event| event.payload));
                Ok(())
            })
        };
        frontier.advance_to(2., 100_000, 32, reduce)?;
        assert!(!frontier.cancel_pending(|&event| event == 'a')?);
        assert!(frontier.cancel_pending(|&event| event == 'b')?);
        frontier.advance_to(4., 100_000, 32, reduce)?;
        assert!(
            frontier
                .map_states(|state| Ok(state.clone()))?
                .branches()
                .all(|(_, state)| state == &['a'])
        );
        Ok(())
    }
}
