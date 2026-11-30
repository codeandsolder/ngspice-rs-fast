//! Conditional logical traces. Evaluate the same native state-transition
//! kernel under each guarded physical ordering. Delay origins are added
//! only after choosing or publishing a trace, so comparing alternatives
//! cannot accidentally assign independent uncertainty to the same event.

use super::Drive;
use super::causal_history::{COMPARISON_BUDGET, InputEdge};
use super::sequential_timing::{TimingCheck, TimingContract, TimingState, ViolationPolicy};
use super::source_logic::{Causes, LogicKernel, LogicMemory};
use crate::analysis::digital::timing::{
    EventDelta, Guarded, GuardedReduction, Scheduled, SymbolicQueue, TimingGuard, TimingRelation,
    TimingWindow,
};
use crate::primitives::{SpiceError, SpiceResult};

#[derive(Clone, Debug)]
pub(super) struct PortEvent {
    pub(super) port: usize,
    pub(super) edge: InputEdge,
}

#[derive(Clone, Debug)]
pub(super) struct LogicalTransition {
    pub(super) cause: TimingWindow,
    pub(super) causes: Causes,
    pub(super) before: Drive,
    pub(super) after: Drive,
}

impl LogicalTransition {
    pub(super) fn equivalent(&self, other: &Self) -> SpiceResult<bool> {
        if self.before != other.before || self.after != other.after || self.causes != other.causes {
            return Ok(false);
        }
        let b = self.cause.relative_to(&other.cause, COMPARISON_BUDGET)?;
        Ok(b.is_exact() && b.minimum() == 0.)
    }
}

#[derive(Clone, Debug)]
pub(super) struct LogicTrace {
    pub(super) memory: LogicMemory,
    pub(super) inputs: Vec<Drive>,
    pub(super) transitions: Vec<LogicalTransition>,
    violations: Vec<SymbolicViolation>,
    timing: Option<TimingState<TimingWindow>>,
}

impl LogicTrace {
    fn equivalent(&self, other: &Self) -> SpiceResult<bool> {
        if self.memory != other.memory
            || self.inputs != other.inputs
            || self.transitions.len() != other.transitions.len()
            || self.violations.len() != other.violations.len()
        {
            return Ok(false);
        }
        for (lhs, rhs) in self.transitions.iter().zip(&other.transitions) {
            if !lhs.equivalent(rhs)? {
                return Ok(false);
            }
        }
        match (&self.timing, &other.timing) {
            (Some(lhs), Some(rhs)) if !lhs.equivalent_by(rhs, same_time)? => return Ok(false),
            (Some(_), None) | (None, Some(_)) => return Ok(false),
            _ => {}
        }
        for (lhs, rhs) in self.violations.iter().zip(&other.violations) {
            if !lhs.equivalent(rhs)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

#[derive(Clone, Debug)]
struct SymbolicViolation {
    time: TimingWindow,
    check: TimingCheck<TimingWindow>,
}

fn same_time(a: &TimingWindow, b: &TimingWindow) -> SpiceResult<bool> {
    let relative = a.relative_to(b, COMPARISON_BUDGET)?;
    Ok(relative.is_exact() && relative.minimum() == 0.)
}

impl SymbolicViolation {
    fn equivalent(&self, other: &Self) -> SpiceResult<bool> {
        Ok(self.check.kind == other.check.kind
            && self.check.input == other.check.input
            && self.check.minimum.partial_cmp(&other.check.minimum)
                == Some(core::cmp::Ordering::Equal)
            && self.check.poisons == other.check.poisons
            && same_time(&self.time, &other.time)?
            && same_time(&self.check.previous, &other.check.previous)?)
    }
}

/// Branch-local native logic execution. Input deliveries use posting
/// identity for transport supersession, and physical delta groups are
/// reduced atomically. Timing violations may further refine the branch
/// even after event ordering has been fully determined.
#[derive(Clone, Debug)]
struct LogicExecution {
    trace: LogicTrace,
    delivered: Vec<Option<u64>>,
    checks: Vec<TimingCheck<TimingWindow>>,
    changed: bool,
    poisoned: bool,
}

impl LogicExecution {
    fn new(kernel: &LogicKernel, initial: &LogicMemory, inputs: &[Drive]) -> SpiceResult<Self> {
        let timing = kernel
            .timing
            .as_ref()
            .filter(|timing| !timing.is_unconstrained())
            .map(|timing| {
                let mut state = timing.initial_state();
                timing.checks(true, &TimingWindow::exact(0.)?, inputs, &mut state)?;
                Ok::<_, SpiceError>(state)
            })
            .transpose()?;
        Ok(Self {
            trace: LogicTrace {
                memory: initial.clone(),
                inputs: inputs.to_vec(),
                transitions: Vec::new(),
                violations: Vec::new(),
                timing,
            },
            delivered: vec![None; inputs.len()],
            checks: Vec::new(),
            changed: false,
            poisoned: false,
        })
    }

    fn deliver(
        &mut self,
        kernel: &LogicKernel,
        time: &TimingWindow,
        events: &[Scheduled<PortEvent>],
    ) -> SpiceResult<()> {
        self.changed = false;
        self.poisoned = false;
        self.checks.clear();
        for event in events {
            let port = event.payload.port;
            let prior = &mut self.delivered[port];
            if prior.is_some_and(|sequence| sequence > event.sequence) {
                continue;
            }
            *prior = Some(event.sequence);
            let input = &mut self.trace.inputs[port];
            self.changed |= *input != event.payload.edge.to;
            *input = event.payload.edge.to;
        }
        if self.changed
            && let (Some(timing), Some(state)) = (&kernel.timing, &mut self.trace.timing)
        {
            self.checks = timing.checks(false, time, &self.trace.inputs, state)?;
        }
        Ok(())
    }

    fn finish(&mut self, kernel: &LogicKernel, time: &TimingWindow) -> SpiceResult<()> {
        if self.changed {
            let before = self.trace.memory.requested;
            let (after, causes) = kernel.desired_from_qualified(
                &self.trace.inputs,
                &mut self.trace.memory,
                false,
                self.poisoned,
            )?;
            self.trace.memory.requested = after;
            if before != after {
                self.trace.transitions.push(LogicalTransition {
                    cause: time.clone(),
                    causes,
                    before,
                    after,
                });
            }
        }
        Ok(())
    }

    fn apply_checks(
        reduction: &mut GuardedReduction<PortEvent, Self>,
        time: &TimingWindow,
        timing: &TimingContract,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        let count = reduction
            .states()
            .map(|state| state.checks.len())
            .max()
            .unwrap_or(0);
        for index in 0..count {
            reduction.split(
                budget,
                |state| {
                    state
                        .checks
                        .get(index)
                        .map(|check| {
                            TimingGuard::separation(
                                time.clone(),
                                check.previous.clone(),
                                TimingRelation::Before,
                                check.minimum,
                            )
                        })
                        .transpose()
                },
                |_, violation, _, state, _| {
                    if violation {
                        let check = &state.checks[index];
                        state.poisoned |=
                            check.poisons && matches!(timing.policy, ViolationPolicy::Unknown);
                        state.trace.violations.push(SymbolicViolation {
                            time: time.clone(),
                            check: check.clone(),
                        });
                    }
                    Ok(())
                },
            )?;
        }
        Ok(())
    }

    fn group(
        kernel: &LogicKernel,
        time: &TimingWindow,
        events: &[Scheduled<PortEvent>],
        reduction: &mut GuardedReduction<PortEvent, Self>,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        reduction.apply(budget, |_, _, state, _| state.deliver(kernel, time, events))?;
        if let Some(timing) = &kernel.timing {
            Self::apply_checks(reduction, time, timing, budget)?;
        }
        reduction.apply(budget, |_, _, state, _| state.finish(kernel, time))
    }
}

/// The boundary-announcement adapter retains the already established
/// announcement group order at coincident physical times. Native queue
/// clients instead post their actual Fixed/Propagated delta semantics.
fn announcement_deltas(events: &[PortEvent]) -> Vec<usize> {
    let key = |index: usize| {
        let context = events[index].edge.announced;
        (context.time.to_bits(), context.delta)
    };
    let mut order: Vec<_> = (0..events.len()).collect();
    order.sort_unstable_by_key(|&index| key(index));
    let mut deltas = vec![0; events.len()];
    let mut rank = 0;
    let mut prior = None;
    for index in order {
        let next = key(index);
        if prior.is_some_and(|previous| previous != next) {
            rank += 1;
        }
        deltas[index] = rank;
        prior = Some(next);
    }
    deltas
}

pub(super) fn conditional_trace(
    kernel: &LogicKernel,
    initial: &LogicMemory,
    inputs: &[Drive],
    events: &[PortEvent],
) -> SpiceResult<Guarded<LogicTrace>> {
    let mut queue = SymbolicQueue::default();
    for (event, delta) in events.iter().zip(announcement_deltas(events)) {
        queue.post(
            event.edge.window.clone(),
            EventDelta::Fixed(delta),
            event.clone(),
        )?;
    }
    let initial = LogicExecution::new(kernel, initial, inputs)?;
    let mut budget = COMPARISON_BUDGET;
    queue
        .settle(
            initial,
            &mut budget,
            |time, _, events, reduction, budget| {
                LogicExecution::group(kernel, time, events, reduction, budget)
            },
        )?
        .try_map(|state| Ok(state.trace.clone()))
}

/// Largest settled announcement prefix that is guaranteed to precede
/// every remaining event (including same-time delta order). A continuous
/// chain of overlapping absolute envelopes can still be compacted when
/// common origins prove the physical order.
pub(super) fn settled_prefix(
    events: &[PortEvent],
    now: crate::primitives::Real,
) -> SpiceResult<usize> {
    let settled = events
        .iter()
        .take_while(|event| event.edge.window.bounds().maximum() <= now)
        .count();
    if settled == 0 || settled == events.len() {
        return Ok(settled);
    }
    let mut blocked_until = 0;
    let mut prefix = 0;
    for i in 0..settled {
        let earlier = &events[i].edge;
        for (j, event) in events.iter().enumerate().skip(i + 1) {
            let later = &event.edge;
            if earlier.window.bounds().maximum() < later.window.bounds().minimum() {
                continue;
            }
            let bounds = later.relative_to(earlier)?;
            let ordered_delta = (earlier.announced.time, earlier.announced.delta)
                < (later.announced.time, later.announced.delta);
            if bounds.minimum() < 0. || (bounds.minimum() == 0. && !ordered_delta) {
                blocked_until = blocked_until.max(j);
            }
        }
        if blocked_until <= i {
            prefix = i + 1;
        }
    }
    Ok(prefix)
}

/// Reduction is valid only when every guarded branch agrees on both the
/// complete output request sequence and the final native logical state.
/// An infeasible but not yet excluded guard can prevent reduction; it
/// can never make a differing feasible branch disappear.
pub(super) fn common_trace(conditional: &Guarded<LogicTrace>) -> SpiceResult<Option<LogicTrace>> {
    let mut branches = conditional.branches();
    let (_, first) = branches
        .next()
        .ok_or_else(|| SpiceError::circuit("empty conditional logic trace"))?;
    for (_, trace) in branches {
        if !first.equivalent(trace)? {
            return Ok(None);
        }
    }
    Ok(Some(first.clone()))
}

#[cfg(test)]
mod tests {
    use super::super::source_logic::{CausalPaths, DriveStrengths, Operation};
    use super::super::{DelayMode, Delays, EventContext, GateKind, Logic, Strength};
    use super::*;
    use crate::analysis::digital::timing::{DelayWindow, Origin};
    use crate::primitives::Real;
    use std::collections::BTreeMap;

    fn gate(kind: GateKind, inputs: usize) -> LogicKernel {
        LogicKernel {
            operation: Operation::Gate(kind),
            inputs,
            initial: Logic::Zero,
            delays: Delays::ZERO,
            causal: CausalPaths::default(),
            mode: DelayMode::Transport,
            pulse: None,
            strength: DriveStrengths::uniform(Strength::STRONG),
            invert: vec![false; inputs],
            timing: None,
        }
    }

    fn edge(
        port: usize,
        from: Logic,
        to: Logic,
        window: TimingWindow,
        announced: Real,
    ) -> PortEvent {
        PortEvent {
            port,
            edge: InputEdge {
                from: Drive::strong(from),
                to: Drive::strong(to),
                window,
                announced: EventContext {
                    time: announced,
                    delta: 0,
                    initial: false,
                },
            },
        }
    }

    #[test]
    fn guarded_and_pulse_is_optional_and_correlated() -> SpiceResult<()> {
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let u = Origin::shared(0);
        let v = Origin::shared(1);
        let a = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 20.)?, u)?;
        let b = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 20.)?, v)?;
        let trace = conditional_trace(
            &gate(GateKind::And, 2),
            &LogicMemory::new(low),
            &[low, high],
            &[
                edge(0, Logic::Zero, Logic::One, a, 10.),
                edge(1, Logic::One, Logic::Zero, b, 10.),
            ],
        )?;
        assert!(common_trace(&trace)?.is_none());
        for (x, y) in [(0., 1.), (1., 0.), (0.5, 0.5)] {
            let origins = BTreeMap::from([(u, x), (v, y)]);
            let selected = trace.realize(&origins, 100_000)?;
            let sequence: Vec<_> = selected
                .transitions
                .iter()
                .map(|event| event.after)
                .collect();
            assert_eq!(sequence, if x < y { vec![high, low] } else { vec![] });
            let mut matching = 0;
            for (guard, payload) in trace.branches() {
                if guard.holds(&origins, 100_000)? {
                    matching += 1;
                    assert!(payload.equivalent(selected)?);
                }
            }
            assert_eq!(matching, 1);
        }
        Ok(())
    }

    #[test]
    fn later_posted_event_suppresses_earlier_event_in_reversed_realization() -> SpiceResult<()> {
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let u = Origin::shared(0);
        let v = Origin::shared(1);
        let a = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 20.)?, u)?;
        let b = TimingWindow::exact(0.)?.after(DelayWindow::new(12., 22.)?, v)?;
        let trace = conditional_trace(
            &gate(GateKind::Buffer, 1),
            &LogicMemory::new(low),
            &[low],
            &[
                edge(0, Logic::Zero, Logic::One, a, 10.),
                edge(0, Logic::One, Logic::Zero, b, 12.),
            ],
        )?;
        let ordinary = trace.realize(&BTreeMap::from([(u, 0.), (v, 1.)]), 100_000)?;
        assert_eq!(
            ordinary
                .transitions
                .iter()
                .map(|t| t.after)
                .collect::<Vec<_>>(),
            [high, low]
        );
        let reversed = trace.realize(&BTreeMap::from([(u, 1.), (v, 0.)]), 100_000)?;
        assert!(reversed.transitions.is_empty());
        assert_eq!(reversed.memory.requested, low);
        Ok(())
    }
    #[test]
    fn correlated_settled_prefix_compacts_overlapping_absolute_windows() -> SpiceResult<()> {
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(10., 100.)?, Origin::shared(0))?;
        let mut events = Vec::new();
        for index in 0..10_u32 {
            let time = f64::from(index);
            let window = root.after(DelayWindow::new(time, time)?, Origin::shared(1))?;
            events.push(edge(0, Logic::Zero, Logic::One, window, 10. + time));
        }
        assert_eq!(settled_prefix(&events, 104.)?, 5);
        assert_eq!(settled_prefix(&events, 99.)?, 0);
        // No cut through a simultaneous group even if both endpoints
        // are at the accepted physical time.
        let exact = TimingWindow::exact(10.)?;
        let uncertain = exact.after(DelayWindow::new(0., 10.)?, Origin::shared(2))?;
        let same = [
            edge(0, Logic::Zero, Logic::One, exact, 10.),
            edge(1, Logic::Zero, Logic::One, uncertain, 10.),
        ];
        assert_eq!(settled_prefix(&same, 10.)?, 0);
        assert_eq!(settled_prefix(&same, 20.)?, 2);
        Ok(())
    }

    #[test]
    fn native_capture_poison_is_guarded_without_merging_clean_storage() -> SpiceResult<()> {
        use super::super::sequential_timing::TimingSpec;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let origin = Origin::shared(0);
        let data = TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?;
        let clock = TimingWindow::exact(4.)?;
        let mut kernel = gate(GateKind::Buffer, 2);
        kernel.operation = Operation::from_value(11., 2, None)?;
        let mut spec = TimingSpec::default();
        spec.set_vector("timing_setup", vec![2.])?;
        spec.set_policy(1.)?;
        kernel.timing = spec.bind(kernel.operation, 2)?;
        let mut memory = LogicMemory::new(low);
        memory.requested = kernel
            .desired_from_qualified(&[low, low], &mut memory, true, false)?
            .0;
        let trace = conditional_trace(
            &kernel,
            &memory,
            &[low, low],
            &[
                edge(0, Logic::Zero, Logic::One, data, 1.),
                edge(1, Logic::Zero, Logic::One, clock, 4.),
            ],
        )?;
        for (fraction, expected, violations) in [
            (0., high, 0),
            (0.5, high, 0),
            (1., Drive::strong(Logic::Unknown), 1),
        ] {
            let state = trace.realize(&BTreeMap::from([(origin, fraction)]), 100_000)?;
            assert_eq!(state.memory.requested, expected);
            assert_eq!(state.violations.len(), violations);
            if let Some(violation) = state.violations.first() {
                assert_eq!(violation.check.kind, "setup");
            }
        }
        assert!(common_trace(&trace)?.is_none());
        Ok(())
    }
}
