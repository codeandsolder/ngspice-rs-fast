//! Shared symbolic timing checks and the native logic binding used by
//! the event frontier. No branch receives a projected R/F/X timing phase.

use super::sequential_timing::{TimingCheck, TimingContract, TimingState, ViolationPolicy};
use super::source_logic::{
    CausalPaths, Causes, DriveStrengths, LogicKernel, LogicMemory, Operation,
};
use super::window_delays::WindowPaths;
use super::{
    CodeModel, DelayMode, Delays, Drive, EventContext, GateKind, GuardedLogic, GuardedLogicState,
    GuardedTimingViolation, Logic, ModelSchema, Output, Strength, WindowDelays,
};
use crate::analysis::digital::timing::{Origin, TimingGuard, TimingRelation, TimingWindow};
use crate::primitives::{SpiceError, SpiceResult};

#[derive(Clone, Debug)]
pub(super) struct SymbolicTiming {
    pub(super) history: Option<TimingState<TimingWindow>>,
    checks: Vec<TimingCheck<TimingWindow>>,
    pub(super) poisoned: bool,
}

impl SymbolicTiming {
    pub(super) fn new(timing: Option<&TimingContract>) -> Self {
        Self {
            history: timing
                .filter(|contract| !contract.is_unconstrained())
                .map(TimingContract::initial_state),
            checks: Vec::new(),
            poisoned: false,
        }
    }

    pub(super) fn prepare(
        &mut self,
        timing: Option<&TimingContract>,
        initial: bool,
        time: &TimingWindow,
        inputs: &[Drive],
    ) -> SpiceResult<()> {
        self.poisoned = false;
        self.checks.clear();
        if let (Some(timing), Some(history)) = (timing, &mut self.history) {
            self.checks = timing.checks(initial, time, inputs, history)?;
        }
        Ok(())
    }

    pub(super) const fn count(&self) -> usize {
        self.checks.len()
    }

    pub(super) fn predicate(
        &self,
        time: &TimingWindow,
        index: usize,
    ) -> SpiceResult<Option<TimingGuard>> {
        self.checks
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
    }

    pub(super) fn violation(
        &mut self,
        timing: &TimingContract,
        time: &TimingWindow,
        index: usize,
    ) -> SpiceResult<GuardedTimingViolation> {
        let check = self
            .checks
            .get(index)
            .ok_or_else(|| SpiceError::circuit("missing guarded timing check"))?;
        let policy = timing.policies.get(check.kind);
        self.poisoned |= check.poisons && matches!(policy, ViolationPolicy::Unknown);
        Ok(GuardedTimingViolation {
            kind: check.kind.label(),
            input: check.input,
            minimum: check.minimum,
            time: time.clone(),
            previous: check.previous.clone(),
            fatal: matches!(policy, ViolationPolicy::Error),
        })
    }
}

impl GuardedLogic {
    /// Construct a strongly driven gate with exact or bounded propagation.
    ///
    /// # Errors
    /// Invalid gate arity.
    pub fn gate(
        kind: GateKind,
        inputs: usize,
        delays: WindowDelays,
        mode: DelayMode,
    ) -> SpiceResult<Self> {
        if inputs == 0 || (matches!(kind, GateKind::Buffer | GateKind::Inverter) && inputs != 1) {
            return Err(SpiceError::circuit("invalid guarded gate arity"));
        }
        Ok(Self::from_gate(
            Operation::gate(kind),
            inputs,
            delays,
            mode,
            DriveStrengths::uniform(Strength::STRONG),
            vec![false; inputs],
        ))
    }

    pub(super) fn from_kernel(
        kernel: LogicKernel,
        primary: WindowDelays,
        paths: &WindowPaths,
    ) -> Self {
        let path = |bounded: Option<WindowDelays>, exact: Option<Delays>| {
            bounded
                .or_else(|| exact.map(WindowDelays::exact))
                .unwrap_or(primary)
        };
        let paths = [
            primary,
            path(paths.gate, kernel.causal.gate),
            path(paths.preset, kernel.causal.preset),
            path(paths.clear, kernel.causal.clear),
        ];
        Self { kernel, paths }
    }

    pub(super) fn from_gate(
        operation: Operation,
        inputs: usize,
        delays: WindowDelays,
        mode: DelayMode,
        strength: DriveStrengths,
        invert: Vec<bool>,
    ) -> Self {
        Self {
            kernel: LogicKernel {
                operation,
                inputs,
                initial: Logic::Unknown,
                delays: Delays::ZERO,
                causal: CausalPaths::default(),
                mode,
                pulse: None,
                strength,
                invert,
                timing: None,
            },
            paths: [delays; 4],
        }
    }

    pub(crate) fn initial_state(&self) -> GuardedLogicState {
        GuardedLogicState {
            memory: LogicMemory::new(self.kernel.strength.drive(self.kernel.initial)),
            timing: SymbolicTiming::new(self.kernel.timing.as_ref()),
            causes: Causes::default(),
            inputs: vec![Drive::default(); self.kernel.inputs],
        }
    }

    pub(crate) const fn mode(&self) -> DelayMode {
        self.kernel.mode
    }

    /// Prepare one physical group using actual branch-local resolved inputs.
    pub(crate) fn prepare(
        &self,
        state: &mut GuardedLogicState,
        initial: bool,
        time: &TimingWindow,
        inputs: &[Drive],
    ) -> SpiceResult<()> {
        if inputs.len() != self.kernel.inputs {
            return Err(SpiceError::circuit(
                "guarded logic input dimension mismatch",
            ));
        }
        let qualified = self.kernel.inverted_inputs(inputs);
        state.inputs.clear();
        state
            .inputs
            .extend_from_slice(qualified.as_deref().unwrap_or(inputs));
        if initial {
            state.memory = LogicMemory::new(self.kernel.strength.drive(self.kernel.initial));
        }
        state
            .timing
            .prepare(self.kernel.timing.as_ref(), initial, time, &state.inputs)
    }

    pub(crate) fn violation(
        &self,
        state: &mut GuardedLogicState,
        time: &TimingWindow,
        index: usize,
    ) -> SpiceResult<GuardedTimingViolation> {
        let timing = self
            .kernel
            .timing
            .as_ref()
            .ok_or_else(|| SpiceError::circuit("missing guarded timing contract"))?;
        state.timing.violation(timing, time, index)
    }

    pub(crate) fn pulse_minimum(&self) -> Option<crate::primitives::Real> {
        self.kernel.pulse.map(super::pulse::PulseFilter::minimum)
    }

    /// Resolve the actual logical request before any propagation-policy
    /// partition. Each branch retains its own logical memory and causes.
    pub(crate) fn resolve(&self, state: &mut GuardedLogicState, initial: bool) -> SpiceResult<()> {
        let (target, causes) = self.kernel.desired_from_qualified(
            &state.inputs,
            &mut state.memory,
            initial,
            state.timing.poisoned,
        )?;
        state.memory.requested = target;
        state.causes = causes;
        Ok(())
    }

    /// Select the physical delivery expression from the actual preceding
    /// drive chosen by the transport, inertial or pulse qualification law.
    pub(crate) fn arrival(
        &self,
        state: &GuardedLogicState,
        time: &TimingWindow,
        before: Drive,
        origin: impl FnMut(usize) -> SpiceResult<Origin>,
    ) -> SpiceResult<TimingWindow> {
        let target = state.target();
        if time.bounds().maximum() == 0. || target == before {
            Ok(time.clone())
        } else {
            self.propagate(time, state.causes, before, target, origin)
        }
    }

    fn propagate(
        &self,
        time: &TimingWindow,
        causes: Causes,
        before: Drive,
        after: Drive,
        mut origin: impl FnMut(usize) -> SpiceResult<Origin>,
    ) -> SpiceResult<TimingWindow> {
        let arrivals = causes
            .selected()
            .into_iter()
            .zip(self.paths)
            .enumerate()
            .filter(|(_, (active, _))| *active)
            .map(|(index, (_, path))| time.after(path.transition(before, after)?, origin(index)?))
            .collect::<SpiceResult<Vec<_>>>()?;
        TimingWindow::latest(arrivals)
    }
}

// A bounded binding is a native guarded law, never a scalar phase model.
impl CodeModel for GuardedLogic {
    type State = ();

    fn schema(&self) -> ModelSchema {
        ModelSchema::digital(self.kernel.inputs, 1)
    }

    fn initial_state(&self) -> Self::State {}

    fn guarded_logic(&self) -> Option<GuardedLogic> {
        Some(self.clone())
    }

    fn requires_guarded(&self) -> bool {
        true
    }

    fn evaluate(
        &self,
        _context: EventContext,
        _inputs: &[Drive],
        _state: &mut Self::State,
    ) -> SpiceResult<Vec<Output>> {
        Err(SpiceError::circuit(
            "guarded logical binding cannot execute in a scalar event domain",
        ))
    }
}

impl GuardedLogicState {
    pub(crate) const fn target(&self) -> Drive {
        self.memory.requested
    }

    pub(crate) fn equivalent(&self, other: &Self) -> SpiceResult<bool> {
        if self.memory != other.memory || self.inputs != other.inputs {
            return Ok(false);
        }
        match (&self.timing.history, &other.timing.history) {
            (None, None) => Ok(true),
            (Some(a), Some(b)) => a.equivalent_by(b, |a, b| {
                if a.same_expression(b) || (a.bounds().is_exact() && a.bounds() == b.bounds()) {
                    return Ok(true);
                }
                // A proof of equality is optional for compaction. Keep
                // distinct live state if a bounded comparison cannot
                // establish semantic identity.
                Ok(a.relative_to(b, 10_000)
                    .is_ok_and(|bounds| bounds.is_exact() && bounds.minimum() == 0.))
            }),
            _ => Ok(false),
        }
    }

    pub(crate) const fn check_count(&self) -> usize {
        self.timing.count()
    }

    pub(crate) fn predicate(
        &self,
        time: &TimingWindow,
        index: usize,
    ) -> SpiceResult<Option<TimingGuard>> {
        self.timing.predicate(time, index)
    }
}

#[cfg(test)]
mod tests {
    use super::super::sequential_timing::TimingSpec;
    use super::*;
    use crate::analysis::digital::timing::DelayWindow;
    use crate::analysis::digital::{Limits, Network, guarded::GuardedEngine};
    use crate::primitives::Real;
    use std::collections::BTreeMap;

    fn dff(timing: Option<(Real, Real)>) -> SpiceResult<GuardedLogic> {
        let operation = Operation::from_value(11., 2, None, None, None, None)?;
        let timing = timing
            .map(|(minimum, policy)| {
                let mut spec = TimingSpec::default();
                spec.set_vector("timing_setup", vec![minimum])?;
                spec.set_policies(vec![policy; 5])?;
                spec.bind(operation, 2)
            })
            .transpose()?
            .flatten();
        let kernel = LogicKernel {
            operation,
            inputs: 2,
            initial: Logic::Zero,
            delays: Delays::ZERO,
            causal: CausalPaths::default(),
            mode: DelayMode::Transport,
            pulse: None,
            strength: DriveStrengths::uniform(Strength::STRONG),
            invert: vec![false; 2],
            timing,
        };
        Ok(GuardedLogic::from_kernel(
            kernel,
            WindowDelays::exact(Delays::ZERO),
            &WindowPaths::default(),
        ))
    }

    #[test]
    fn divergent_capture_survives_accepted_observation_and_converges_on_next_clock()
    -> SpiceResult<()> {
        let mut network = Network::default();
        let data = network.add_net();
        let clock = network.add_net();
        let q = network.add_net();
        let d = network.add_source(data)?;
        let c = network.add_source(clock)?;
        network.add_model(dff(None)?, &[data, clock], &[q])?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let origin = Origin::shared(0);
        let mut trial = engine.trial();
        trial.schedule(d, 0., low)?;
        trial.schedule(c, 0., low)?;
        trial.schedule_window(
            d,
            &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
            high,
        )?;
        trial.schedule(c, 2., high)?;
        trial.advance_to(4.)?;
        trial.commit()?;
        for (fraction, expected) in [(0., high), (1., low)] {
            assert_eq!(
                *engine
                    .value(q)?
                    .realize(&BTreeMap::from([(origin, fraction)]), 100_000)?,
                expected
            );
        }
        let mut trial = engine.trial();
        trial.schedule(c, 5., low)?;
        trial.schedule(c, 6., high)?;
        trial.advance_to(6.)?;
        assert!(trial.value(q)?.branches().all(|(_, drive)| *drive == high));
        trial.commit()?;
        Ok(())
    }

    #[test]
    fn actual_network_guarded_setup_policy_and_fatal_rollback() -> SpiceResult<()> {
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let origin = Origin::shared(0);
        for policy in [0., 1., 2.] {
            let mut network = Network::default();
            let data = network.add_net();
            let clock = network.add_net();
            let q = network.add_net();
            let d = network.add_source(data)?;
            let c = network.add_source(clock)?;
            network.add_model(dff(Some((2., policy)))?, &[data, clock], &[q])?;
            let mut engine = GuardedEngine::new(network, Limits::default())?;
            let mut trial = engine.trial();
            trial.schedule(d, 0., low)?;
            trial.schedule(c, 0., low)?;
            trial.schedule_window(
                d,
                &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
                high,
            )?;
            trial.schedule(c, 4., high)?;
            trial.advance_to(4.)?;
            for fraction in [0., 0.5, 1.] {
                let origins = BTreeMap::from([(origin, fraction)]);
                let diagnostics = trial.diagnostics()?;
                let selected = diagnostics.realize(&origins, 100_000)?;
                assert_eq!(selected.len(), usize::from(fraction > 0.5));
                if let Some(violation) = selected.first() {
                    assert_eq!(violation.violation.kind, "setup");
                }
                let expected = if fraction > 0.5 && policy == 1. {
                    Drive::strong(Logic::Unknown)
                } else {
                    high
                };
                assert_eq!(*trial.value(q)?.realize(&origins, 100_000)?, expected);
            }
            if policy == 0. {
                assert!(trial.commit().is_err());
                assert_eq!(engine.time(), 0.);
                assert!(
                    engine
                        .diagnostics()?
                        .branches()
                        .all(|(_, ds)| ds.is_empty())
                );
            } else {
                trial.commit()?;
            }
        }
        Ok(())
    }

    #[test]
    fn report_only_capture_and_unknown_async_width_share_native_policy() -> SpiceResult<()> {
        use super::super::source_logic::AsyncPolicy;
        use crate::analysis::digital::{Engine, NetId, SourceId};
        use Logic::{One, Unknown, Zero};

        let bind = || -> SpiceResult<(Network, [SourceId; 4], NetId)> {
            let mut network = Network::default();
            let ports = std::array::from_fn::<_, 4, _>(|_| network.add_net());
            let output = network.add_net();
            let [data, clock, preset, clear] = ports;
            let sources = [
                network.add_source(data)?,
                network.add_source(clock)?,
                network.add_source(preset)?,
                network.add_source(clear)?,
            ];
            let operation = Operation::from_value(
                11.,
                4,
                Some(AsyncPolicy {
                    preset: Zero,
                    clear: Zero,
                    both: Unknown,
                    both_retained: Unknown,
                }),
                None,
                None,
                None,
            )?;
            let mut spec = TimingSpec::default();
            spec.set_vector("timing_setup", vec![2.])?;
            spec.set_vector("timing_hold", vec![2.])?;
            spec.set_vector("timing_clock_min", vec![3., 3.])?;
            spec.set_vector("timing_async_min", vec![3., 3.])?;
            spec.set_vector("timing_recovery", vec![2., 2.])?;
            spec.set_policies(vec![2., 2., 2., 1., 2.])?;
            network.add_model(
                LogicKernel {
                    operation,
                    inputs: 4,
                    initial: Zero,
                    delays: Delays::ZERO,
                    causal: CausalPaths::default(),
                    mode: DelayMode::Transport,
                    pulse: None,
                    strength: DriveStrengths::uniform(Strength::STRONG),
                    invert: Vec::new(),
                    timing: spec.bind(operation, 4)?,
                },
                &ports,
                &[output],
            )?;
            Ok((network, sources, output))
        };
        let (network, sources, output) = bind()?;
        let mut scalar = Engine::new(network, Limits::default())?;
        let (network, guarded_sources, guarded_output) = bind()?;
        let mut guarded = GuardedEngine::new(network, Limits::default())?;
        let mut st = scalar.trial();
        let mut gt = guarded.trial();
        for (port, logic) in [Zero, Zero, One, One].into_iter().enumerate() {
            st.schedule(sources[port], 0., Drive::strong(logic))?;
            gt.schedule(guarded_sources[port], 0., Drive::strong(logic))?;
        }
        // Positive setup/hold violations do not poison a capture.
        // A short asynchronous clear pulse does, and a later legal
        // capture restores known state in either execution domain.
        let events = [
            (0, 9., One, Zero),
            (1, 10., One, One),
            (0, 11., Zero, One),
            (1, 20., Zero, One),
            (3, 21., Zero, Zero),
            (3, 22., One, Unknown),
            (0, 24., One, Unknown),
            (1, 30., One, One),
        ];
        for (port, time, logic, expected) in events {
            st.schedule(sources[port], time, Drive::strong(logic))?;
            gt.schedule(guarded_sources[port], time, Drive::strong(logic))?;
            st.advance_to(time)?;
            gt.advance_to(time)?;
            assert_eq!(
                st.value(output),
                Some(Drive::strong(expected)),
                "scalar at {time}"
            );
            assert!(
                gt.value(guarded_output)?
                    .branches()
                    .all(|(_, drive)| *drive == Drive::strong(expected)),
                "guarded at {time}"
            );
        }
        let expected = ["setup", "hold", "asynchronous pulse width"];
        let scalar_records = st.diagnostics();
        assert_eq!(scalar_records.len(), expected.len());
        for (diagnostic, kind) in scalar_records.iter().zip(expected) {
            let timing = diagnostic
                .timing()
                .ok_or_else(|| SpiceError::circuit("expected timing diagnostic"))?;
            assert_eq!(timing.kind, kind);
            assert!(!timing.fatal);
        }
        let symbolic = gt.diagnostics()?;
        assert!(symbolic.branches().all(|(_, ds)| {
            ds.len() == expected.len()
                && ds
                    .iter()
                    .zip(expected)
                    .all(|(d, kind)| d.violation.kind == kind && !d.violation.fatal)
        }));
        st.commit()?;
        gt.commit()?;
        Ok(())
    }
}

#[cfg(test)]
mod sequential_tests;

#[cfg(test)]
mod pulse_tests;

#[cfg(test)]
mod edge_enable_tests;

#[cfg(test)]
mod sr_latch_tests;
