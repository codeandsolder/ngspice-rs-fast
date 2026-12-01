//! Transactional sequential timing checks. This is a deterministic contract
//! over resolved input events, not a simulator-specific timing-corner model.

use super::source_logic::{AsyncPolicy, Edge, EdgeEnablePolicy, Operation};
use super::{Drive, EventContext, Logic, ModelDiagnostic};
use crate::primitives::{Real, SpiceError, SpiceResult};

#[derive(Clone, Copy, Debug, Default)]
pub(super) enum ViolationPolicy {
    #[default]
    Error,
    Unknown,
    Warn,
}

/// Independent classes of sequential timing requirements. A dialect
/// can report an aperture violation without poisoning a capture while
/// invalidating storage after an insufficient asynchronous pulse.
#[derive(Clone, Copy, Debug)]
pub(super) enum CheckKind {
    Setup,
    Hold,
    EnableSetup,
    EnableHold,
    ClockWidth,
    AsyncWidth,
    Recovery,
}

impl CheckKind {
    pub(super) const fn label(self) -> &'static str {
        match self {
            Self::Setup => "setup",
            Self::Hold => "hold",
            Self::EnableSetup => "clock enable setup",
            Self::EnableHold => "clock enable hold",
            Self::ClockWidth => "clock/gate pulse width",
            Self::AsyncWidth => "asynchronous pulse width",
            Self::Recovery => "asynchronous recovery",
        }
    }

    const fn index(self) -> usize {
        match self {
            Self::Setup | Self::EnableSetup => 0,
            Self::Hold | Self::EnableHold => 1,
            Self::ClockWidth => 2,
            Self::AsyncWidth => 3,
            Self::Recovery => 4,
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct ViolationPolicies([ViolationPolicy; 5]);

impl ViolationPolicies {
    fn from_values(values: [Real; 5]) -> SpiceResult<Self> {
        let mut policies = Self::default();
        for (policy, value) in policies.0.iter_mut().zip(values) {
            *policy = match value {
                0. => ViolationPolicy::Error,
                1. => ViolationPolicy::Unknown,
                2. => ViolationPolicy::Warn,
                _ => {
                    return Err(SpiceError::circuit(
                        "invalid sequential timing violation policy",
                    ));
                }
            };
        }
        Ok(policies)
    }

    pub(super) const fn get(self, kind: CheckKind) -> ViolationPolicy {
        self.0[kind.index()]
    }
}

/// Optional timing declarations. Explicit zero means no required interval;
/// omission never substitutes a finite propagation delay.
#[derive(Clone, Debug, Default)]
pub(super) struct TimingSpec {
    setup: Option<Vec<Real>>,
    hold: Option<Vec<Real>>,
    enable_setup: Option<[Real; 2]>,
    enable_hold: Option<[Real; 2]>,
    clock_min: Option<[Real; 2]>,
    async_min: Option<[Real; 2]>,
    recovery: Option<[Real; 2]>,
    policies: Option<ViolationPolicies>,
}

impl TimingSpec {
    pub(super) fn set_vector(&mut self, name: &str, values: Vec<Real>) -> SpiceResult<()> {
        if values.iter().any(|value| !value.is_finite() || *value < 0.) {
            return Err(SpiceError::circuit("invalid sequential timing interval"));
        }
        let pair = |values: Vec<Real>| {
            values
                .try_into()
                .map_err(|_| SpiceError::circuit(format!("{name} requires two intervals")))
        };
        match name {
            "timing_setup" => self.setup = Some(values),
            "timing_hold" => self.hold = Some(values),
            "timing_enable_setup" => self.enable_setup = Some(pair(values)?),
            "timing_enable_hold" => self.enable_hold = Some(pair(values)?),
            "timing_clock_min" => self.clock_min = Some(pair(values)?),
            "timing_async_min" => self.async_min = Some(pair(values)?),
            "timing_recovery" => self.recovery = Some(pair(values)?),
            _ => return Err(SpiceError::circuit("unregistered timing vector")),
        }
        Ok(())
    }

    pub(super) fn set_policies(&mut self, values: Vec<Real>) -> SpiceResult<()> {
        self.policies = Some(ViolationPolicies::from_values(values.try_into().map_err(|_| {
            SpiceError::circuit("timing_violation requires setup, hold, clock width, asynchronous width and recovery policies")
        })?)?);
        Ok(())
    }

    pub(super) fn bind(
        &self,
        operation: Operation,
        inputs: usize,
    ) -> SpiceResult<Option<TimingContract>> {
        if self.setup.is_none()
            && self.hold.is_none()
            && self.enable_setup.is_none()
            && self.enable_hold.is_none()
            && self.clock_min.is_none()
            && self.async_min.is_none()
            && self.recovery.is_none()
            && self.policies.is_none()
        {
            return Ok(None);
        }
        let (clock, edge, asynchronous, edge_enable) = match operation {
            Operation::Clocked(clocked) => (
                clocked.kind.arity() - 1,
                clocked.trigger,
                clocked.asynchronous,
                clocked.edge_enable,
            ),
            // Transparent latches capture the final data at the closing
            // edge. Setup/hold are relative to that edge, not the opening.
            Operation::Enabled(enabled) => (
                enabled.kind.data_count(),
                if enabled.active == Logic::One {
                    Edge::Falling
                } else {
                    Edge::Rising
                },
                enabled.asynchronous,
                None,
            ),
            _ => {
                return Err(SpiceError::circuit(
                    "sequential timing requires clocked or enabled storage",
                ));
            }
        };
        if asynchronous.is_none() && (self.async_min.is_some() || self.recovery.is_some()) {
            return Err(SpiceError::circuit(
                "asynchronous timing requires preset/clear ports",
            ));
        }
        if edge_enable.is_none() && (self.enable_setup.is_some() || self.enable_hold.is_some()) {
            return Err(SpiceError::circuit(
                "enable timing requires independent edge-enable ports",
            ));
        }
        let data = |values: &Option<Vec<Real>>| -> SpiceResult<Vec<Real>> {
            match values {
                Some(values) if values.len() == clock => Ok(values.clone()),
                Some(_) => Err(SpiceError::circuit(
                    "setup/hold vector must match data input count",
                )),
                None => Ok(vec![0.; clock]),
            }
        };
        Ok(Some(TimingContract {
            inputs,
            clock,
            edge,
            asynchronous,
            edge_enable,
            enable_setup: self.enable_setup.unwrap_or([0.; 2]),
            enable_hold: self.enable_hold.unwrap_or([0.; 2]),
            setup: data(&self.setup)?,
            hold: data(&self.hold)?,
            clock_min: self.clock_min.unwrap_or([0.; 2]),
            async_min: self.async_min.unwrap_or([0.; 2]),
            recovery: self.recovery.unwrap_or([0.; 2]),
            policies: self.policies.unwrap_or_default(),
        }))
    }
}

#[derive(Clone, Debug)]
pub(super) struct TimingContract {
    pub(super) inputs: usize,
    pub(super) clock: usize,
    pub(super) edge: Edge,
    pub(super) asynchronous: Option<AsyncPolicy>,
    pub(super) edge_enable: Option<EdgeEnablePolicy>,
    pub(super) enable_setup: [Real; 2],
    pub(super) enable_hold: [Real; 2],
    pub(super) setup: Vec<Real>,
    pub(super) hold: Vec<Real>,
    pub(super) clock_min: [Real; 2],
    pub(super) async_min: [Real; 2],
    pub(super) recovery: [Real; 2],
    pub(super) policies: ViolationPolicies,
}

#[derive(Clone, Debug)]
pub(super) struct TimingState<T = Real> {
    previous: Vec<Logic>,
    changed: Vec<Option<T>>,
    capture: Option<T>,
    enable_capture: [Option<T>; 2],
}

impl<T> TimingState<T> {
    pub(super) fn equivalent_by(
        &self,
        other: &Self,
        mut same: impl FnMut(&T, &T) -> SpiceResult<bool>,
    ) -> SpiceResult<bool> {
        if self.previous != other.previous {
            return Ok(false);
        }
        for (lhs, rhs) in self
            .changed
            .iter()
            .zip(&other.changed)
            .chain(std::iter::once((&self.capture, &other.capture)))
            .chain(self.enable_capture.iter().zip(&other.enable_capture))
        {
            match (lhs, rhs) {
                (Some(a), Some(b)) if !same(a, b)? => return Ok(false),
                (Some(_), None) | (None, Some(_)) => return Ok(false),
                _ => {}
            }
        }
        Ok(true)
    }
}

/// One physical minimum-separation check selected by the native sequential
/// transition law. Selection is independent of the representation of time:
/// a scalar event uses its clock, a guarded event retains its expression.
#[derive(Clone, Debug)]
pub(super) struct TimingCheck<T> {
    pub(super) kind: CheckKind,
    pub(super) input: usize,
    pub(super) previous: T,
    pub(super) minimum: Real,
    pub(super) poisons: bool,
}

impl<T: Clone> TimingCheck<T> {
    fn append(
        checks: &mut Vec<Self>,
        kind: CheckKind,
        input: usize,
        previous: Option<&T>,
        minimum: Real,
        poisons: bool,
    ) {
        if minimum > 0.
            && let Some(previous) = previous
        {
            checks.push(Self {
                kind,
                input,
                previous: previous.clone(),
                minimum,
                poisons,
            });
        }
    }
}

impl TimingCheck<Real> {
    fn evaluate(&self, now: Real, policy: ViolationPolicy) -> Option<ModelDiagnostic> {
        // Preserve the deterministic scheduler's representable deadline
        // convention. Symbolic comparisons use the full expression.
        (now <= self.previous || now < self.previous + self.minimum).then_some(ModelDiagnostic {
            fatal: matches!(policy, ViolationPolicy::Error),
            kind: self.kind.label(),
            input: self.input,
            elapsed: now - self.previous,
            maximum_elapsed: now - self.previous,
            certainty: crate::analysis::digital::timing::Certainty::DefiniteViolation,
            minimum: self.minimum,
        })
    }
}

pub(super) fn may_trigger(edge: Edge, before: Logic, after: Logic) -> bool {
    if before == after {
        return false;
    }
    // A phase start is a possible leading edge. Returning to its
    // starting level can also be the trailing edge of a possible pulse.
    // The opposite settled endpoint completes the same leading edge.
    match (before, after) {
        (_, Logic::Rising) | (Logic::Falling, Logic::One) => {
            matches!(edge, Edge::Rising | Edge::Both)
        }
        (_, Logic::Falling) | (Logic::Rising, Logic::Zero) => {
            matches!(edge, Edge::Falling | Edge::Both)
        }
        (Logic::Rising, Logic::One) | (Logic::Falling, Logic::Zero) => false,
        _ => match edge {
            Edge::Rising => before != Logic::One && after != Logic::Zero,
            Edge::Falling => before != Logic::Zero && after != Logic::One,
            Edge::Both => true,
        },
    }
}

impl TimingContract {
    pub(super) fn is_unconstrained(&self) -> bool {
        self.setup
            .iter()
            .chain(&self.hold)
            .chain(&self.enable_setup)
            .chain(&self.enable_hold)
            .chain(&self.clock_min)
            .chain(&self.async_min)
            .chain(&self.recovery)
            .all(|&minimum| minimum == 0.)
    }

    pub(super) fn initial_state<T: Clone>(&self) -> TimingState<T> {
        TimingState {
            previous: vec![Logic::Unknown; self.inputs],
            changed: vec![None; self.inputs],
            capture: None,
            enable_capture: [None, None],
        }
    }

    const fn async_start(&self) -> usize {
        self.clock + 1 + if self.edge_enable.is_some() { 2 } else { 0 }
    }

    fn capture_possible(&self, inputs: &[Drive]) -> bool {
        self.asynchronous.is_none_or(|policy| {
            let preset = inputs[self.async_start()].logic;
            let clear = inputs[self.async_start() + 1].logic;
            preset != policy.preset && clear != policy.clear
        })
    }

    fn pulse_width_checks<T: Clone>(
        &self,
        inputs: &[Drive],
        state: &TimingState<T>,
        capture_possible: bool,
        checks: &mut Vec<TimingCheck<T>>,
    ) {
        let before = state.previous[self.clock];
        let after = inputs[self.clock].logic;
        if before != after {
            let minimum = match before {
                Logic::Zero => self.clock_min[0],
                Logic::One => self.clock_min[1],
                Logic::Unknown | Logic::Rising | Logic::Falling => 0.,
            };
            TimingCheck::append(
                checks,
                CheckKind::ClockWidth,
                self.clock,
                state.changed[self.clock].as_ref(),
                minimum,
                capture_possible,
            );
        }
        if let Some(policy) = self.asynchronous {
            for (offset, active) in [policy.preset, policy.clear].into_iter().enumerate() {
                let index = self.async_start() + offset;
                if state.previous[index] == active && inputs[index].logic != active {
                    TimingCheck::append(
                        checks,
                        CheckKind::AsyncWidth,
                        index,
                        state.changed[index].as_ref(),
                        self.async_min[offset],
                        true,
                    );
                }
            }
        }
    }

    fn capture_checks<T: Clone>(&self, state: &TimingState<T>, checks: &mut Vec<TimingCheck<T>>) {
        for (index, &minimum) in self.setup.iter().enumerate() {
            TimingCheck::append(
                checks,
                CheckKind::Setup,
                index,
                state.changed[index].as_ref(),
                minimum,
                true,
            );
        }
        if self.asynchronous.is_some() {
            for (offset, &minimum) in self.recovery.iter().enumerate() {
                let index = self.async_start() + offset;
                TimingCheck::append(
                    checks,
                    CheckKind::Recovery,
                    index,
                    state.changed[index].as_ref(),
                    minimum,
                    true,
                );
            }
        }
    }

    fn enable_hold_checks<T: Clone>(
        &self,
        inputs: &[Drive],
        state: &TimingState<T>,
        checks: &mut Vec<TimingCheck<T>>,
    ) {
        if self.edge_enable.is_some() {
            for offset in 0..2 {
                let index = self.clock + 1 + offset;
                if state.previous[index] != inputs[index].logic {
                    TimingCheck::append(
                        checks,
                        CheckKind::EnableHold,
                        index,
                        state.enable_capture[offset].as_ref(),
                        self.enable_hold[offset],
                        true,
                    );
                }
            }
        }
    }

    fn enabled_capture<T: Clone>(
        &self,
        inputs: &[Drive],
        [before, after]: [Logic; 2],
        now: &T,
        state: &mut TimingState<T>,
        checks: &mut Vec<TimingCheck<T>>,
    ) -> bool {
        let Some(policy) = self.edge_enable else {
            return may_trigger(self.edge, before, after);
        };
        let mut captured = false;
        for (offset, edge) in [Edge::Rising, Edge::Falling].into_iter().enumerate() {
            if may_trigger(edge, before, after) {
                let index = self.clock + 1 + offset;
                let enabled = policy.may_enable(offset, inputs[index]);
                TimingCheck::append(
                    checks,
                    CheckKind::EnableSetup,
                    index,
                    state.changed[index].as_ref(),
                    self.enable_setup[offset],
                    enabled,
                );
                if enabled {
                    state.enable_capture[offset] = Some(now.clone());
                    captured = true;
                }
            }
        }
        captured
    }

    /// Select checks and update history for one actual simultaneous
    /// resolved input group. No assumption about arrival-time uncertainty
    /// is made here; the caller evaluates each selected comparison in its
    /// own scalar or guarded domain.
    pub(super) fn checks<T: Clone>(
        &self,
        initial: bool,
        now: &T,
        inputs: &[Drive],
        state: &mut TimingState<T>,
    ) -> SpiceResult<Vec<TimingCheck<T>>> {
        if inputs.len() != self.inputs {
            return Err(SpiceError::circuit(
                "sequential timing input dimension mismatch",
            ));
        }
        if initial {
            for (previous, input) in state.previous.iter_mut().zip(inputs) {
                *previous = input.logic;
            }
            state.changed.fill(None);
            state.capture = None;
            state.enable_capture = [None, None];
            return Ok(Vec::new());
        }
        let mut checks = Vec::new();
        let capture_possible = self.capture_possible(inputs);
        if capture_possible {
            for (index, (&previous, input)) in state
                .previous
                .iter()
                .zip(inputs)
                .take(self.clock)
                .enumerate()
            {
                if previous != input.logic {
                    TimingCheck::append(
                        &mut checks,
                        CheckKind::Hold,
                        index,
                        state.capture.as_ref(),
                        self.hold[index],
                        true,
                    );
                }
            }
            self.enable_hold_checks(inputs, state, &mut checks);
        } else {
            // A known asynchronous assertion supersedes the pending
            // synchronous storage capture and its hold interval.
            state.capture = None;
            state.enable_capture = [None, None];
        }
        let before = state.previous[self.clock];
        let after = inputs[self.clock].logic;
        self.pulse_width_checks(inputs, state, capture_possible, &mut checks);
        for (index, (previous, input)) in state.previous.iter_mut().zip(inputs).enumerate() {
            if *previous != input.logic {
                state.changed[index] = Some(now.clone());
                *previous = input.logic;
            }
        }
        if capture_possible
            && self.enabled_capture(inputs, [before, after], now, state, &mut checks)
        {
            self.capture_checks(state, &mut checks);
            state.capture = Some(now.clone());
        }
        Ok(checks)
    }

    /// Validate a resolved input event before a sequential state transition.
    /// Returns true if the explicit policy requires unknown output.
    /// State belongs to the event engine's disposable trial.
    pub(super) fn observe(
        &self,
        context: EventContext,
        inputs: &[Drive],
        state: &mut TimingState,
        diagnostics: &mut Vec<ModelDiagnostic>,
    ) -> SpiceResult<bool> {
        let mut unknown = false;
        for check in self.checks(context.initial, &context.time, inputs, state)? {
            let policy = self.policies.get(check.kind);
            if let Some(diagnostic) = check.evaluate(context.time, policy) {
                unknown |= check.poisons && matches!(policy, ViolationPolicy::Unknown);
                diagnostics.push(diagnostic);
            }
        }
        Ok(unknown)
    }
}

#[cfg(test)]
mod tests {
    use super::super::source_logic::AsyncPolicy;
    use super::*;

    fn contract(policy: Real) -> SpiceResult<TimingContract> {
        let mut spec = TimingSpec::default();
        for (name, values) in [
            ("timing_setup", vec![2.]),
            ("timing_hold", vec![1.]),
            ("timing_clock_min", vec![3., 3.]),
            ("timing_async_min", vec![2., 2.]),
            ("timing_recovery", vec![2., 2.]),
        ] {
            spec.set_vector(name, values)?;
        }
        spec.set_policies(vec![policy; 5])?;
        let operation = Operation::from_value(
            11.,
            4,
            Some(AsyncPolicy {
                preset: Logic::One,
                clear: Logic::One,
                both: Logic::Unknown,
                both_retained: Logic::Unknown,
            }),
            None,
            None,
            None,
        )?;
        spec.bind(operation, 4)?
            .ok_or_else(|| SpiceError::circuit("missing timing contract"))
    }

    fn sample(
        contract: &TimingContract,
        state: &mut TimingState,
        time: Real,
        bits: [Logic; 4],
    ) -> SpiceResult<bool> {
        let mut diagnostics = Vec::new();
        let unknown = contract.observe(
            EventContext {
                time,
                delta: 0,
                initial: time == 0.,
            },
            &bits.map(Drive::strong),
            state,
            &mut diagnostics,
        )?;
        if let Some(violation) = diagnostics.iter().find(|violation| violation.fatal) {
            return Err(SpiceError::circuit(format!("{} violation", violation.kind)));
        }
        Ok(unknown)
    }

    #[test]
    fn exact_intervals_and_transactional_violations() -> SpiceResult<()> {
        use Logic::{One, Zero};
        let timing = contract(0.)?;
        let mut state = timing.initial_state();
        sample(&timing, &mut state, 0., [Zero, Zero, Zero, Zero])?;
        sample(&timing, &mut state, 1., [One, Zero, Zero, Zero])?;
        // Setup equality at t=3 and hold equality at t=4 are valid.
        sample(&timing, &mut state, 3., [One, One, Zero, Zero])?;
        sample(&timing, &mut state, 4., [Zero, One, Zero, Zero])?;
        let mut rejected = state.clone();
        let err = sample(&timing, &mut rejected, 5., [Zero, Zero, Zero, Zero]).unwrap_err();
        assert!(err.to_string().contains("pulse width"));
        sample(&timing, &mut state, 6., [Zero, Zero, Zero, Zero])?;
        sample(&timing, &mut state, 7., [One, Zero, Zero, Zero])?;
        sample(&timing, &mut state, 9., [One, One, Zero, Zero])?;
        let err = sample(&timing, &mut state.clone(), 9.5, [Zero, One, Zero, Zero]).unwrap_err();
        assert!(err.to_string().contains("hold"));
        Ok(())
    }

    #[test]
    fn async_recovery_and_pulse_width_are_distinct() -> SpiceResult<()> {
        use Logic::{One, Zero};
        let timing = contract(0.)?;
        let mut state = timing.initial_state();
        sample(&timing, &mut state, 0., [Zero, Zero, Zero, Zero])?;
        sample(&timing, &mut state, 1., [Zero, Zero, One, Zero])?;
        let err = sample(&timing, &mut state.clone(), 2., [Zero, Zero, Zero, Zero]).unwrap_err();
        assert!(err.to_string().contains("asynchronous pulse"));
        sample(&timing, &mut state, 3., [Zero, Zero, Zero, Zero])?;
        let err = sample(&timing, &mut state.clone(), 4., [Zero, One, Zero, Zero]).unwrap_err();
        assert!(err.to_string().contains("recovery"));
        sample(&timing, &mut state, 5., [Zero, One, Zero, Zero])?;
        let timing = contract(1.)?;
        let mut state = timing.initial_state();
        sample(&timing, &mut state, 0., [Zero, Zero, Zero, Zero])?;
        sample(&timing, &mut state, 1., [One, Zero, Zero, Zero])?;
        assert!(sample(&timing, &mut state, 2., [One, One, Zero, Zero])?);
        Ok(())
    }

    #[test]
    fn violation_policy_vector_has_one_valid_entry_per_check_family() -> SpiceResult<()> {
        let mut spec = TimingSpec::default();
        for invalid in [
            vec![2.],
            vec![2.; 6],
            vec![2., 2., 2., 3., 2.],
            vec![2., 2., 2., f64::NAN, 2.],
        ] {
            assert!(spec.set_policies(invalid).is_err());
        }
        spec.set_policies(vec![0., 1., 2., 1., 0.])?;
        let policies = spec
            .policies
            .ok_or_else(|| SpiceError::circuit("missing policies"))?;
        assert!(matches!(
            policies.get(CheckKind::Setup),
            ViolationPolicy::Error
        ));
        assert!(matches!(
            policies.get(CheckKind::Hold),
            ViolationPolicy::Unknown
        ));
        assert!(matches!(
            policies.get(CheckKind::ClockWidth),
            ViolationPolicy::Warn
        ));
        assert!(matches!(
            policies.get(CheckKind::AsyncWidth),
            ViolationPolicy::Unknown
        ));
        assert!(matches!(
            policies.get(CheckKind::Recovery),
            ViolationPolicy::Error
        ));
        Ok(())
    }
}
