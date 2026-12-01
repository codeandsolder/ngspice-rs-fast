//! Localize executed constitutive guard transitions using disposable physical
//! derivative-array solves against the same accepted integration history.

use super::{
    AcceptedCandidate, AcceptedPoint, AttemptedStep, Boundary, DerivativePredictor, Driver,
    NextStep, Order, OutputSelection, Phase, PhysicalTrial, ReadyStep, RestartProbe, StepClock,
    StepDecision, TrialPoint, failure,
};
use crate::maths::Vector;
use crate::primitives::{Real, SpiceResult};

/// A confirmed crossing, bounded by independently converged germs.
struct LocalizedEvent {
    time: Real,
    left_time: Real,
    left: TrialPoint,
    right: TrialPoint,
    right_limit: bool,
}

enum Localization {
    Event(Box<LocalizedEvent>),
    Retry(Real),
}

enum BranchResolution {
    Point(TrialPoint),
    Event(Box<LocalizedEvent>),
    Probe(ReadyStep),
}

/// A restart midpoint is an independently solved physical point. If it
/// confirms an earlier crossing, preserve the point and its exact time.
struct SolvedProbe {
    ready: ReadyStep,
    attempt: AttemptedStep,
    point: TrialPoint,
}

enum PhysicalDecision {
    Step(StepDecision, Option<Vector>),
    Crossing(Box<SolvedProbe>),
}

impl Driver<'_> {
    /// Physical derivative-array trials are separate from the companion
    /// Newton loop: guard probes and germ transitions do not need ordinary
    /// transient stamping or mixed-signal preview state.
    pub(super) fn advance_physical(
        &mut self,
        mut ready: ReadyStep,
        mut iterate: Vector,
        output: OutputSelection<'_>,
    ) -> SpiceResult<AcceptedPoint> {
        let min_step = self.settings.min_step();
        let start = ready.clock;
        let seed = iterate.clone();
        let physical_event = self.next_physical_event(start.time)?;
        'advance: loop {
            self.check_step_budget(start.time)?;
            if let Some(event) = physical_event {
                ready.limit_to_event(event);
            }
            self.limit_branch_probe(&mut ready)?;
            let attempt = ready.begin(&self.steps, &self.settings)?;
            let point = match self.derivative_trial(&attempt, &iterate)? {
                PhysicalTrial::NotConverged { last } => {
                    iterate = last;
                    self.stats.rejected += 1;
                    let next = NextStep {
                        delta: attempt.clock.next.delta / 8.,
                        order: Order::One,
                    };
                    ready = attempt.retry(next, min_step)?;
                    ready.clock.time = start.time;
                    continue;
                }
                PhysicalTrial::Converged(point) => point,
            };
            let mut solved = SolvedProbe {
                ready,
                attempt,
                point,
            };
            loop {
                self.check_step_budget(start.time)?;
                let SolvedProbe {
                    ready: solved_ready,
                    attempt,
                    point,
                } = solved;
                let (attempt, point, right, integrated) = match self
                    .resolve_branch(start, &seed, &attempt, point)?
                {
                    BranchResolution::Point(point) => (attempt, point, None, Some(solved_ready)),
                    BranchResolution::Event(event) => {
                        let LocalizedEvent {
                            time,
                            left_time,
                            left,
                            right,
                            right_limit,
                        } = *event;
                        // Estimate integration error on the actual old-branch
                        // interval, not across the zero-duration transition.
                        let integrated = (left_time > start.time).then(|| {
                            let mut step = Self::branch_probe_step(start, &attempt, left_time);
                            if left_time.to_bits() == time.to_bits() {
                                step.limit_to_event(time);
                            }
                            step
                        });
                        let mut landing = Self::branch_probe_step(start, &attempt, time);
                        landing.limit_to_event(time);
                        (
                            landing.begin(&self.steps, &self.settings)?,
                            left,
                            Some((right, right_limit)),
                            integrated,
                        )
                    }
                    BranchResolution::Probe(probe) => {
                        ready = probe;
                        iterate = seed.clone();
                        self.stats.rejected += 1;
                        continue 'advance;
                    }
                };
                let decision = if let Some(integrated) = integrated {
                    self.physical_step_decision(integrated, &point, &seed)?
                } else {
                    // The old germ is the accepted start itself: there is no
                    // smooth interval to integrate or estimate. Right-limit
                    // continuity is still checked before publication.
                    PhysicalDecision::Step(StepDecision::Accept(attempt.clock.next), None)
                };
                match decision {
                    PhysicalDecision::Step(StepDecision::Retry(next), retry_seed) => {
                        iterate = retry_seed.unwrap_or(point.x);
                        self.stats.rejected += 1;
                        ready = attempt.retry(next, min_step)?;
                        ready.clock.time = start.time;
                        continue 'advance;
                    }
                    PhysicalDecision::Step(StepDecision::Accept(next), _) => {
                        return self.accept_physical(attempt, next, point, right, &output);
                    }
                    PhysicalDecision::Crossing(probe) => {
                        solved = *probe;
                    }
                }
            }
        }
    }

    fn physical_step_decision(
        &mut self,
        ready: ReadyStep,
        point: &TrialPoint,
        seed: &Vector,
    ) -> SpiceResult<PhysicalDecision> {
        let attempt = ready.begin(&self.steps, &self.settings)?;
        let midpoint = if self.steps.is_empty() && ready.clock.phase == Phase::Continuing {
            if let Some((dt, midpoint_attempt)) = self.restart_midpoint(ready)? {
                match self.derivative_trial(&midpoint_attempt, seed)? {
                    PhysicalTrial::Converged(point)
                        if self.accepted_guards.same_regions(&point.guards) =>
                    {
                        RestartProbe::Midpoint {
                            dt,
                            x: point.x,
                            state: point.state,
                        }
                    }
                    PhysicalTrial::Converged(point) => {
                        // This is a confirmed earlier event, not an LTE
                        // failure. Do not lose its solved germ by retrying
                        // below the minimum representable integration step.
                        let midpoint = Self::branch_probe_step(
                            ready.clock,
                            &midpoint_attempt,
                            midpoint_attempt.clock.time,
                        );
                        return Ok(PhysicalDecision::Crossing(Box::new(SolvedProbe {
                            ready: midpoint,
                            attempt: midpoint_attempt,
                            point,
                        })));
                    }
                    PhysicalTrial::NotConverged { last } => {
                        return Ok(PhysicalDecision::Step(
                            StepDecision::Retry(NextStep {
                                delta: dt,
                                order: Order::One,
                            }),
                            Some(last),
                        ));
                    }
                }
            } else {
                RestartProbe::Unneeded
            }
        } else {
            RestartProbe::Unneeded
        };
        let decision = if let Some(next) = self.derived_storage_retry(&attempt, &point.state)? {
            StepDecision::Retry(next)
        } else if let Some(decision) =
            self.restart_decision(&attempt, &point.state, &point.x, &midpoint)?
        {
            decision
        } else {
            attempt.decision(&self.settings, &self.steps, |coefficients| {
                self.truncation_limit(coefficients, &point.state, &point.x, attempt.clock.time)
            })?
        };
        Ok(PhysicalDecision::Step(decision, None))
    }

    fn resolve_branch(
        &mut self,
        start: StepClock,
        seed: &Vector,
        attempt: &AttemptedStep,
        point: TrialPoint,
    ) -> SpiceResult<BranchResolution> {
        if !self.accepted_guards.same_regions(&point.guards) {
            return Ok(match self.localize_branch(start, seed, attempt, point)? {
                Localization::Event(event) => BranchResolution::Event(event),
                Localization::Retry(at) => {
                    BranchResolution::Probe(Self::branch_probe_step(start, attempt, at))
                }
            });
        }
        if let Some(at) = self.backward_branch_probe(start, attempt, &point)? {
            return Ok(BranchResolution::Probe(Self::branch_probe_step(
                start, attempt, at,
            )));
        }
        Ok(BranchResolution::Point(point))
    }

    fn accept_physical(
        &mut self,
        attempt: AttemptedStep,
        mut next: NextStep,
        point: TrialPoint,
        right: Option<(TrialPoint, bool)>,
        output: &OutputSelection<'_>,
    ) -> SpiceResult<AcceptedPoint> {
        let event = self.crosses_physical_event(&attempt);
        let TrialPoint {
            x,
            state,
            guards,
            seed,
        } = if event {
            next.order = Order::One;
            match right {
                Some((mut right, true)) => {
                    if self.verify_derivative_event(&attempt, &point, &mut right)? {
                        right
                    } else {
                        self.derivative_event(&attempt, &point, Some(&right), true)?
                    }
                }
                Some((right, false)) => {
                    self.derivative_event(&attempt, &point, Some(&right), false)?
                }
                None => self.derivative_event(&attempt, &point, None, false)?,
            }
        } else {
            point
        };
        let time = attempt.clock.time;
        let limit = if attempt.event_start.is_some() && time >= self.settings.stop {
            crate::devices::Limit::Left
        } else {
            crate::devices::Limit::Right
        };
        let candidate = AcceptedCandidate {
            output: self.candidate_output(&attempt, &x, &state, output, || {
                self.observe_derivative_point(&x, Some(&state), time, limit, output.selected)
            })?,
            mixed: None,
            solution: x,
            state,
        };
        let accepted = self.commit_candidate(attempt, next, candidate, None, false)?;
        self.accepted_guards = guards;
        self.derivative_predictor = Some(DerivativePredictor {
            time,
            state: accepted.solution.clone(),
            seed,
        });
        Ok(accepted)
    }

    /// A rate-only truncation estimate cannot see a jump when both endpoint
    /// derivatives vanish. Compare the actual derived coordinate increment
    /// with the endpoint rate envelope, without imposing another DAE row.
    pub(super) fn derived_storage_retry(
        &self,
        attempt: &AttemptedStep,
        trial: &crate::devices::TrialState,
    ) -> SpiceResult<Option<super::NextStep>> {
        let dt = attempt.clock.next.delta;
        let tol = &self.settings.tolerances;
        let old = self
            .history
            .accepted(1)
            .ok_or_else(|| failure("missing accepted derivative history"))?;
        for (device, truncation) in self.circuit.devices().iter().zip(&self.truncation) {
            for slot in truncation.slots.iter().filter(|slot| slot.derived) {
                let range = slot.base..=slot.base + 1;
                let Some(&[q0, r0]) = old.get(range.clone()) else {
                    return Err(failure("missing accepted derivative slots"));
                };
                let Some(&[q1, r1]) = trial.values().get(range) else {
                    return Err(failure("missing trial derivative slots"));
                };
                let error = (-dt).mul_add(Real::midpoint(r0, r1), q1 - q0).abs();
                let envelope = dt * 0.5 * (r1 - r0).abs();
                let tolerance = tol.reltol.mul_add(q0.abs().max(q1.abs()), tol.vntol);
                if error > envelope + tolerance {
                    if dt * 0.5 <= self.settings.min_step() {
                        return Err(failure(format!(
                            "{}: unresolved derivative input increment at t = {:e}; change {:e} is inconsistent with endpoint rates {r0:e}, {r1:e}",
                            device.name(),
                            attempt.clock.time,
                            q1 - q0
                        )));
                    }
                    return Ok(Some(super::NextStep {
                        delta: dt * 0.5,
                        order: super::Order::One,
                    }));
                }
            }
        }
        Ok(None)
    }

    pub(super) fn limit_branch_probe(&self, ready: &mut ReadyStep) -> SpiceResult<()> {
        if self.accepted_guards.is_empty() {
            return Ok(());
        }
        let start = ready.clock.time;
        let end = ready.end_time();
        let duration = end - start;
        if let Some(offset) = self
            .accepted_guards
            .predicted_offset(duration, self.timing.step())
            .map_err(|error| {
                failure(format!(
                    "constitutive branch prediction at t = {start:e}: {error}"
                ))
            })?
        {
            let at = (start + offset).max(start.next_up());
            if at < end {
                // This is only a proposed inspection point, not a physical
                // event. A converged guard observation must confirm it.
                ready.clock.next.delta = at - start;
                ready.event_landing = None;
                ready.probe_landing = Some(at);
                ready.boundary = Boundary::Ordinary;
            }
        }
        Ok(())
    }

    /// If the endpoint's backward germ predicts a hidden interior root,
    /// inspect that time before accepting two identical region signatures.
    pub(super) fn backward_branch_probe(
        &self,
        start: StepClock,
        attempt: &AttemptedStep,
        point: &TrialPoint,
    ) -> SpiceResult<Option<Real>> {
        let end = attempt.clock.time;
        let Some(offset) = point
            .guards
            .predicted_backward_offset(
                end - start.time,
                self.timing.step(),
                attempt.event_start.is_some(),
            )
            .map_err(|error| {
                failure(format!(
                    "constitutive backward branch prediction at t = {end:e}: {error}"
                ))
            })?
        else {
            return Ok(None);
        };
        let at = end - offset;
        // Adjacent floating-point endpoint roots are already covered by
        // the endpoint germ comparison. Avoid an endless probe loop.
        Ok((at > start.time.next_up() && at < end.next_down()).then_some(at))
    }

    pub(super) fn branch_probe_step(
        start: StepClock,
        original: &AttemptedStep,
        end: Real,
    ) -> ReadyStep {
        let mut clock = start;
        clock.next = original.clock.next;
        clock.next.delta = end - start.time;
        ReadyStep {
            clock,
            boundary: Boundary::Ordinary,
            event_landing: None,
            probe_landing: Some(end),
        }
    }

    fn probe_branch(
        &self,
        start: StepClock,
        original: &AttemptedStep,
        time: Real,
        left: bool,
        seed: &Vector,
    ) -> SpiceResult<PhysicalTrial> {
        let mut ready = Self::branch_probe_step(start, original, time);
        // Bind the exact probe time rather than reconstituting it by
        // adding a rounded delta. For a right probe no event is accepted.
        if left {
            ready.limit_to_event(time);
        }
        let attempt = ready.begin(&self.steps, &self.settings)?;
        self.derivative_trial(&attempt, seed)
    }

    fn localize_branch(
        &mut self,
        start: StepClock,
        seed: &Vector,
        original: &AttemptedStep,
        endpoint: TrialPoint,
    ) -> SpiceResult<Localization> {
        let mut left_time = start.time;
        let mut right_time = original.clock.time;
        let mut left_point = None;
        let mut right_point = endpoint;
        let mut right_limit = original.event_start.is_none();
        let device = self
            .accepted_guards
            .changed_device(&right_point.guards)
            .and_then(|index| self.circuit.devices().get(index))
            .map_or("constitutive law", |device| device.name())
            .to_owned();
        // Confirm an exact one-sided root without relying on the predictor.
        self.count_branch_probe()?;
        if original.event_start.is_none()
            && let PhysicalTrial::Converged(left) =
                self.probe_branch(start, original, right_time, true, seed)?
            && self.accepted_guards.same_regions(&left.guards)
        {
            return Ok(Localization::Event(Box::new(LocalizedEvent {
                time: right_time,
                left_time: right_time,
                left,
                right: right_point,
                right_limit,
            })));
        }
        // Keep both solved endpoints. Reintegrating at an unresolvable
        // intermediate time can amplify rounding in charge differences into
        // spurious rates, or alternate between discontinuous constitutive
        // branches. Once the confirmed bracket is below the existing minimum
        // integration step, the continuity-constrained right-limit solve,
        // not an additional finite-difference probe, decides the event.
        for _ in 0..128 {
            if left_time.next_up() >= right_time {
                break;
            }
            let at = Real::midpoint(left_time, right_time);
            self.count_branch_probe()?;
            match self.probe_branch(start, original, at, false, seed)? {
                PhysicalTrial::Converged(point) => {
                    if self.accepted_guards.same_regions(&point.guards) {
                        left_time = at;
                        left_point = Some(point);
                    } else {
                        right_time = at;
                        right_point = point;
                        right_limit = true;
                    }
                }
                PhysicalTrial::NotConverged { .. } => {
                    if right_time - left_time <= self.settings.min_step() {
                        break;
                    }
                    let retry = Real::midpoint(start.time, at);
                    if retry <= start.time || retry - start.time <= self.settings.min_step() {
                        return Err(failure(format!(
                            "{device}: unresolved constitutive branch crossing at t = {at:e}"
                        )));
                    }
                    return Ok(Localization::Retry(retry));
                }
            }
        }
        if left_time.next_up() < right_time && right_time - left_time > self.settings.min_step() {
            return Err(failure(format!(
                "{device}: constitutive branch isolation budget exhausted at t = {left_time:e}..{right_time:e}"
            )));
        }
        let left = match left_point {
            Some(point) => point,
            None => self.accepted_branch_point(seed)?,
        };
        Ok(Localization::Event(Box::new(LocalizedEvent {
            time: right_time,
            left_time,
            left,
            right: right_point,
            right_limit,
        })))
    }

    fn count_branch_probe(&mut self) -> SpiceResult<()> {
        if self.stats.accepted + self.stats.rejected >= self.settings.max_steps {
            return Err(failure("work limit during constitutive branch isolation"));
        }
        self.stats.rejected += 1;
        Ok(())
    }

    fn accepted_branch_point(&self, seed: &Vector) -> SpiceResult<TrialPoint> {
        let values = self
            .history
            .accepted(1)
            .ok_or_else(|| failure("missing accepted branch history"))?;
        let mut state = self.history.trial();
        for (slot, &value) in values.iter().enumerate() {
            self.history.set_candidate_slot(&mut state, slot, value)?;
        }
        Ok(TrialPoint {
            x: seed.clone(),
            state,
            guards: self.accepted_guards.clone(),
            seed: self
                .derivative_predictor
                .as_ref()
                .ok_or_else(|| failure("missing accepted physical predictor"))?
                .seed
                .clone(),
        })
    }
}
