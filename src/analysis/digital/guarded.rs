//! Native event execution over a joint timing domain.
//!
//! Every feasible branch owns its model memory, actual drivers, resolved nets and queue.
//! Projected waveforms are observations only, never logical inputs.

use super::timing::{
    Arrival, DelayWindow, DeliveryHistory, DriveTrace, EventDelta, Guarded, GuardedFrontier,
    GuardedReduction, GuardedWaveform, Origin, RequestOrigins, Scheduled, SymbolicQueue,
    TimingWindow, WaveformRequest, charge,
};
use super::{
    Change, DiagnosticDetail, EventDiagnostic, Limits, NetId, Network, SourceId, Stats,
    external_identity,
};
use crate::devices::code_model::{
    DelayMode, Drive, GuardedLogic, GuardedLogicState, GuardedTimingViolation, Logic,
    ModelDiagnostic, Output,
};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::collections::{BTreeMap, BTreeSet};
mod pulse;
use std::rc::Rc;

#[derive(Clone, Copy, Debug)]
enum Event {
    Initialize,
    Pulse {
        driver: usize,
        target: Drive,
        kind: pulse::Delivery,
    },
    SourceRequest {
        driver: usize,
        output: Output,
    },
    Drive {
        driver: usize,
        target: Drive,
        external: Option<u64>,
        transport: bool,
    },
}

/// Identity of an external guarded event, independent of branch posting order.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct GuardedEventId(u64);

/// Timing diagnostic in an actual branch of the joint event execution.
#[derive(Clone, Debug)]
pub struct GuardedDiagnostic {
    /// Instance producing the check.
    pub model: std::sync::Arc<str>,
    /// Physical delta group of the check.
    pub delta: usize,
    /// Constraint and exact arrival expressions.
    pub violation: GuardedTimingViolation,
}

#[derive(Clone, Debug)]
struct State {
    drivers: Vec<Drive>,
    requested: Vec<Option<Drive>>,
    delivery: DeliveryHistory,
    pulses: BTreeMap<usize, pulse::Runtime>,
    origins: Rc<[RequestOrigins]>,
    request_ordinals: Vec<u64>,
    nets: Vec<Drive>,
    models: Vec<GuardedLogicState>,
    dirty: BTreeSet<usize>,
    diagnostics: Vec<GuardedDiagnostic>,
    trace_initial: Vec<Drive>,
    traces: Vec<Vec<WaveformRequest>>,
}

impl State {
    fn new(network: &Network, bindings: &[GuardedLogic]) -> SpiceResult<Self> {
        let drivers = network.drivers.len();
        let nets = network.nets.len();
        Ok(Self {
            drivers: vec![Drive::default(); drivers],
            requested: vec![None; drivers],
            delivery: DeliveryHistory::new(drivers),
            pulses: BTreeMap::new(),
            origins: Self::new_origins(drivers)?,
            request_ordinals: vec![0; drivers],
            nets: vec![Drive::default(); nets],
            models: bindings.iter().map(GuardedLogic::initial_state).collect(),
            dirty: BTreeSet::new(),
            diagnostics: Vec::new(),
            trace_initial: vec![Drive::default(); nets],
            traces: vec![Vec::new(); nets],
        })
    }

    fn new_origins(drivers: usize) -> SpiceResult<Rc<[RequestOrigins]>> {
        (0..drivers)
            .map(|_| RequestOrigins::new())
            .collect::<SpiceResult<Vec<_>>>()
            .map(Into::into)
    }

    fn clear_traces(&mut self) {
        self.trace_initial.clone_from(&self.nets);
        for trace in &mut self.traces {
            trace.clear();
        }
    }

    fn equivalent_live(&self, other: &Self) -> SpiceResult<bool> {
        if self
            .pulses
            .values()
            .chain(other.pulses.values())
            .any(|pulse| !pulse.idle())
        {
            return Err(SpiceError::circuit(
                "quiet frontier retains pulse delivery state",
            ));
        }
        if self.drivers != other.drivers
            || self.requested != other.requested
            || self.nets != other.nets
        {
            return Ok(false);
        }
        for (lhs, rhs) in self.models.iter().zip(&other.models) {
            if !lhs.equivalent(rhs)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn reset_delivery(&mut self) -> SpiceResult<()> {
        self.delivery = DeliveryHistory::new(self.drivers.len());
        self.origins = Self::new_origins(self.drivers.len())?;
        self.request_ordinals.fill(0);
        self.pulses.clear();
        Ok(())
    }

    fn deliver(
        &mut self,
        network: &Network,
        time: &TimingWindow,
        delta: usize,
        events: &[Scheduled<Event>],
        queue: &mut SymbolicQueue<Event>,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        self.dirty.clear();
        let mut affected = BTreeSet::new();
        let mut superseded = BTreeSet::new();
        charge(budget, events.len().saturating_mul(2))?;
        // Qualified analog samples are posted before an equal-time timer
        // group. Process their cancellation before delivering that group.
        for event in events {
            if let Event::SourceRequest { driver, output } = event.payload
                && self.source_request(driver, output, &event.time, delta, queue)?
            {
                superseded.insert(driver);
                affected.insert(network.drivers[driver]);
            }
        }
        for event in events {
            match event.payload {
                Event::Initialize => self.dirty.extend(0..network.models.len()),
                Event::SourceRequest { .. } => {}
                Event::Pulse {
                    driver,
                    target,
                    kind,
                } => {
                    let pulse = self
                        .pulses
                        .get_mut(&driver)
                        .ok_or_else(|| SpiceError::circuit("pulse delivery lacks model state"))?;
                    pulse.deliver(kind, event.sequence)?;
                    if self.delivery.accept(driver, event.sequence)?
                        && self.drivers[driver] != target
                    {
                        self.drivers[driver] = target;
                        affected.insert(network.drivers[driver]);
                    }
                }
                Event::Drive {
                    driver,
                    target,
                    external,
                    transport,
                } => {
                    if external.is_none() && superseded.contains(&driver) {
                        continue;
                    }
                    // Exact external stimuli are prescribed physical
                    // events even if the caller posted them out of order.
                    // Transport requests suppress older pending requests.
                    let latest = !transport || self.delivery.accept(driver, event.sequence)?;
                    if latest && self.drivers[driver] != target {
                        self.drivers[driver] = target;
                        affected.insert(network.drivers[driver]);
                    }
                }
            }
        }
        for net in affected {
            let binding = &network.nets[net.0];
            charge(
                budget,
                binding
                    .drivers
                    .len()
                    .saturating_add(binding.subscribers.len()),
            )?;
            let drive = Drive::resolve_with_policy(
                binding.drivers.iter().map(|&driver| self.drivers[driver]),
                binding.resolution.unwrap_or_default(),
            );
            let previous = std::mem::replace(&mut self.nets[net.0], drive);
            if previous != drive {
                self.traces[net.0].push(WaveformRequest::new(
                    Arrival::new(previous, drive, time.clone())?,
                    EventDelta::Fixed(delta),
                ));
                self.dirty.extend(binding.subscribers.iter().copied());
            }
        }
        Ok(())
    }

    /// Return true if this source request supersedes already due
    /// deliveries. Their queue group has been extracted but not applied.
    fn source_request(
        &mut self,
        driver: usize,
        output: Output,
        time: &TimingWindow,
        delta: usize,
        queue: &mut SymbolicQueue<Event>,
    ) -> SpiceResult<bool> {
        let requested = self.requested[driver];
        if requested == Some(output.drive) {
            return Ok(false);
        }
        let delivered = self.drivers[driver];
        let inertial = output.mode == DelayMode::Inertial;
        let before = if inertial {
            delivered
        } else {
            requested.unwrap_or(delivered)
        };
        let delay = if time.bounds().maximum() == 0. {
            0.
        } else {
            output.delays.transition(before, output.drive)
        };
        self.requested[driver] = Some(output.drive);
        let supersedes = inertial || delay == 0.;
        if supersedes {
            queue.cancel(|event| matches!(event, Event::Drive { driver: prior, external: None, .. } if *prior == driver));
        }
        if delay == 0. {
            // A qualified zero-delay receiver sample participates in the
            // current physical group rather than a later model delta.
            self.drivers[driver] = output.drive;
        } else if !inertial || delivered != output.drive {
            let interval = DelayWindow::new(delay, delay)?.with_grid(output.delays.grid())?;
            let arrival = time.after(interval, Origin::independent()?)?;
            queue.post(
                arrival,
                EventDelta::Propagated {
                    cause: time.clone(),
                    parent_delta: delta,
                },
                Event::Drive {
                    driver,
                    target: output.drive,
                    external: None,
                    transport: true,
                },
            )?;
        }
        Ok(supersedes)
    }

    fn output(
        &mut self,
        model: &GuardedLogic,
        index: usize,
        driver: usize,
        time: &TimingWindow,
        delta: usize,
        queue: &mut SymbolicQueue<Event>,
    ) -> SpiceResult<()> {
        let target = self.models[index].target();
        let requested = self.requested[driver];
        if requested == Some(target) {
            return Ok(());
        }
        let delivered = self.drivers[driver];
        let pulse = model.pulse_minimum().is_some() && time.bounds().maximum() != 0.;
        let before = if pulse {
            self.pulses
                .get(&driver)
                .map_or(delivered, |pulse| pulse.tail(delivered))
        } else if model.mode() == DelayMode::Inertial {
            delivered
        } else {
            requested.unwrap_or(delivered)
        };
        let origins = self.origins[driver];
        let ordinal = self.request_ordinals[driver];
        let arrival = model.arrival(&self.models[index], time, before, |path| {
            origins.at(ordinal, path)
        })?;
        self.request_ordinals[driver] = ordinal
            .checked_add(1)
            .ok_or_else(|| SpiceError::circuit("native output request sequence overflow"))?;
        self.requested[driver] = Some(target);
        if pulse {
            if target != before {
                self.pulses.entry(driver).or_default().start(
                    driver,
                    pulse::Candidate {
                        from: before,
                        to: target,
                        since: time.clone(),
                        due: arrival,
                    },
                    delta,
                    queue,
                )?;
            }
            return Ok(());
        }
        if model.mode() == DelayMode::Inertial {
            queue.cancel(|event| matches!(event, Event::Drive { driver: prior, external: None, .. } if *prior == driver));
            if self.drivers[driver] == target {
                return Ok(());
            }
        }
        queue.post(
            arrival,
            EventDelta::Propagated {
                cause: time.clone(),
                parent_delta: delta,
            },
            Event::Drive {
                driver,
                target,
                external: None,
                transport: true,
            },
        )?;
        Ok(())
    }
}

type Frontier = GuardedFrontier<Event, State>;
type Reduction = GuardedReduction<Event, State>;

fn waveform(frontier: &Frontier, net: NetId) -> SpiceResult<GuardedWaveform> {
    Ok(GuardedWaveform::new(frontier.map_states(|state| {
        DriveTrace::new(state.trace_initial[net.0], state.traces[net.0].clone())
    })?))
}

fn possible(frontier: &Frontier, net: NetId) -> Vec<Drive> {
    frontier
        .states()
        .map(|(_, state)| {
            let drive = state.nets[net.0];
            (drive.strength, drive.logic)
        })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|(strength, logic)| Drive { logic, strength })
        .collect()
}

fn first_observation_change<V: PartialEq>(
    accepted: &Frontier,
    trial: &Frontier,
    net: NetId,
    budget: usize,
    mut observe: impl FnMut(&[Drive]) -> SpiceResult<V>,
) -> SpiceResult<Option<Real>> {
    let old = observe(&possible(accepted, net))?;
    let projection = waveform(trial, net)?.project(budget)?;
    let start = accepted.time();
    if observe(projection.possible_at(start)?)? != old {
        return Ok(Some(start));
    }
    for change in projection.changes() {
        let time = change.time();
        if time > start && time <= trial.time() && observe(change.possible())? != old {
            return Ok(Some(time));
        }
    }
    Ok(None)
}

/// A fixed native network with joint guarded transactional state.
///
/// Models must expose a symbolic logical binding. This is the native
/// event execution core; mixed-domain analog coupling is separate.
#[derive(Clone, Debug)]
pub struct GuardedEngine {
    network: Rc<Network>,
    bindings: Rc<[GuardedLogic]>,
    accepted: Frontier,
    // Observing a continuously uncertain event does not itself create a
    // causal boundary. Re-evaluate the open observation span from its
    // latest external request (or a fully settled frontier).
    observation_anchor: Option<Box<Frontier>>,
    archived_diagnostics: Rc<Vec<EventDiagnostic>>,
    limits: Limits,
}

impl GuardedEngine {
    /// Bind symbolic model laws and schedule the initial settlement.
    ///
    /// # Errors
    /// Unsupported model binding or invalid work limits.
    pub fn new(network: Network, limits: Limits) -> SpiceResult<Self> {
        Self::from_shared(Rc::new(network), limits)
    }

    pub(super) fn from_shared(network: Rc<Network>, limits: Limits) -> SpiceResult<Self> {
        if limits.delta_cycles == 0 || limits.work == 0 {
            return Err(SpiceError::circuit("zero guarded event work limit"));
        }
        let bindings = network
            .models
            .iter()
            .map(|model| {
                if model.outputs.len() != 1 {
                    return Err(SpiceError::circuit(format!(
                        "{}: unsupported guarded output schema",
                        model.name
                    )));
                }
                model.kernel.guarded_logic().ok_or_else(|| {
                    SpiceError::circuit(format!("{}: no native guarded timing law", model.name))
                })
            })
            .collect::<SpiceResult<Vec<_>>>()?;
        let mut accepted = Frontier::new(State::new(&network, &bindings)?);
        accepted.announce(&TimingWindow::exact(0.)?, Event::Initialize, limits.work)?;
        Ok(Self {
            network,
            bindings: bindings.into(),
            accepted,
            observation_anchor: None,
            archived_diagnostics: Rc::new(Vec::new()),
            limits,
        })
    }

    /// Last accepted observation time.
    #[must_use = "the accepted horizon determines causal scheduling"]
    pub const fn time(&self) -> Real {
        self.accepted.time()
    }

    /// Read the actual resolved net value in every feasible realization.
    ///
    /// # Errors
    /// Unknown net.
    pub fn value(&self, net: NetId) -> SpiceResult<Guarded<Drive>> {
        self.network.check_net(net)?;
        self.accepted.map_states(|state| Ok(state.nets[net.0]))
    }

    /// Last requested drive of an external output source in each branch.
    /// This is distinct from its possibly delayed physical delivery.
    ///
    /// # Errors
    /// Unknown source.
    pub fn requested(&self, source: SourceId) -> SpiceResult<Guarded<Drive>> {
        let driver = *self
            .network
            .sources
            .get(source.0)
            .ok_or_else(|| SpiceError::circuit("unknown digital source"))?;
        self.accepted
            .map_states(|state| Ok(state.requested[driver].unwrap_or(state.drivers[driver])))
    }

    /// Preview the first change in an observable function of the exact
    /// possible drive set, not the next potentially deliverable instant.
    ///
    /// # Errors
    /// Unknown net, invalid horizon, execution or projection failure.
    pub fn preview_observation<V: PartialEq>(
        &self,
        net: NetId,
        horizon: Real,
        observe: impl FnMut(&[Drive]) -> SpiceResult<V>,
    ) -> SpiceResult<Option<Real>> {
        self.network.check_net(net)?;
        let mut trial = self.accepted.clone();
        self.advance_frontier(&mut trial, horizon)?;
        first_observation_change(&self.accepted, &trial, net, self.limits.work, observe)
    }

    fn advance_frontier(&self, frontier: &mut Frontier, time: Real) -> SpiceResult<Stats> {
        let mut stats = Stats::default();
        frontier.advance_to(
            time,
            self.limits.work,
            self.limits.delta_cycles,
            |time, delta, events, reduction, budget| {
                stats.events += events.len();
                stats.rounds += 1;
                self.group(time, delta, events, reduction, budget, &mut stats)
            },
        )?;
        Ok(stats)
    }

    pub(super) fn next_event_bound(&self) -> Option<Real> {
        self.accepted.next_lower_bound()
    }

    pub(super) fn source_unused(&self, driver: usize) -> bool {
        self.accepted.states().all(|(_, state)| state.drivers[driver] == Drive::default())
            && !self.accepted.any_pending(|event| matches!(event,
                Event::Drive { driver: id, .. } | Event::SourceRequest { driver: id, .. } if *id == driver))
    }

    pub(super) fn request_driver(
        &mut self,
        driver: usize,
        time: Real,
        output: Output,
    ) -> SpiceResult<()> {
        post_source_request(&mut self.accepted, driver, time, output, self.limits.work)?;
        // An external request can depend on the accepted observation.
        // Freeze that causal cut, including already settled equal-time
        // groups, before replaying another observation-only span.
        self.observation_anchor = None;
        Ok(())
    }

    pub(super) fn advance_observation(
        &mut self,
        end: Real,
        previous: &[Drive],
    ) -> SpiceResult<ObservedAdvance> {
        let start = self.time();
        if end < start {
            return Err(SpiceError::circuit("digital observation runs backwards"));
        }
        let mut frontier = if let Some(anchor) = &self.observation_anchor {
            anchor.as_ref().clone()
        } else {
            let mut anchor = self.accepted.clone();
            anchor.edit_states(|state| {
                state.clear_traces();
                Ok(())
            })?;
            anchor
        };
        let anchor = frontier.clone();
        let cumulative = self.advance_frontier(&mut frontier, end)?;
        // The same physical work can be replayed as a continuous timing
        // interval is observed. Count actual computation, including replay,
        // but do not append duplicate diagnostic occurrences.
        let stats = cumulative;
        let (nets, changes) = project_changes(&frontier, start, previous, self.limits.work)?;
        let mut diagnostics = self.archived_diagnostics.as_ref().clone();
        diagnostics.extend(summarize_diagnostics(&frontier, self.limits.work)?);
        if frontier.is_quiet() {
            // Diagnostics are complete at quiescence. Preserve their
            // certainty and occurrence information separately from the
            // live state, before forgetting a uniform joint partition.
            frontier.edit_states(|state| {
                state.clear_traces();
                state.diagnostics.clear();
                Ok(())
            })?;
            frontier.collapse_quiet(State::equivalent_live, State::reset_delivery)?;
            self.archived_diagnostics = Rc::new(diagnostics.clone());
            self.observation_anchor = None;
        } else {
            self.observation_anchor = Some(Box::new(anchor));
        }
        self.accepted = frontier;
        Ok(ObservedAdvance {
            nets,
            changes,
            diagnostics,
            stats,
        })
    }

    /// Retain the joint branch predicates on accepted timing diagnostics.
    ///
    /// # Errors
    /// Failure to construct the diagnostic observation.
    pub fn diagnostics(&self) -> SpiceResult<Guarded<Vec<GuardedDiagnostic>>> {
        self.accepted
            .map_states(|state| Ok(state.diagnostics.clone()))
    }

    /// Start a disposable simulation transaction.
    pub fn trial(&mut self) -> GuardedTrial<'_> {
        let frontier = self.accepted.clone();
        GuardedTrial {
            engine: self,
            frontier,
            failed: false,
        }
    }

    fn group(
        &self,
        time: &TimingWindow,
        delta: usize,
        events: &[Scheduled<Event>],
        reduction: &mut Reduction,
        budget: &mut usize,
        stats: &mut Stats,
    ) -> SpiceResult<()> {
        reduction.apply(budget, |_, queue, state, budget| {
            state.deliver(&self.network, time, delta, events, queue, budget)
        })?;
        let dirty: BTreeSet<_> = reduction
            .states()
            .flat_map(|state| state.dirty.iter().copied())
            .collect();
        for index in dirty {
            stats.evaluations += self.evaluate(index, time, delta, reduction, budget)?;
        }
        Ok(())
    }

    fn evaluate(
        &self,
        index: usize,
        time: &TimingWindow,
        delta: usize,
        reduction: &mut Reduction,
        budget: &mut usize,
    ) -> SpiceResult<usize> {
        let instance = &self.network.models[index];
        let binding = &self.bindings[index];
        reduction.apply(budget, |_, _, state, budget| {
            if state.dirty.contains(&index) {
                charge(budget, instance.inputs.len().saturating_add(1))?;
                let inputs = instance
                    .inputs
                    .iter()
                    .map(|net| state.nets[net.0])
                    .collect::<Vec<_>>();
                binding.prepare(
                    &mut state.models[index],
                    time.bounds().maximum() == 0.,
                    time,
                    &inputs,
                )?;
            }
            Ok(())
        })?;
        self.refine_checks(index, time, delta, reduction, budget)?;
        reduction.apply(budget, |_, _, state, _| {
            if state.dirty.contains(&index) {
                binding.resolve(&mut state.models[index], time.bounds().maximum() == 0.)?;
            }
            Ok(())
        })?;
        if let Some(minimum) = binding.pulse_minimum() {
            self.refine_pulse(index, time, delta, minimum, reduction, budget)?;
        }
        let evaluated = reduction
            .states()
            .filter(|state| state.dirty.contains(&index))
            .count();
        reduction.apply(budget, |_, queue, state, _| {
            if state.dirty.remove(&index) {
                state.output(binding, index, instance.outputs[0], time, delta, queue)?;
            }
            Ok(())
        })?;
        Ok(evaluated)
    }

    fn refine_pulse(
        &self,
        index: usize,
        time: &TimingWindow,
        delta: usize,
        minimum: Real,
        reduction: &mut Reduction,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        let driver = self.network.models[index].outputs[0];
        reduction.split(
            budget,
            |state| {
                if !state.dirty.contains(&index)
                    || state.requested[driver] == Some(state.models[index].target())
                {
                    return Ok(None);
                }
                state
                    .pulses
                    .get(&driver)
                    .map_or_else(|| Ok(None), |pulse| pulse.predicate(time, minimum))
            },
            |_, qualified, queue, state, _| {
                state
                    .pulses
                    .get_mut(&driver)
                    .ok_or_else(|| SpiceError::circuit("missing pulse state"))?
                    .reverse(driver, time, delta, qualified, queue)
            },
        )
    }

    fn refine_checks(
        &self,
        index: usize,
        time: &TimingWindow,
        delta: usize,
        reduction: &mut Reduction,
        budget: &mut usize,
    ) -> SpiceResult<()> {
        let count = reduction
            .states()
            .filter(|state| state.dirty.contains(&index))
            .map(|state| state.models[index].check_count())
            .max()
            .unwrap_or(0);
        for check in 0..count {
            reduction.split(
                budget,
                |state| {
                    if state.dirty.contains(&index) {
                        state.models[index].predicate(time, check)
                    } else {
                        Ok(None)
                    }
                },
                |_, violation, _, state, _| {
                    if violation {
                        let violation = self.bindings[index].violation(
                            &mut state.models[index],
                            time,
                            check,
                        )?;
                        state.diagnostics.push(GuardedDiagnostic {
                            model: self.network.models[index].name.clone(),
                            delta,
                            violation,
                        });
                    }
                    Ok(())
                },
            )?;
        }
        Ok(())
    }
}

fn post_source_request(
    frontier: &mut Frontier,
    driver: usize,
    time: Real,
    output: Output,
    budget: usize,
) -> SpiceResult<()> {
    frontier.announce(
        &TimingWindow::exact(time)?,
        Event::SourceRequest { driver, output },
        budget,
    )
}

fn check_acceptance(frontier: &Frontier) -> SpiceResult<()> {
    if let Some(violation) = frontier
        .states()
        .flat_map(|(_, state)| &state.diagnostics)
        .find(|diagnostic| diagnostic.violation.fatal)
    {
        return Err(SpiceError::circuit(format!(
            "{}: feasible {} violation",
            violation.model, violation.violation.kind
        )));
    }
    Ok(())
}

#[derive(Debug)]
pub(super) struct ObservedAdvance {
    pub(super) nets: Vec<Drive>,
    pub(super) changes: Vec<Change>,
    pub(super) diagnostics: Vec<EventDiagnostic>,
    pub(super) stats: Stats,
}

fn display_drive(possible: &[Drive], previous: Drive) -> Drive {
    if let [drive] = possible {
        return *drive;
    }
    if let [low, high] = possible
        && low.logic == Logic::Zero
        && high.logic == Logic::One
        && low.strength == high.strength
    {
        let logic = match previous.logic {
            Logic::Zero | Logic::Rising => Logic::Rising,
            Logic::One | Logic::Falling => Logic::Falling,
            Logic::Unknown => Logic::Unknown,
        };
        return Drive {
            logic,
            strength: low.strength,
        };
    }
    Drive {
        logic: Logic::Unknown,
        strength: possible
            .iter()
            .map(|drive| drive.strength)
            .max()
            .unwrap_or_default(),
    }
}

fn project_changes(
    frontier: &Frontier,
    start: Real,
    previous: &[Drive],
    budget: usize,
) -> SpiceResult<(Vec<Drive>, Vec<Change>)> {
    let mut nets = previous.to_vec();
    let mut changes = Vec::new();
    for (index, current) in nets.iter_mut().enumerate() {
        if frontier
            .states()
            .all(|(_, state)| state.traces[index].is_empty())
        {
            continue;
        }
        let net = NetId(index);
        let projection = waveform(frontier, net)?.project(budget)?;
        for change in projection.changes() {
            if change.time() < start || change.time() > frontier.time() {
                continue;
            }
            let drive = display_drive(change.possible(), *current);
            if drive != *current {
                *current = drive;
                changes.push(Change {
                    time: change.time(),
                    delta: 0,
                    net,
                    drive,
                });
            }
        }
    }
    changes.sort_by(|a, b| a.time.total_cmp(&b.time).then_with(|| a.net.cmp(&b.net)));
    Ok((nets, changes))
}

struct DiagnosticSummary {
    representative: GuardedDiagnostic,
    branches: BTreeSet<usize>,
    elapsed: super::timing::Bounds,
}

impl DiagnosticSummary {
    fn matches(&self, other: &GuardedDiagnostic, budget: usize) -> SpiceResult<bool> {
        let a = &self.representative;
        let b = other;
        if a.model != b.model
            || a.delta != b.delta
            || a.violation.kind != b.violation.kind
            || a.violation.input != b.violation.input
            || a.violation.minimum.to_bits() != b.violation.minimum.to_bits()
            || a.violation.fatal != b.violation.fatal
        {
            return Ok(false);
        }
        let relative = a.violation.time.relative_to(&b.violation.time, budget)?;
        Ok(relative.is_exact() && relative.minimum() == 0.)
    }

    fn into_diagnostic(self, total: usize) -> EventDiagnostic {
        let representative = self.representative;
        let violation = representative.violation;
        EventDiagnostic {
            model: representative.model,
            time: violation.time.bounds().minimum(),
            delta: representative.delta,
            detail: DiagnosticDetail::Timing(ModelDiagnostic {
                fatal: violation.fatal,
                kind: violation.kind,
                input: violation.input,
                elapsed: self.elapsed.minimum(),
                maximum_elapsed: self.elapsed.maximum(),
                certainty: if self.branches.len() == total {
                    super::timing::Certainty::DefiniteViolation
                } else {
                    super::timing::Certainty::PossibleViolation
                },
                minimum: violation.minimum,
            }),
        }
    }
}

fn summarize_diagnostics(frontier: &Frontier, budget: usize) -> SpiceResult<Vec<EventDiagnostic>> {
    let mut summaries = Vec::<DiagnosticSummary>::new();
    let total = frontier.states().count();
    for (branch, (_, state)) in frontier.states().enumerate() {
        for diagnostic in &state.diagnostics {
            let elapsed = diagnostic
                .violation
                .time
                .relative_to(&diagnostic.violation.previous, budget)?;
            let mut matching = None;
            for summary in &mut summaries {
                if summary.matches(diagnostic, budget)? {
                    matching = Some(summary);
                    break;
                }
            }
            if let Some(summary) = matching {
                summary.branches.insert(branch);
                summary.elapsed = super::timing::Bounds::new(
                    summary.elapsed.minimum().min(elapsed.minimum()),
                    summary.elapsed.maximum().max(elapsed.maximum()),
                )?;
            } else {
                summaries.push(DiagnosticSummary {
                    representative: diagnostic.clone(),
                    branches: BTreeSet::from([branch]),
                    elapsed,
                });
            }
        }
    }
    let mut result = summaries
        .into_iter()
        .map(|summary| summary.into_diagnostic(total))
        .collect::<Vec<_>>();
    result.sort_by(|a, b| {
        a.time
            .total_cmp(&b.time)
            .then_with(|| a.delta.cmp(&b.delta))
            .then_with(|| a.model.cmp(&b.model))
    });
    Ok(result)
}

/// Disposable symbolic event transaction.
pub struct GuardedTrial<'a> {
    engine: &'a mut GuardedEngine,
    frontier: Frontier,
    failed: bool,
}

impl GuardedTrial<'_> {
    fn schedule_request(
        &mut self,
        source: SourceId,
        time: &TimingWindow,
        drive: Drive,
        transport: bool,
    ) -> SpiceResult<GuardedEventId> {
        if self.failed {
            return Err(SpiceError::circuit("invalid guarded source request"));
        }
        if time.bounds().minimum() == 0. && !time.bounds().is_exact() {
            return Err(SpiceError::circuit(
                "causal uncertainty starts before initial settlement",
            ));
        }
        let driver = *self
            .engine
            .network
            .sources
            .get(source.0)
            .ok_or_else(|| SpiceError::circuit("unknown digital source"))?;
        let identity = external_identity()?;
        self.frontier.announce(
            time,
            Event::Drive {
                driver,
                target: drive,
                external: Some(identity),
                transport,
            },
            self.engine.limits.work,
        )?;
        Ok(GuardedEventId(identity))
    }

    /// Schedule a prescribed external physical event.
    ///
    /// # Errors
    /// Invalid source, drive, or physical time.
    pub fn schedule(
        &mut self,
        source: SourceId,
        time: Real,
        drive: Drive,
    ) -> SpiceResult<GuardedEventId> {
        self.schedule_request(source, &TimingWindow::exact(time)?, drive, false)
    }

    /// Schedule a transport request at a bounded physical arrival time.
    /// Unlike prescribed physical stimuli, a newer delivered transport
    /// request supersedes older undelivered transport requests.
    ///
    /// # Errors
    /// Invalid source, drive, or causal time.
    pub fn schedule_window(
        &mut self,
        source: SourceId,
        time: &TimingWindow,
        drive: Drive,
    ) -> SpiceResult<GuardedEventId> {
        self.schedule_request(source, time, drive, true)
    }

    /// Post a sampled source output through the native delay and
    /// cancellation law. Use a dedicated source for this request stream.
    /// Posting before advancement gives a qualified sample precedence over
    /// an equal-time pending timer; posting after advancement is a later delta.
    ///
    /// # Errors
    /// Invalid source, target or time, or failed trial.
    pub fn request(&mut self, source: SourceId, time: Real, output: Output) -> SpiceResult<()> {
        if self.failed {
            return Err(SpiceError::circuit("invalid guarded source output"));
        }
        let driver = *self
            .engine
            .network
            .sources
            .get(source.0)
            .ok_or_else(|| SpiceError::circuit("unknown digital source"))?;
        post_source_request(
            &mut self.frontier,
            driver,
            time,
            output,
            self.engine.limits.work,
        )
    }

    /// Cancel a request only while it is pending in every feasible branch.
    ///
    /// # Errors
    /// Failure to update the joint pending-event partition.
    pub fn cancel(&mut self, id: GuardedEventId) -> SpiceResult<bool> {
        self.frontier.cancel_pending(|event| matches!(event, Event::Drive { external: Some(identity), .. } if *identity == id.0))
    }

    /// Settle all physical event groups through the observation horizon.
    ///
    /// # Errors
    /// Invalid time, model failure, or exhausted event work.
    pub fn advance_to(&mut self, time: Real) -> SpiceResult<()> {
        if self.failed {
            return Err(SpiceError::circuit("guarded trial already failed"));
        }
        let result = self
            .engine
            .advance_frontier(&mut self.frontier, time)
            .map(|_| ());
        self.failed = result.is_err();
        result
    }

    /// Actual provisional drive under each feasible origin assignment.
    ///
    /// # Errors
    /// Unknown net.
    pub fn value(&self, net: NetId) -> SpiceResult<Guarded<Drive>> {
        self.engine.network.check_net(net)?;
        self.frontier.map_states(|state| Ok(state.nets[net.0]))
    }

    /// Physical net traces over this trial's accepted-start-to-horizon interval.
    /// Guarded projection can derive observable boundaries without feeding
    /// projected values back into the event engine.
    ///
    /// # Errors
    /// Unknown net or invalid waveform.
    pub fn waveform(&self, net: NetId) -> SpiceResult<GuardedWaveform> {
        self.engine.network.check_net(net)?;
        waveform(&self.frontier, net)
    }

    /// First change to an observable target over the already advanced trial.
    ///
    /// # Errors
    /// Unknown net, invalid projection, or observation failure.
    pub fn first_observation_change<V: PartialEq>(
        &self,
        net: NetId,
        observe: impl FnMut(&[Drive]) -> SpiceResult<V>,
    ) -> SpiceResult<Option<Real>> {
        self.engine.network.check_net(net)?;
        first_observation_change(
            &self.engine.accepted,
            &self.frontier,
            net,
            self.engine.limits.work,
            observe,
        )
    }

    /// Timing checks in the disposable event state.
    ///
    /// # Errors
    /// Failure to construct the diagnostic observation.
    pub fn diagnostics(&self) -> SpiceResult<Guarded<Vec<GuardedDiagnostic>>> {
        self.frontier
            .map_states(|state| Ok(state.diagnostics.clone()))
    }

    /// Accept the complete joint state at the trial's observation horizon.
    ///
    /// # Errors
    /// Failed advance or a feasible fatal timing violation.
    pub fn commit(mut self) -> SpiceResult<()> {
        if self.failed {
            return Err(SpiceError::circuit("cannot commit failed guarded trial"));
        }
        check_acceptance(&self.frontier)?;
        self.frontier.edit_states(|state| {
            state.clear_traces();
            Ok(())
        })?;
        self.engine.accepted = self.frontier;
        self.engine.observation_anchor = None;
        Ok(())
    }
}

/// Schedule two crossing input transitions for the joint-timing witnesses.
#[cfg(test)]
pub(crate) fn crossing_inputs(
    trial: &mut GuardedTrial<'_>,
    first: SourceId,
    second: SourceId,
    second_initial: Logic,
) -> SpiceResult<Origin> {
    let origin = Origin::shared(0);
    trial.schedule(first, 0., Drive::strong(Logic::Zero))?;
    trial.schedule(second, 0., Drive::strong(second_initial))?;
    trial.schedule_window(
        first,
        &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
        Drive::strong(Logic::One),
    )?;
    trial.schedule(second, 2., Drive::strong(second_initial.invert()))?;
    Ok(origin)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::digital::timing::{DelayWindow, Origin};
    use crate::devices::code_model::{Delays, Gate, GateKind, WindowDelays};
    use std::collections::BTreeMap;

    #[test]
    fn optional_hazard_reconverges_without_projected_phase_feedback() -> SpiceResult<()> {
        let mut network = Network::default();
        let a = network.add_net();
        let b = network.add_net();
        let pulse = network.add_net();
        let reconverged = network.add_net();
        let input_a = network.add_source(a)?;
        let input_b = network.add_source(b)?;
        let zero = DelayWindow::new(0., 0.)?;
        network.add_model(
            GuardedLogic::gate(
                GateKind::And,
                2,
                WindowDelays::binary(zero, zero),
                DelayMode::Transport,
            )?,
            &[a, b],
            &[pulse],
        )?;
        network.add_model(
            Gate::new(GateKind::Xor, 2, Delays::new(0., 0.)?, DelayMode::Transport)?,
            &[pulse, pulse],
            &[reconverged],
        )?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let mut trial = engine.trial();
        let origin = crossing_inputs(&mut trial, input_a, input_b, Logic::One)?;
        trial.advance_to(1.5)?;
        for (fraction, expected) in [(0., high), (1., low)] {
            let origins = BTreeMap::from([(origin, fraction)]);
            assert_eq!(*trial.value(pulse)?.realize(&origins, 100_000)?, expected);
            assert_eq!(*trial.value(reconverged)?.realize(&origins, 100_000)?, low);
        }
        trial.advance_to(4.)?;
        let projected = trial.waveform(pulse)?.project(1_000_000)?;
        assert_eq!(projected.possible_at(1.5)?, [low, high]);
        assert_eq!(projected.possible_at(2.)?, [low]);
        assert_eq!(
            trial
                .waveform(reconverged)?
                .project(1_000_000)?
                .possible_at(1.5)?,
            [low]
        );
        trial.commit()?;
        Ok(())
    }

    #[test]
    fn branch_local_resolution_and_inertial_pending_requests() -> SpiceResult<()> {
        let mut network = Network::default();
        let bus = network.add_net();
        let output = network.add_net();
        let pull = network.add_source(bus)?;
        let source = network.add_source(bus)?;
        network.add_model(
            Gate::new(
                GateKind::Buffer,
                1,
                Delays::new(2., 2.)?,
                DelayMode::Inertial,
            )?,
            &[bus],
            &[output],
        )?;
        let low = Drive::strong(Logic::Zero);
        let weak_low = Drive {
            logic: Logic::Zero,
            strength: crate::devices::code_model::Strength::RESISTIVE,
        };
        let high = Drive::strong(Logic::One);
        let origin = Origin::shared(1);
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let mut trial = engine.trial();
        trial.schedule(pull, 0., weak_low)?;
        trial.schedule(source, 0., Drive::default())?;
        trial.schedule_window(
            source,
            &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
            high,
        )?;
        trial.schedule(source, 4., Drive::default())?;
        trial.advance_to(3.5)?;
        for (fraction, expected) in [(0., high), (1., low)] {
            let origins = BTreeMap::from([(origin, fraction)]);
            assert_eq!(*trial.value(bus)?.realize(&origins, 100_000)?, high);
            assert_eq!(*trial.value(output)?.realize(&origins, 100_000)?, expected);
        }
        trial.commit()?;
        let mut trial = engine.trial();
        trial.advance_to(6.)?;
        assert!(
            trial
                .value(output)?
                .branches()
                .all(|(_, drive)| *drive == low)
        );
        trial.commit()?;
        Ok(())
    }

    #[test]
    fn qualified_receiver_sample_cancels_same_time_timer_before_delivery() -> SpiceResult<()> {
        let mut network = Network::default();
        let net = network.add_net();
        let source = network.add_source(net)?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let output = |drive, delay| -> SpiceResult<Output> {
            Ok(Output {
                drive,
                delays: Delays::new(delay, delay)?,
                mode: DelayMode::Inertial,
            })
        };
        let mut trial = engine.trial();
        trial.request(source, 0., output(low, 0.)?)?;
        trial.request(source, 1., output(high, 2.)?)?;
        trial.advance_to(2.)?;
        trial.commit()?;
        assert!(
            engine
                .requested(source)?
                .branches()
                .all(|(_, drive)| *drive == high)
        );
        assert!(
            engine
                .value(net)?
                .branches()
                .all(|(_, drive)| *drive == low)
        );
        let mut trial = engine.trial();
        trial.request(source, 3., output(low, 0.)?)?;
        trial.advance_to(3.)?;
        assert!(trial.value(net)?.branches().all(|(_, drive)| *drive == low));
        assert!(
            trial
                .waveform(net)?
                .traces()
                .branches()
                .all(|(_, trace)| trace.requests().is_empty())
        );
        drop(trial);
        let mut trial = engine.trial();
        trial.advance_to(3.)?;
        assert!(
            trial
                .value(net)?
                .branches()
                .all(|(_, drive)| *drive == high)
        );
        trial.request(source, 3., output(low, 0.)?)?;
        trial.advance_to(3.)?;
        assert!(
            trial
                .waveform(net)?
                .traces()
                .branches()
                .all(|(_, trace)| trace.requests().len() == 2)
        );
        trial.commit()?;
        Ok(())
    }

    #[test]
    fn observable_preview_skips_interior_uncertainty_and_electrically_equal_changes()
    -> SpiceResult<()> {
        let mut network = Network::default();
        let net = network.add_net();
        let source = network.add_source(net)?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let origin = Origin::shared(0);
        let mut trial = engine.trial();
        trial.schedule(source, 0., low)?;
        trial.schedule_window(
            source,
            &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
            high,
        )?;
        trial.advance_to(1.5)?;
        trial.commit()?;
        let observe = |drives: &[Drive]| -> SpiceResult<Logic> {
            Ok(if drives.len() == 1 {
                drives[0].logic
            } else {
                Logic::Unknown
            })
        };
        assert_eq!(engine.preview_observation(net, 5., observe)?, Some(3.));
        assert_eq!(engine.preview_observation(net, 5., |_| Ok(0_u8))?, None);
        assert!(
            engine
                .value(net)?
                .branches()
                .any(|(_, drive)| *drive == low)
        );
        assert!(
            engine
                .value(net)?
                .branches()
                .any(|(_, drive)| *drive == high)
        );
        assert_eq!(engine.time(), 1.5);
        Ok(())
    }

    #[test]
    fn repeated_observations_do_not_create_causal_partitions() -> SpiceResult<()> {
        let mut network = Network::default();
        let input = network.add_net();
        let middle = network.add_net();
        let output = network.add_net();
        let source = network.add_source(input)?;
        for (from, to, max) in [(input, middle, 3.), (middle, output, 2.)] {
            let delay = DelayWindow::new(1., max)?;
            network.add_model(
                GuardedLogic::gate(
                    GateKind::Buffer,
                    1,
                    WindowDelays::binary(delay, delay),
                    DelayMode::Transport,
                )?,
                &[from],
                &[to],
            )?;
        }
        let driver = network.sources[source.0];
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let delays = Delays::new(0., 0.)?;
        let sample = |drive| Output {
            drive,
            delays,
            mode: DelayMode::Transport,
        };
        engine.request_driver(driver, 0., sample(low))?;
        let mut nets = engine.advance_observation(0., &[Drive::default(); 3])?.nets;
        engine.request_driver(driver, 1., sample(high))?;
        let mut maximum_branches = 0;
        for i in 0..=200 {
            let time = 1. + f64::from(i) / 25.;
            nets = engine.advance_observation(time, &nets)?.nets;
            let expected = if time < 3. {
                Logic::Zero
            } else if time < 6. {
                Logic::Rising
            } else {
                Logic::One
            };
            assert_eq!(nets[output.0].logic, expected, "observation at {time}");
            maximum_branches = maximum_branches.max(engine.accepted.states().count());
        }
        assert!(maximum_branches <= 4, "{maximum_branches} distinct states");
        assert_eq!(engine.accepted.states().count(), 1);
        assert!(engine.observation_anchor.is_none());
        Ok(())
    }

    #[test]
    fn native_delay_request_identity_survives_observation_partition() -> SpiceResult<()> {
        let mut network = Network::default();
        let input = network.add_net();
        let output = network.add_net();
        let source = network.add_source(input)?;
        let delay = DelayWindow::new(1., 2.)?;
        network.add_model(
            GuardedLogic::gate(
                GateKind::Buffer,
                1,
                WindowDelays::binary(delay, delay),
                DelayMode::Transport,
            )?,
            &[input],
            &[output],
        )?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let mut trial = engine.trial();
        trial.schedule(source, 0., low)?;
        let time = TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, Origin::shared(77))?;
        trial.schedule_window(source, &time, high)?;
        trial.advance_to(2.)?;
        trial.advance_to(10.)?;
        let waveform = trial.waveform(output)?;
        let arrivals = waveform
            .traces()
            .branches()
            .map(|(_, trace)| {
                trace
                    .requests()
                    .last()
                    .expect("delivered rising edge")
                    .arrival()
                    .window()
            })
            .collect::<Vec<_>>();
        assert!(arrivals.len() > 1);
        for window in &arrivals[1..] {
            let relative = window.relative_to(arrivals[0], 10_000)?;
            assert!(
                relative.is_exact() && relative.minimum() == 0.,
                "{relative:?}"
            );
        }
        trial.commit()?;
        Ok(())
    }
}
