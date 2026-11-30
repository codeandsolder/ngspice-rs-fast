//! Native event execution over a joint timing domain. Every feasible
//! branch owns its model memory, actual drivers, resolved nets and queue.
//! Projected waveforms are observations only, never logical inputs.

use super::timing::{
    Arrival, DeliveryHistory, DriveTrace, EventDelta, Guarded, GuardedFrontier, GuardedReduction,
    GuardedWaveform, Scheduled, SymbolicQueue, TimingWindow, WaveformRequest, charge,
};
use super::{Limits, NetId, Network, SourceId, external_identity};
use crate::devices::code_model::{
    DelayMode, Drive, GuardedLogic, GuardedLogicState, GuardedTimingViolation, Logic,
};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug)]
enum Event {
    Initialize,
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
    nets: Vec<Drive>,
    models: Vec<GuardedLogicState>,
    dirty: BTreeSet<usize>,
    diagnostics: Vec<GuardedDiagnostic>,
    trace_initial: Vec<Drive>,
    traces: Vec<Vec<WaveformRequest>>,
}

impl State {
    fn new(network: &Network, bindings: &[GuardedLogic]) -> Self {
        let drivers = network.drivers.len();
        let nets = network.nets.len();
        Self {
            drivers: vec![Drive::default(); drivers],
            requested: vec![None; drivers],
            delivery: DeliveryHistory::new(drivers),
            nets: vec![Drive::default(); nets],
            models: bindings.iter().map(GuardedLogic::initial_state).collect(),
            dirty: BTreeSet::new(),
            diagnostics: Vec::new(),
            trace_initial: vec![Drive::default(); nets],
            traces: vec![Vec::new(); nets],
        }
    }

    fn clear_traces(&mut self) {
        self.trace_initial.clone_from(&self.nets);
        for trace in &mut self.traces {
            trace.clear();
        }
    }

    fn deliver(
        &mut self,
        network: &Network,
        time: &TimingWindow,
        delta: usize,
        events: &[Scheduled<Event>],
        budget: &mut usize,
    ) -> SpiceResult<()> {
        self.dirty.clear();
        let mut affected = BTreeSet::new();
        charge(budget, events.len())?;
        for event in events {
            match event.payload {
                Event::Initialize => self.dirty.extend(0..network.models.len()),
                Event::Drive {
                    driver,
                    target,
                    transport,
                    ..
                } => {
                    let latest = !transport || self.delivery.accept(driver, event.sequence)?;
                    // Exact external stimuli are prescribed physical
                    // events even if the caller posted them out of order.
                    // Transport requests suppress older pending requests.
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
            let drive = Drive::resolve_with_margin(
                binding.drivers.iter().map(|&driver| self.drivers[driver]),
                binding.margin.unwrap_or(std::num::NonZeroU8::MIN),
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

    fn output(
        &mut self,
        model: &GuardedLogic,
        index: usize,
        driver: usize,
        time: &TimingWindow,
        delta: usize,
        queue: &mut SymbolicQueue<Event>,
    ) -> SpiceResult<()> {
        let initial = time.bounds().maximum() == 0.;
        let Some((target, arrival)) = model.finish(
            &mut self.models[index],
            initial,
            time,
            self.drivers[driver],
            self.requested[driver],
        )?
        else {
            return Ok(());
        };
        self.requested[driver] = Some(target);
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

/// A fixed native network with joint guarded transactional state.
///
/// Models must expose a symbolic logical binding. This is the native
/// event execution core; mixed-domain analog coupling is separate.
#[derive(Debug)]
pub struct GuardedEngine {
    network: Network,
    bindings: Vec<GuardedLogic>,
    accepted: Frontier,
    limits: Limits,
}

impl GuardedEngine {
    /// Bind symbolic model laws and schedule the initial settlement.
    ///
    /// # Errors
    /// Unsupported model binding or invalid work limits.
    pub fn new(network: Network, limits: Limits) -> SpiceResult<Self> {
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
        let mut accepted = Frontier::new(State::new(&network, &bindings));
        accepted.announce(&TimingWindow::exact(0.)?, Event::Initialize, limits.work)?;
        Ok(Self {
            network,
            bindings,
            accepted,
            limits,
        })
    }

    /// Last accepted observation time.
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
    ) -> SpiceResult<()> {
        reduction.apply(budget, |_, _, state, budget| {
            state.deliver(&self.network, time, delta, events, budget)
        })?;
        let dirty: BTreeSet<_> = reduction
            .states()
            .flat_map(|state| state.dirty.iter().copied())
            .collect();
        for index in dirty {
            self.evaluate(index, time, delta, reduction, budget)?;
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
    ) -> SpiceResult<()> {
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
        reduction.apply(budget, |_, queue, state, _| {
            if state.dirty.remove(&index) {
                state.output(binding, index, instance.outputs[0], time, delta, queue)?;
            }
            Ok(())
        })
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
        if self.failed || matches!(drive.logic, Logic::Rising | Logic::Falling) {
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
        let result = self.frontier.advance_to(
            time,
            self.engine.limits.work,
            self.engine.limits.delta_cycles,
            |time, delta, events, reduction, budget| {
                self.engine.group(time, delta, events, reduction, budget)
            },
        );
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
        Ok(GuardedWaveform::new(self.frontier.map_states(|state| {
            DriveTrace::new(state.trace_initial[net.0], state.traces[net.0].clone())
        })?))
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
        if let Some(violation) = self
            .frontier
            .states()
            .flat_map(|(_, state)| &state.diagnostics)
            .find(|diagnostic| diagnostic.violation.fatal)
        {
            return Err(SpiceError::circuit(format!(
                "{}: feasible {} violation",
                violation.model, violation.violation.kind
            )));
        }
        self.frontier.edit_states(|state| {
            state.clear_traces();
            Ok(())
        })?;
        self.engine.accepted = self.frontier;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::digital::timing::{DelayWindow, Origin};
    use crate::devices::code_model::{Delays, Gate, GateKind, WindowDelays, WindowGate};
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
            WindowGate::new(GateKind::And, 2, WindowDelays::binary(zero, zero))?,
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
        let origin = Origin::shared(0);
        let mut trial = engine.trial();
        trial.schedule(input_a, 0., low)?;
        trial.schedule(input_b, 0., high)?;
        trial.schedule_window(
            input_a,
            &TimingWindow::exact(0.)?.after(DelayWindow::new(1., 3.)?, origin)?,
            high,
        )?;
        trial.schedule(input_b, 2., low)?;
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
}
