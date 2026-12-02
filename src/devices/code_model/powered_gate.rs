//! A supply-referenced logic receiver and complementary physical rail network.
//! The material kernel owns only the instantaneous branch conductances.
mod state;
use super::GateKind;
use super::phase_ramp::PhaseTiming;
use super::rail_output::{RailOutputMaterial, RailOutputNetwork};
use super::source::{SourceModel, analog_pair, numeric_scalar};
use crate::devices::models::{ModelContext, PreparationKey, ResolvedModel};
use crate::devices::noise::{DeviceNoise, NoiseContext, NoiseFamily, NoiseSource};
use crate::devices::state::BinaryEventQueue;
use crate::devices::traits::{
    ChargeContext, ConvergenceContext, DeviceTransientEvents, InitialVoltageStorage,
    PhysicalChargeHistory, TransientEventContext,
};
use crate::devices::{AnalysisMode, Device, LinearContext, StampContext};
use crate::maths::Vector;
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use state::{Candidate, MAX_INPUTS, MAX_SLOTS, Sample, State};

#[derive(Clone, Copy, Debug)]
struct Material {
    output: RailOutputMaterial,
    kind: GateKind,
    timing: PhaseTiming,
    minimum_supply: Real,
    tolerance: Real,
    threshold: Option<Real>,
    initial: Option<bool>,
}

const DEFAULT_EVENT_TOLERANCE: Real = 10e-12;

impl Material {
    fn compile(card: &ModelCard) -> SpiceResult<Self> {
        SourceModel::RailPoweredGate.validate_parameters(card)?;
        let mut resistance = [100.; 2];
        let mut multiplier = 1.;
        let mut kind = GateKind::And;
        let mut timing = PhaseTiming {
            durations: [0.; 2],
            delays: [0.; 2],
            commit_equal_deadline: false,
        };
        let mut capacitances = [0.; 2];
        let mut off = [0.; 2];
        let mut damping = 0.;
        let mut minimum_supply = 0.;
        let mut tolerance = DEFAULT_EVENT_TOLERANCE;
        let mut threshold = None;
        let mut initial = None;
        for parameter in &card.parameters {
            let value = numeric_scalar(parameter)?;
            match parameter.name.as_str() {
                "operation" => {
                    kind = match value {
                        0. => GateKind::And,
                        1. => GateKind::Or,
                        2. => GateKind::Xor,
                        3. => GateKind::ExactlyOne,
                        _ => return Err(SpiceError::circuit("invalid rail gate operation")),
                    };
                }
                "source_resistance" => resistance[0] = value,
                "sink_resistance" => resistance[1] = value,
                "impedance_multiplier" => multiplier = value,
                "cap_upper" => capacitances[0] = value,
                "cap_lower" => capacitances[1] = value,
                "off_upper_scale" => off[0] = value,
                "off_lower_scale" => off[1] = value,
                "damping_scale" => damping = value,
                "minimum_supply" => minimum_supply = value,
                "timetol" => {
                    tolerance = if value == 0. {
                        DEFAULT_EVENT_TOLERANCE
                    } else {
                        value
                    }
                }
                "threshold_offset" => threshold = Some(value),
                "rise_time" => timing.durations[1] = value,
                "fall_time" => timing.durations[0] = value,
                "rise_delay" => timing.delays[1] = value,
                "fall_delay" => timing.delays[0] = value,
                "ic" => initial = Some(value != 0.),
                _ => return Err(SpiceError::circuit("unregistered rail gate parameter")),
            }
        }
        if capacitances
            .into_iter()
            .chain(off)
            .chain(timing.durations)
            .chain(timing.delays)
            .chain([damping, minimum_supply, tolerance])
            .any(|value| value < 0.)
        {
            return Err(SpiceError::circuit(
                "negative rail gate storage, timing, supply or damping",
            ));
        }
        Ok(Self {
            output: RailOutputMaterial::new(resistance, multiplier, capacitances, off, damping)?,
            kind,
            timing,
            minimum_supply,
            tolerance,
            threshold,
            initial,
        })
    }
}

#[derive(Debug)]
struct PoweredGate {
    name: String,
    model: String,
    material: Material,
    terminals: Vec<NodeId>,
    rails: [NodeId; 2],
    output: RailOutputNetwork,
    inputs: Vec<NodeId>,
}

impl PoweredGate {
    const fn receiver_slots(&self) -> usize {
        State::slots(self.inputs.len())
    }

    fn sample(&self, time: Real, voltage: impl Fn(NodeId) -> Real) -> SpiceResult<Sample> {
        let [upper, lower] = self.rails.map(&voltage);
        let power = (upper - lower) - self.material.minimum_supply;
        let threshold = self
            .material
            .threshold
            .map_or_else(|| upper.midpoint(lower), |offset| lower + offset);
        let mut inputs = [0.; MAX_INPUTS];
        for (margin, node) in inputs.iter_mut().zip(&self.inputs) {
            *margin = voltage(*node) - threshold;
        }
        if !time.is_finite()
            || !power.is_finite()
            || !threshold.is_finite()
            || inputs.iter().any(|value| !value.is_finite())
        {
            return Err(SpiceError::circuit("nonfinite rail gate receiver sample"));
        }
        Ok(Sample {
            time,
            power,
            inputs,
        })
    }

    fn candidate(&self, sample: &Sample, old: Option<&State>) -> SpiceResult<Candidate> {
        old.map_or_else(
            || {
                Ok(Candidate {
                    state: State::initial(
                        sample,
                        self.material.kind,
                        self.inputs.len(),
                        self.material.initial,
                    ),
                    retry: None,
                })
            },
            |old| {
                old.advance(
                    sample,
                    self.material.timing,
                    self.material.kind,
                    self.inputs.len(),
                    self.material.tolerance,
                )
            },
        )
    }

    fn phase(&self, state: &State, old: Option<&State>) -> SpiceResult<Option<Real>> {
        let time = state.sample.time;
        // A step landing on a discontinuity integrates the preceding law.
        // The accepted receiver and slew state nevertheless represent the right side.
        if state
            .jump
            .is_some_and(|jump| jump.to_bits() == time.to_bits())
            && let Some(old) = old
            && time > old.sample.time
        {
            return old.phase(self.material.timing, time);
        }
        state.phase(self.material.timing, time)
    }

    fn frozen(
        &self,
        states: Option<&[Real]>,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<Option<Real>> {
        let state = match states {
            Some(states) => State::decode(states, self.inputs.len())?,
            None => self.candidate(&self.sample(0., voltage)?, None)?.state,
        };
        self.phase(&state, None)
    }

    fn accepted(&self, context: &StampContext<'_>, time: Real) -> SpiceResult<Option<State>> {
        if time <= 0. {
            return Ok(None);
        }
        let mut slots = [0.; MAX_SLOTS];
        let slots = &mut slots[..self.receiver_slots()];
        for (index, value) in slots.iter_mut().enumerate() {
            *value = context
                .states
                .accepted(1, index)
                .ok_or_else(|| SpiceError::circuit("missing rail gate accepted state"))?;
        }
        State::decode(slots, self.inputs.len()).map(Some)
    }

    fn store(&self, state: &State, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if !context.states.is_empty() {
            let mut slots = [0.; MAX_SLOTS];
            state.encode(self.inputs.len(), &mut slots);
            context
                .states
                .write_prefix(&slots[..self.receiver_slots()])?;
        }
        Ok(())
    }
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let material = *model.prepare(PreparationKey::Inputs, || Material::compile(model.card()))?;
    let [supply, output, input] = instance.code_ports.as_slice() else {
        return Err(SpiceError::circuit(
            "rail gate requires supply, outputs and inputs",
        ));
    };
    if output.terminals.len() != 2 || input.terminals.len() > MAX_INPUTS {
        return Err(SpiceError::circuit("invalid rail gate vector arity"));
    }
    nodes.transaction(|nodes| {
        let rails = analog_pair(&supply.terminals[0], nodes)?;
        let mut outputs = [None; 2];
        for (port, output) in output.terminals.iter().zip(&mut outputs) {
            if !port.positive.eq_ignore_ascii_case("null") {
                *output = Some(nodes.intern(&port.positive)?);
            }
        }
        let inputs = input
            .terminals
            .iter()
            .filter(|port| !port.positive.eq_ignore_ascii_case("null"))
            .map(|port| nodes.intern(&port.positive))
            .collect::<SpiceResult<Vec<_>>>()?;
        let terminals = rails
            .into_iter()
            .chain(outputs.into_iter().flatten())
            .chain(inputs.iter().copied())
            .collect();
        Ok(Box::new(PoweredGate {
            name: instance.name.clone(),
            model: model.card().name.clone(),
            material,
            terminals,
            rails,
            output: RailOutputNetwork::new(
                material.output,
                rails,
                outputs,
                State::slots(inputs.len()),
            ),
            inputs,
        }) as Box<dyn Device>)
    })
}

impl Device for PoweredGate {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn model_name(&self) -> Option<&str> {
        Some(&self.model)
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn has_discrete_state(&self) -> bool {
        true
    }
    fn depends_on_time(&self) -> bool {
        true
    }
    fn small_signal_uses_trial_state(&self) -> bool {
        true
    }

    fn state_count(&self) -> usize {
        self.receiver_slots() + self.output.state_count()
    }
    fn truncation_slots(&self) -> Vec<usize> {
        self.output.truncation_slots()
    }
    fn initial_voltage_storages(
        &self,
        _: &ModelContext,
    ) -> SpiceResult<Vec<InitialVoltageStorage>> {
        Ok(self.output.initial_voltage_storages())
    }
    fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        self.output.physical_charge_histories(visit)
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }
    fn transient_events(&self) -> Option<&dyn DeviceTransientEvents> {
        Some(self)
    }

    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        self.output.setup_matrix(setup);
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let time = match context.mode {
            AnalysisMode::OperatingPoint | AnalysisMode::DcSweep => 0.,
            AnalysisMode::Transient { time, .. } | AnalysisMode::Instantaneous { time } => time,
            AnalysisMode::Ac { .. } => {
                return Err(SpiceError::circuit("rail gate AC requires frozen bias"));
            }
        };
        let old = self.accepted(context, time)?;
        let state = self
            .candidate(
                &self.sample(time, |node| context.node_voltage(node))?,
                old.as_ref(),
            )?
            .state;
        let phase = self.phase(
            &state,
            if context.integration.is_some() {
                old.as_ref()
            } else {
                None
            },
        )?;
        self.store(&state, context)?;
        self.output.stamp(&self.name, phase, context)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let phase = self.frozen(context.states, |node| {
            context
                .unknowns
                .node_row(node)
                .and_then(|row| bias.get(row))
                .unwrap_or(0.)
        })?;
        self.output.assemble_small_signal(phase, context)
    }
    fn assemble_nonlinear_charge(&self, context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        self.output.assemble_nonlinear_charge(context)
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let phase = self.frozen(context.states, |node| context.voltage(node))?;
        self.output.noise(phase, context, sources)?;
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::RailPoweredGate,
            model: Some(&self.model),
            total: true,
        })
    }
}

impl crate::devices::DeviceConvergence for PoweredGate {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        let old = if context.time > 0. {
            context
                .history
                .accepted(1)
                .and_then(|values| values.get(context.state_range.clone()))
                .map(|values| State::decode(values, self.inputs.len()))
                .transpose()?
        } else {
            None
        };
        let actual = self
            .candidate(
                &self.sample(context.time, |node| context.voltage(node))?,
                old.as_ref(),
            )?
            .state;
        let stamped = State::decode(context.states, self.inputs.len())?;
        let old = if context.integration.is_some() {
            old
        } else {
            None
        };
        let expected = self.phase(&actual, old.as_ref())?;
        let observed = self.phase(&stamped, old.as_ref())?;
        if expected.is_some() != observed.is_some()
            || actual.motion.requested != stamped.motion.requested
            || actual.motion.ramp.target != stamped.motion.ramp.target
        {
            return Ok(true);
        }
        self.output.convergence_test(expected, observed, context)
    }
}

impl DeviceTransientEvents for PoweredGate {
    fn next_boundary(&self, accepted: &[Real]) -> SpiceResult<Option<Real>> {
        State::decode(accepted, self.inputs.len())?.next_boundary(self.material.timing)
    }

    fn discontinuity(&self, _: &[Real], candidate: &[Real]) -> SpiceResult<Option<Real>> {
        Ok(State::decode(candidate, self.inputs.len())?.jump)
    }

    fn refine_trial(
        &self,
        context: &TransientEventContext<'_>,
        trial: &mut [Real],
        _: &mut BinaryEventQueue,
    ) -> SpiceResult<Option<Real>> {
        let old = State::decode(context.accepted, self.inputs.len())?;
        let candidate = self.candidate(
            &self.sample(context.time, |node| context.voltage(node))?,
            Some(&old),
        )?;
        candidate.state.encode(self.inputs.len(), trial);
        Ok(candidate.retry)
    }
}
