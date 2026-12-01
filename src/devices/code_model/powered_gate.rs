//! A supply-referenced logic receiver and complementary physical rail network.
//! The material kernel owns only the instantaneous branch conductances.
mod state;
use super::GateKind;
use super::phase_ramp::PhaseTiming;
use super::source::{SourceModel, analog_pair, numeric_scalar};
use crate::devices::models::{ModelContext, PreparationKey, ResolvedModel};
use crate::devices::noise::{DeviceNoise, NoiseContext, NoiseFamily, NoiseKind, NoiseSource};
use crate::devices::rlc::ReactiveLoad;
use crate::devices::state::BinaryEventQueue;
use crate::devices::traits::{
    ChargeContext, ConvergenceContext, DeviceTransientEvents, InitialVoltageStorage,
    PhysicalChargeHistory, TransientEventContext, VoltageStorageHistory,
};
use crate::devices::{AnalysisMode, Device, LinearContext, StampContext};
use crate::maths::Vector;
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::rail_divider::{RailConductances, RailDivider};
use state::{Candidate, MAX_INPUTS, MAX_SLOTS, Sample, State};

fn material_error(error: impl std::fmt::Display) -> SpiceError {
    SpiceError::circuit(format!("rail gate material: {error}"))
}

#[derive(Clone, Copy, Debug)]
struct Material {
    divider: RailDivider,
    kind: GateKind,
    timing: PhaseTiming,
    capacitances: [Real; 2],
    off: [Real; 2],
    damping: Real,
    minimum_supply: Real,
    tolerance: Real,
    threshold: Option<Real>,
    initial: Option<bool>,
}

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
        let mut tolerance = 10e-12;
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
                "timetol" => tolerance = value,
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
            divider: RailDivider::new(resistance[0], resistance[1], multiplier)
                .map_err(material_error)?,
            kind,
            timing,
            capacitances,
            off,
            damping,
            minimum_supply,
            tolerance,
            threshold,
            initial,
        })
    }

    fn conductances(
        self,
        phase: Option<Real>,
        complement: bool,
        gmin: Real,
    ) -> SpiceResult<RailConductances> {
        match phase {
            Some(phase) => self.divider.at(if complement { 1. - phase } else { phase }),
            None => RailConductances::new(gmin * self.off[0], gmin * self.off[1]),
        }
        .map_err(material_error)
    }
}

#[derive(Debug)]
struct PoweredGate {
    name: String,
    model: String,
    material: Material,
    terminals: Vec<NodeId>,
    rails: [NodeId; 2],
    outputs: [Option<NodeId>; 2],
    inputs: Vec<NodeId>,
}

#[derive(Clone, Copy)]
struct Branch {
    pair: [NodeId; 2],
    complement: bool,
    upper: bool,
    capacitance: Real,
    slot: Option<usize>,
}

impl PoweredGate {
    fn receiver_slots(&self) -> usize {
        State::slots(self.inputs.len())
    }

    fn branches(&self) -> impl Iterator<Item = Branch> + '_ {
        let mut slot = self.receiver_slots();
        self.outputs
            .into_iter()
            .enumerate()
            .flat_map(move |(output, node)| {
                node.into_iter().flat_map(move |node| {
                    [
                        ([self.rails[0], node], true, self.material.capacitances[0]),
                        ([node, self.rails[1]], false, self.material.capacitances[1]),
                    ]
                    .map(move |(pair, upper, capacitance)| (pair, output != 0, upper, capacitance))
                })
            })
            .map(move |(pair, complement, upper, capacitance)| {
                let storage = (capacitance > 0. && pair[0] != pair[1]).then(|| {
                    let current = slot;
                    slot += 2;
                    current
                });
                Branch {
                    pair,
                    complement,
                    upper,
                    capacitance,
                    slot: storage,
                }
            })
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

    fn candidate(&self, sample: Sample, old: Option<State>) -> SpiceResult<Candidate> {
        if let Some(old) = old {
            old.advance(
                sample,
                self.material.timing,
                self.material.kind,
                self.inputs.len(),
                self.material.tolerance,
            )
        } else {
            Ok(Candidate {
                state: State::initial(
                    sample,
                    self.material.kind,
                    self.inputs.len(),
                    self.material.initial,
                ),
                retry: None,
            })
        }
    }

    fn phase(&self, state: State, old: Option<State>) -> SpiceResult<Option<Real>> {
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
            None => self.candidate(self.sample(0., voltage)?, None)?.state,
        };
        self.phase(state, None)
    }

    fn conductance(&self, branch: Branch, phase: Option<Real>, gmin: Real) -> SpiceResult<Real> {
        let rails = self.material.conductances(phase, branch.complement, gmin)?;
        Ok(if branch.upper {
            rails.upper
        } else {
            rails.lower
        })
    }

    fn damping(&self, branch: Branch, gmin: Real) -> Real {
        branch.capacitance * self.material.damping * gmin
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

    fn store(&self, state: State, context: &mut StampContext<'_>) -> SpiceResult<()> {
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
            outputs,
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
        self.receiver_slots()
            + 2 * self
                .branches()
                .filter(|branch| branch.slot.is_some())
                .count()
    }

    fn truncation_slots(&self) -> Vec<usize> {
        self.branches().filter_map(|branch| branch.slot).collect()
    }

    fn initial_voltage_storages(
        &self,
        _: &ModelContext,
    ) -> SpiceResult<Vec<InitialVoltageStorage>> {
        Ok(self
            .branches()
            .filter_map(|branch| {
                Some(InitialVoltageStorage {
                    terminals: branch.pair,
                    voltage: None,
                    slot: branch.slot?,
                    history: VoltageStorageHistory::Linear(branch.capacitance),
                    equation: None,
                })
            })
            .collect())
    }

    fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for branch in self.branches() {
            if let Some(slot) = branch.slot {
                visit(PhysicalChargeHistory {
                    slot,
                    electrical: Some((branch.pair, 1.)),
                })?;
            }
        }
        Ok(())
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
        for branch in self.branches() {
            setup.conductance(branch.pair[0], branch.pair[1]);
        }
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
            .candidate(self.sample(time, |node| context.node_voltage(node))?, old)?
            .state;
        let phase = self.phase(
            state,
            if context.integration.is_some() {
                old
            } else {
                None
            },
        )?;
        self.store(state, context)?;
        let gmin = context.configured_gmin;
        for branch in self.branches() {
            let conductance = self.conductance(branch, phase, gmin)? + self.damping(branch, gmin);
            crate::devices::linear::nodal_stamp(
                context.matrix,
                context.unknowns,
                branch.pair,
                conductance,
            )?;
            if let Some(slot) = branch.slot {
                ReactiveLoad {
                    bias: None,
                    name: &self.name,
                    terminals: branch.pair,
                    value: branch.capacitance,
                    initial: None,
                    slot,
                }
                .stamp_capacitor(context)?;
            }
        }
        Ok(())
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
        let gmin = context.model_context.configured_gmin;
        for branch in self.branches() {
            context.nodal(
                branch.pair,
                self.conductance(branch, phase, gmin)? + self.damping(branch, gmin),
                false,
            )?;
            context.nodal(branch.pair, branch.capacitance, true)?;
        }
        Ok(())
    }

    fn assemble_nonlinear_charge(&self, context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        for branch in self.branches() {
            if branch.slot.is_some() {
                let [p, n] = branch.pair;
                context.branch(
                    branch.pair,
                    branch.capacitance * (context.voltage(p) - context.voltage(n)),
                    branch.capacitance,
                )?;
            }
        }
        Ok(())
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let phase = self.frozen(context.states, |node| context.voltage(node))?;
        let gmin = context.model_context.configured_gmin;
        for branch in self.branches() {
            let conductances = self
                .material
                .conductances(phase, branch.complement, gmin)?
                .thermal_noise()
                .map_err(material_error)?;
            let suffix = match (branch.complement, branch.upper) {
                (false, true) => "_q_upper",
                (false, false) => "_q_lower",
                (true, true) => "_bar_upper",
                (true, false) => "_bar_lower",
            };
            sources.push(NoiseSource::new(
                suffix,
                branch.pair,
                NoiseKind::Thermal {
                    conductance: conductances[usize::from(!branch.upper)],
                    temperature: context.circuit_kelvin(),
                },
            ));
        }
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
                self.sample(context.time, |node| context.voltage(node))?,
                old,
            )?
            .state;
        let stamped = State::decode(context.states, self.inputs.len())?;
        let old = if context.integration.is_some() {
            old
        } else {
            None
        };
        let expected = self.phase(actual, old)?;
        let observed = self.phase(stamped, old)?;
        let gmin = context.model_context.configured_gmin;
        if expected.is_some() != observed.is_some()
            || actual.motion.requested != stamped.motion.requested
            || actual.motion.ramp.target != stamped.motion.ramp.target
        {
            return Ok(true);
        }
        for branch in self.branches() {
            let [p, n] = branch.pair;
            let voltage = context.voltage(p) - context.voltage(n);
            let expected = self.conductance(branch, expected, gmin)? * voltage;
            let observed = self.conductance(branch, observed, gmin)? * voltage;
            if !expected.is_finite() || !observed.is_finite() {
                return Err(SpiceError::circuit("nonfinite rail gate current"));
            }
            if (expected - observed).abs()
                > context
                    .reltol
                    .mul_add(expected.abs().max(observed.abs()), context.abstol)
            {
                return Ok(true);
            }
        }
        Ok(false)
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
            self.sample(context.time, |node| context.voltage(node))?,
            Some(old),
        )?;
        candidate.state.encode(self.inputs.len(), trial);
        Ok(candidate.retry)
    }
}
