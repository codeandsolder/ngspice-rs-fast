//! Circuit binding and sparse MNA stamping for native callbacks.

use std::{
    borrow::Cow,
    cell::{Ref, RefCell, RefMut},
    rc::Rc,
    sync::Arc,
};

use model_prepare_osdi::schema::Device as Descriptor;

use super::{
    BoundInstance, BoundTopology, EvaluationContext, NativeAnalysis, NativeInstance,
    NativeLimiting, NativeOutput, NativeRuntime, SimulationParameters, StateLayout,
    runtime::Workspace,
};
use crate::{
    devices::{
        Circuit, ConvergenceKind, Device, DeviceState, IterationPhase, ModelContext,
        elaboration::ElaborationSize,
        linear::LinearContext,
        noise::{DeviceNoise, NoiseContext, NoiseFamily, NoiseKind, NoiseSource},
        nonlinear::charge::ChargeBranch,
        setup::MatrixSetup,
        traits::{
            AnalysisMode, ChargeContext, DeviceTimestepControl, PhysicalChargeHistory,
            StampContext, TruncationContext,
        },
    },
    maths::{Vector, integrator::Coefficients},
    primitives::{NodeId, Real, SpiceError, SpiceResult},
};

/// Explicitly prepared OSDI device.
///
/// No model selection or compilation occurs during elaboration or evaluation. The circuit owns solver history; the
/// native session owns only opaque setup data and disposable callback scratch.
#[derive(Debug)]
pub struct NativeDevice {
    name: String,
    model_name: Option<String>,
    binding: Arc<BoundInstance>,
    runtime: Rc<RefCell<NativeRuntime>>,
    workspace: Rc<RefCell<Workspace>>,
    topology: BoundTopology,
    external: Vec<NodeId>,
    constitutive: Vec<NodeId>,
    flow_nodes: Vec<NodeId>,
    circuit_temperature: Real,
    simulation: SimulationParameters,
}

fn borrow_error() -> SpiceError {
    SpiceError::circuit("OSDI runtime or workspace is already borrowed")
}

fn descriptor(binding: &BoundInstance) -> SpiceResult<&Descriptor> {
    binding
        .model()
        .module()
        .descriptor(binding.parameters().descriptor())
}

impl NativeDevice {
    /// Add a native instance after setup, allocating hidden coordinates and
    /// history slots atomically. The circuit temperature is the context in
    /// which the caller selected the instance's explicit absolute temperature.
    ///
    /// Multiple instances may share one native session. Independent candidate
    /// circuits must use separate sessions. A changed setup temperature
    /// requires explicit re-preparation before solving.
    ///
    /// # Errors
    /// Invalid topology, duplicate instance name, resource budget, foreign
    /// session, or native setup/binding failure.
    pub fn bind(
        circuit: &mut Circuit,
        runtime: &Rc<RefCell<NativeRuntime>>,
        mut instance: NativeInstance,
        name: &str,
        model_name: Option<&str>,
        terminals: &[NodeId],
        circuit_temperature: Real,
    ) -> SpiceResult<()> {
        if !circuit_temperature.is_finite() {
            return Err(SpiceError::circuit("invalid OSDI circuit temperature"));
        }
        let binding = Arc::clone(&instance.binding);
        let schema = descriptor(&binding)?;
        let local_topology = binding.topology(instance.collapsed())?;
        let hidden = local_topology.internal_nodes().len();
        let states = StateLayout::new(schema)?.total();
        let simulation = instance.simulation;
        circuit.add_prepared_devices(ElaborationSize::new(1, hidden, states), |nodes| {
            let topology = runtime
                .try_borrow_mut()
                .map_err(|_| borrow_error())?
                .bind_instance(&mut instance, nodes, name, terminals)?;
            let mut constitutive = Vec::new();
            let mut flow_nodes = Vec::new();
            for &ordinal in local_topology.internal_nodes() {
                let node = &schema.nodes[ordinal];
                let row = topology.rows()[ordinal];
                let flow = node.kind == model_prepare_osdi::schema::NodeKind::Flow;
                if flow {
                    flow_nodes.push(row);
                }
                if flow || node.units != "V" || node.residual_units != "A" {
                    constitutive.push(row);
                }
            }
            let workspace = Workspace::new(instance, &topology)?;
            Ok(vec![Box::new(Self {
                name: name.to_owned(),
                model_name: model_name.map(str::to_owned),
                binding: Arc::clone(&binding),
                runtime: Rc::clone(runtime),
                workspace: Rc::new(RefCell::new(workspace)),
                topology,
                external: terminals.to_vec(),
                constitutive,
                flow_nodes,
                circuit_temperature,
                simulation,
            })])
        })
    }

    pub(super) const fn runtime(&self) -> &Rc<RefCell<NativeRuntime>> {
        &self.runtime
    }

    pub(super) const fn workspace(&self) -> &Rc<RefCell<Workspace>> {
        &self.workspace
    }

    fn workspace_mut(&self) -> SpiceResult<RefMut<'_, Workspace>> {
        self.workspace.try_borrow_mut().map_err(|_| borrow_error())
    }

    fn output(&self) -> SpiceResult<Ref<'_, NativeOutput>> {
        Ref::filter_map(
            self.workspace.try_borrow().map_err(|_| borrow_error())?,
            |workspace| workspace.instance.output(),
        )
        .map_err(|_| SpiceError::circuit("missing OSDI evaluated output"))
    }

    fn check_context(&self, context: &ModelContext) -> SpiceResult<()> {
        if self.circuit_temperature.to_bits() != context.temperature.to_bits()
            || self.simulation.nominal_temperature.to_bits()
                != context.nominal_temperature.to_bits()
        {
            return Err(SpiceError::circuit(format!(
                "{}: OSDI setup temperature changed; prepare a new instance",
                self.name
            )));
        }
        Ok(())
    }

    fn simulation(
        &self,
        context: &ModelContext,
        diagonal: Real,
    ) -> SpiceResult<SimulationParameters> {
        self.check_context(context)?;
        Ok(SimulationParameters {
            gmin: context.gmin.max(diagonal),
            gdev: context.gmin,
            source_scale: context.source_factor,
            relative_tolerance: context.reltol,
            ..self.simulation
        })
    }

    fn gather(&self, workspace: &mut Workspace, voltage: impl Fn(NodeId) -> Real) {
        for (value, &node) in workspace
            .solution
            .iter_mut()
            .zip(self.topology.callback_rows())
        {
            *value = voltage(node);
        }
    }

    pub(in crate::devices) fn prepare_real(
        &self,
        context: &ModelContext,
        mode: AnalysisMode,
        integration: Option<&Coefficients>,
        diagonal: Real,
        states: &DeviceState<'_>,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<()> {
        let analysis = match mode {
            AnalysisMode::OperatingPoint
                if context.bias_analysis == Some(crate::primitives::AnalysisKind::Transient) =>
            {
                NativeAnalysis::TransientOperatingPoint
            }
            AnalysisMode::OperatingPoint | AnalysisMode::DcSweep => NativeAnalysis::Dc,
            AnalysisMode::Instantaneous { time } => NativeAnalysis::Transient {
                time,
                alpha: 0.,
                initial: false,
            },
            AnalysisMode::Transient { time, dt } => {
                let coeff = integration.ok_or_else(|| {
                    SpiceError::circuit("OSDI transient load lacks integration coefficients")
                })?;
                if coeff.dt().to_bits() != dt.to_bits() {
                    return Err(SpiceError::circuit("OSDI integration timestep mismatch"));
                }
                NativeAnalysis::Transient {
                    time,
                    alpha: coeff.ag()[0],
                    initial: states.initial_transient(),
                }
            }
            AnalysisMode::Ac { .. } => {
                return Err(SpiceError::circuit(
                    "OSDI AC requires small-signal assembly",
                ));
            }
        };
        let limiting = if !states.device_limiting() {
            NativeLimiting::Exact
        } else if states.phase() == IterationPhase::Junction {
            NativeLimiting::Initialize
        } else {
            NativeLimiting::Limited
        };
        let simulation = self.simulation(context, diagonal)?;
        let mut workspace = self.workspace_mut()?;
        workspace.context = EvaluationContext {
            analysis,
            limiting,
            simulation,
        };
        self.gather(&mut workspace, voltage);
        for (slot, value) in workspace.state.iter_mut().enumerate() {
            *value = crate::devices::limiting::previous_finite(states, slot)
                .or_else(|| states.carried(slot))
                .or_else(|| states.accepted(1, slot))
                .unwrap_or(0.);
        }
        Ok(())
    }

    pub(in crate::devices) fn prepare_bias(
        &self,
        context: &ModelContext,
        states: Option<&[Real]>,
        analysis: NativeAnalysis,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<()> {
        let simulation = self.simulation(context, 0.)?;
        let mut workspace = self.workspace_mut()?;
        workspace.context = EvaluationContext {
            analysis,
            limiting: NativeLimiting::Exact,
            simulation,
        };
        self.gather(&mut workspace, voltage);
        let width = workspace.state.len();
        if width > 0 {
            let state = states
                .and_then(|slots| slots.get(..width))
                .ok_or_else(|| SpiceError::circuit("OSDI bias callback state missing"))?;
            workspace.state.copy_from_slice(state);
        }
        Ok(())
    }

    pub(in crate::devices) fn prepare_noise(&self, context: &NoiseContext<'_>) -> SpiceResult<()> {
        self.prepare_bias(
            context.model_context,
            context.states,
            NativeAnalysis::Noise {
                frequency: context.model_context.frequency,
            },
            |node| context.voltage(node),
        )
    }

    pub(in crate::devices) fn noise_evaluated(
        &self,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let descriptor = descriptor(&self.binding)?;
        if descriptor.noise_sources.is_empty() {
            return Ok(DeviceNoise::Noiseless);
        }
        let output = self.output()?;
        for (source, &density) in descriptor.noise_sources.iter().zip(&output.noise) {
            if density < 0. {
                return Err(SpiceError::circuit("negative OSDI noise density"));
            }
            sources.push(NoiseSource {
                suffix: Cow::Owned(format!("_{}", source.name)),
                nodes: [
                    self.topology.rows()[source.nodes.first as usize],
                    source
                        .nodes
                        .second
                        .map_or(NodeId::GROUND, |node| self.topology.rows()[node as usize]),
                ],
                kind: NoiseKind::Gain { factor: density },
            });
        }
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::Prepared,
            model: self.model_name.as_deref(),
            total: true,
        })
    }

    fn evaluate_one(&self) -> SpiceResult<()> {
        self.runtime
            .try_borrow_mut()
            .map_err(|_| borrow_error())?
            .evaluate_workspaces(std::iter::once(self.workspace.as_ref()))
    }

    pub(in crate::devices) fn stamp_evaluated(
        &self,
        context: &mut StampContext<'_>,
    ) -> SpiceResult<()> {
        let output = self.output()?;
        let alpha = context.integration.map_or(0., |coeff| coeff.ag()[0]);
        for ((&(row, col), &g), &c) in self
            .topology
            .jacobian()
            .iter()
            .zip(&output.conductance)
            .zip(&output.capacitance)
        {
            context.stamp(row, col, alpha.mul_add(c, g))?;
        }
        for (&row, &rhs) in self.topology.callback_rows().iter().zip(&output.rhs) {
            context.stamp_rhs(row, rhs)?;
        }
        for (slot, &value) in output.state.iter().enumerate() {
            context.states.set(slot, value)?;
        }
        if output.limited {
            context.states.report_nonconvergence()?;
        }
        for ((&row, slots), &charge) in self
            .topology
            .rows()
            .iter()
            .zip(self.topology.state().charge_slots())
            .zip(&output.charge)
        {
            if let Some([slot, _]) = slots {
                let branch = ChargeBranch::new(*slot, charge, 1.);
                branch.store(&mut context.states)?;
                if let Some(coeff) = context.integration {
                    if context.states.initial_transient() {
                        branch.seed(&mut context.states)?;
                    }
                    let companion = branch.integrate(&mut context.states, coeff)?;
                    context.stamp_rhs(row, -companion.derivative)?;
                    if context.states.initial_transient() {
                        branch.seed_derivative(&mut context.states, companion.derivative)?;
                    }
                } else {
                    branch.zero_derivative(&mut context.states)?;
                }
            }
        }
        if let Some(slot) = self.topology.state().bound_step_slot() {
            context.states.set(
                slot,
                if output.bound_step.is_finite() {
                    output.bound_step
                } else {
                    0.
                },
            )?;
        }
        Ok(())
    }

    pub(in crate::devices) fn stamp_ac_evaluated(
        &self,
        context: &mut LinearContext<'_>,
    ) -> SpiceResult<()> {
        let output = self.output()?;
        for ((&(row, col), &g), &c) in self
            .topology
            .jacobian()
            .iter()
            .zip(&output.conductance)
            .zip(&output.capacitance)
        {
            if let (Some(row), Some(col)) = (
                context.unknowns.node_row(row),
                context.unknowns.node_row(col),
            ) {
                context.system.a.add(row, col, g)?;
                context.system.e.add(row, col, c)?;
            }
        }
        Ok(())
    }
}

impl Device for NativeDevice {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'n'
    }
    fn model_name(&self) -> Option<&str> {
        self.model_name.as_deref()
    }
    fn terminals(&self) -> &[NodeId] {
        self.topology.rows()
    }
    fn external_terminals(&self) -> &[NodeId] {
        &self.external
    }
    fn constitutive_nodes(&self) -> &[NodeId] {
        &self.constitutive
    }
    fn constitutive_convergence(&self, node: NodeId) -> ConvergenceKind {
        if self.flow_nodes.contains(&node) {
            ConvergenceKind::Current
        } else {
            ConvergenceKind::Voltage
        }
    }
    fn c_device_type(&self) -> crate::devices::setup::CDeviceType {
        crate::devices::setup::CDeviceType::Osdi
    }
    fn requires_analysis_context(&self) -> bool {
        true
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn state_count(&self) -> usize {
        self.topology.state().total()
    }
    fn small_signal_uses_trial_state(&self) -> bool {
        true
    }
    fn validate_dc_inputs(&self, context: &ModelContext) -> SpiceResult<()> {
        self.check_context(context)
    }
    fn truncation_slots(&self) -> Vec<usize> {
        self.topology
            .state()
            .charge_slots()
            .iter()
            .flatten()
            .map(|slots| slots[0])
            .collect()
    }
    fn timestep_control(&self) -> Option<&dyn DeviceTimestepControl> {
        self.topology
            .state()
            .bound_step_slot()
            .map(|_| self as &dyn DeviceTimestepControl)
    }
    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        for &(row, col) in self.topology.jacobian() {
            setup.nodes(row, col);
        }
        Ok(true)
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        self.prepare_real(
            &context.model_context(),
            context.mode,
            context.integration,
            0.,
            &context.states,
            |node| context.node_voltage(node),
        )?;
        self.evaluate_one()?;
        self.stamp_evaluated(context)
    }
    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.prepare_bias(
            context.model_context,
            context.states,
            NativeAnalysis::Ac,
            |node| {
                context
                    .unknowns
                    .node_row(node)
                    .and_then(|row| bias.get(row))
                    .unwrap_or(0.)
            },
        )?;
        self.evaluate_one()?;
        self.stamp_ac_evaluated(context)
    }
    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }
    fn assemble_nonlinear_charge(&self, context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        self.prepare_bias(
            context.model,
            None,
            NativeAnalysis::Transient {
                time: context.time,
                alpha: 0.,
                initial: false,
            },
            |node| context.voltage(node),
        )?;
        self.evaluate_one()?;
        let output = self.output()?;
        for (&node, &charge) in self.topology.rows().iter().zip(&output.charge) {
            if let Some(row) = context.unknowns.node_row(node) {
                context.charge.add_to(row, charge)?;
            }
        }
        for (&(row, col), &c) in self.topology.jacobian().iter().zip(&output.capacitance) {
            if let (Some(row), Some(col)) = (
                context.unknowns.node_row(row),
                context.unknowns.node_row(col),
            ) {
                context.jacobian.add(row, col, c)?;
            }
        }
        Ok(())
    }
    fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let descriptor = descriptor(&self.binding)?;
        for ((node, &row), slots) in descriptor
            .nodes
            .iter()
            .zip(self.topology.rows())
            .zip(self.topology.state().charge_slots())
        {
            if let Some([slot, _]) = slots {
                visit(PhysicalChargeHistory {
                    slot: *slot,
                    electrical: (row != NodeId::GROUND && node.residual_units == "A")
                        .then_some(([row, NodeId::GROUND], 1.)),
                })?;
            }
        }
        Ok(())
    }
    fn noise_depends_on_frequency(&self) -> bool {
        true
    }
    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        if descriptor(&self.binding)?.noise_sources.is_empty() {
            return Ok(DeviceNoise::Noiseless);
        }
        self.prepare_noise(context)?;
        self.evaluate_one()?;
        self.noise_evaluated(sources)
    }
}

impl DeviceTimestepControl for NativeDevice {
    fn timestep_limit(&self, context: &TruncationContext<'_>) -> SpiceResult<Option<Real>> {
        let Some(slot) = self.topology.state().bound_step_slot() else {
            return Ok(None);
        };
        let value = context
            .trial
            .get(slot)
            .copied()
            .ok_or_else(|| SpiceError::circuit("missing OSDI timestep state"))?;
        Ok((value > 0.).then_some(value))
    }
}
