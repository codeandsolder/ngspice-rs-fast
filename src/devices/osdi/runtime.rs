//! Safe, persistent command interface for native OSDI callbacks.
//!
//! The explicitly selected helper is trusted to execute native artifacts.
//! Its process boundary is not a sandbox. Each session owns its model and
//! instance storage; candidate runs must not share mutable sessions.

use std::{
    cell::RefCell,
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
    sync::Arc,
};

use model_prepare_osdi::{
    Abi,
    binding::{BoundParameters, Scalar, Value},
    schema::Device,
};

use super::{AdmittedModule, BoundInstance, BoundModel, BoundTopology};
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult, filled_vec};

const LOAD: u32 = 1;
const MODEL: u32 = 2;
const INSTANCE: u32 = 3;
const BIND: u32 = 4;
const EVALUATE: u32 = 5;
const PROTOCOL: u32 = 1;

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn count(value: usize) -> io::Result<u32> {
    u32::try_from(value).map_err(|_| invalid("OSDI protocol count overflow"))
}

struct Wire {
    child: Child,
    input: BufWriter<ChildStdin>,
    output: BufReader<ChildStdout>,
}

impl std::fmt::Debug for Wire {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Wire")
            .field("pid", &self.child.id())
            .finish_non_exhaustive()
    }
}

impl Drop for Wire {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Wire {
    fn spawn(command: &mut Command) -> io::Result<Self> {
        let mut child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::inherit())
            .spawn()?;
        let (Some(input), Some(output)) = (child.stdin.take(), child.stdout.take()) else {
            let _ = child.kill();
            let _ = child.wait();
            return Err(invalid("OSDI host pipes missing"));
        };
        Ok(Self {
            child,
            input: BufWriter::new(input),
            output: BufReader::new(output),
        })
    }

    fn u32(&mut self, value: u32) -> io::Result<()> {
        self.input.write_all(&value.to_ne_bytes())
    }

    fn real(&mut self, value: Real) -> io::Result<()> {
        self.input.write_all(&value.to_ne_bytes())
    }

    fn reals(&mut self, values: &[Real]) -> io::Result<()> {
        for &value in values {
            self.real(value)?;
        }
        Ok(())
    }

    fn read_u32(&mut self) -> io::Result<u32> {
        let mut bytes = [0; 4];
        self.output.read_exact(&mut bytes)?;
        Ok(u32::from_ne_bytes(bytes))
    }

    fn read_real(&mut self) -> io::Result<Real> {
        let mut bytes = [0; 8];
        self.output.read_exact(&mut bytes)?;
        Ok(Real::from_ne_bytes(bytes))
    }

    fn read_reals(&mut self, values: &mut [Real]) -> io::Result<()> {
        for value in values {
            *value = self.read_real()?;
            if !value.is_finite() {
                return Err(invalid("nonfinite OSDI callback output"));
            }
        }
        Ok(())
    }

    fn acknowledge(&mut self) -> io::Result<()> {
        self.input.flush()?;
        if self.read_u32()? != 0 {
            return Err(invalid("OSDI host rejected request"));
        }
        Ok(())
    }

    fn scalar(&mut self, value: &Scalar) -> io::Result<()> {
        match value {
            Scalar::Real(value) => self.real(*value),
            Scalar::Integer(value) => self.input.write_all(&value.to_ne_bytes()),
            Scalar::String(value) => {
                self.u32(count(value.len())?)?;
                self.input.write_all(value.as_bytes())
            }
        }
    }

    fn parameters(&mut self, parameters: &BoundParameters) -> io::Result<()> {
        self.u32(count(parameters.values().count())?)?;
        for (ordinal, value) in parameters.values() {
            self.u32(ordinal)?;
            match value {
                Value::Scalar(value) => {
                    self.u32(1)?;
                    self.scalar(value)?;
                }
                Value::Array(values) => {
                    self.u32(count(values.len())?)?;
                    for value in values {
                        self.scalar(value)?;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Scalar simulation parameters supplied to the model's ABI, rather than
/// inferred from its source or deck. Temperatures here are in Celsius.
#[derive(Clone, Copy, Debug)]
pub struct SimulationParameters {
    /// Largest applicable junction/continuation minimum conductance.
    pub gmin: Real,
    /// Device junction minimum conductance.
    pub gdev: Real,
    /// Nominal model temperature in Celsius.
    pub nominal_temperature: Real,
    /// Simulator version reported through the ABI.
    pub simulator_version: Real,
    /// Independent source scale factor.
    pub source_scale: Real,
    /// Minimum numerical epsilon.
    pub epsilon: Real,
    /// Relative convergence tolerance.
    pub relative_tolerance: Real,
    /// Voltage convergence tolerance.
    pub voltage_tolerance: Real,
    /// Current convergence tolerance.
    pub current_tolerance: Real,
}

impl SimulationParameters {
    fn values(self, initialize_limiting: bool) -> [Real; 10] {
        [
            Real::from(u8::from(initialize_limiting)),
            self.gmin,
            self.gdev,
            self.nominal_temperature,
            self.simulator_version,
            self.source_scale,
            self.epsilon,
            self.relative_tolerance,
            self.voltage_tolerance,
            self.current_tolerance,
        ]
    }

    fn validate(self) -> SpiceResult<()> {
        if self.values(false).iter().all(|value| value.is_finite()) {
            Ok(())
        } else {
            Err(SpiceError::circuit("nonfinite OSDI simulation parameter"))
        }
    }
}

/// Analysis flags and affine reactive coefficient for an evaluation.
#[derive(Clone, Copy, Debug)]
pub enum NativeAnalysis {
    /// Static operating point or DC sweep.
    Dc,
    /// Bias of a transient analysis: transient physical laws, without a companion.
    TransientOperatingPoint,
    /// Time-domain load, with the caller's integration coefficient. Zero
    /// coefficient requests an unintegrated transient physical point.
    Transient {
        /// Absolute time in seconds.
        time: Real,
        /// Leading charge integration coefficient in inverse seconds.
        alpha: Real,
        /// First transient load, which seeds integration history.
        initial: bool,
    },
    /// Bias-linearized small-signal evaluation.
    Ac,
    /// Bias-linearized noise evaluation.
    Noise {
        /// Frequency in Hz.
        frequency: Real,
    },
}

/// Explicit Newton limiting phase.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NativeLimiting {
    /// Evaluate exactly at the given solution.
    Exact,
    /// Limit relative to the supplied previous callback state.
    Limited,
    /// Initialize limiting for a junction-start load.
    Initialize,
}

/// Numerical context for one native callback evaluation.
#[derive(Clone, Copy, Debug)]
pub struct EvaluationContext {
    /// Requested analysis and its phase.
    pub analysis: NativeAnalysis,
    /// Limiting policy for this load.
    pub limiting: NativeLimiting,
    /// Runtime scalar simulation parameters.
    pub simulation: SimulationParameters,
}

impl EvaluationContext {
    fn wire_values(self) -> SpiceResult<(u32, [Real; 3])> {
        // Request both residuals, both Jacobians, and operating-point data
        // in every evaluation, so exact observations use the same path.
        let mut flags = 1 | 2 | 4 | 8 | 32;
        let values = match self.analysis {
            NativeAnalysis::Dc => {
                flags |= 2048 | 32768;
                [0.; 3]
            }
            NativeAnalysis::TransientOperatingPoint => {
                flags |= 8192;
                [0.; 3]
            }
            NativeAnalysis::Transient {
                time,
                alpha,
                initial,
            } => {
                flags |= 8192;
                if initial {
                    flags |= 16384 | 32768;
                }
                [time, alpha, 0.]
            }
            NativeAnalysis::Ac => {
                flags |= 4096;
                [0.; 3]
            }
            NativeAnalysis::Noise { frequency } => {
                flags |= 16 | 1024 | 4096;
                [0., 0., frequency]
            }
        };
        if self.limiting != NativeLimiting::Exact {
            flags |= 64 | 128 | 256;
            if self.limiting == NativeLimiting::Initialize {
                flags |= 512;
            }
        }
        self.simulation.validate()?;
        if !values.iter().all(|value| value.is_finite() && *value >= 0.) {
            return Err(SpiceError::circuit("invalid OSDI analysis context"));
        }
        Ok((flags, values))
    }
}

/// A model allocation inside exactly one runtime session.
#[derive(Debug)]
pub struct NativeModel {
    session: Arc<()>,
    id: u32,
    binding: Arc<BoundModel>,
    simulation: SimulationParameters,
}

/// An instance allocation and its reusable numerical result buffers.
#[derive(Debug)]
pub struct NativeInstance {
    session: Arc<()>,
    id: u32,
    pub(super) binding: Arc<BoundInstance>,
    pub(super) model_id: u32,
    pub(super) model_simulation: SimulationParameters,
    pub(super) temperature: Real,
    pub(super) simulation: SimulationParameters,
    collapsed: Vec<bool>,
    output: Option<NativeOutput>,
    valid: bool,
}

impl NativeInstance {
    /// Setup-generated collapse decisions in descriptor order.
    #[must_use = "the collapse decisions determine the final circuit topology"]
    pub fn collapsed(&self) -> &[bool] {
        &self.collapsed
    }

    /// The last complete successful evaluation, if any.
    #[must_use = "the output is needed to stamp the callback's equations"]
    pub fn output(&self) -> Option<&NativeOutput> {
        self.output.as_ref().filter(|_| self.valid)
    }
}

/// Sparse callback results. Every buffer is allocated when topology binds,
/// and its order remains invariant for the lifetime of the instance.
#[derive(Debug)]
pub struct NativeOutput {
    /// Callback requested another Newton iteration due to limiting.
    pub limited: bool,
    /// Maximum proposed timestep in seconds; infinity denotes no bound.
    pub bound_step: Real,
    /// Resistive Jacobian in descriptor sparse-entry order.
    pub conductance: Vec<Real>,
    /// Reactive Jacobian in descriptor sparse-entry order.
    pub capacitance: Vec<Real>,
    /// Native affine RHS in compact callback coordinate order, including
    /// limiting corrections and, for transient, the charge linearization.
    /// The solver must subtract the integrated charge rates separately.
    pub rhs: Vec<Real>,
    /// Resistive residual in compact callback coordinate order.
    pub residual: Vec<Real>,
    /// Original per-node reactive residual before collapse accumulation.
    pub charge: Vec<Real>,
    /// Updated callback-owned Newton trial state slots.
    pub state: Vec<Real>,
    /// Noise densities in original descriptor order, zero outside noise loads.
    pub noise: Vec<Real>,
}

impl NativeOutput {
    fn new(descriptor: &Device, width: usize) -> SpiceResult<Self> {
        let buffer = |len| filled_vec(len, 0., "OSDI callback output");
        Ok(Self {
            limited: false,
            bound_step: Real::INFINITY,
            conductance: buffer(descriptor.jacobian.len())?,
            capacitance: buffer(descriptor.jacobian.len())?,
            rhs: buffer(width)?,
            residual: buffer(width)?,
            charge: buffer(descriptor.nodes.len())?,
            state: buffer(descriptor.instance.states as usize)?,
            noise: buffer(descriptor.noise_sources.len())?,
        })
    }

    fn read(&mut self, wire: &mut Wire) -> io::Result<()> {
        self.limited = match wire.read_u32()? {
            0 => false,
            1 => true,
            _ => return Err(invalid("invalid OSDI evaluation flags")),
        };
        self.bound_step = wire.read_real()?;
        if self.bound_step.is_nan() || self.bound_step <= 0. {
            return Err(invalid("invalid OSDI bound step"));
        }
        for values in [
            &mut self.conductance,
            &mut self.capacitance,
            &mut self.rhs,
            &mut self.residual,
            &mut self.charge,
            &mut self.state,
            &mut self.noise,
        ] {
            wire.read_reals(values)?;
        }
        Ok(())
    }
}

/// One lane in a batch. All lanes are sent before any results are read.
pub struct Evaluation<'a> {
    /// An instance that has completed circuit-node binding.
    pub instance: &'a mut NativeInstance,
    /// Solution values in compact callback coordinate order, starting at ground.
    pub solution: &'a [Real],
    /// Previous Newton callback state, not the integrated charge history.
    pub state: &'a [Real],
    /// Analysis and simulator scalar context.
    pub context: EvaluationContext,
}

impl Evaluation<'_> {
    fn validate(&self, session: &Arc<()>) -> SpiceResult<()> {
        let output = self
            .instance
            .output
            .as_ref()
            .ok_or_else(|| SpiceError::circuit("OSDI instance is not bound"))?;
        if !Arc::ptr_eq(&self.instance.session, session)
            || self.solution.len() != output.rhs.len()
            || self.state.len() != output.state.len()
            || self.solution.first().copied() != Some(0.)
            || !self
                .solution
                .iter()
                .chain(self.state)
                .all(|value| value.is_finite())
        {
            return Err(SpiceError::circuit("invalid OSDI evaluation binding"));
        }
        self.context.wire_values()?;
        Ok(())
    }

    fn write(&self, wire: &mut Wire) -> io::Result<()> {
        let (flags, values) = self
            .context
            .wire_values()
            .map_err(|_| invalid("invalid OSDI evaluation context"))?;
        wire.u32(self.instance.id)?;
        wire.u32(flags)?;
        wire.reals(&values)?;
        wire.reals(
            &self
                .context
                .simulation
                .values(self.context.limiting == NativeLimiting::Initialize),
        )?;
        wire.reals(self.solution)?;
        wire.reals(self.state)
    }
}

/// Reusable instance-local input/output arena used by the circuit's batch
/// schedule. The runtime lends each workspace sequentially; no borrow of
/// another lane's mutable state survives the write or read operation.
#[derive(Debug)]
pub(super) struct Workspace {
    pub(super) instance: NativeInstance,
    pub(super) solution: Vec<Real>,
    pub(super) state: Vec<Real>,
    pub(super) context: EvaluationContext,
}

impl Workspace {
    pub(super) fn new(instance: NativeInstance, topology: &BoundTopology) -> SpiceResult<Self> {
        let context = EvaluationContext {
            analysis: NativeAnalysis::Dc,
            limiting: NativeLimiting::Exact,
            simulation: instance.simulation,
        };
        Ok(Self {
            instance,
            solution: filled_vec(topology.callback_rows().len(), 0., "OSDI callback solution")?,
            state: filled_vec(topology.state().callback_count(), 0., "OSDI callback state")?,
            context,
        })
    }

    fn evaluation(&mut self) -> Evaluation<'_> {
        Evaluation {
            instance: &mut self.instance,
            solution: &self.solution,
            state: &self.state,
            context: self.context,
        }
    }
}

/// Persistent native session for one admitted module and independent run.
///
/// A transport or callback failure invalidates the session; it is never
/// silently retried against a different host or a replacement artifact.
#[derive(Debug)]
pub struct NativeRuntime {
    module: Arc<AdmittedModule>,
    host: PathBuf,
    session: Arc<()>,
    wire: Option<Wire>,
    models: u32,
    instances: u32,
}

impl NativeRuntime {
    /// Start the explicitly selected absolute helper path and load the admitted bytes.
    ///
    /// The caller authorizes the helper and module to execute native code.
    /// The helper's standard input/output are reserved for the protocol.
    /// A restart uses the same explicitly selected helper and immutable module.
    ///
    /// # Errors
    /// Launch, transport, or native ABI/loader failure.
    pub fn start(module: Arc<AdmittedModule>, host: &Path) -> SpiceResult<Self> {
        if !host.is_absolute() {
            return Err(SpiceError::circuit("OSDI helper path must be absolute"));
        }
        let wire = Wire::spawn(&mut Command::new(host)).map_err(|error| transport_error(&error))?;
        let mut runtime = Self {
            module,
            host: host.to_owned(),
            session: Arc::new(()),
            wire: Some(wire),
            models: 0,
            instances: 0,
        };
        let module = Arc::clone(&runtime.module);
        let envelope = module.schema().envelope();
        runtime.transaction(|wire| {
            wire.u32(LOAD)?;
            wire.u32(PROTOCOL)?;
            wire.u32(match envelope.abi {
                Abi::V03 => 3,
                Abi::V04 => 4,
            })?;
            wire.u32(envelope.descriptor_count)?;
            wire.u32(envelope.descriptor_stride)?;
            let length = u64::try_from(module.bytes().len())
                .map_err(|_| invalid("OSDI module size overflow"))?;
            wire.input.write_all(&length.to_ne_bytes())?;
            wire.input.write_all(module.bytes())?;
            wire.acknowledge()
        })?;
        Ok(runtime)
    }

    pub(super) fn fresh(&self) -> SpiceResult<Self> {
        Self::start(Arc::clone(&self.module), &self.host)
    }

    fn transaction<T>(
        &mut self,
        operation: impl FnOnce(&mut Wire) -> io::Result<T>,
    ) -> SpiceResult<T> {
        let wire = self
            .wire
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("OSDI runtime is closed"))?;
        match operation(wire) {
            Ok(result) => Ok(result),
            Err(error) => {
                self.wire = None;
                Err(transport_error(&error))
            }
        }
    }

    /// Allocate and prepare a model, leaving omitted parameters to the
    /// native setup callback.
    ///
    /// # Errors
    /// Foreign artifact, invalid context, or native setup/transport failure.
    pub fn setup_model(
        &mut self,
        binding: Arc<BoundModel>,
        simulation: SimulationParameters,
    ) -> SpiceResult<NativeModel> {
        simulation.validate()?;
        if binding.parameters().digest() != &self.module.schema().envelope().sha256 {
            return Err(SpiceError::circuit("foreign OSDI model artifact"));
        }
        let id = self.models;
        let next = id
            .checked_add(1)
            .ok_or_else(|| SpiceError::circuit("OSDI model count overflow"))?;
        self.transaction(|wire| {
            wire.u32(MODEL)?;
            wire.u32(binding.parameters().descriptor())?;
            wire.reals(&simulation.values(false))?;
            wire.parameters(binding.parameters())?;
            wire.acknowledge()
        })?;
        self.models = next;
        Ok(NativeModel {
            session: Arc::clone(&self.session),
            id,
            binding,
            simulation,
        })
    }

    /// Prepare a model instance at the explicit absolute temperature in
    /// kelvins. The returned collapse decisions must precede MNA binding.
    ///
    /// # Errors
    /// Foreign model/session, invalid temperature or context, or native
    /// setup/transport failure.
    pub fn setup_instance(
        &mut self,
        model: &NativeModel,
        binding: Arc<BoundInstance>,
        temperature: Real,
        simulation: SimulationParameters,
    ) -> SpiceResult<NativeInstance> {
        simulation.validate()?;
        if !Arc::ptr_eq(&model.session, &self.session)
            || !std::ptr::eq(model.binding.as_ref(), binding.model())
            || model.simulation.nominal_temperature.to_bits()
                != simulation.nominal_temperature.to_bits()
            || !temperature.is_finite()
            || temperature <= 0.
        {
            return Err(SpiceError::circuit("invalid OSDI instance setup binding"));
        }
        let descriptor = self.module.descriptor(binding.parameters().descriptor())?;
        let mut collapsed = filled_vec(
            descriptor.collapsible_nodes.len(),
            false,
            "OSDI collapse decisions",
        )?;
        let id = self.instances;
        let next = id
            .checked_add(1)
            .ok_or_else(|| SpiceError::circuit("OSDI instance count overflow"))?;
        self.transaction(|wire| {
            wire.u32(INSTANCE)?;
            wire.u32(model.id)?;
            wire.u32(count(binding.connected_terminals())?)?;
            wire.real(temperature)?;
            wire.reals(&simulation.values(false))?;
            wire.parameters(binding.parameters())?;
            wire.acknowledge()?;
            for active in &mut collapsed {
                *active = match wire.read_u32()? {
                    0 => false,
                    1 => true,
                    _ => return Err(invalid("invalid OSDI collapse decision")),
                };
            }
            Ok(())
        })?;
        self.instances = next;
        Ok(NativeInstance {
            session: Arc::clone(&self.session),
            id,
            binding,
            model_id: model.id,
            model_simulation: model.simulation,
            temperature,
            simulation,
            collapsed,
            output: None,
            valid: false,
        })
    }

    /// Transactionally allocate internal circuit nodes and prebind the
    /// helper's compact solution, state and Jacobian pointer mappings.
    ///
    /// # Errors
    /// Foreign/already-bound instance, invalid circuit topology or native
    /// transport failure.
    pub fn bind_instance(
        &mut self,
        instance: &mut NativeInstance,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        terminals: &[NodeId],
    ) -> SpiceResult<BoundTopology> {
        if !Arc::ptr_eq(&instance.session, &self.session) || instance.output.is_some() {
            return Err(SpiceError::circuit("invalid OSDI runtime instance binding"));
        }
        nodes.transaction(|nodes| {
            let topology =
                instance
                    .binding
                    .bind_nodes(nodes, name, terminals, &instance.collapsed)?;
            self.bind_existing(instance, &topology)?;
            Ok(topology)
        })
    }

    pub(super) fn bind_existing(
        &mut self,
        instance: &mut NativeInstance,
        topology: &BoundTopology,
    ) -> SpiceResult<()> {
        if !Arc::ptr_eq(&instance.session, &self.session) || instance.output.is_some() {
            return Err(SpiceError::circuit("invalid OSDI runtime instance binding"));
        }
        let descriptor = self
            .module
            .descriptor(instance.binding.parameters().descriptor())?;
        let output = NativeOutput::new(descriptor, topology.callback_rows().len())?;
        self.transaction(|wire| {
            wire.u32(BIND)?;
            wire.u32(instance.id)?;
            wire.u32(count(topology.callback_rows().len())?)?;
            for &index in topology.callback_indices() {
                wire.u32(index)?;
            }
            wire.acknowledge()
        })?;
        instance.output = Some(output);
        Ok(())
    }

    pub(super) fn evaluate_workspaces<'a, I>(&mut self, workspaces: I) -> SpiceResult<()>
    where
        I: ExactSizeIterator<Item = &'a RefCell<Workspace>> + Clone,
    {
        if workspaces.len() == 0 {
            return Ok(());
        }
        for workspace in workspaces.clone() {
            let mut workspace = workspace
                .try_borrow_mut()
                .map_err(|_| SpiceError::circuit("OSDI evaluation workspace already borrowed"))?;
            workspace.evaluation().validate(&self.session)?;
            workspace.instance.valid = false;
        }
        self.transaction(|wire| {
            wire.u32(EVALUATE)?;
            wire.u32(count(workspaces.len())?)?;
            for workspace in workspaces.clone() {
                let mut workspace = workspace
                    .try_borrow_mut()
                    .map_err(|_| invalid("OSDI workspace borrowed"))?;
                workspace.evaluation().write(wire)?;
            }
            wire.acknowledge()?;
            for workspace in workspaces.clone() {
                let mut workspace = workspace
                    .try_borrow_mut()
                    .map_err(|_| invalid("OSDI workspace borrowed"))?;
                workspace
                    .instance
                    .output
                    .as_mut()
                    .ok_or_else(|| invalid("unbound OSDI lane"))?
                    .read(wire)?;
            }
            Ok(())
        })?;
        for workspace in workspaces {
            workspace
                .try_borrow_mut()
                .map_err(|_| SpiceError::circuit("OSDI workspace borrowed"))?
                .instance
                .valid = true;
        }
        Ok(())
    }

    /// Evaluate multiple instances in one request. The input state belongs
    /// to the current trial; caller-owned accepted histories are untouched.
    ///
    /// # Errors
    /// Invalid lane dimensions, context or ownership, duplicate lanes,
    /// native evaluation/transport failure, or nonfinite output.
    pub fn evaluate(&mut self, lanes: &mut [Evaluation<'_>]) -> SpiceResult<()> {
        if lanes.is_empty() {
            return Ok(());
        }
        for lane in lanes.iter() {
            lane.validate(&self.session)?;
        }
        for lane in lanes.iter_mut() {
            lane.instance.valid = false;
        }
        self.transaction(|wire| {
            wire.u32(EVALUATE)?;
            wire.u32(count(lanes.len())?)?;
            for lane in lanes.iter() {
                lane.write(wire)?;
            }
            wire.acknowledge()?;
            for lane in lanes.iter_mut() {
                lane.instance
                    .output
                    .as_mut()
                    .ok_or_else(|| invalid("unbound OSDI lane"))?
                    .read(wire)?;
            }
            Ok(())
        })?;
        for lane in lanes.iter_mut() {
            lane.instance.valid = true;
        }
        Ok(())
    }
}

fn transport_error(error: &io::Error) -> SpiceError {
    SpiceError::circuit(format!("OSDI native host: {error}"))
}
