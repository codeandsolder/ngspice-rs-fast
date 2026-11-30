//! Explicit admission and instance topology for prepared OSDI modules.
//!
//! The caller selects the artifact and its expected digest. Admission does not
//! execute native code, invoke a compiler, or infer a device from a deck.

use std::{fmt, mem::size_of, sync::Arc};

use model_prepare_osdi::{
    ModuleEnvelope,
    binding::{BoundParameters, Scope},
    schema::{Device, ModuleSchema, inspect_schema},
};
use object::Architecture;

use crate::primitives::{NodeAppend, NodeId, SpiceError, SpiceResult};

pub(super) mod batch;
mod device;
mod runtime;
mod topology;
pub use device::NativeDevice;
pub use runtime::{
    Evaluation, EvaluationContext, NativeAnalysis, NativeInstance, NativeLimiting, NativeModel,
    NativeOutput, NativeRuntime, SimulationParameters,
};
pub use topology::{BoundTopology, Coordinate, InstanceTopology, StateLayout};

/// A host-compatible, explicitly identified immutable module snapshot.
///
/// Static ABI inspection is not a guarantee of native code safety. The
/// runtime consumes these exact bytes, not reopen the original file.
pub struct AdmittedModule {
    bytes: Arc<[u8]>,
    schema: ModuleSchema,
}

impl fmt::Debug for AdmittedModule {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("AdmittedModule")
            .field("envelope", self.schema.envelope())
            .finish_non_exhaustive()
    }
}

fn host_matches(envelope: &ModuleEnvelope) -> bool {
    let architecture = match (std::env::consts::ARCH, size_of::<usize>()) {
        ("x86_64", 8) => Architecture::X86_64,
        ("x86_64", 4) => Architecture::X86_64_X32,
        ("x86", 4) => Architecture::I386,
        ("aarch64", 8) => Architecture::Aarch64,
        ("aarch64", 4) => Architecture::Aarch64_Ilp32,
        ("riscv32", 4) => Architecture::Riscv32,
        ("riscv64", 8) => Architecture::Riscv64,
        _ => return false,
    };
    cfg!(target_os = "linux")
        && envelope.architecture == architecture
        && usize::from(envelope.pointer_bytes) == size_of::<usize>()
        && envelope.little_endian == cfg!(target_endian = "little")
}

impl AdmittedModule {
    /// Inspect an explicitly supplied immutable artifact and verify its identity
    /// and host ABI. This operation never executes a constructor or callback.
    ///
    /// # Errors
    /// The bytes fail static validation, their digest differs from the caller's
    /// expected digest, or their architecture/width/byte order is incompatible.
    pub fn admit(bytes: Arc<[u8]>, expected_digest: [u8; 32]) -> SpiceResult<Self> {
        let schema = inspect_schema(&bytes)
            .map_err(|error| SpiceError::circuit(format!("OSDI artifact: {error:#}")))?;
        let envelope = schema.envelope();
        if envelope.sha256 != expected_digest {
            return Err(SpiceError::circuit("OSDI artifact digest mismatch"));
        }
        if !host_matches(envelope) {
            return Err(SpiceError::circuit(
                "OSDI artifact target does not match host",
            ));
        }
        Ok(Self { bytes, schema })
    }

    /// The precise immutable bytes checked during admission.
    #[must_use = "the runtime must consume the exact admitted bytes"]
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// The accepted descriptor schema and artifact identity.
    #[must_use = "the schema describes the validated binary and its devices"]
    pub const fn schema(&self) -> &ModuleSchema {
        &self.schema
    }

    fn descriptor(&self, ordinal: u32) -> SpiceResult<&Device> {
        self.schema
            .devices()
            .get(ordinal as usize)
            .ok_or_else(|| SpiceError::circuit("unknown OSDI descriptor ordinal"))
    }

    fn check_binding(&self, parameters: &BoundParameters, scope: Scope) -> SpiceResult<()> {
        if parameters.digest() != &self.schema.envelope().sha256 || parameters.scope() != scope {
            return Err(SpiceError::circuit(
                "OSDI parameter artifact or scope mismatch",
            ));
        }
        self.descriptor(parameters.descriptor())?;
        Ok(())
    }

    /// Admit already resolved model parameters for this exact artifact.
    /// The same immutable model binding may be shared by multiple instances.
    ///
    /// # Errors
    /// Wrong artifact, namespace, or descriptor ordinal.
    pub fn bind_model(self: &Arc<Self>, parameters: BoundParameters) -> SpiceResult<BoundModel> {
        self.check_binding(&parameters, Scope::Model)?;
        Ok(BoundModel {
            module: Arc::clone(self),
            parameters,
        })
    }
}

/// Model-level setup input, tied to a specific admitted descriptor.
#[derive(Debug)]
pub struct BoundModel {
    module: Arc<AdmittedModule>,
    parameters: BoundParameters,
}

impl BoundModel {
    /// Module supplying this model's descriptor and callbacks.
    #[must_use = "the module owns the artifact used by the bound model"]
    pub fn module(&self) -> &AdmittedModule {
        &self.module
    }

    /// Already resolved model parameter ordinals and values.
    #[must_use = "the ordinals and values are needed for model setup"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Bind one instance without resolving names again. Connected terminals
    /// form an ordered prefix of the descriptor's declared terminals.
    ///
    /// # Errors
    /// Wrong artifact, namespace or descriptor, or too many connected terminals.
    pub fn bind_instance(
        self: &Arc<Self>,
        parameters: BoundParameters,
        connected_terminals: usize,
    ) -> SpiceResult<BoundInstance> {
        self.module.check_binding(&parameters, Scope::Instance)?;
        if parameters.descriptor() != self.parameters.descriptor() {
            return Err(SpiceError::circuit(
                "OSDI instance/model descriptor mismatch",
            ));
        }
        let descriptor = self.module.descriptor(parameters.descriptor())?;
        let terminal_count = descriptor
            .nodes
            .iter()
            .take_while(|node| node.binding == model_prepare_osdi::schema::NodeBinding::Terminal)
            .count();
        if connected_terminals > terminal_count {
            return Err(SpiceError::circuit("too many OSDI connected terminals"));
        }
        Ok(BoundInstance {
            model: Arc::clone(self),
            parameters,
            connected_terminals,
        })
    }
}

/// Instance-level setup input, without any mutable runtime storage.
#[derive(Debug)]
pub struct BoundInstance {
    model: Arc<BoundModel>,
    parameters: BoundParameters,
    connected_terminals: usize,
}

impl BoundInstance {
    /// Shared immutable model-level setup input.
    #[must_use = "the model owns the artifact used by the instance"]
    pub fn model(&self) -> &BoundModel {
        &self.model
    }

    /// Already resolved instance parameter ordinals and values.
    #[must_use = "the ordinals and values are needed for instance setup"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Ordered prefix of terminals supplied by the circuit.
    #[must_use = "the connected prefix determines the topology binding"]
    pub const fn connected_terminals(&self) -> usize {
        self.connected_terminals
    }

    /// Bind setup-time topology to circuit nodes transactionally.
    ///
    /// The caller reserves resources for the retained hidden unknowns and
    /// state layout before adding the device to the circuit.
    ///
    /// # Errors
    /// Invalid terminal IDs, malformed collapse output, or a hidden-node
    /// name collision.
    pub fn bind_nodes(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        terminals: &[NodeId],
        collapsed: &[bool],
    ) -> SpiceResult<BoundTopology> {
        let descriptor = self.model.module.descriptor(self.parameters.descriptor())?;
        let topology = self.topology(collapsed)?;
        topology.bind(nodes, name, terminals, descriptor)
    }

    /// Resolve setup-time collapse decisions into distinct circuit terminals,
    /// internal unknowns and ground. No callback is invoked by this method.
    ///
    /// # Errors
    /// Malformed collapse output or an invalid descriptor binding.
    pub fn topology(&self, collapsed: &[bool]) -> SpiceResult<InstanceTopology> {
        let descriptor = self.model.module.descriptor(self.parameters.descriptor())?;
        InstanceTopology::new(
            descriptor.nodes.len(),
            self.connected_terminals,
            &descriptor.collapsible_nodes,
            collapsed,
        )
    }
}
