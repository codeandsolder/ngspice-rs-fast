//! Native BSIM3v3.3 solver policy over the common physical producer.
//!
//! Conditional drain/source primes implement external sheet resistance.
//! The producer supplies the augmented NQS equations; unsupported analyses are refused
//! explicitly rather than silently producing incomplete stamps.
#![expect(
    clippy::similar_names,
    reason = "C-translated equation symbols keep their original distinct names for source-level audit"
)]
#![expect(
    clippy::too_many_lines,
    reason = "a complete translated C numerical routine remains contiguous for equation parity review"
)]
#![expect(
    clippy::many_single_char_names,
    reason = "physical-model equation symbols are kept consistent with the ngspice C reference"
)]

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

use super::{Inputs, ModelParameters, Value, producer};
use crate::devices::limiting::{fetlim, limvds, pnjlim};
use crate::devices::models::{ModelContext, ResolvedModel};
use crate::devices::nonlinear::{JunctionPoint, junction_companion};
use crate::devices::physical_dae::TaylorContext;
use crate::devices::prepared_model::taylor::{Origin, Projection, Workspace};
use crate::devices::state::{DeviceState, IterationPhase};
use crate::devices::traits::{Device, PhysicalChargeHistory, StampContext};
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, NodeId, NodeKind, Real, SourceLoc, SpiceError, SpiceResult};
use model_compact_intrinsic::{
    bsim3v32::OccurrenceState,
    bsim3v33::{ChargeEvaluation, Point as NativePoint},
};
use model_kernel_api::{Artifact, Point, PointBuffer, Prepared};
use model_kernel_bsim::bsim3v33::{Bsim3V33Kernel, Bsim3V33Metadata};
use sha2::{Digest, Sha256};

/// State slots. The first block is `b3ld.c`'s DC state; the charge block
/// follows C's `bsim3def.h` order, with each integrated charge immediately
/// followed by its derivative slot (C `BSIM3qg`/`BSIM3cqg`, which
/// `NIintegrate` writes as `qcap+1`).
mod slot {
    pub(super) const VBS: usize = 0;
    pub(super) const VBD: usize = 1;
    pub(super) const VGS: usize = 2;
    pub(super) const VDS: usize = 3;
    pub(super) const VON: usize = 4;
    pub(super) const VDSAT: usize = 5;
    pub(super) const MODE: usize = 6;
    pub(super) const CD: usize = 7;
    pub(super) const CBS: usize = 8;
    pub(super) const CBD: usize = 9;
    pub(super) const GM: usize = 10;
    pub(super) const GDS: usize = 11;
    pub(super) const GMBS: usize = 12;
    pub(super) const GBD: usize = 13;
    pub(super) const GBS: usize = 14;
    pub(super) const GBGS: usize = 15;
    pub(super) const GBDS: usize = 16;
    pub(super) const GBBS: usize = 17;
    pub(super) const CSUB: usize = 18;
    /// `CKTstate0[BSIM3qb]` and its derivative `cqb`.
    pub(super) const QB: usize = 19;
    pub(super) const CQB: usize = 20;
    /// `CKTstate0[BSIM3qg]` and `cqg`.
    pub(super) const QG: usize = 21;
    pub(super) const CQG: usize = 22;
    /// `CKTstate0[BSIM3qd]` and `cqd`.
    pub(super) const QD: usize = 23;
    pub(super) const CQD: usize = 24;
    /// `CKTstate0[BSIM3qbs]`.
    pub(super) const QBS: usize = 25;
    /// `CKTstate0[BSIM3qbd]`.
    pub(super) const QBD: usize = 26;
    /// C `here->BSIM3qinv`, the inversion charge the noise model reads.
    pub(super) const QINV: usize = 27;
    pub(super) const COUNT: usize = 28;
    // Only allocated for transient NQS. QSTATE is physical internal storage,
    // in the same normalization as QB/QG/QD; DEFICIT is a signed coordinate.
    pub(super) const DEFICIT: usize = COUNT;
    pub(super) const QSTATE: usize = COUNT + 1;
    pub(super) const NQS_COUNT: usize = COUNT + 3;
}

/// `devsup.c`'s thermal voltage at 300.15 K (`CONSTvt0` in `main.c`).
const CONST_VT0: Real = 1.380_648_52e-23 * (27.0 + 273.15) / 1.602_176_620_8e-19;

/// How this load treated the supplied voltages (C's start/limiting phases).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Start {
    Conditions,
    Junction,
    HeldOff,
    Limited,
    Exact,
}

struct Cached {
    temperature: Real,
    nominal: Real,
    gmin: Real,
    artifact: Arc<Artifact<Bsim3V33Kernel>>,
    prepared: Prepared<Bsim3V33Kernel>,
    metadata: Bsim3V33Metadata,
}

fn kernel_error(error: model_kernel_api::Error) -> SpiceError {
    SpiceError::Numerical {
        context: "BSIM3 prepared physical evaluation".into(),
        message: match error {
            model_kernel_api::Error::Domain(message) => message,
            other => other.to_string(),
        },
    }
}

fn hash_inputs(hash: &mut Sha256, inputs: &Inputs) {
    for input in inputs.applied() {
        hash.update((input.parameter.name.len() as u64).to_le_bytes());
        hash.update(input.parameter.name.as_bytes());
        match &input.value {
            Value::Real(v) => {
                hash.update([0]);
                hash.update(v.to_bits().to_le_bytes());
            }
            Value::Integer(v) => {
                hash.update([1]);
                hash.update(v.to_le_bytes());
            }
            Value::Flag(v) => hash.update([2, u8::from(*v)]),
            Value::String(v) => {
                hash.update([3]);
                hash.update((v.len() as u64).to_le_bytes());
                hash.update(v.as_bytes());
            }
            Value::InitialConditions(values) => {
                hash.update([4]);
                hash.update((values.len() as u64).to_le_bytes());
                for value in values {
                    hash.update(value.to_bits().to_le_bytes());
                }
            }
        }
    }
}

impl Cached {
    fn compile(
        params: &ModelParameters,
        physical: &mut producer::PhysicalModel,
        instance: &DeviceInstance,
        inputs: &Inputs,
        context: &ModelContext,
    ) -> SpiceResult<Self> {
        let occurrence = physical.stage_occurrence(inputs, &instance.location)?;
        Self::compile_staged(
            params,
            physical,
            instance,
            inputs,
            context,
            occurrence.as_ref(),
            None,
        )
    }

    fn compile_staged(
        params: &ModelParameters,
        physical: &mut producer::PhysicalModel,
        instance: &DeviceInstance,
        inputs: &Inputs,
        context: &ModelContext,
        occurrence: Option<&OccurrenceState>,
        history: Option<([u8; 16], u8)>,
    ) -> SpiceResult<Self> {
        let mut hash = Sha256::new();
        hash.update(b"bsim3/native/5");
        if let Some((predecessor, event)) = history {
            hash.update([1, event]);
            hash.update(predecessor);
        } else {
            hash.update([0]);
        }
        if let Some(state) = occurrence {
            hash.update(state.length().to_bits().to_le_bytes());
        }
        hash.update([u8::from(
            params.selected.variant() == model_compact_intrinsic::ModelVariant::Bsim3V32,
        )]);
        hash.update(params.polarity.to_le_bytes());
        hash_inputs(&mut hash, &params.inputs);
        hash.update(b"occurrence");
        hash_inputs(&mut hash, inputs);
        hash.update(context.nominal_temperature.to_bits().to_le_bytes());
        hash.update(context.temperature.to_bits().to_le_bytes());
        hash.update(context.gmin.to_bits().to_le_bytes());
        let digest = hash.finalize();
        let mut fingerprint = [0; 16];
        fingerprint.copy_from_slice(&digest[..16]);
        let (artifact, prepared) =
            physical.compile_staged(inputs, &instance.location, fingerprint, occurrence)?;
        let metadata = artifact.metadata(&prepared).map_err(kernel_error)?;
        Ok(Self {
            temperature: context.temperature,
            nominal: context.nominal_temperature,
            gmin: context.gmin,
            artifact,
            prepared,
            metadata,
        })
    }

    fn prepare(
        artifact: Arc<Artifact<Bsim3V33Kernel>>,
        temperature: Real,
        nominal: Real,
        gmin: Real,
    ) -> SpiceResult<Self> {
        let values = artifact
            .descriptor()
            .parameters
            .iter()
            .map(|slot| {
                if slot.name == "gmin" {
                    gmin
                } else {
                    slot.default
                }
            })
            .collect::<Vec<_>>();
        let prepared = artifact
            .prepare(
                &values,
                model_kernel_api::TemperatureContext::uniform(temperature + 273.15),
            )
            .map_err(kernel_error)?;
        let metadata = artifact.metadata(&prepared).map_err(kernel_error)?;
        Ok(Self {
            temperature,
            nominal,
            gmin,
            artifact,
            prepared,
            metadata,
        })
    }

    fn require_charge(&self, location: &SourceLoc) -> SpiceResult<()> {
        self.metadata
            .charge_mode
            .require_dynamic()
            .map_err(|error| producer::physical_error(&error, location))
    }

    fn evaluate(&self, coordinates: &[Real], out: &mut Point<'_>) -> SpiceResult<NativePoint> {
        self.artifact
            .evaluate_observed(&self.prepared, coordinates, out)
            .map_err(kernel_error)
    }
}

/// Native source data is retained only when a model's nominal temperature
/// needs to be rebound. An external prepared occurrence never reconstructs
/// native parameters from its electrical marker.
struct NativeRecipe {
    params: ModelParameters,
    inputs: Inputs,
    instance: DeviceInstance,
    scale: Real,
}

/// Accepted native state is independent of the last numeric cache entry.
#[derive(Clone)]
struct AcceptedV32 {
    physical: producer::PhysicalModel,
    occurrence: OccurrenceState,
    cache: Rc<Cached>,
}

/// Already prepared physical occurrence. The immutable cache is shared with
/// structural rebuilds, but each device owns its current analysis cache.
#[derive(Clone)]
pub(crate) struct BoundOccurrence {
    pub(crate) instance_name: String,
    model_name: String,
    cache: Rc<Cached>,
    off: bool,
    ic: [Option<Real>; 3],
}

/// Preserve the selected producer schema and component presence. Native
/// setup defaults are not source initial conditions.
fn prepared_start_settings(
    inputs: &model_compact_intrinsic::BoundParameters,
    revision: model_compact_intrinsic::Bsim3Revision,
) -> SpiceResult<(bool, [Option<Real>; 3])> {
    use model_compact_intrinsic::{Bsim3Revision, ParameterScope, ParameterValue};
    let variant = revision.variant();
    if inputs.variant() != variant || inputs.scope() != ParameterScope::Instance {
        return Err(SpiceError::circuit(
            "prepared BSIM3 startup schema mismatch",
        ));
    }
    let get = |name| {
        let spec = variant.parameter(ParameterScope::Instance, name)?;
        inputs.get_slot(spec.slot)
    };
    let off = matches!(get("off"), Some(ParameterValue::Flag(true)));
    let ic = match revision {
        Bsim3Revision::V32(_) => {
            let mut initial = [None; 3];
            if let Some(ParameterValue::RealVector(values)) = get("ic") {
                if !(1..=3).contains(&values.len()) {
                    return Err(SpiceError::circuit("invalid prepared BSIM3 IC vector"));
                }
                // Source vector order is VDS, VGS, VBS; load order is reversed.
                for (slot, &value) in initial.iter_mut().rev().zip(values) {
                    *slot = Some(value);
                }
            }
            initial
        }
        Bsim3Revision::V33 => ["icvbs", "icvgs", "icvds"].map(|name| match get(name) {
            Some(ParameterValue::Real(value)) => Some(*value),
            _ => None,
        }),
    };
    Ok((off, ic))
}

impl BoundOccurrence {
    pub(crate) fn new(
        instance_name: String,
        model_name: String,
        artifact: Arc<Artifact<Bsim3V33Kernel>>,
        prepared: Prepared<Bsim3V33Kernel>,
        inputs: &model_compact_intrinsic::BoundParameters,
        context: &ModelContext,
    ) -> SpiceResult<Self> {
        let metadata = artifact.metadata(&prepared).map_err(kernel_error)?;
        let (off, ic) = prepared_start_settings(inputs, metadata.revision)?;
        Ok(Self {
            instance_name,
            model_name,
            off,
            ic,
            cache: Rc::new(Cached {
                temperature: context.temperature,
                nominal: context.nominal_temperature,
                gmin: context.gmin,
                artifact,
                prepared,
                metadata,
            }),
        })
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::devices) enum NativeSetupEvent {
    FirstTask,
    NextTask,
    Temperature,
    Reset,
}

impl NativeSetupEvent {
    const fn history_tag(self) -> u8 {
        match self {
            Self::FirstTask => 0,
            Self::NextTask => 1,
            Self::Temperature => 2,
            Self::Reset => 3,
        }
    }
}

/// One BSIM3 instance. Holds the defaulted model and effective parameters per
/// (temperature, nominal temperature), as C re-runs `BSIM3temp` on changes.
pub struct Bsim3 {
    name: String,
    model_name: String,
    /// External drain/gate/source/bulk, then any internal primes.
    terminals: Vec<NodeId>,
    /// Drain/source prime nodes, present when C's series conductance is nonzero.
    primes: [Option<NodeId>; 2],
    /// A signed charge-deficit coordinate, never a referenced voltage.
    deficit: Option<NodeId>,
    ac_nqs: bool,
    native: Option<Box<NativeRecipe>>,
    output: RefCell<PointBuffer>,
    taylor_workspace: RefCell<Option<Workspace>>,
    location: SourceLoc,
    polarity: Real,
    off: bool,
    ic: [Option<Real>; 3],
    cache: RefCell<Rc<Cached>>,
    accepted_v32: RefCell<Option<AcceptedV32>>,
}

impl std::fmt::Debug for Bsim3 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Bsim3")
            .field("name", &self.name)
            .field("model", &self.model_name)
            .field("polarity", &self.polarity)
            .finish_non_exhaustive()
    }
}

impl Bsim3 {
    /// Build an instance, validating everything before interning nodes.
    ///
    /// # Errors
    /// Invalid schema/setup input, ACM geometry, RSH-created internal nodes,
    /// or a nonpositive effective size (`b3check.c`).
    pub(crate) fn instantiate(
        instance: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        model: &ResolvedModel<'_>,
        context: &ModelContext,
        physical: &mut producer::PhysicalModel,
    ) -> SpiceResult<Box<dyn Device>> {
        Ok(Box::new(Self::build(
            instance, nodes, model, context, physical,
        )?))
    }

    fn build(
        instance: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        model: &ResolvedModel<'_>,
        context: &ModelContext,
        physical: &mut producer::PhysicalModel,
    ) -> SpiceResult<Self> {
        if instance.nodes.len() != 4 {
            return Err(SpiceError::parse(
                instance.location.clone(),
                "BSIM3 needs four terminals: drain, gate, source, bulk",
            ));
        }
        let params = super::model_parameters(model)?;
        let inputs = params.instance_parameters(instance, context.geometry_scale)?;
        context.validate(&params.location)?;
        let mut next = physical.clone();
        let occurrence = next.stage_occurrence(&inputs, &instance.location)?;
        let cached = Rc::new(Cached::compile_staged(
            &params,
            &mut next,
            instance,
            &inputs,
            context,
            occurrence.as_ref(),
            None,
        )?);
        let accepted_v32 = occurrence.map(|occurrence| AcceptedV32 {
            physical: next.clone(),
            occurrence,
            cache: Rc::clone(&cached),
        });
        let off = inputs
            .get("off")
            .is_some_and(|applied| matches!(applied.value, Value::Flag(true)));
        let [vds, vgs, vbs] = inputs.initial_conditions();
        let ic = [vbs, vgs, vds];
        let native = NativeRecipe {
            params,
            inputs,
            instance: instance.clone(),
            scale: context.geometry_scale,
        };
        let device = Self::bind(
            instance,
            nodes,
            model.card().name.clone(),
            cached,
            Some(Box::new(native)),
            off,
            ic,
        )?;
        *device.accepted_v32.borrow_mut() = accepted_v32;
        *physical = next;
        Ok(device)
    }

    pub(crate) fn instantiate_prepared(
        instance: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        occurrence: &BoundOccurrence,
    ) -> SpiceResult<Box<dyn Device>> {
        if !instance
            .name
            .eq_ignore_ascii_case(&occurrence.instance_name)
            || !instance.parameters.is_empty()
            || instance.nodes.len() != 4
        {
            return Err(SpiceError::parse(
                instance.location.clone(),
                "prepared BSIM3 occurrence identity or marker parameters mismatch",
            ));
        }
        Ok(Box::new(Self::bind(
            instance,
            nodes,
            occurrence.model_name.clone(),
            Rc::clone(&occurrence.cache),
            None,
            occurrence.off,
            occurrence.ic,
        )?))
    }

    fn bind(
        instance: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        model_name: String,
        cached: Rc<Cached>,
        native: Option<Box<NativeRecipe>>,
        off: bool,
        ic: [Option<Real>; 3],
    ) -> SpiceResult<Self> {
        let output = PointBuffer::new(cached.artifact.descriptor()).map_err(kernel_error)?;
        let [drain, _, source, _] = cached.metadata.intrinsic_rows;
        let (terminals, primes, deficit) = nodes.transaction(|staged| {
            let mut terminals: Vec<NodeId> = instance
                .nodes
                .iter()
                .map(|n| staged.intern(n))
                .collect::<SpiceResult<Vec<_>>>()?;
            let mut primes = [None; 2];
            for (index, present, suffix) in [(0, drain != 0, "drain"), (1, source != 2, "source")] {
                if !present {
                    continue;
                }
                let name = format!("{}#{suffix}", instance.name);
                if staged.get(&name).is_some() {
                    return Err(SpiceError::circuit(format!(
                        "{}: internal node name collision: {name}",
                        instance.name
                    )));
                }
                let prime = staged.intern(&name)?;
                staged.set_kind(prime, NodeKind::Internal)?;
                terminals.push(prime);
                primes[index] = Some(prime);
            }
            let deficit = if let Some(row) = cached.metadata.deficit_row {
                if row != terminals.len() {
                    return Err(SpiceError::circuit("BSIM3 invalid deficit layout"));
                }
                let name = format!("{}#charge", instance.name);
                if staged.get(&name).is_some() {
                    return Err(SpiceError::circuit(format!(
                        "{}: internal node name collision: {name}",
                        instance.name
                    )));
                }
                let node = staged.intern(&name)?;
                staged.set_kind(node, NodeKind::Internal)?;
                terminals.push(node);
                Some(node)
            } else {
                None
            };
            Ok((terminals, primes, deficit))
        })?;
        Ok(Self {
            name: instance.name.clone(),
            model_name,
            terminals,
            primes,
            deficit,
            ac_nqs: cached.metadata.charge_mode.ac_nqs(),
            polarity: Real::from(cached.metadata.polarity),
            native,
            output: RefCell::new(output),
            taylor_workspace: RefCell::new(None),
            location: instance.location.clone(),
            off,
            ic,
            cache: RefCell::new(cached),
            accepted_v32: RefCell::new(None),
        })
    }

    /// The setup for these temperatures, rebuilt when C would re-run
    /// `BSIM3temp`. Share the immutable snapshot so no cell borrow outlives
    /// the call and repeated loads do not clone the parameter tables.
    fn ensure(&self, temperature: Real, nominal: Real, gmin: Real) -> SpiceResult<Rc<Cached>> {
        let mut cache = self
            .cache
            .try_borrow_mut()
            .map_err(|_| SpiceError::circuit(format!("{}: reentrant BSIM3 load", self.name)))?;
        if cache.temperature.to_bits() != temperature.to_bits()
            || cache.nominal.to_bits() != nominal.to_bits()
            || cache.gmin.to_bits() != gmin.to_bits()
        {
            let accepted = self.accepted_v32.borrow();
            let baseline = accepted
                .as_ref()
                .map_or_else(|| cache.as_ref(), |state| state.cache.as_ref());
            let next = if baseline.nominal.to_bits() == nominal.to_bits() {
                Cached::prepare(Arc::clone(&baseline.artifact), temperature, nominal, gmin)?
            } else {
                let mut context = ModelContext::new(temperature, nominal).with_junction_gmin(gmin);
                let native = self.native.as_ref().ok_or_else(|| {
                    SpiceError::circuit(
                        "prepared BSIM3 nominal-temperature change requires candidate elaboration",
                    )
                })?;
                context.geometry_scale = native.scale;
                if let Some(accepted) = accepted.as_ref() {
                    let mut physical = accepted.physical.stage_model_setup(&context)?;
                    Cached::compile_staged(
                        &native.params,
                        &mut physical,
                        &native.instance,
                        &native.inputs,
                        &context,
                        Some(&accepted.occurrence),
                        Some((accepted.cache.artifact.descriptor().fingerprint, 4)),
                    )?
                } else {
                    Cached::compile(
                        &native.params,
                        &mut native.params.physical_model(&context)?,
                        &native.instance,
                        &native.inputs,
                        &context,
                    )?
                }
            };
            if next.metadata.intrinsic_rows != cache.metadata.intrinsic_rows
                || next.metadata.deficit_row != cache.metadata.deficit_row
                || next.metadata.charge_mode != cache.metadata.charge_mode
            {
                return Err(SpiceError::circuit(
                    "BSIM3 temperature change requires a new topology",
                ));
            }
            *cache = Rc::new(next);
        }
        Ok(Rc::clone(&cache))
    }

    pub(in crate::devices) fn has_native_v32_history(&self) -> bool {
        self.accepted_v32.borrow().is_some()
    }

    /// One actual C setup/temperature event, in declaration occurrence order.
    /// Models share the previous final model-check snapshot. Compile all
    /// replacements before publishing any history, and never touch history
    /// from a scalar load or speculative preflight.
    pub(in crate::devices) fn advance_native_v32(
        devices: &[crate::devices::ElaboratedDevice],
        indices: &[usize],
        context: &ModelContext,
        event: NativeSetupEvent,
    ) -> SpiceResult<()> {
        use std::collections::BTreeMap;
        if indices.is_empty() {
            return Ok(());
        }
        let mut models = BTreeMap::new();
        let mut active = Vec::new();
        for &index in indices {
            let entry = &devices[index];
            let Some(device) = (entry.as_ref() as &dyn std::any::Any).downcast_ref::<Self>() else {
                continue;
            };
            let Some(previous) = device.accepted_v32.borrow().clone() else {
                continue;
            };
            if event == NativeSetupEvent::FirstTask
                && previous.cache.temperature.to_bits() == context.temperature.to_bits()
                && previous.cache.nominal.to_bits() == context.nominal_temperature.to_bits()
                && previous.cache.gmin.to_bits() == context.gmin.to_bits()
            {
                continue;
            }
            models.insert(
                device.model_name.to_ascii_lowercase(),
                previous.physical.clone(),
            );
            active.push((device, previous));
        }
        for physical in models.values_mut() {
            *physical = match event {
                NativeSetupEvent::FirstTask | NativeSetupEvent::Reset => {
                    physical.reset_model(context)?
                }
                NativeSetupEvent::NextTask => physical.stage_model_setup(context)?,
                NativeSetupEvent::Temperature => physical.stage_temperature(context)?,
            };
        }
        let mut staged = Vec::with_capacity(active.len());
        for (device, previous) in active {
            let native = device
                .native
                .as_ref()
                .ok_or_else(|| SpiceError::circuit("missing native BSIM3 recipe"))?;
            let physical = models
                .get_mut(&device.model_name.to_ascii_lowercase())
                .ok_or_else(|| SpiceError::circuit("missing native BSIM3 model history"))?;
            let occurrence = match event {
                NativeSetupEvent::NextTask => physical.next_setup(&previous.occurrence)?,
                NativeSetupEvent::Reset => physical
                    .stage_occurrence(&native.inputs, &native.instance.location)?
                    .ok_or_else(|| SpiceError::circuit("missing native BSIM3 reset occurrence"))?,
                NativeSetupEvent::FirstTask | NativeSetupEvent::Temperature => previous.occurrence,
            };
            let history = if matches!(event, NativeSetupEvent::FirstTask | NativeSetupEvent::Reset)
            {
                None
            } else {
                Some((
                    previous.cache.artifact.descriptor().fingerprint,
                    event.history_tag(),
                ))
            };
            let cache = Rc::new(Cached::compile_staged(
                &native.params,
                physical,
                &native.instance,
                &native.inputs,
                context,
                Some(&occurrence),
                history,
            )?);
            if cache.metadata.intrinsic_rows != previous.cache.metadata.intrinsic_rows
                || cache.metadata.deficit_row != previous.cache.metadata.deficit_row
                || cache.metadata.charge_mode != previous.cache.metadata.charge_mode
            {
                return Err(SpiceError::circuit(
                    "BSIM3 native setup requires a new topology",
                ));
            }
            staged.push((
                device,
                AcceptedV32 {
                    physical: physical.clone(),
                    occurrence,
                    cache,
                },
            ));
        }
        for (device, history) in staged {
            *device.cache.borrow_mut() = Rc::clone(&history.cache);
            *device.accepted_v32.borrow_mut() = Some(history);
        }
        Ok(())
    }

    /// Transfer the accepted physical history to an identical source
    /// occurrence in the fresh circuit for a subsequent job of one task.
    pub(in crate::devices) fn inherit_native_v32(&self, previous: &Self) {
        let (Some(next), Some(old)) = (&self.native, &previous.native) else {
            return;
        };
        if next.params != old.params
            || next.inputs != old.inputs
            || self.model_name != previous.model_name
        {
            return;
        }
        let history = previous.accepted_v32.borrow().clone();
        if let Some(history) = history {
            let mut cache = self.cache.borrow_mut();
            if cache.metadata.intrinsic_rows == history.cache.metadata.intrinsic_rows
                && cache.metadata.deficit_row == history.cache.metadata.deficit_row
                && cache.metadata.charge_mode == history.cache.metadata.charge_mode
            {
                *cache = Rc::clone(&history.cache);
                *self.accepted_v32.borrow_mut() = Some(history);
            }
        }
    }

    fn coordinates(&self, voltage: impl Fn(NodeId) -> Real) -> [Real; 7] {
        let mut output = [0.; 7];
        let origin = voltage(self.primes[1].unwrap_or(self.terminals[2]));
        for (value, node) in output.iter_mut().zip(&self.terminals) {
            *value = voltage(*node)
                - if Some(*node) == self.deficit {
                    0.
                } else {
                    origin
                };
        }
        output
    }

    /// C `b3getic.c`: under `uic`, unset IC components are the terminal
    /// voltages; otherwise they are zero (`b3set.c` defaults).
    fn start_conditions(
        &self,
        conditions: bool,
        voltage: impl Fn(NodeId) -> Real,
    ) -> [Option<Real>; 3] {
        let [d, g, s, b] = [0, 1, 2, 3].map(|k| self.terminals[k]);
        let mut result = self.ic;
        if conditions {
            let filled = [
                voltage(b) - voltage(s),
                voltage(g) - voltage(s),
                voltage(d) - voltage(s),
            ];
            for (value, fallback) in result.iter_mut().zip(filled) {
                if value.is_none() {
                    *value = Some(fallback);
                }
            }
        }
        result
    }

    /// C `b3ld.c`'s start and limiting block.
    fn select(
        cached: &Cached,
        states: &DeviceState<'_>,
        raw: [Real; 3],
        ic: [Option<Real>; 3],
        off: bool,
        polarity: Real,
        xfact: Real,
    ) -> ([Real; 3], Start, bool) {
        let scaled = [0, 1, 2].map(|k| polarity * ic[k].unwrap_or(0.));
        if states.initial_conditions() {
            let v = if off { [0.; 3] } else { scaled };
            return (v, Start::Conditions, true);
        }
        if !states.device_limiting() {
            return (raw, Start::Exact, false);
        }
        match states.phase() {
            IterationPhase::Junction => {
                let v = if off {
                    [0.; 3]
                } else if scaled.iter().all(|v| *v == 0.) {
                    // `b3ld.c`: Vbs=0, Vgs=type*Vth0+0.1, Vds=0.1.
                    [0., polarity.mul_add(cached.metadata.vth0, 0.1), 0.1]
                } else {
                    scaled
                };
                (v, Start::Junction, true)
            }
            IterationPhase::Fix if off => ([0.; 3], Start::HeldOff, true),
            IterationPhase::Predict if states.initial_transient() => {
                // b3ld.c MODEINITTRAN: CKTstate1's voltages, unlimited, and
                // Check stays 1.
                match (
                    states.accepted(1, slot::VBS),
                    states.accepted(1, slot::VGS),
                    states.accepted(1, slot::VDS),
                ) {
                    (Some(vbs), Some(vgs), Some(vds)) => ([vbs, vgs, vds], Start::Junction, true),
                    _ => (raw, Start::Exact, false),
                }
            }
            IterationPhase::Predict => {
                // b3ld.c MODEINITPRED: DEVpred's extrapolation, limited against
                // CKTstate1 (copied into CKTstate0).
                let values = (
                    states.predicted(slot::VBS, xfact),
                    states.predicted(slot::VGS, xfact),
                    states.predicted(slot::VDS, xfact),
                    states.accepted(1, slot::VBS),
                    states.accepted(1, slot::VGS),
                    states.accepted(1, slot::VDS),
                    states.accepted(1, slot::VON),
                );
                let (
                    Some(vbs),
                    Some(vgs),
                    Some(vds),
                    Some(old_vbs),
                    Some(old_vgs),
                    Some(old_vds),
                    Some(von),
                ) = values
                else {
                    return (raw, Start::Exact, false);
                };
                let (v, check) = limit([vbs, vgs, vds], [old_vbs, old_vgs, old_vds], von, cached);
                (v, Start::Limited, check)
            }
            IterationPhase::Fix | IterationPhase::Float => {
                let previous = |slot: usize| states.iterate(slot).filter(|v| v.is_finite());
                let values = (
                    previous(slot::VBS),
                    previous(slot::VBD),
                    previous(slot::VGS),
                    previous(slot::VDS),
                    previous(slot::VON),
                );
                let (Some(old_vbs), Some(old_vbd), Some(old_vgs), Some(old_vds), Some(von)) =
                    values
                else {
                    return (raw, Start::Exact, false);
                };
                let (v, check) = limit(raw, [old_vbs, old_vgs, old_vds], von, cached);
                let _ = old_vbd;
                (v, Start::Limited, check)
            }
        }
    }
    /// Check the internal charge-deficit equation in amperes, independently
    /// of its numerical coordinate scale. The solver intentionally excludes
    /// this mixed-unit row from ordinary node-voltage convergence tests.
    fn deficit_not_converged(
        &self,
        context: &crate::devices::ConvergenceContext<'_>,
    ) -> SpiceResult<bool> {
        let Some(node) = self.deficit else {
            return Ok(false);
        };
        let model = context.model_context;
        let cached = self.ensure(model.temperature, model.nominal_temperature, model.gmin)?;
        let row = cached
            .metadata
            .deficit_row
            .ok_or_else(|| SpiceError::circuit("BSIM3 missing deficit row"))?;
        let coordinates = self.coordinates(|node| context.voltage(node));
        let mut buffer = self.output.borrow_mut();
        let mut point = buffer.point();
        let width = self.terminals.len();
        cached.evaluate(&coordinates[..width], &mut point)?;
        let scale = self.polarity * cached.metadata.multiplier;
        let charge = point.charge[row] / scale;
        let (rate, rounding) = if let Some(coefficients) = context.integration {
            let companion =
                crate::devices::nonlinear::charge::ChargeBranch::new(slot::QSTATE, charge, 1.)
                    .companion(coefficients, |age, slot| context.accepted(age, slot))?;
            let rounding = (4. * Real::EPSILON * companion.conductance.abs())
                .mul_add(charge.abs(), 4. * Real::EPSILON * companion.current.abs())
                * scale.abs();
            (companion.derivative * scale, rounding)
        } else {
            (0., 0.)
        };
        let current = point.current[row];
        let last = |slot| {
            context
                .states
                .get(slot)
                .copied()
                .ok_or_else(|| SpiceError::circuit("BSIM3 missing deficit trial history"))
        };
        let disagree = |actual: Real, expected: Real, floor: Real| {
            !actual.is_finite()
                || !expected.is_finite()
                || (actual - expected).abs()
                    > context
                        .reltol
                        .mul_add(actual.abs().max(expected.abs()), context.abstol + floor)
        };
        // Both the solved residual and the last trial's history must agree.
        // Otherwise a small change of the scaled coordinate could accept a
        // materially different relaxation current or stale storage rate.
        let previous_current = point.conductance[row * width + row] * last(slot::DEFICIT)?;
        Ok(disagree(current, -rate, rounding)
            || disagree(current, previous_current, 0.)
            || disagree(rate, last(slot::QSTATE + 1)? * scale, rounding)
            || !context.voltage(node).is_finite())
    }

    fn stamp_point<const N: usize, const E: usize>(
        &self,
        context: &mut StampContext<'_>,
        rows: [usize; N],
        coordinates: &[Real],
        point: &Point<'_>,
        dynamic: [Real; 7],
    ) -> SpiceResult<()> {
        let width = self.terminals.len();
        let integration = context.integration;
        let derivative = |row: usize, col: usize| {
            let index = row * width + col;
            integration.map_or_else(
                || point.conductance[index],
                |coeff| coeff.ag()[0].mul_add(point.capacitance[index], point.conductance[index]),
            )
        };
        let mut entries = [(NodeId::GROUND, NodeId::GROUND, 0.); E];
        for (i, row) in rows.into_iter().enumerate() {
            let mut rhs = -point.current[row] - dynamic[row];
            for (j, col) in rows.into_iter().enumerate() {
                let value = derivative(row, col);
                entries[i * N + j] = (self.terminals[row], self.terminals[col], value);
                // Electrical gauge invariance gives a row-local reference;
                // series branches contribute no nonlinear RHS.
                let reference = if i < 4 && j < 4 { coordinates[row] } else { 0. };
                rhs = value.mul_add(coordinates[col] - reference, rhs);
            }
            context.stamp_rhs(self.terminals[row], rhs)?;
        }
        // The intrinsic diagonal already includes the series conductance.
        // Absent branches use the ground sentinel so the fixed-batch trace
        // contains only the structural entries of the actual occurrence.
        for (branch, (external, inner)) in [(0, rows[0]), (2, rows[2])].into_iter().enumerate() {
            if external != inner {
                for (offset, (row, col)) in
                    [(external, external), (external, inner), (inner, external)]
                        .into_iter()
                        .enumerate()
                {
                    entries[N * N + branch * 3 + offset] = (
                        self.terminals[row],
                        self.terminals[col],
                        derivative(row, col),
                    );
                }
            }
        }
        context.stamp_fixed(entries)
    }
}

/// `b3ld.c`'s limiting block over `DEVfetlim`, `DEVlimvds` and `DEVpnjlim`.
fn limit(raw: [Real; 3], old: [Real; 3], von: Real, cached: &Cached) -> ([Real; 3], bool) {
    let [vbs_in, vgs_in, vds_in] = raw;
    let [old_vbs, old_vgs, old_vds] = old;
    let vcrit = cached.metadata.vcrit;
    let vgd_raw = vgs_in - vds_in;
    let mut check = false;
    let (vgs, vds);
    if old_vds >= 0. {
        let limited_vgs = fetlim(vgs_in, old_vgs, von);
        let candidate = if limited_vgs.to_bits() == vgs_in.to_bits() {
            vds_in
        } else {
            limited_vgs - vgd_raw
        };
        vgs = limited_vgs;
        vds = limvds(candidate, old_vds);
    } else {
        let limited_vgd = fetlim(vgd_raw, old_vgs - old_vds, von);
        let same_gate = limited_vgd.to_bits() == vgd_raw.to_bits();
        let candidate = if same_gate {
            vds_in
        } else {
            vgs_in - limited_vgd
        };
        vds = -limvds(-candidate, -old_vds);
        vgs = if same_gate && vds.to_bits() == vds_in.to_bits() {
            vgs_in
        } else {
            limited_vgd + vds
        };
    }
    let vbs = if vds >= 0. {
        let result = pnjlim(vbs_in, old_vbs, CONST_VT0, vcrit);
        check |= result.limited;
        result.value
    } else {
        let vbd_in = vbs_in - vds_in;
        let result = pnjlim(vbd_in, vbs_in - old_vds, CONST_VT0, vcrit);
        check |= result.limited;
        if !result.limited && vds.to_bits() == vds_in.to_bits() {
            vbs_in
        } else {
            result.value + vds
        }
    };
    ([vbs, vgs, vds], check)
}

impl Device for Bsim3 {
    fn validate_dc_inputs(&self, context: &crate::devices::ModelContext) -> SpiceResult<()> {
        self.ensure(
            context.temperature,
            context.nominal_temperature,
            context.gmin,
        )
        .map(|_| ())
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn model_name(&self) -> Option<&str> {
        Some(&self.model_name)
    }

    fn designator(&self) -> char {
        'm'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn external_terminals(&self) -> &[NodeId] {
        &self.terminals[..4]
    }

    fn constitutive_nodes(&self) -> &[NodeId] {
        self.deficit.as_slice()
    }

    fn is_nonlinear(&self) -> bool {
        true
    }

    fn has_start_settings(&self) -> bool {
        self.off || self.ic.iter().any(Option::is_some)
    }

    fn state_count(&self) -> usize {
        if self.deficit.is_some() {
            slot::NQS_COUNT
        } else {
            slot::COUNT
        }
    }

    fn c_device_type(&self) -> crate::devices::setup::CDeviceType {
        crate::devices::setup::CDeviceType::Bsim
    }

    /// C's BSIM3 has no `DEVdisto` (`bsim3init.c`): `.disto` sees only its
    /// AC load.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    /// The three independent electrical storage pairs from `BSIM3trunc`,
    /// plus the independent augmented storage when transient NQS is enabled.
    /// Extrinsic terminal charge alone cannot bound the channel-state error.
    fn truncation_slots(&self) -> Vec<usize> {
        let mut slots = vec![slot::QB, slot::QG, slot::QD];
        if self.deficit.is_some() {
            slots.push(slot::QSTATE);
        }
        slots
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if context.mode.is_ac() {
            return Err(SpiceError::not_yet_ported(
                format!("{}: BSIM3 small-signal load", self.name),
                "src/spicelib/devices/bsim3/b3acld.c",
            ));
        }
        let cached = self.ensure(
            context.temperature,
            context.nominal_temperature,
            context.gmin,
        )?;
        let [d, g, s, b] = [0, 1, 2, 3].map(|k| self.terminals[k]);
        let dp = self.primes[0].unwrap_or(d);
        let sp = self.primes[1].unwrap_or(s);
        let voltage = |node: NodeId| context.node_voltage(node);
        let pol = self.polarity;
        let raw = [
            pol * (voltage(b) - voltage(sp)),
            pol * (voltage(g) - voltage(sp)),
            pol * (voltage(dp) - voltage(sp)),
        ];
        let ic = self.start_conditions(context.states.initial_conditions(), voltage);
        // C `xfact = CKTdelta / CKTdeltaOld[1]`; one in a `.dc` sweep.
        let ratio = context
            .integration
            .map_or(1., crate::maths::integrator::Coefficients::predictor_ratio);
        let ([vbs, vgs, vds], start, check) =
            Self::select(&cached, &context.states, raw, ic, self.off, pol, ratio);
        let mut coordinates = [0.; 7];
        let rows = cached.metadata.intrinsic_rows;
        for (row, value) in rows.into_iter().zip([vds, vgs, 0., vbs]) {
            coordinates[row] = pol * value;
        }
        // A series resistor is exactly linear. Evaluate it at zero drop
        // without changing the nonlinear intrinsic coordinates. Its Jacobian
        // still stamps the two real circuit nodes, but no large g*V terms
        // need cancel out of the nonlinear right hand side.
        coordinates[0] = coordinates[rows[0]];
        coordinates[2] = coordinates[rows[2]];
        if let Some(row) = cached.metadata.deficit_row {
            let raw = voltage(self.terminals[row]);
            let states = &context.states;
            coordinates[row] = if states.initial_conditions() {
                0.
            } else if !states.device_limiting() {
                raw
            } else {
                match states.phase() {
                    IterationPhase::Junction => 0.,
                    IterationPhase::Fix if self.off => 0.,
                    IterationPhase::Predict if states.initial_transient() => {
                        states.accepted(1, slot::DEFICIT).unwrap_or(raw)
                    }
                    IterationPhase::Predict => {
                        states.predicted(slot::DEFICIT, ratio).unwrap_or(raw)
                    }
                    _ => raw,
                }
            };
            context.states.set(slot::DEFICIT, coordinates[row])?;
        }
        let coordinates = &coordinates[..self.terminals.len()];
        let mut buffer = self.output.borrow_mut();
        let mut point = buffer.point();
        if context.integration.is_some() {
            cached.require_charge(&self.location)?;
        }
        let observed = cached.evaluate(coordinates, &mut point)?;
        if context.matrix.capturing_bias_residual() {
            let width = self.terminals.len();
            let series = [(0, rows[0]), (2, rows[2])].map(|(outer, inner)| {
                let drop = context.node_voltage(self.terminals[outer])
                    - context.node_voltage(self.terminals[inner]);
                (
                    (outer, inner),
                    point.conductance[outer * width + outer] * drop,
                )
            });
            crate::devices::prepared_model::capture_physical_bias(
                context,
                cached.artifact.descriptor(),
                &self.terminals,
                &point,
                |incidence, value| {
                    if let model_kernel_api::residual::Incidence::Branch { positive, negative } =
                        incidence
                    {
                        for ((outer, inner), current) in series {
                            let distinct = outer != inner;
                            let same_branch = (positive, negative) == (outer, inner);
                            if distinct && same_branch {
                                return current;
                            }
                        }
                    }
                    value
                },
            )?;
        }
        let e = observed.dc;
        let report = match start {
            Start::Junction => true,
            Start::Limited => {
                check
                    || (context.matrix.capturing_bias_residual()
                        && raw.map(Real::to_bits) != [vbs, vgs, vds].map(Real::to_bits))
            }
            Start::Conditions | Start::Exact | Start::HeldOff => false,
        };
        if report {
            context.states.report_nonconvergence()?;
        }
        for (slot, value) in dc_history(vbs, vgs, vds, &e) {
            context.states.set(slot, value)?;
        }

        let dynamic = if let Some(charge) = observed.charge {
            charge_history(
                context,
                &charge,
                &point,
                &cached.metadata,
                pol * cached.metadata.multiplier,
            )?
        } else {
            for slot in [
                slot::QB,
                slot::CQB,
                slot::QG,
                slot::CQG,
                slot::QD,
                slot::CQD,
                slot::QBS,
                slot::QBD,
                slot::QINV,
            ] {
                context.states.set(slot, 0.)?;
            }
            [0.; 7]
        };
        if let Some(state) = cached.metadata.deficit_row {
            let [d, g, s, b] = rows;
            self.stamp_point::<5, 31>(context, [d, g, s, b, state], coordinates, &point, dynamic)
        } else {
            self.stamp_point::<4, 22>(context, rows, coordinates, &point, dynamic)
        }
    }

    fn observation_parameter(
        &self,
        keyword: &str,
        _context: &ModelContext,
    ) -> SpiceResult<Option<Real>> {
        if keyword.eq_ignore_ascii_case("l")
            && let Some(history) = self.accepted_v32.borrow().as_ref()
        {
            return history
                .physical
                .reported_length(&history.occurrence)
                .map(Some);
        }
        Ok(None)
    }

    /// `b3ask.c`'s bias-dependent values at the solution, times the
    /// multiplicity: the DC quantities, then the `capMod=3` charges and
    /// capacitance derivatives the charge block leaves on the instance.
    fn observation_operating(
        &self,
        keyword: &str,
        context: &ModelContext,
        voltage: &dyn Fn(NodeId) -> Real,
        _transient: bool,
        state: Option<crate::devices::traits::ObservationState<'_>>,
    ) -> SpiceResult<Option<Real>> {
        let cached = self.ensure(
            context.temperature,
            context.nominal_temperature,
            context.gmin,
        )?;
        if matches!(
            cached.metadata.revision,
            model_compact_intrinsic::Bsim3Revision::V32(_)
        ) {
            let rate_slot = match keyword.to_ascii_lowercase().as_str() {
                "cqb" => Some(slot::CQB),
                "cqg" => Some(slot::CQG),
                "cqd" => Some(slot::CQD),
                _ => None,
            };
            if let Some(rate_slot) = rate_slot {
                return Ok(Some(
                    state
                        .and_then(|sample| sample.values.get(rate_slot))
                        .copied()
                        .unwrap_or(0.)
                        * cached.metadata.multiplier,
                ));
            }
        }
        let coordinates = self.coordinates(voltage);
        let mut buffer = self.output.borrow_mut();
        let mut point = buffer.point();
        let observed = cached.evaluate(&coordinates[..self.terminals.len()], &mut point)?;
        let e = observed.dc;
        let m = cached.metadata.multiplier;
        if let Some(value) = e.ask(keyword) {
            return Ok(Some(value * m));
        }
        let lower = keyword.to_ascii_lowercase();
        if !CHARGE_ASKS.contains(&lower.as_str()) {
            return Ok(None);
        }
        cached.require_charge(&self.location)?;
        let c = observed
            .charge
            .ok_or_else(|| SpiceError::circuit("BSIM3 missing declared charge"))?;
        let [drain, gate, _, bulk] = cached.metadata.intrinsic_rows;
        // Producer terminal storage is signed and multiplicity-scaled. C asks
        // for its native polarity-normalized charge, including multiplicity.
        let value = match lower.as_str() {
            "qg" => return Ok(Some(point.charge[gate] * self.polarity)),
            "qb" => return Ok(Some(point.charge[bulk] * self.polarity)),
            "qd" => return Ok(Some(point.charge[drain] * self.polarity)),
            "cgg" => c.cggb,
            "cgd" => c.cgdb,
            "cgs" => c.cgsb,
            "cdg" => c.cdgb,
            "cdd" => c.cddb,
            "cds" => c.cdsb,
            "cbg" => c.cbgb,
            "cbd" => c.cbdb,
            "cbs" => c.cbsb,
            "capbd" => c.capbd,
            "capbs" => c.capbs,
            _ => return Ok(None),
        };
        Ok(Some(value * m))
    }

    fn supports_physical_time_law(&self) -> bool {
        self.cache.borrow().metadata.charge_mode.dynamic_available()
    }

    fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let cached = self.cache.borrow();
        if !cached.metadata.charge_mode.dynamic_available() {
            return Ok(());
        }
        let source = self.terminals[cached.metadata.intrinsic_rows[2]];
        let scale = self.polarity * cached.metadata.multiplier;
        for (row, slot) in history_rows(&cached.metadata) {
            visit(PhysicalChargeHistory {
                slot,
                electrical: (Some(row) != cached.metadata.deficit_row)
                    .then_some(([self.terminals[row], source], scale)),
            })?;
        }
        Ok(())
    }

    fn assemble_nonlinear_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let model = context.model;
        let cached = self.ensure(model.temperature, model.nominal_temperature, model.gmin)?;
        cached.require_charge(&self.location)?;
        let projection = Projection::new(
            context,
            cached.artifact.descriptor(),
            &self.terminals,
            &self.name,
            Some(&self.location),
        )?;
        let mut workspace = self.taylor_workspace.borrow_mut();
        let evaluation = projection.evaluate(
            context,
            &mut workspace,
            Origin {
                electrical_reference: Some(cached.metadata.intrinsic_rows[2]),
            },
            |input, point| {
                cached
                    .artifact
                    .evaluate_taylor(&cached.prepared, input, point)
                    .map_err(kernel_error)
            },
        )?;
        let scale = self.polarity * cached.metadata.multiplier;
        projection.stamp(
            context,
            |row| {
                history_rows(&cached.metadata)
                    .find_map(|(i, slot)| (row == i).then_some((slot, 1. / scale)))
            },
            &evaluation,
        )?;
        let coordinates = evaluation.coordinates();
        if let Some(row) = cached.metadata.deficit_row {
            context.candidate_state(slot::DEFICIT, coordinates[row])?;
        }
        // The committed physical history pairs are produced by the germ,
        // never by this ordinary scalar observation refresh.
        if context.output.guards.is_some() {
            let mut buffer = self.output.borrow_mut();
            let observed = cached.evaluate(coordinates, &mut buffer.point())?;
            let [drain, gate, source, bulk] = cached.metadata.intrinsic_rows;
            let vbs = self.polarity * (coordinates[bulk] - coordinates[source]);
            let vgs = self.polarity * (coordinates[gate] - coordinates[source]);
            let vds = self.polarity * (coordinates[drain] - coordinates[source]);
            for (slot, value) in dc_history(vbs, vgs, vds, &observed.dc) {
                context.candidate_state(slot, value)?;
            }
            if let Some(charge) = observed.charge {
                for (slot, value) in [
                    (slot::QBS, charge.qbs),
                    (slot::QBD, charge.qbd),
                    (slot::QINV, charge.qinv),
                ] {
                    context.candidate_state(slot, value)?;
                }
            }
        }
        Ok(())
    }

    fn assemble_nonlinear_charge(
        &self,
        context: &mut crate::devices::traits::ChargeContext<'_>,
    ) -> SpiceResult<()> {
        let model = context.model;
        let cached = self.ensure(model.temperature, model.nominal_temperature, model.gmin)?;
        cached.require_charge(&self.location)?;
        let coordinates = self.coordinates(|node| context.voltage(node));
        let mut buffer = self.output.borrow_mut();
        let mut point = buffer.point();
        cached.evaluate(&coordinates[..self.terminals.len()], &mut point)?;
        let width = self.terminals.len();
        for (i, &node) in self.terminals.iter().enumerate() {
            if let Some(row) = context.unknowns.node_row(node) {
                context.charge.add_to(row, point.charge[i])?;
                for (j, &node) in self.terminals.iter().enumerate() {
                    if let Some(col) = context.unknowns.node_row(node)
                        && physical_entry(&cached.metadata, i, j)
                    {
                        context
                            .jacobian
                            .add(row, col, point.capacitance[i * width + j])?;
                    }
                }
            }
        }
        Ok(())
    }

    fn small_signal_depends_on_frequency(&self) -> bool {
        self.ac_nqs
    }

    /// `b3acld.c`: the DC conductances in `A` and the `j omega` capacitance
    /// terms in `E`, both at the operating point's bias.
    fn assemble_small_signal(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> SpiceResult<()> {
        let model = context.model_context;
        let cached = self.ensure(model.temperature, model.nominal_temperature, model.gmin)?;
        cached.require_charge(&self.location)?;
        let unknowns = context.unknowns;
        let coordinates = self.coordinates(|node| {
            unknowns
                .node_row(node)
                .and_then(|row| bias.get(row))
                .unwrap_or(0.)
        });
        let mut buffer = self.output.borrow_mut();
        let mut point = buffer.point();
        let width = self.terminals.len();
        if self.ac_nqs {
            let omega = std::f64::consts::TAU * model.frequency;
            let mut real = [0.; 49];
            let mut imaginary = [0.; 49];
            cached
                .artifact
                .evaluate_ac(
                    &cached.prepared,
                    &coordinates[..width],
                    omega,
                    &mut model_kernel_api::ac::AcPoint {
                        real: &mut real[..width * width],
                        imaginary: &mut imaginary[..width * width],
                    },
                )
                .map_err(kernel_error)?;
            point.conductance.copy_from_slice(&real[..width * width]);
            for (cap, value) in point.capacitance.iter_mut().zip(imaginary) {
                *cap = if omega == 0. { 0. } else { value / omega };
            }
        } else {
            cached.evaluate(&coordinates[..width], &mut point)?;
        }
        for (i, &row) in self.terminals.iter().enumerate() {
            for (j, &col) in self.terminals.iter().enumerate() {
                if !physical_entry(&cached.metadata, i, j) {
                    continue;
                }
                if let (Some(r), Some(k)) = (unknowns.node_row(row), unknowns.node_row(col)) {
                    context
                        .system
                        .a
                        .add(r, k, point.conductance[i * width + j])?;
                    context
                        .system
                        .e
                        .add(r, k, point.capacitance[i * width + j])?;
                }
            }
        }
        Ok(())
    }

    /// C `b3pzld.c` equals `b3acld.c` with `j omega` replaced by `s`: the
    /// same `A + s E` pencil.
    fn assemble_pole_zero(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> SpiceResult<()> {
        if self.ac_nqs {
            return Err(SpiceError::not_yet_ported(
                format!("{}: BSIM3 ACNQS pole-zero pencil", self.name),
                "src/spicelib/devices/bsim3/b3pzld.c",
            ));
        }
        self.assemble_small_signal(context, bias)
    }

    fn noise(
        &self,
        context: &crate::devices::noise::NoiseContext<'_>,
        sources: &mut Vec<crate::devices::noise::NoiseSource>,
    ) -> SpiceResult<crate::devices::noise::DeviceNoise<'_>> {
        use crate::devices::noise::{DeviceNoise, FlickerLaw, NoiseFamily, NoiseKind, NoiseSource};
        if self.native.is_none() {
            return Err(SpiceError::Unsupported {
                feature: "prepared BSIM3 source noise is not qualified".into(),
                location: Some(self.location.clone()),
            });
        }
        let model = context.model_context;
        let cached = self.ensure(model.temperature, model.nominal_temperature, model.gmin)?;
        if (self.deficit.is_some() || self.ac_nqs)
            && !matches!(
                cached.metadata.revision,
                model_compact_intrinsic::Bsim3Revision::V32(_)
            )
        {
            return Err(SpiceError::not_yet_ported(
                format!("{}: BSIM3 NQS noise", self.name),
                "src/spicelib/devices/bsim3/b3noi.c",
            ));
        }
        cached.require_charge(&self.location)?;
        let coordinates = self.coordinates(|node| context.voltage(node));
        let [dp, _, sp, _] = cached.metadata.intrinsic_rows;
        let densities = cached
            .artifact
            .noise_observations(&cached.prepared, &coordinates[..self.terminals.len()])
            .map_err(kernel_error)?;
        let [d, s, dp, sp] = [0, 2, dp, sp].map(|index| self.terminals[index]);
        let thermal = |conductance: Real| NoiseKind::Thermal {
            conductance,
            temperature: context.circuit_kelvin(),
        };
        sources.extend([
            NoiseSource::new(".rd", [dp, d], thermal(densities.drain_conductance)),
            NoiseSource::new(".rs", [sp, s], thermal(densities.source_conductance)),
            NoiseSource::new(".id", [dp, sp], thermal(densities.channel)),
            NoiseSource::new(
                ".1overf",
                [dp, sp],
                NoiseKind::Flicker {
                    numerator: densities.flicker_numerator,
                    law: FlickerLaw::Channel {
                        exponent: Some(densities.flicker_exponent),
                        factors: densities.flicker_factors,
                    },
                },
            ),
        ]);
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::Bsim3,
            model: Some(&self.model_name),
            total: true,
        })
    }
}

impl crate::devices::DeviceConvergence for Bsim3 {
    /// `BSIM3convTest` (`b3cvtest.c`) on the last load's state, reading
    /// `CKTrhsOld` (the iterate that load used) as C does. `NIiter` runs it
    /// in `MODEINITFIX` too, where an `off` instance is not tested.
    fn convergence_test(
        &self,
        context: &crate::devices::ConvergenceContext<'_>,
    ) -> SpiceResult<bool> {
        let at = |k: usize| context.states.get(k).copied().unwrap_or(0.);
        let rhs_old = |node: NodeId| {
            context
                .unknowns
                .node_row(node)
                .and_then(|row| context.previous.get(row))
                .unwrap_or(0.)
        };
        let [d, g, s, b] = [0, 1, 2, 3].map(|k| self.terminals[k]);
        let dp = self.primes[0].unwrap_or(d);
        let sp = self.primes[1].unwrap_or(s);
        let pol = self.polarity;
        let vbs = pol * (rhs_old(b) - rhs_old(sp));
        let vgs = pol * (rhs_old(g) - rhs_old(sp));
        let vds = pol * (rhs_old(dp) - rhs_old(sp));
        let vbd = vbs - vds;
        let vgd = vgs - vds;
        let vgdo = at(slot::VGS) - at(slot::VDS);
        let delvbs = vbs - at(slot::VBS);
        let delvbd = vbd - at(slot::VBD);
        let delvgs = vgs - at(slot::VGS);
        let delvds = vds - at(slot::VDS);
        let delvgd = vgd - vgdo;
        let (gbd, gbs, gm, gds, gmbs) = (
            at(slot::GBD),
            at(slot::GBS),
            at(slot::GM),
            at(slot::GDS),
            at(slot::GMBS),
        );
        let (gbbs, gbgs, gbds, csub) = (
            at(slot::GBBS),
            at(slot::GBGS),
            at(slot::GBDS),
            at(slot::CSUB),
        );
        let forward = at(slot::MODE) >= 0.;
        let mut cd = at(slot::CD) - at(slot::CBD);
        let cdhat = if forward {
            cd += csub;
            f64::mul_add(
                gds + gbds,
                delvds,
                f64::mul_add(
                    gm + gbgs,
                    delvgs,
                    f64::mul_add(gmbs + gbbs, delvbs, f64::mul_add(gbd, -delvbd, cd)),
                ),
            )
        } else {
            f64::mul_add(
                gds,
                -delvds,
                f64::mul_add(gm, delvgd, f64::mul_add(gmbs - gbd, delvbd, cd)),
            )
        };
        let fix = context.phase == crate::devices::IterationPhase::Fix;
        if !self.off || !fix {
            let max = |a: Real, b: Real| if a > b { a } else { b };
            let tol = context
                .reltol
                .mul_add(max(cdhat.abs(), cd.abs()), context.abstol);
            if (cdhat - cd).abs() >= tol {
                return Ok(true);
            }
            let (cbs, cbd) = (at(slot::CBS), at(slot::CBD));
            let cbhat = if forward {
                f64::mul_add(
                    gbds,
                    -delvds,
                    f64::mul_add(
                        gbgs,
                        -delvgs,
                        f64::mul_add(
                            gbs - gbbs,
                            delvbs,
                            f64::mul_add(gbd, delvbd, cbs + cbd - csub),
                        ),
                    ),
                )
            } else {
                f64::mul_add(
                    gbds,
                    delvds,
                    f64::mul_add(
                        gbgs,
                        -delvgd,
                        f64::mul_add(
                            gbd - gbbs,
                            delvbd,
                            f64::mul_add(gbs, delvbs, cbs + cbd - csub),
                        ),
                    ),
                )
            };
            let tol = context
                .reltol
                .mul_add(max(cbhat.abs(), (cbs + cbd - csub).abs()), context.abstol);
            if (cbhat - (cbs + cbd - csub)).abs() > tol {
                return Ok(true);
            }
        }
        self.deficit_not_converged(context)
    }
}

/// `b3ask.c` charge/C-V keywords the charge block leaves on the instance.
/// `qbs`/`qbd` and `cqg`/`cqb`/`cqd` are not in C's instance parameter table,
/// so they are not askable even though `b3ask.c` handles them.
const CHARGE_ASKS: [&str; 14] = [
    "qg", "qb", "qd", "cgg", "cgd", "cgs", "cdg", "cdd", "cds", "cbg", "cbd", "cbs", "capbd",
    "capbs",
];

/// The dense producer point contains only intrinsic coupling and the two
/// structurally present series branches. Do not insert unrelated zero entries.
fn physical_entry(metadata: &Bsim3V33Metadata, row: usize, col: usize) -> bool {
    let [drain, _, source, _] = metadata.intrinsic_rows;
    let intrinsic = |i| metadata.intrinsic_rows.contains(&i) || metadata.deficit_row == Some(i);
    (intrinsic(row) && intrinsic(col))
        || [[0, drain], [2, source]]
            .iter()
            .any(|pair| pair.contains(&row) && pair.contains(&col))
}

fn dc_history(
    vbs: Real,
    vgs: Real,
    vds: Real,
    e: &model_compact_intrinsic::bsim3v33::DcEvaluation,
) -> [(usize, Real); 19] {
    [
        (slot::VBS, vbs),
        (slot::VBD, vbs - vds),
        (slot::VGS, vgs),
        (slot::VDS, vds),
        (slot::VON, e.von),
        (slot::VDSAT, e.vdsat),
        (slot::MODE, Real::from(e.mode)),
        (slot::CD, e.ids),
        (slot::CBS, e.cbs),
        (slot::CBD, e.cbd),
        (slot::GM, e.gm),
        (slot::GDS, e.gds),
        (slot::GMBS, e.gmbs),
        (slot::GBD, e.gbd),
        (slot::GBS, e.gbs),
        (slot::GBGS, e.gbgs),
        (slot::GBDS, e.gbds),
        (slot::GBBS, e.gbbs),
        (slot::CSUB, e.isub),
    ]
}

fn history_rows(metadata: &Bsim3V33Metadata) -> impl Iterator<Item = (usize, usize)> {
    let [drain, gate, _, bulk] = metadata.intrinsic_rows;
    [(bulk, slot::QB), (gate, slot::QG), (drain, slot::QD)]
        .into_iter()
        .chain(metadata.deficit_row.map(|row| (row, slot::QSTATE)))
}

/// The producer returns native unscaled charge observations; the engine owns
/// the original QB/QG/QD integration history and truncation slots.
fn charge_history(
    context: &mut StampContext<'_>,
    c: &ChargeEvaluation,
    point: &Point<'_>,
    metadata: &Bsim3V33Metadata,
    scale: Real,
) -> SpiceResult<[Real; 7]> {
    let [drain, gate, source, bulk] = metadata.intrinsic_rows;
    for (slot, value) in [(slot::QBS, c.qbs), (slot::QBD, c.qbd), (slot::QINV, c.qinv)] {
        context.states.set(slot, value)?;
    }
    let mut dynamic = [0.; 7];
    // The F/Q point is authoritative: for NQS its terminal Q contains only
    // instantaneous extrinsic storage, not equilibrium channel charge.
    // Integrating the signed difference QSTATE linearly is equivalent to
    // integrating the native qcdump and qcheq separately with one integrator.
    for (row, slot) in history_rows(metadata) {
        let charge = point.charge[row] / scale;
        context.states.set(slot, charge)?;
        if let Some(coefficients) = context.integration {
            let (_, derivative) = junction_companion(
                context,
                coefficients,
                JunctionPoint {
                    current: 0.,
                    conductance: 0.,
                    charge,
                    capacitance: 0.,
                },
                slot,
            )?;
            dynamic[row] = derivative * scale;
        } else {
            context.states.set(slot + 1, 0.)?;
        }
    }
    dynamic[source] = -(dynamic[bulk] + dynamic[gate] + dynamic[drain]);
    Ok(dynamic)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::devices::models::ModelResolver;
    use crate::netlist::{Parser, source::parse_deck_text};
    use std::path::Path;

    #[test]
    fn traced_nqs_germs_preserve_native_history_and_candidate_isolation() -> SpiceResult<()> {
        use crate::devices::{Circuit, Limit, TransientTiming};
        use crate::maths::Vector;
        let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("nqs-trace.cir"), "NQS trace\nm1 d g s s nn l=1u w=10u m=2\n.model nn pmos level=8 nqsmod=1 acnqsmod=1 xpart=0\n.end\n"))?;
        let circuit = Circuit::from_netlist(&deck)?;
        let run = circuit.prepare_run();
        let model = ModelContext::default();
        let hot = ModelContext::new(85., 27.);
        let timing = TransientTiming::new(1e-12, 1e-9, 1e-12)?;
        let row = |name| {
            circuit
                .unknowns()
                .node_row(circuit.nodes().get(name).unwrap())
                .unwrap()
        };
        let [drain, gate, source, deficit] = ["d", "g", "s", "m1#charge"].map(row);
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 3];
        // Exact source/drain exchange, with nonzero common-mode and deficit.
        for (row, value, slope) in [
            (drain, -0.4, -0.01),
            (source, -0.4, 0.),
            (gate, -2.5, -0.003),
            (deficit, 1.8e-6, -1e-7),
        ] {
            state[0].set(row, value)?;
            state[1].set(row, slope)?;
        }
        let before = circuit.state_history()?;
        let eval = |model, side| {
            run.prepare_physical_dae(model, timing)?
                .evaluate_taylor_with_guards(&state, 0., 1e-12, side)
        };
        let first = eval(&model, Limit::Right)?;
        let left = eval(&model, Limit::Left)?;
        let changed = eval(&hot, Limit::Right)?;
        let again = eval(&model, Limit::Right)?;
        let first_guards = first.guards.as_ref().unwrap();
        assert!(!first_guards.is_empty());
        assert!(!first_guards.same_regions(left.guards.as_ref().unwrap()));
        assert!(first_guards.same_regions(again.guards.as_ref().unwrap()));
        let slots = circuit.state_rows(0).unwrap();
        let keys = [slot::QB, slot::QG, slot::QD, slot::QSTATE].map(|slot| slots.start + slot);
        assert!(first.storage.keys().copied().eq(keys));
        for (slot, row) in keys.into_iter().zip([source, gate, drain, deficit]) {
            let charge = &first.storage[&slot];
            // Bulk is tied to source: global electrical row includes both
            // local charges, while each independent stored pair is retained.
            if row != source {
                assert_eq!(charge.values[0], first.charge[0].as_slice()[row] / -2.);
            }
            assert_eq!(charge.values, again.storage[&slot].values);
            assert_eq!(charge.gradients, again.storage[&slot].gradients);
        }
        assert_ne!(
            first.storage[&keys[3]].values,
            changed.storage[&keys[3]].values
        );
        assert_eq!(first.candidate_states, again.candidate_states);
        assert!(
            first
                .candidate_states
                .contains(&(slots.start + slot::DEFICIT, 1.8e-6))
        );
        for (a, b) in first.residual.iter().zip(&again.residual) {
            assert_eq!(a.as_slice(), b.as_slice());
        }
        assert_eq!(before, circuit.state_history()?);
        Ok(())
    }

    #[test]
    fn prepared_start_settings_preserve_exact_schema_and_given_components() {
        use model_compact_intrinsic::{
            BoundParameters, Bsim3Revision, ModelVariant, ParameterScope, ParameterValue,
            bsim3v32::Revision,
        };
        let old = Bsim3Revision::V32(Revision::V324);
        let new = Bsim3Revision::V33;
        for (fields, expected) in [
            (vec![], [None; 3]),
            (vec![0.], [None, None, Some(0.)]),
            (vec![0.1, 0.2], [None, Some(0.2), Some(0.1)]),
            (vec![0.1, 0.2, -0.3], [Some(-0.3), Some(0.2), Some(0.1)]),
        ] {
            let mut assignments = vec![("off", ParameterValue::Flag(true))];
            if !fields.is_empty() {
                assignments.push(("ic", ParameterValue::RealVector(fields)));
            }
            let bound = BoundParameters::bind(
                ModelVariant::Bsim3V32,
                ParameterScope::Instance,
                assignments,
            )
            .unwrap();
            assert_eq!(
                prepared_start_settings(&bound, old).unwrap(),
                (true, expected)
            );
            assert!(prepared_start_settings(&bound, new).is_err());
        }
        let bound = BoundParameters::bind(
            ModelVariant::Bsim3V33,
            ParameterScope::Instance,
            [
                ("off", ParameterValue::Flag(false)),
                ("icvgs", ParameterValue::Real(0.)),
            ],
        )
        .unwrap();
        assert_eq!(
            prepared_start_settings(&bound, new).unwrap(),
            (false, [None, Some(0.), None])
        );
        assert!(prepared_start_settings(&bound, old).is_err());
        for len in [0, 4] {
            let invalid = BoundParameters::bind(
                ModelVariant::Bsim3V32,
                ParameterScope::Instance,
                [("ic", ParameterValue::RealVector(vec![0.; len]))],
            )
            .unwrap();
            assert!(prepared_start_settings(&invalid, old).is_err());
        }
    }

    #[test]
    fn temperature_change_reuses_defaults_and_failed_setup_preserves_snapshot() {
        let deck = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("bsim3-cache.cir"),
                "BSIM3 cache\nm1 d g s 0 model l=1u w=10u\n.model model nmos level=8\n.end\n",
            ))
            .unwrap();
        let resolver = ModelResolver::new(&deck.models).unwrap();
        let inst = &deck.devices[0];
        let resolved = resolver.resolve(inst).unwrap().unwrap();
        let device = crate::primitives::NodeTable::new()
            .transaction(|nodes| {
                Bsim3::build(
                    inst,
                    nodes,
                    &resolved,
                    &ModelContext::new(27., 27.),
                    &mut super::super::model_parameters(&resolved)?
                        .physical_model(&ModelContext::new(27., 27.))?,
                )
            })
            .unwrap();
        let initial = device.ensure(27., 27., 1e-12).unwrap();
        assert!(Rc::ptr_eq(
            &initial,
            &device.ensure(27., 27., 1e-12).unwrap()
        ));
        let hot = device.ensure(127., 27., 1e-12).unwrap();
        assert!(!Rc::ptr_eq(&initial, &hot));
        assert!(Arc::ptr_eq(&initial.artifact, &hot.artifact));
        assert!(device.ensure(-273.15, 27., 1e-12).is_err());
        assert!(Rc::ptr_eq(&hot, &device.ensure(127., 27., 1e-12).unwrap()));
        let new_nominal = device.ensure(127., 42., 1e-12).unwrap();
        assert!(!Arc::ptr_eq(&hot.artifact, &new_nominal.artifact));
        let fresh = crate::primitives::NodeTable::new()
            .transaction(|nodes| {
                Bsim3::build(
                    inst,
                    nodes,
                    &resolved,
                    &ModelContext::new(127., 42.),
                    &mut super::super::model_parameters(&resolved)?
                        .physical_model(&ModelContext::new(127., 42.))?,
                )
            })
            .unwrap();
        let fresh = fresh.ensure(127., 42., 1e-12).unwrap();
        assert_eq!(new_nominal.metadata, fresh.metadata);
        let stepped = device.ensure(127., 42., 1e-5).unwrap();
        assert!(Arc::ptr_eq(&stepped.artifact, &new_nominal.artifact));
    }
}
