//! Device parameter descriptions for `.sens` sensitivity analysis.
//!
//! C reference (behaviour only, reimplemented): `sens_sens()` in
//! `src/spicelib/analysis/cktsens.c` and the parameter generator `sgen_init()`/
//! `sgen_next()` in `cktsgen.c`. ngspice's `.sens` does **not** use the
//! SPICE2 adjoint `*sload.c` routines: for every real instance and model
//! parameter it can set and ask, it perturbs the parameter in place
//! (`DEVparam`/`DEVmodParam` followed by `DEVtemperature`), reloads the one
//! device (`DEVload` for DC, `DEVacLoad` for AC) and solves
//! `Y dx = dI - dY x` with the operating-point (or AC) matrix `Y`.
//!
//! The perturbation acts on C's live device structures and is "restored" by
//! calling the setter again with the value it asked before. Setters mark the
//! parameter *given*, some setters are not idempotent, and `DEVsetup` runs
//! once per parameter before the perturbation (so quantities it derives do
//! not follow the perturbed value). Those side effects persist from one
//! parameter to the next, from one frequency to the next and across the
//! instances of a model, and they shape C's numbers. The port therefore
//! models each device as C's own record of fields and *given* flags
//! ([`SensitivityRecord`]) and replays C's sequence of setter, temperature
//! update, setup and load calls on it ([`DeviceSensitivity`]); the analysis
//! (`crate::analysis` `.sens`) owns the order, the bookkeeping and the solves.
//!
//! A device describes itself through [`crate::devices::Device::sensitivity`],
//! whose default is an explicit [`SpiceError::NotYetPorted`]: a device whose
//! C parameters the port cannot reproduce is refused, never silently left
//! out of the parameter list. See `docs/port/SENSITIVITY.md`.

use super::bsim4::fields::{Instance, Model, SizeParam};
use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

mod controlled;
mod misc;
mod reactive;
mod res;
mod source;
pub(super) use controlled::ControlledSensitivity;
pub(super) use misc::{BehaviouralSensitivity, MutualSensitivity, SwitchSensitivity};
pub(super) use reactive::{ReactiveKind, ReactiveSensitivity};
pub(super) use res::ResistorSensitivity;
pub(super) use source::SourceSensitivity;

use crate::devices::{Device, LinearContext, StampContext};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

/// The C device types in the order of C's `DEVices[]` table
/// (`src/spicelib/devices/dev.c`), which is the order `sgen_next()` visits
/// them and therefore the order of the `.sens` output columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SensitivityFamily {
    /// `asrc`: B sources.
    Asrc,
    /// `bjt`.
    Bjt,
    /// `bsim4` (`m` levels 14/54).
    Bsim4,
    /// `cap`: capacitors.
    Capacitor,
    /// `cccs`: F sources.
    Cccs,
    /// `ccvs`: H sources.
    Ccvs,
    /// `csw`: W switches.
    CurrentSwitch,
    /// `dio`: diodes.
    Diode,
    /// `hfeta`: HFET1 (`z` level 5).
    Hfet1,
    /// `hfet2`: HFET2 (`z` level 6).
    Hfet2,
    /// `ind`: inductors.
    Inductor,
    /// `mut`: K mutual inductance.
    Mutual,
    /// `isrc`: independent current sources.
    CurrentSource,
    /// `jfet`: JFET level 1.
    Jfet,
    /// `jfet2`: JFET level 2 (Parker-Skellern).
    Jfet2,
    /// `mes`: MESFET level 1 (Statz).
    Mes,
    /// `mesa`: MESA levels 2-4.
    Mesa,
    /// `mos1`.
    Mos1,
    /// `mos2`.
    Mos2,
    /// `mos3`.
    Mos3,
    /// `mos6`.
    Mos6,
    /// `mos9`.
    Mos9,
    /// `res`: resistors.
    Resistor,
    /// `sw`: S switches.
    VoltageSwitch,
    /// `vccs`: G sources.
    Vccs,
    /// `vcvs`: E sources.
    Vcvs,
    /// `vsrc`: independent voltage sources.
    VoltageSource,
    /// Native prepared linear contributions with no independent scalar
    /// sensitivity setters. They participate in the solved equations.
    PreparedFixed,
}

/// Whether a parameter belongs to the model or to the instance.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ParameterScope {
    /// A model parameter (`DEVmodParam`), named `<instance>:<keyword>`.
    Model,
    /// An instance parameter (`DEVparam`), named `<instance>_<keyword>`, or
    /// `<instance>` alone for the first principal parameter.
    Instance,
}

/// A real device parameter available to sensitivity analysis.
///
/// One entry of a C `IFparm` table that `set_param()` (`cktsgen.c`) accepts:
/// flagged `IF_SET|IF_ASK|IF_REAL`, neither `IF_VECTOR`, `IF_REDUNDANT` nor
/// `IF_NONSENSE`, and asked successfully by the device's `DEVask`. Tables list
/// them in C's table order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SensitivityParameter {
    /// The C keyword, e.g. `rsh`, `tc1`, `dc`.
    pub keyword: &'static str,
    /// `IF_PRINCIPAL`: the first such parameter of an instance is named after
    /// the instance alone.
    pub principal: bool,
    /// `IF_AC` or `IF_AC_ONLY`: perturbed only by an AC sensitivity analysis.
    pub ac: bool,
}

impl SensitivityParameter {
    /// A parameter that every analysis perturbs.
    #[must_use = "the returned descriptor selects a DC sensitivity parameter"]
    pub const fn dc(keyword: &'static str) -> Self {
        Self {
            keyword,
            principal: false,
            ac: false,
        }
    }

    /// An `IF_AC`/`IF_AC_ONLY` parameter.
    #[must_use = "the returned descriptor selects an AC sensitivity parameter"]
    pub const fn ac(keyword: &'static str) -> Self {
        Self {
            keyword,
            principal: false,
            ac: true,
        }
    }

    /// An `IF_PRINCIPAL` parameter, `ac` when it is also `IF_AC`/`IF_AC_ONLY`.
    #[must_use = "the returned descriptor identifies the principal sensitivity parameter and AC support"]
    pub const fn principal(keyword: &'static str, ac: bool) -> Self {
        Self {
            keyword,
            principal: true,
            ac,
        }
    }
}

/// Scalar layouts are immutable once a record enters the replay walker.
/// The field map preserves the declaration ordinal and is shared by all
/// snapshots of a family and role.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ScalarLayout {
    fields: BTreeMap<&'static str, usize>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum ScalarValue {
    Real(Real),
    Index(usize),
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct ScalarSlot {
    value: ScalarValue,
    given: bool,
}

#[derive(Clone)]
struct Scalars {
    layout: Arc<ScalarLayout>,
    slots: Vec<ScalarSlot>,
}

/// BSIM4's C instance, size-dependent data, and replay-only topology state.
/// No C integer, bool, string or floating-point member is encoded in another type.
#[derive(Clone)]
pub(super) struct Bsim4InstanceSnapshot {
    pub(super) instance: Instance,
    pub(super) size: SizeParam,
    pub(super) unset: bool,
    pub(super) created: u32,
}

#[derive(Clone)]
enum RecordData {
    Scalars(Scalars),
    Bsim4Model(Box<Model>),
    Bsim4Instance(Box<Bsim4InstanceSnapshot>),
}

/// A family/role-specific sensitivity snapshot. Scalar families share a
/// checked named layout and BSIM4 retains its native heterogeneous structs.
#[derive(Clone)]
pub struct SensitivityRecord {
    family: SensitivityFamily,
    scope: ParameterScope,
    data: RecordData,
}

impl fmt::Debug for SensitivityRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("SensitivityRecord")
            .field("family", &self.family)
            .field("scope", &self.scope)
            .finish_non_exhaustive()
    }
}

fn missing(keyword: &str) -> SpiceError {
    SpiceError::circuit(format!("sensitivity record has no field '{keyword}'"))
}

fn wrong_type(keyword: &str) -> SpiceError {
    SpiceError::circuit(format!(
        "sensitivity field '{keyword}' has an incompatible type"
    ))
}

impl SensitivityRecord {
    pub(in crate::devices) fn new(family: SensitivityFamily, scope: ParameterScope) -> Self {
        Self {
            family,
            scope,
            data: RecordData::Scalars(Scalars {
                layout: Arc::new(ScalarLayout {
                    fields: BTreeMap::new(),
                }),
                slots: Vec::new(),
            }),
        }
    }

    pub(super) fn from_bsim4_model(model: Model) -> Self {
        Self {
            family: SensitivityFamily::Bsim4,
            scope: ParameterScope::Model,
            data: RecordData::Bsim4Model(Box::new(model)),
        }
    }

    pub(super) fn from_bsim4_instance(instance: Bsim4InstanceSnapshot) -> Self {
        Self {
            family: SensitivityFamily::Bsim4,
            scope: ParameterScope::Instance,
            data: RecordData::Bsim4Instance(Box::new(instance)),
        }
    }

    pub(super) fn bsim4_model(&self) -> SpiceResult<&Model> {
        match &self.data {
            RecordData::Bsim4Model(model) => Ok(model),
            _ => Err(wrong_type("BSIM4 model")),
        }
    }

    pub(super) fn bsim4_model_mut(&mut self) -> SpiceResult<&mut Model> {
        match &mut self.data {
            RecordData::Bsim4Model(model) => Ok(model),
            _ => Err(wrong_type("BSIM4 model")),
        }
    }

    pub(super) fn bsim4_instance(&self) -> SpiceResult<&Bsim4InstanceSnapshot> {
        match &self.data {
            RecordData::Bsim4Instance(instance) => Ok(instance),
            _ => Err(wrong_type("BSIM4 instance")),
        }
    }

    pub(super) fn bsim4_instance_mut(&mut self) -> SpiceResult<&mut Bsim4InstanceSnapshot> {
        match &mut self.data {
            RecordData::Bsim4Instance(instance) => Ok(instance),
            _ => Err(wrong_type("BSIM4 instance")),
        }
    }

    /// Reject a mismatched family or model/instance role before replay.
    pub(crate) fn validate(
        &self,
        family: SensitivityFamily,
        scope: ParameterScope,
    ) -> SpiceResult<()> {
        let representation_matches = match (&self.data, family, scope) {
            (RecordData::Bsim4Model(_), SensitivityFamily::Bsim4, ParameterScope::Model)
            | (RecordData::Bsim4Instance(_), SensitivityFamily::Bsim4, ParameterScope::Instance) => {
                true
            }
            (RecordData::Scalars(_), family, _) => family != SensitivityFamily::Bsim4,
            _ => false,
        };
        if self.family != family || self.scope != scope || !representation_matches {
            return Err(SpiceError::circuit(format!(
                "sensitivity record identity mismatch: expected {family:?}/{scope:?}, got {:?}/{:?}",
                self.family, self.scope,
            )));
        }
        Ok(())
    }

    /// All members of one family/role must have exactly the same scalar
    /// fields, types and declaration order. Intern the layout at ingestion.
    pub(crate) fn share_layout(&mut self, canonical: &Self) -> SpiceResult<()> {
        self.validate(canonical.family, canonical.scope)?;
        match (&mut self.data, &canonical.data) {
            (RecordData::Scalars(record), RecordData::Scalars(reference)) => {
                let same_types = record.slots.iter().zip(&reference.slots).all(|(a, b)| {
                    std::mem::discriminant(&a.value) == std::mem::discriminant(&b.value)
                });
                if record.layout != reference.layout
                    || record.slots.len() != reference.slots.len()
                    || !same_types
                {
                    return Err(SpiceError::circuit("sensitivity record layout mismatch"));
                }
                record.layout = Arc::clone(&reference.layout);
                Ok(())
            }
            (RecordData::Bsim4Model(_), RecordData::Bsim4Model(_))
            | (RecordData::Bsim4Instance(_), RecordData::Bsim4Instance(_)) => Ok(()),
            _ => Err(SpiceError::circuit("sensitivity record layout mismatch")),
        }
    }

    /// Append one real field during construction. Reject duplicate names,
    /// rather than silently retaining one of two ambiguous setters.
    pub(in crate::devices) fn with(
        self,
        keyword: &'static str,
        value: Real,
        given: bool,
    ) -> SpiceResult<Self> {
        self.with_slot(keyword, ScalarValue::Real(value), given)
    }

    pub(super) fn with_index(self, keyword: &'static str, value: usize) -> SpiceResult<Self> {
        self.with_slot(keyword, ScalarValue::Index(value), false)
    }

    fn with_slot(
        mut self,
        keyword: &'static str,
        value: ScalarValue,
        given: bool,
    ) -> SpiceResult<Self> {
        let RecordData::Scalars(record) = &mut self.data else {
            return Err(wrong_type(keyword));
        };
        let layout = Arc::make_mut(&mut record.layout);
        if layout.fields.contains_key(keyword) {
            return Err(SpiceError::circuit(format!(
                "duplicate sensitivity field '{keyword}'"
            )));
        }
        layout.fields.insert(keyword, record.slots.len());
        record.slots.push(ScalarSlot { value, given });
        Ok(self)
    }

    fn entry(&self, keyword: &str) -> SpiceResult<&ScalarSlot> {
        let RecordData::Scalars(record) = &self.data else {
            return Err(wrong_type(keyword));
        };
        record
            .layout
            .fields
            .get(keyword)
            .and_then(|&index| record.slots.get(index))
            .ok_or_else(|| missing(keyword))
    }

    fn entry_mut(&mut self, keyword: &str) -> SpiceResult<&mut ScalarSlot> {
        let RecordData::Scalars(record) = &mut self.data else {
            return Err(wrong_type(keyword));
        };
        record
            .layout
            .fields
            .get(keyword)
            .and_then(|&index| record.slots.get_mut(index))
            .ok_or_else(|| missing(keyword))
    }

    /// A real field's value.
    ///
    /// # Errors
    /// The record has no such real field.
    pub fn value(&self, keyword: &str) -> SpiceResult<Real> {
        match self.entry(keyword)?.value {
            ScalarValue::Real(value) => Ok(value),
            ScalarValue::Index(_) => Err(wrong_type(keyword)),
        }
    }

    pub(crate) fn index(&self, keyword: &str) -> SpiceResult<usize> {
        match self.entry(keyword)?.value {
            ScalarValue::Index(value) => Ok(value),
            ScalarValue::Real(_) => Err(wrong_type(keyword)),
        }
    }

    /// A scalar field's given flag (false for an absent field).
    #[must_use = "the result distinguishes explicitly given parameters from defaulted ones"]
    pub fn given(&self, keyword: &str) -> bool {
        self.entry(keyword).is_ok_and(|entry| entry.given)
    }

    /// C's plain setter: stores the real and marks the field given.
    ///
    /// # Errors
    /// Missing or non-real field.
    pub fn set(&mut self, keyword: &str, value: Real) -> SpiceResult<()> {
        let entry = self.entry_mut(keyword)?;
        let ScalarValue::Real(slot) = &mut entry.value else {
            return Err(wrong_type(keyword));
        };
        *slot = value;
        entry.given = true;
        Ok(())
    }

    /// Stores a real without touching its given flag.
    ///
    /// # Errors
    /// Missing or non-real field.
    pub fn store(&mut self, keyword: &str, value: Real) -> SpiceResult<()> {
        let ScalarValue::Real(slot) = &mut self.entry_mut(keyword)?.value else {
            return Err(wrong_type(keyword));
        };
        *slot = value;
        Ok(())
    }

    pub(crate) fn store_index(&mut self, keyword: &str, value: usize) -> SpiceResult<()> {
        let ScalarValue::Index(slot) = &mut self.entry_mut(keyword)?.value else {
            return Err(wrong_type(keyword));
        };
        *slot = value;
        Ok(())
    }

    /// Changes only the given flag of a real parameter.
    ///
    /// # Errors
    /// Missing or non-real field.
    pub fn set_given(&mut self, keyword: &str, given: bool) -> SpiceResult<()> {
        let entry = self.entry_mut(keyword)?;
        if !matches!(entry.value, ScalarValue::Real(_)) {
            return Err(wrong_type(keyword));
        }
        entry.given = given;
        Ok(())
    }
}

/// A model record and an instance record, as one device load sees them.
#[derive(Debug, Clone, Copy)]
pub struct RecordPair<'a> {
    /// The model's record (shared by every instance of the model).
    pub model: &'a SensitivityRecord,
    /// The instance's record.
    pub instance: &'a SensitivityRecord,
}

fn validate_pair(
    family: SensitivityFamily,
    model: &SensitivityRecord,
    instance: &SensitivityRecord,
) -> SpiceResult<()> {
    model.validate(family, ParameterScope::Model)?;
    instance.validate(family, ParameterScope::Instance)
}

impl RecordPair<'_> {
    fn validate(self, family: SensitivityFamily) -> SpiceResult<()> {
        validate_pair(family, self.model, self.instance)
    }
}

/// A DC replay either uses the unchanged device or a reconstructed device
/// with the same circuit bindings.
#[derive(Debug)]
pub enum DcSensitivityLoad {
    /// Exactly what the circuit's own device loads.
    Original,
    /// Reconstructed device for the current records.
    Replacement(Box<dyn Device>),
}

impl DcSensitivityLoad {
    pub(in crate::devices) fn replacement(device: impl Device) -> Self {
        Self::Replacement(Box::new(device))
    }
}

/// AC-only sensitivity assembly. A reset stamp cannot be used as a DC device.
///
/// ```compile_fail
/// use ngspice_rs::devices::sensitivity::{AcSensitivityLoad, DcSensitivityLoad};
/// fn misuse(load: AcSensitivityLoad) -> DcSensitivityLoad { load }
/// ```
pub trait AcSensitivityStamp: fmt::Debug {
    /// Add this replay's ordered contributions to the bound AC system.
    /// # Errors
    /// Invalid physics or matrix bindings.
    fn stamp_ac(&self, context: &mut LinearContext<'_>) -> SpiceResult<()>;
}

/// A reconstructed physical device whose historical AC load combines the
/// reset-state conductances with the current instance and model fields.
pub(in crate::devices) trait ResetAcDevice: Device {
    fn stamp_reset_ac(
        state: &Self,
        current: &Self,
        omega: Real,
        context: &mut LinearContext<'_>,
    ) -> SpiceResult<()>;
}

#[derive(Debug)]
struct ResetDevicePair<D> {
    state: D,
    current: D,
    omega: Real,
}

impl<D: ResetAcDevice> AcSensitivityStamp for ResetDevicePair<D> {
    fn stamp_ac(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        D::stamp_reset_ac(&self.state, &self.current, self.omega, context)
    }
}

/// An explicit choice of ordinary device AC assembly or a specialized
/// AC-only stamp (including the historical reset protocol).
#[derive(Debug)]
pub enum AcSensitivityLoad {
    /// Reconstructed device with its ordinary small-signal assembly.
    Device(Box<dyn Device>),
    /// Specialized AC-only assembly.
    Stamp(Box<dyn AcSensitivityStamp>),
    /// A physical device load and its dependent reactive contributions.
    WithDependentStamps {
        /// The original device load.
        primary: Box<Self>,
        /// Contributions owned by other devices that change with this one.
        stamps: Vec<ResetStamp>,
    },
}

impl AcSensitivityLoad {
    /// Reconstruct the ordinary small-signal device from the current records.
    pub(in crate::devices) fn ordinary<D: Device>(
        _reset: AcReset<'_>,
        current: RecordPair<'_>,
        reconstruct: impl FnOnce(RecordPair<'_>) -> SpiceResult<D>,
    ) -> SpiceResult<Self> {
        Ok(Self::Device(Box::new(reconstruct(current)?)))
    }

    pub(in crate::devices) fn stamp(stamp: impl AcSensitivityStamp + 'static) -> Self {
        Self::Stamp(Box::new(stamp))
    }

    /// Reconstruct the two distinct device snapshots in historical load order.
    pub(in crate::devices) fn reset<D: ResetAcDevice>(
        reset: AcReset<'_>,
        current: RecordPair<'_>,
        reconstruct: impl Fn(RecordPair<'_>) -> SpiceResult<D>,
    ) -> SpiceResult<Self> {
        Ok(Self::stamp(ResetDevicePair {
            state: reconstruct(reset.state)?,
            current: reconstruct(current)?,
            omega: reset.omega,
        }))
    }

    pub(crate) fn with_dependent_stamps(self, stamps: Vec<ResetStamp>) -> Self {
        if stamps.is_empty() {
            self
        } else {
            Self::WithDependentStamps {
                primary: Box::new(self),
                stamps,
            }
        }
    }

    pub(super) fn assemble(
        &self,
        context: &mut LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> SpiceResult<()> {
        match self {
            Self::Device(device) => device.assemble_small_signal(context, bias),
            Self::Stamp(stamp) => stamp.stamp_ac(context),
            Self::WithDependentStamps { primary, stamps } => {
                primary.assemble(context, bias)?;
                stamp_reset("dependent sensitivity", stamps.iter().copied(), context)
            }
        }
    }
}

// Implement the two disjoint replay hooks for families that reconstruct a
// device for DC and explicitly choose ordinary AC or historical reset AC.
// This macro only supplies the trait methods; all reconstruction and stamp
// computation remains in the typed device implementation.
macro_rules! reconstructed_loads {
    ($ac:ident, $(#[$ac_doc:meta])* $reconstruct:ident) => {
        fn dc_load(
            &self,
            _setup: $crate::devices::sensitivity::RecordPair<'_>,
            current: $crate::devices::sensitivity::RecordPair<'_>,
        ) -> $crate::primitives::SpiceResult<$crate::devices::sensitivity::DcSensitivityLoad> {
            Ok($crate::devices::sensitivity::DcSensitivityLoad::replacement(self.$reconstruct(current)?))
        }

        $(#[$ac_doc])*
        fn ac_load(
            &self,
            _setup: $crate::devices::sensitivity::RecordPair<'_>,
            reset: $crate::devices::sensitivity::AcReset<'_>,
            current: $crate::devices::sensitivity::RecordPair<'_>,
        ) -> $crate::primitives::SpiceResult<$crate::devices::sensitivity::AcSensitivityLoad> {
            $crate::devices::sensitivity::AcSensitivityLoad::$ac(reset, current, |records| self.$reconstruct(records))
        }
    };
}

pub(in crate::devices) use reconstructed_loads;

/// One device as `.sens` sees it: C's parameter tables, its records, and its
/// setter, setup, temperature and load routines replayed on those records.
pub trait DeviceSensitivity: fmt::Debug + sealed::Sealed {
    /// The C device type.
    fn family(&self) -> SensitivityFamily;

    /// The model's name, `None` for C's default model of the type (instances
    /// without a model card share it).
    fn model(&self) -> Option<&str>;

    /// The perturbable model parameters (`IFparm` model table order).
    fn model_parameters(&self) -> &'static [SensitivityParameter];

    /// The perturbable instance parameters (`IFparm` instance table order).
    fn instance_parameters(&self) -> &'static [SensitivityParameter];

    /// C's model and instance records after the circuit's own setup and
    /// temperature update. Instances of one model return the same model
    /// record; the analysis keeps the first.
    ///
    /// # Errors
    /// Device data C's records cannot represent.
    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)>;

    /// `DEVask`/`DEVmodAsk`: the value `sgen` reads before perturbing. The
    /// default reads the field of the same name.
    ///
    /// # Errors
    /// An unknown field.
    fn ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real>;

    /// Input coordinate for a smooth physical perturbation, rather than a
    /// historical device observation returned by `DEVask`.
    ///
    /// # Errors
    /// An unknown field or an incompatible record.
    fn physical_ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real>;

    /// `DEVparam`/`DEVmodParam`. The default stores the value and marks the
    /// field given.
    ///
    /// # Errors
    /// An unknown field.
    fn set(
        &self,
        scope: ParameterScope,
        keyword: &str,
        value: Real,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()>;

    /// The record side effects of `DEVsetup` (defaults for fields not given,
    /// flags it clears). Runs once per parameter, before the perturbation.
    ///
    /// # Errors
    /// An unknown field.
    fn setup(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()>;

    /// `DEVunsetup`, which `cktsens.c`'s `CKTunsetup` runs on every device
    /// before each AC frequency's `CKTsetup`. The default does nothing.
    ///
    /// # Errors
    /// An unknown field.
    fn unsetup(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()>;

    /// The `(row, column)` node pairs `DEVsetup` allocates on `delta_Y` for
    /// the records `setup` left, in `TSTALLOC` order, when they differ from
    /// the circuit's own setup elements (`b4set.c` re-aliases internal nodes
    /// when it runs again). `None` (the default) uses the circuit's.
    ///
    /// # Errors
    /// A record does not belong to the device family or scope.
    fn setup_elements(&self, _setup: RecordPair<'_>) -> SpiceResult<Option<Vec<(NodeId, NodeId)>>>;

    /// `DEVtemperature`: recomputes the derived fields from the parameters.
    ///
    /// # Errors
    /// An unknown field or invalid physics.
    fn temperature(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()>;

    /// What the device loads with the records `current`; `setup` holds the
    /// records as `DEVsetup` last saw them, for quantities only setup derives.
    ///
    /// # Errors
    /// Device physics the port cannot evaluate in this state.
    fn dc_load(
        &self,
        setup: RecordPair<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<DcSensitivityLoad>;

    /// `DEVacLoad` as `sens_sens()` (`cktsens.c`) calls it in an AC sweep.
    /// Before every frequency C runs `CKTunsetup`/`CKTsetup` (fresh, zeroed
    /// state vectors and solution), `CKTtemp` and a DC load
    /// (`MODEDCOP|MODEINITFLOAT`) at all-zero node voltages, then
    /// `NIacIter`. So an AC load reads whatever that DC load left in
    /// `CKTstate0` (a junction's conductance at zero bias, computed from
    /// `state`, the records at that load), zero for the state slots only a
    /// small-signal or transient load writes (charge capacitances), and its
    /// temperature-derived instance fields from `current`.
    ///
    /// Stateless devices explicitly select ordinary small-signal assembly;
    /// state-dependent families supply a specialized AC-only stamp.
    ///
    /// # Errors
    /// As [`Self::dc_load`]; a device whose reset AC load is not ported.
    fn ac_load(
        &self,
        setup: RecordPair<'_>,
        reset: AcReset<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<AcSensitivityLoad>;

    /// The C file of this device's AC load when that load reads instance
    /// fields only a small-signal (`MODEINITSMSIG`) or transient load writes
    /// (MOS `capbd`/`capbs`). `cktsens.c`'s reset does not touch them, so
    /// they hold whatever an earlier analysis of the deck left
    /// ([`AcReset::small_signal`]), or C's zero initialisation when none did;
    /// after a `.tran` they come from [`AcReset::transient`].
    fn stale_ac_fields(&self) -> Option<&'static str>;

    /// For a K coupling, the names of its two inductors: the analysis
    /// mirrors their `INDinduct` and branch rows into this device's instance
    /// record (`induct1`, `induct2`, `row1`, `row2`), which `MUTtemp` and
    /// `MUTacLoad` read through C's instance pointers.
    fn coupled_inductors(&self) -> Option<[&str; 2]> {
        None
    }
}

/// Internal family-specific replay hooks. The sealed public interface validates records.
pub(in crate::devices) trait SensitivityKernel: fmt::Debug {
    fn family(&self) -> SensitivityFamily;

    fn model(&self) -> Option<&str>;

    fn model_parameters(&self) -> &'static [SensitivityParameter];

    fn instance_parameters(&self) -> &'static [SensitivityParameter];

    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)>;

    fn ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        match scope {
            ParameterScope::Model => records.model.value(keyword),
            ParameterScope::Instance => records.instance.value(keyword),
        }
    }

    fn physical_ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        self.ask(scope, keyword, records)
    }

    fn set(
        &self,
        scope: ParameterScope,
        keyword: &str,
        value: Real,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        match scope {
            ParameterScope::Model => model.set(keyword, value),
            ParameterScope::Instance => instance.set(keyword, value),
        }
    }

    fn setup(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        Ok(())
    }

    fn unsetup(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        Ok(())
    }

    fn setup_elements(&self, _setup: RecordPair<'_>) -> SpiceResult<Option<Vec<(NodeId, NodeId)>>> {
        Ok(None)
    }

    fn temperature(
        &self,
        _model: &mut SensitivityRecord,
        _instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        Ok(())
    }

    fn dc_load(
        &self,
        setup: RecordPair<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<DcSensitivityLoad>;

    fn ac_load(
        &self,
        setup: RecordPair<'_>,
        reset: AcReset<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<AcSensitivityLoad>;

    fn stale_ac_fields(&self) -> Option<&'static str> {
        None
    }

    fn coupled_inductors(&self) -> Option<[&str; 2]> {
        None
    }
}

/// Fixed prepared linear device. Derived storage shunts delegate their AC
/// contribution to the owning storage's replay, so the perturbation includes
/// the whole dependent equation exactly once.
#[derive(Debug)]
pub(in crate::devices) struct FixedLinearSensitivity<'a, D> {
    device: &'a D,
    delegated: bool,
}

impl<'a, D> FixedLinearSensitivity<'a, D> {
    pub(in crate::devices) const fn new(device: &'a D, delegated: bool) -> Self {
        Self { device, delegated }
    }
}

impl<D: Device + Clone> SensitivityKernel for FixedLinearSensitivity<'_, D> {
    fn family(&self) -> SensitivityFamily {
        SensitivityFamily::PreparedFixed
    }

    fn model(&self) -> Option<&str> {
        None
    }

    fn model_parameters(&self) -> &'static [SensitivityParameter] {
        &[]
    }

    fn instance_parameters(&self) -> &'static [SensitivityParameter] {
        &[]
    }

    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)> {
        Ok((
            SensitivityRecord::new(SensitivityFamily::PreparedFixed, ParameterScope::Model),
            SensitivityRecord::new(SensitivityFamily::PreparedFixed, ParameterScope::Instance),
        ))
    }

    fn dc_load(
        &self,
        _setup: RecordPair<'_>,
        _current: RecordPair<'_>,
    ) -> SpiceResult<DcSensitivityLoad> {
        Ok(DcSensitivityLoad::Original)
    }

    fn ac_load(
        &self,
        _setup: RecordPair<'_>,
        _reset: AcReset<'_>,
        _current: RecordPair<'_>,
    ) -> SpiceResult<AcSensitivityLoad> {
        if self.delegated {
            Ok(AcSensitivityLoad::stamp(ResetStamps::<0>::new(
                self.device.name(),
                [],
            )?))
        } else {
            Ok(AcSensitivityLoad::Device(Box::new(self.device.clone())))
        }
    }
}

mod sealed {
    pub trait Sealed {}
    impl<T: super::SensitivityKernel + ?Sized> Sealed for T {}
}

// Family kernels cannot bypass these checks. Model and instance identities
// are checked before any state changes, including paths that ignore a record.
impl<T: SensitivityKernel + ?Sized> DeviceSensitivity for T {
    fn family(&self) -> SensitivityFamily {
        SensitivityKernel::family(self)
    }

    fn model(&self) -> Option<&str> {
        SensitivityKernel::model(self)
    }

    fn model_parameters(&self) -> &'static [SensitivityParameter] {
        SensitivityKernel::model_parameters(self)
    }

    fn instance_parameters(&self) -> &'static [SensitivityParameter] {
        SensitivityKernel::instance_parameters(self)
    }

    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)> {
        let (model, instance) = SensitivityKernel::records(self)?;
        validate_pair(SensitivityKernel::family(self), &model, &instance)?;
        Ok((model, instance))
    }

    fn ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        records.validate(SensitivityKernel::family(self))?;
        SensitivityKernel::ask(self, scope, keyword, records)
    }

    fn physical_ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        records.validate(SensitivityKernel::family(self))?;
        SensitivityKernel::physical_ask(self, scope, keyword, records)
    }

    fn set(
        &self,
        scope: ParameterScope,
        keyword: &str,
        value: Real,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        validate_pair(SensitivityKernel::family(self), model, instance)?;
        SensitivityKernel::set(self, scope, keyword, value, model, instance)
    }

    fn setup(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        validate_pair(SensitivityKernel::family(self), model, instance)?;
        SensitivityKernel::setup(self, model, instance)
    }

    fn unsetup(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        validate_pair(SensitivityKernel::family(self), model, instance)?;
        SensitivityKernel::unsetup(self, model, instance)
    }

    fn temperature(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        validate_pair(SensitivityKernel::family(self), model, instance)?;
        SensitivityKernel::temperature(self, model, instance)
    }

    fn setup_elements(&self, setup: RecordPair<'_>) -> SpiceResult<Option<Vec<(NodeId, NodeId)>>> {
        setup.validate(SensitivityKernel::family(self))?;
        SensitivityKernel::setup_elements(self, setup)
    }

    fn dc_load(
        &self,
        setup: RecordPair<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<DcSensitivityLoad> {
        let family = SensitivityKernel::family(self);
        setup.validate(family)?;
        current.validate(family)?;
        SensitivityKernel::dc_load(self, setup, current)
    }

    fn ac_load(
        &self,
        setup: RecordPair<'_>,
        reset: AcReset<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<AcSensitivityLoad> {
        let family = SensitivityKernel::family(self);
        setup.validate(family)?;
        reset.state.validate(family)?;
        current.validate(family)?;
        SensitivityKernel::ac_load(self, setup, reset, current)
    }

    fn stale_ac_fields(&self) -> Option<&'static str> {
        SensitivityKernel::stale_ac_fields(self)
    }

    fn coupled_inductors(&self) -> Option<[&str; 2]> {
        SensitivityKernel::coupled_inductors(self)
    }
}

/// Replay the common temperature defaults without changing the given flags.
/// The model nominal temperature is handled by the family before this call.
pub(in crate::devices) fn instance_temperature_defaults(
    instance: &mut SensitivityRecord,
    circuit_kelvin: Real,
) -> SpiceResult<()> {
    if !instance.given("dtemp") {
        instance.store("dtemp", 0.)?;
    }
    if !instance.given("temp") {
        let dtemp = instance.value("dtemp")?;
        instance.store("temp", circuit_kelvin + dtemp)?;
    }
    Ok(())
}

/// Apply the nominal-model and instance-temperature defaults, in that order.
pub(in crate::devices) fn junction_temperature_defaults(
    model: &mut SensitivityRecord,
    instance: &mut SensitivityRecord,
    nominal_kelvin: Real,
    circuit_kelvin: Real,
) -> SpiceResult<()> {
    if !model.given("tnom") {
        model.store("tnom", nominal_kelvin)?;
    }
    instance_temperature_defaults(instance, circuit_kelvin)
}

/// What `cktsens.c`'s per-frequency reset leaves for an AC load
/// ([`DeviceSensitivity::ac_load`]).
#[derive(Debug, Clone, Copy)]
pub struct AcReset<'a> {
    /// The records the reset DC load saw.
    pub state: RecordPair<'a>,
    /// C's `CKTomega`.
    pub omega: Real,
    /// The operating point at which an earlier analysis's `MODEINITSMSIG`
    /// load wrote the instance fields the reset leaves alone
    /// ([`DeviceSensitivity::stale_ac_fields`]); `None` when no earlier
    /// analysis did, so they still hold C's zero initialisation.
    pub small_signal: Option<&'a crate::maths::Vector>,
    /// This device's slots from the final load of an earlier transient when
    /// it last wrote the stale instance fields. These are the actual accepted
    /// load values, not a re-evaluation at its final solution. Mutually
    /// exclusive with `small_signal`; `None` when no transient wrote them last.
    pub transient: Option<&'a [Real]>,
}

/// Where a [`ResetStamps`] entry goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StampAt {
    /// Between two circuit nodes (ground rows and columns are skipped).
    Nodes(NodeId, NodeId),
    /// Between two matrix rows (C's branch-equation pointers).
    Rows(usize, usize),
    /// Node row, this device's branch column.
    NodeBranch(NodeId),
    /// This device's branch row, node column.
    BranchNode(NodeId),
}

/// Which part of an element a [`ResetStamp`] adds to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StampPart {
    /// The real part.
    Real,
    /// The imaginary part, `omega * value` (a capacitance or inductance).
    Reactive,
    /// The imaginary part, `value` as given (C already multiplied by
    /// `CKTomega`).
    Imaginary,
}

/// One element addition of a C `DEVacLoad`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResetStamp {
    /// The element.
    pub at: StampAt,
    /// The addend.
    pub value: Real,
    /// Where it goes.
    pub part: StampPart,
}

/// An owned list of AC contributions in reference order.
#[derive(Debug, Clone, PartialEq)]
pub struct ResetStamps<const N: usize> {
    name: String,
    stamps: [ResetStamp; N],
}

impl<const N: usize> ResetStamps<N> {
    /// Validate and own a set of AC-only stamps.
    /// # Errors
    /// A nonfinite addend.
    pub fn new(name: &str, stamps: [ResetStamp; N]) -> SpiceResult<Self> {
        validate_reset_stamps(name, stamps.iter().copied())?;
        Ok(Self {
            name: name.to_owned(),
            stamps,
        })
    }
}

impl<const N: usize> AcSensitivityStamp for ResetStamps<N> {
    fn stamp_ac(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        add_reset_stamps(&self.name, self.stamps.iter().copied(), context)
    }
}

fn validate_reset_stamps(
    name: &str,
    mut stamps: impl Iterator<Item = ResetStamp>,
) -> SpiceResult<()> {
    if let Some(stamp) = stamps.find(|stamp| !stamp.value.is_finite()) {
        return Err(SpiceError::Numerical {
            context: format!("AC sensitivity of {name}"),
            message: format!(
                "the reset load gives a nonfinite matrix element {}",
                stamp.value
            ),
        });
    }
    Ok(())
}

/// Convert a borrowed ordered list of node contributions to reset stamps
/// without allocating storage or changing the arithmetic.
pub fn node_stamps(
    values: &[(NodeId, NodeId, Real)],
    part: StampPart,
) -> impl Iterator<Item = ResetStamp> + Clone + '_ {
    values.iter().map(move |&(a, b, value)| ResetStamp {
        at: StampAt::Nodes(a, b),
        value,
        part,
    })
}

/// Validate every addend (even ground entries) before stamping in order.
/// # Errors
/// A nonfinite addend or an invalid matrix/branch binding.
pub fn stamp_reset(
    name: &str,
    stamps: impl Iterator<Item = ResetStamp> + Clone,
    context: &mut LinearContext<'_>,
) -> SpiceResult<()> {
    validate_reset_stamps(name, stamps.clone())?;
    add_reset_stamps(name, stamps, context)
}

fn add_reset_stamps(
    name: &str,
    stamps: impl Iterator<Item = ResetStamp>,
    context: &mut LinearContext<'_>,
) -> SpiceResult<()> {
    for stamp in stamps {
        let (row, col) = match stamp.at {
            StampAt::Nodes(a, b) => {
                match (context.unknowns.node_row(a), context.unknowns.node_row(b)) {
                    (Some(row), Some(col)) => (row, col),
                    _ => continue,
                }
            }
            StampAt::Rows(row, col) => (row, col),
            StampAt::NodeBranch(node) | StampAt::BranchNode(node) => {
                let branch = context
                    .branch
                    .ok_or_else(|| SpiceError::circuit(format!("{name}: missing branch row")))?;
                let Some(row) = context.unknowns.node_row(node) else {
                    continue;
                };
                if matches!(stamp.at, StampAt::NodeBranch(_)) {
                    (row, branch)
                } else {
                    (branch, row)
                }
            }
        };
        match stamp.part {
            StampPart::Real => context.system.a.add(row, col, stamp.value)?,
            StampPart::Reactive => context.system.e.add(row, col, stamp.value)?,
            StampPart::Imaginary => context.dynamic_prescaled(row, col, stamp.value)?,
        }
    }
    Ok(())
}

/// The explicit refusal of `.sens` for a device whose sensitivity is not
/// ported.
#[must_use = "the error must be propagated to report the unsupported sensitivity operation"]
pub fn not_ported(name: &str, designator: char, detail: &str) -> SpiceError {
    SpiceError::not_yet_ported(
        format!("sensitivity analysis of device {name} (designator '{designator}'){detail}"),
        "src/spicelib/analysis/cktsens.c, cktsgen.c and the device's DEVparam/DEVtemperature/DEVload",
    )
}

/// A two-terminal conductance standing in for a resistor (or switch) in a
/// sensitivity load: `dc` for the Newton stamp (`RESload`), `ac` for the
/// small-signal assembly (`RESacload`, which uses `RESacConduct`).
#[derive(Debug, Clone, PartialEq)]
pub struct SensitivityConductance {
    name: String,
    designator: char,
    terminals: [NodeId; 2],
    dc: Real,
    ac: Real,
}

impl SensitivityConductance {
    /// A stand-in conductance.
    ///
    /// # Errors
    /// A nonfinite conductance.
    pub fn new(
        name: &str,
        designator: char,
        terminals: [NodeId; 2],
        dc: Real,
        ac: Real,
    ) -> SpiceResult<Self> {
        if !dc.is_finite() || !ac.is_finite() {
            return Err(SpiceError::Numerical {
                context: format!("sensitivity of {name}"),
                message: format!("nonfinite conductance (dc {dc}, ac {ac})"),
            });
        }
        Ok(Self {
            name: name.to_owned(),
            designator,
            terminals,
            dc,
            ac,
        })
    }
}

impl Device for SensitivityConductance {
    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        self.designator
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        crate::devices::linear::nodal_stamp(
            context.matrix,
            context.unknowns,
            self.terminals,
            self.dc,
        )
    }

    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        context.nodal(self.terminals, self.ac, false)
    }
}

/// ngspice `CONSTCtoK`.
pub(crate) const CELSIUS_TO_KELVIN: Real = 273.15;

/// A switch model's setters as written (`None` where the card gave none):
/// threshold, hysteresis, on and off resistance.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SwitchValues {
    /// `vt`/`it`.
    pub threshold: Option<Real>,
    /// `vh`/`ih`.
    pub hysteresis: Option<Real>,
    /// `ron`.
    pub on: Option<Real>,
    /// `roff`.
    pub off: Option<Real>,
}

/// Immutable source of passive sensitivity records. Literal devices give
/// only their principal value and optional initial condition; modeled
/// devices already own validated card setters and their provenance.
#[derive(Debug)]
pub(super) enum PassiveInputs<'a> {
    Literal {
        value: Real,
        initial_condition: Option<Real>,
    },
    Validated {
        name: Option<&'a str>,
        model: &'a crate::devices::schema::ScalarValues,
        instance: &'a crate::devices::schema::ScalarValues,
    },
}

impl PassiveInputs<'_> {
    const fn model_name(&self) -> Option<&str> {
        match self {
            Self::Literal { .. } => None,
            Self::Validated { name, .. } => *name,
        }
    }

    fn model_value(&self, keyword: &str) -> Option<Real> {
        match self {
            Self::Literal { .. } => None,
            Self::Validated { model, .. } => written(model, keyword),
        }
    }

    fn instance_value(&self, principal: &str, keyword: &str) -> Option<Real> {
        match self {
            Self::Literal { value, .. } if keyword == principal => Some(*value),
            Self::Literal {
                initial_condition, ..
            } if keyword == "ic" => *initial_condition,
            Self::Literal { .. } => None,
            Self::Validated { instance, .. } => written(instance, keyword),
        }
    }
}

/// A setter the card wrote (`Some`), or `None` for a schema default.
pub(crate) fn written(values: &crate::devices::schema::ScalarValues, name: &str) -> Option<Real> {
    values
        .get(name)
        .filter(|value| value.location.is_some())
        .map(|value| value.value)
}

#[cfg(test)]
mod tests {
    use super::{
        Bsim4InstanceSnapshot, ParameterScope, RecordData, SensitivityFamily, SensitivityRecord,
    };
    use crate::devices::bsim4::fields::{Instance, Model, SizeParam};
    use std::sync::Arc;

    #[test]
    fn records_track_values_and_given_flags() {
        let mut record =
            SensitivityRecord::new(SensitivityFamily::Resistor, ParameterScope::Instance)
                .with("tc1", 0.0, false)
                .unwrap()
                .with("m", 1.0, true)
                .unwrap();
        assert!(!record.given("tc1"));
        record.set("tc1", 1e-3).unwrap();
        assert!(record.given("tc1"));
        assert_eq!(record.value("tc1").unwrap(), 1e-3);
        record.store("m", 2.0).unwrap();
        assert!(record.given("m"));
        record.set_given("m", false).unwrap();
        assert!(!record.given("m"));
        assert!(record.value("nope").is_err());
        assert!(!record.given("nope"));
    }

    #[test]
    fn temperature_defaults_preserve_every_given_flag() {
        for model_given in [false, true] {
            for delta_given in [false, true] {
                for temp_given in [false, true] {
                    let mut model =
                        SensitivityRecord::new(SensitivityFamily::Jfet, ParameterScope::Model)
                            .with("tnom", 320., model_given)
                            .unwrap();
                    let mut instance =
                        SensitivityRecord::new(SensitivityFamily::Jfet, ParameterScope::Instance)
                            .with("dtemp", -12., delta_given)
                            .unwrap()
                            .with("temp", 351., temp_given)
                            .unwrap();
                    super::junction_temperature_defaults(&mut model, &mut instance, 300., 310.)
                        .unwrap();
                    let delta = if delta_given { -12. } else { 0. };
                    assert_eq!(
                        model.value("tnom").unwrap(),
                        if model_given { 320. } else { 300. }
                    );
                    assert_eq!(instance.value("dtemp").unwrap(), delta);
                    assert_eq!(
                        instance.value("temp").unwrap(),
                        if temp_given { 351. } else { 310. + delta }
                    );
                    assert_eq!(model.given("tnom"), model_given);
                    assert_eq!(instance.given("dtemp"), delta_given);
                    assert_eq!(instance.given("temp"), temp_given);
                }
            }
        }
    }

    #[test]
    fn scalar_layout_checks_identity_order_length_and_types() {
        let record = || SensitivityRecord::new(SensitivityFamily::Mutual, ParameterScope::Instance);
        let canonical = record()
            .with("factor", -0., true)
            .unwrap()
            .with_index("row1", usize::MAX)
            .unwrap();
        assert!(
            record()
                .with("factor", 1., false)
                .unwrap()
                .with("factor", 2., true)
                .is_err()
        );
        assert!(record().share_layout(&canonical).is_err());
        let mut reversed = record()
            .with_index("row1", 0)
            .unwrap()
            .with("factor", 0., false)
            .unwrap();
        assert!(reversed.share_layout(&canonical).is_err());
        let mut wrong_type = record()
            .with("factor", 1., true)
            .unwrap()
            .with("row1", 0., false)
            .unwrap();
        assert!(wrong_type.share_layout(&canonical).is_err());
        let mut wrong_family =
            SensitivityRecord::new(SensitivityFamily::Inductor, ParameterScope::Instance);
        assert!(wrong_family.share_layout(&canonical).is_err());
        let mut wrong_role =
            SensitivityRecord::new(SensitivityFamily::Mutual, ParameterScope::Model);
        assert!(wrong_role.share_layout(&canonical).is_err());
        let mut correct = record()
            .with("factor", 2., false)
            .unwrap()
            .with_index("row1", 5)
            .unwrap();
        correct.share_layout(&canonical).unwrap();
        let (RecordData::Scalars(first), RecordData::Scalars(second)) =
            (&canonical.data, &correct.data)
        else {
            unreachable!();
        };
        assert!(Arc::ptr_eq(&first.layout, &second.layout));
        assert_eq!(correct.index("row1").unwrap(), 5);
        assert!(correct.set("row1", 4.).is_err());
        assert!(correct.set_given("row1", true).is_err());
        assert!(correct.store_index("factor", 4).is_err());
        assert_eq!(correct.index("row1").unwrap(), 5);
        assert_eq!(correct.value("factor").unwrap().to_bits(), 2_f64.to_bits());
        let snapshot = canonical.clone();
        assert_eq!(snapshot.index("row1").unwrap(), usize::MAX);
        assert_eq!(
            snapshot.value("factor").unwrap().to_bits(),
            (-0_f64).to_bits()
        );
        assert!(snapshot.given("factor"));
    }

    #[test]
    fn native_bsim4_snapshots_preserve_bits_and_roles() {
        let payload = f64::from_bits(0x7ff8_0000_0000_1234);
        let model = SensitivityRecord::from_bsim4_model(Model {
            vth0: -0.,
            toxref: payload,
            r#type: i32::MIN,
            vth0Given: true,
            version: "test-version".to_owned(),
            ..Model::default()
        });
        let instance = SensitivityRecord::from_bsim4_instance(Bsim4InstanceSnapshot {
            instance: Instance {
                dNodePrime: i32::MAX,
                l: payload,
                lGiven: true,
                ..Instance::default()
            },
            size: SizeParam {
                Length: -0.,
                ..SizeParam::default()
            },
            unset: true,
            created: 0x80,
        });
        let cloned = model.clone();
        let m = cloned.bsim4_model().unwrap();
        assert_eq!(m.vth0.to_bits(), (-0_f64).to_bits());
        assert_eq!(m.toxref.to_bits(), payload.to_bits());
        assert_eq!(m.r#type, i32::MIN);
        assert!(m.vth0Given);
        assert_eq!(m.version, "test-version");
        let cloned = instance.clone();
        let h = cloned.bsim4_instance().unwrap();
        assert_eq!(h.instance.dNodePrime, i32::MAX);
        assert_eq!(h.instance.l.to_bits(), payload.to_bits());
        assert!(h.instance.lGiven && h.unset);
        assert_eq!(h.size.Length.to_bits(), (-0_f64).to_bits());
        assert_eq!(h.created, 0x80);
        // Observe the original as well: this is a clone-preservation test.
        let source = instance.bsim4_instance().unwrap();
        assert_eq!(h.instance.l.to_bits(), source.instance.l.to_bits());
        assert_eq!(h.size.Length.to_bits(), source.size.Length.to_bits());
        assert_eq!(h.created, source.created);
        assert!(cloned.bsim4_model().is_err());
        assert!(model.bsim4_instance().is_err());
        assert!(model.value("BSIM4vth0").is_err());
        let fake = SensitivityRecord::new(SensitivityFamily::Bsim4, ParameterScope::Model);
        assert!(
            fake.validate(SensitivityFamily::Bsim4, ParameterScope::Model)
                .is_err()
        );
    }
}
