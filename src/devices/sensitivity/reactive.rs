//! Capacitors and inductors under `.sens`: `cap.c`/`ind.c` tables, the
//! setters of `capparam.c`/`capmpar.c`/`indparam.c`/`indmpar.c`, the defaults
//! of `capsetup.c`/`indsetup.c`, `captemp.c`/`indtemp.c` and the AC loads
//! `capacld.c`/`indacld.c`. Their DC loads do not depend on any parameter (a
//! capacitor stamps nothing at the operating point, an inductor a short).
//! Explicit prepared storage may additionally own a dependent terminal
//! conductance whose sensitivity is included in both DC and AC.

use super::{
    AcReset, AcSensitivityLoad, AcSensitivityStamp, CELSIUS_TO_KELVIN, DcSensitivityLoad,
    ParameterScope, PassiveInputs, RecordPair, SensitivityFamily, SensitivityKernel,
    SensitivityParameter as P, SensitivityRecord,
};
use crate::devices::passive::physics::{
    CapacitorGeometry, CapacitorSetup, Coefficients, CoilGeometry, CoilSetup, StoragePolynomial,
    StorageValues, TemperaturePoint, scaled,
};
use crate::devices::{Device, LinearContext, StampContext, passive_network::StorageDampingSpec};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};
use std::sync::Arc;

/// `CAPmPTable` entries `set_param()` accepts.
const CAP_MODEL: &[P] = &[
    P::ac("cap"),
    P::ac("cj"),
    P::ac("cjsw"),
    P::ac("narrow"),
    P::ac("short"),
    P::ac("del"),
    P::ac("tc1"),
    P::ac("tc2"),
    P::ac("di"),
    P::ac("thick"),
    P::dc("bv_max"),
];

/// `CAPpTable` entries `set_param()` accepts.
const CAP_INSTANCE: &[P] = &[
    P::principal("capacitance", true),
    P::ac("ic"),
    P::dc("temp"),
    P::dc("dtemp"),
    P::ac("w"),
    P::ac("l"),
    P::dc("m"),
    P::dc("tc1"),
    P::dc("tc2"),
    P::dc("bv_max"),
    P::dc("scale"),
];

/// `INDmPTable` entries `set_param()` accepts (`tnom` is `IF_NONSENSE`).
const IND_MODEL: &[P] = &[
    P::ac("ind"),
    P::ac("tc1"),
    P::ac("tc2"),
    P::ac("csect"),
    P::ac("dia"),
    P::ac("length"),
    P::ac("nt"),
    P::ac("mu"),
];

/// `INDpTable` entries `set_param()` accepts.
const IND_INSTANCE: &[P] = &[
    P::principal("inductance", true),
    P::ac("ic"),
    P::dc("temp"),
    P::dc("dtemp"),
    P::dc("m"),
    P::dc("tc1"),
    P::dc("tc2"),
    P::dc("scale"),
    P::dc("nt"),
];

const EXPLICIT_CAP_INSTANCE: &[P] = &[
    P::principal("capacitance", false),
    P::ac("ic"),
    P::dc("temp"),
    P::dc("m"),
    P::dc("scale"),
];
const EXPLICIT_IND_INSTANCE: &[P] = &[
    P::principal("inductance", false),
    P::ac("ic"),
    P::dc("temp"),
    P::dc("m"),
    P::dc("scale"),
];

/// Which reactive element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::devices) enum ReactiveKind {
    /// A capacitor.
    Capacitor,
    /// An inductor.
    Inductor,
}

/// A capacitor's or inductor's `.sens` description.
#[derive(Debug)]
pub(in crate::devices) struct ReactiveSensitivity<'a> {
    kind: ReactiveKind,
    name: &'a str,
    terminals: [NodeId; 2],
    circuit_kelvin: Real,
    nominal_kelvin: Real,
    inputs: PassiveInputs<'a>,
    hard_branch: bool,
    storage_polynomial: Option<&'a StoragePolynomial>,
    storage_nominal_kelvin: Option<Real>,
    nominal_coupling: bool,
    derived_damping: Option<&'a Arc<StorageDampingSpec>>,
}

impl<'a> ReactiveSensitivity<'a> {
    pub(crate) fn new(
        kind: ReactiveKind,
        name: &'a str,
        terminals: [NodeId; 2],
        inputs: PassiveInputs<'a>,
        context: &crate::devices::ModelContext,
        hard_branch: bool,
    ) -> Self {
        Self {
            kind,
            name,
            terminals,
            circuit_kelvin: context.temperature + CELSIUS_TO_KELVIN,
            nominal_kelvin: context.nominal_temperature + CELSIUS_TO_KELVIN,
            inputs,
            hard_branch,
            storage_polynomial: None,
            storage_nominal_kelvin: None,
            nominal_coupling: false,
            derived_damping: None,
        }
    }

    pub(in crate::devices) fn with_storage_polynomial(
        mut self,
        polynomial: Option<&'a StoragePolynomial>,
        nominal_temperature: Option<Real>,
        nominal_coupling: bool,
        derived_damping: Option<&'a Arc<StorageDampingSpec>>,
    ) -> Self {
        self.storage_polynomial = polynomial;
        self.storage_nominal_kelvin =
            nominal_temperature.map(|nominal| nominal + CELSIUS_TO_KELVIN);
        self.nominal_coupling = nominal_coupling;
        self.derived_damping = derived_damping;
        self
    }

    fn derived_load(
        &self,
        records: RecordPair<'_>,
    ) -> SpiceResult<Option<DerivedSensitivityStamp>> {
        let Some(spec) = self.derived_damping else {
            return Ok(None);
        };
        let i = records.instance;
        let m = i.value("m")?;
        let (principal, effective) = match self.kind {
            ReactiveKind::Capacitor => ("capacitance", i.value("capac")? * m),
            ReactiveKind::Inductor => ("inductance", i.value("induct")? / m),
        };
        let nominal = i.value(principal)? * i.value("scale")?;
        let nominal = match self.kind {
            ReactiveKind::Capacitor => nominal * m,
            ReactiveKind::Inductor => nominal / m,
        };
        if !nominal.is_finite() || !effective.is_finite() {
            return Err(SpiceError::circuit("nonfinite perturbed storage basis"));
        }
        Ok(Some(DerivedSensitivityStamp {
            name: self.name.to_owned(),
            terminals: spec.terminals(),
            spec: Arc::clone(spec),
            values: StorageValues { nominal, effective },
        }))
    }

    const fn fields(&self) -> (&'static [&'static str], &'static [&'static str]) {
        match self.kind {
            ReactiveKind::Capacitor => (
                &[
                    "tnom", "cap", "cj", "cjsw", "defw", "defl", "narrow", "short", "del", "tc1",
                    "tc2", "di", "thick", "bv_max",
                ],
                &[
                    "capacitance",
                    "ic",
                    "temp",
                    "dtemp",
                    "w",
                    "l",
                    "m",
                    "tc1",
                    "tc2",
                    "bv_max",
                    "scale",
                    "capac",
                    "nominal_storage",
                ],
            ),
            ReactiveKind::Inductor => (
                &[
                    "tnom", "ind", "tc1", "tc2", "csect", "dia", "length", "nt", "mu", "spec",
                ],
                &[
                    "inductance",
                    "ic",
                    "temp",
                    "dtemp",
                    "m",
                    "tc1",
                    "tc2",
                    "scale",
                    "nt",
                    "induct",
                    "coupling_base",
                    "nominal_storage",
                ],
            ),
        }
    }
}

impl SensitivityKernel for ReactiveSensitivity<'_> {
    fn family(&self) -> SensitivityFamily {
        match self.kind {
            ReactiveKind::Capacitor => SensitivityFamily::Capacitor,
            ReactiveKind::Inductor => SensitivityFamily::Inductor,
        }
    }

    fn model(&self) -> Option<&str> {
        self.inputs.model_name()
    }

    fn model_parameters(&self) -> &'static [P] {
        if self.storage_polynomial.is_some() {
            return &[];
        }
        match self.kind {
            ReactiveKind::Capacitor => CAP_MODEL,
            ReactiveKind::Inductor => IND_MODEL,
        }
    }

    fn instance_parameters(&self) -> &'static [P] {
        if self.storage_polynomial.is_some() {
            return match self.kind {
                ReactiveKind::Capacitor => EXPLICIT_CAP_INSTANCE,
                ReactiveKind::Inductor => EXPLICIT_IND_INSTANCE,
            };
        }
        match self.kind {
            ReactiveKind::Capacitor => CAP_INSTANCE,
            ReactiveKind::Inductor => IND_INSTANCE,
        }
    }

    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)> {
        let (model_fields, instance_fields) = self.fields();
        let principal = match self.kind {
            ReactiveKind::Capacitor => "capacitance",
            ReactiveKind::Inductor => "inductance",
        };
        let build = |fields: &[&'static str], scope| {
            let mut record = SensitivityRecord::new(self.family(), scope);
            for keyword in fields {
                let value = match scope {
                    ParameterScope::Model => self.inputs.model_value(keyword),
                    ParameterScope::Instance => self.inputs.instance_value(principal, keyword),
                };
                let value = match (*keyword, value) {
                    ("temp" | "tnom", Some(celsius)) => Some(celsius + CELSIUS_TO_KELVIN),
                    (_, value) => value,
                };
                record = record.with(keyword, value.unwrap_or(0.), value.is_some())?;
            }
            Ok::<_, SpiceError>(record)
        };
        let mut model = build(model_fields, ParameterScope::Model)?;
        let mut instance = build(instance_fields, ParameterScope::Instance)?;
        // The instance value is kept as C's `CAPcapacinst`/`INDinductinst`.
        self.setup(&mut model, &mut instance)?;
        self.temperature(&mut model, &mut instance)?;
        Ok((model, instance))
    }

    /// `CAPask`: the capacitance is the temperature-adjusted `CAPcapac`
    /// times `m`; `INDask`: the inductance is `INDinduct`; `temp` in Celsius.
    fn ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        let i = records.instance;
        match (scope, keyword) {
            (ParameterScope::Model, _) => records.model.value(keyword),
            (ParameterScope::Instance, "capacitance" | "inductance")
                if self.storage_polynomial.is_some() =>
            {
                i.value(keyword)
            }
            (ParameterScope::Instance, "capacitance") => Ok(i.value("capac")? * i.value("m")?),
            (ParameterScope::Instance, "inductance") => i.value("induct"),
            (ParameterScope::Instance, "temp") => Ok(i.value("temp")? - CELSIUS_TO_KELVIN),
            (ParameterScope::Instance, _) => i.value(keyword),
        }
    }

    fn physical_ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        match (scope, keyword) {
            (ParameterScope::Instance, "capacitance" | "inductance") => {
                records.instance.value("nominal_storage")
            }
            _ => self.ask(scope, keyword, records),
        }
    }

    /// The setters: `temp` from Celsius; the instance value sets
    /// `CAPcapacinst`/`INDinductinst` (and defaults `m`).
    fn set(
        &self,
        scope: ParameterScope,
        keyword: &str,
        value: Real,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        match (scope, keyword) {
            (ParameterScope::Model, _) => model.set(keyword, value),
            (ParameterScope::Instance, "temp") => instance.set("temp", value + CELSIUS_TO_KELVIN),
            (ParameterScope::Instance, "capacitance" | "inductance") => {
                instance.set(keyword, value)?;
                if !instance.given("m") {
                    instance.store("m", 1.)?;
                }
                Ok(())
            }
            (ParameterScope::Instance, _) => instance.set(keyword, value),
        }
    }

    /// `CAPsetup`/`INDsetup`: model defaults and the quantities only setup
    /// derives (a capacitor's `cj` from `di`/`thick`, `narrow`/`short` from
    /// `del`; an inductor's specific inductance and default `ind`).
    fn setup(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        let default = |record: &mut SensitivityRecord, keyword: &str, value: Real| {
            if record.given(keyword) {
                Ok(())
            } else {
                record.store(keyword, value)
            }
        };
        match self.kind {
            ReactiveKind::Capacitor => {
                for (keyword, value) in [
                    ("cap", 0.),
                    ("cjsw", 0.),
                    ("defw", 10e-6),
                    ("defl", 0.),
                    ("narrow", 0.),
                    ("short", 0.),
                    ("del", 0.),
                    ("tc1", 0.),
                    ("tc2", 0.),
                    ("tnom", self.nominal_kelvin),
                    ("di", 0.),
                    ("thick", 0.),
                    ("bv_max", 1e99),
                ] {
                    default(model, keyword, value)?;
                }
                let given = |key| model.given(key).then(|| model.value(key)).transpose();
                let geometry = CapacitorSetup {
                    cj: given("cj")?,
                    cjsw: model.value("cjsw")?,
                    narrow: given("narrow")?,
                    short: given("short")?,
                    del: given("del")?,
                    dielectric: given("di")?,
                    thickness: given("thick")?,
                }
                .prepare();
                model.store("cj", geometry.cj)?;
                model.store("narrow", geometry.narrow)?;
                model.store("short", geometry.short)?;
                default(instance, "l", 0.)?;
                let bv_max = model.value("bv_max")?;
                default(instance, "bv_max", bv_max)
            }
            ReactiveKind::Inductor => {
                for (keyword, value) in [
                    ("ind", 0.),
                    ("tnom", self.nominal_kelvin),
                    ("tc1", 0.),
                    ("tc2", 0.),
                    ("csect", 0.),
                    ("dia", 0.),
                    ("length", 0.),
                    ("nt", 0.),
                    ("mu", 1.),
                ] {
                    default(model, keyword, value)?;
                }
                let given = |key| model.given(key).then(|| model.value(key)).transpose();
                let geometry = CoilSetup {
                    inductance: given("ind")?,
                    cross_section: given("csect")?,
                    diameter: given("dia")?,
                    length: given("length")?,
                    turns: model.value("nt")?,
                    permeability: model.value("mu")?,
                }
                .prepare();
                model.store("csect", geometry.cross_section)?;
                model.store("spec", geometry.specific)?;
                model.store("ind", geometry.model_inductance)?;
                Ok(())
            }
        }
    }

    /// `CAPtemp`/`INDtemp`.
    fn temperature(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        let temperature = TemperaturePoint::resolve(
            instance
                .given("temp")
                .then(|| instance.value("temp"))
                .transpose()?,
            instance
                .given("dtemp")
                .then(|| instance.value("dtemp"))
                .transpose()?,
            self.circuit_kelvin,
        );
        instance.store("temp", temperature.kelvin)?;
        instance.store("dtemp", temperature.offset)?;
        if !instance.given("scale") {
            instance.store("scale", 1.)?;
        }
        if !instance.given("m") {
            instance.store("m", 1.)?;
        }
        let base = match self.kind {
            ReactiveKind::Capacitor => {
                if !instance.given("w") {
                    instance.store("w", model.value("defw")?)?;
                }
                if instance.given("capacitance") {
                    instance.value("capacitance")?
                } else if model.given("cap") {
                    model.value("cap")?
                } else {
                    CapacitorGeometry {
                        cj: model.value("cj")?,
                        cjsw: model.value("cjsw")?,
                        narrow: model.value("narrow")?,
                        short: model.value("short")?,
                    }
                    .capacitance(instance.value("l")?, instance.value("w")?)
                }
            }
            ReactiveKind::Inductor => {
                if !instance.given("nt") {
                    instance.store("nt", 0.)?;
                }
                let geometry = CoilGeometry {
                    cross_section: model.value("csect")?,
                    specific: model.value("spec")?,
                    model_inductance: model.value("ind")?,
                };
                geometry.inductance(
                    instance
                        .given("inductance")
                        .then(|| instance.value("inductance"))
                        .transpose()?,
                    instance
                        .given("nt")
                        .then(|| instance.value("nt"))
                        .transpose()?,
                )
            }
        };
        let nominal = if self.storage_polynomial.is_some() {
            self.storage_nominal_kelvin.unwrap_or(self.nominal_kelvin)
        } else {
            model.value("tnom")?
        };
        let difference = temperature.difference(nominal);
        let pick = |keyword: &str| -> SpiceResult<Real> {
            if instance.given(keyword) {
                instance.value(keyword)
            } else {
                model.value(keyword)
            }
        };
        let coefficients = Coefficients {
            linear: pick("tc1")?,
            quadratic: pick("tc2")?,
        };
        let factor = match self.storage_polynomial {
            Some(polynomial) => polynomial.factor(difference)?,
            None => coefficients.reactive(difference),
        };
        instance.store("nominal_storage", base)?;
        let value = scaled(base, factor, instance.value("scale")?);
        match self.kind {
            ReactiveKind::Capacitor => instance.store("capac", value),
            ReactiveKind::Inductor => {
                let coupling = if self.nominal_coupling {
                    base * instance.value("scale")?
                } else {
                    value
                };
                let coupling = if self.storage_polynomial.is_some() {
                    coupling / instance.value("m")?
                } else {
                    coupling
                };
                instance.store("coupling_base", coupling)?;
                instance.store("induct", value)
            }
        }
    }

    /// DC: the device's own load (independent of every parameter). AC:
    /// `CAPacLoad` stamps `omega CAPcapac m`, `INDacLoad` `omega INDinduct /
    /// m` on the branch.
    fn dc_load(
        &self,
        _setup: RecordPair<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<DcSensitivityLoad> {
        // Primary C/L DC equations are independent of their storage
        // coefficient. Only the derived shunt contributes a nonzero delta;
        // the unchanged primary equation cancels before adjoint projection.
        Ok(self
            .derived_load(current)?
            .map_or(DcSensitivityLoad::Original, DcSensitivityLoad::replacement))
    }

    fn ac_load(
        &self,
        _setup: RecordPair<'_>,
        _reset: AcReset<'_>,
        current: RecordPair<'_>,
    ) -> SpiceResult<AcSensitivityLoad> {
        let i = current.instance;
        let m = i.value("m")?;
        let value = match self.kind {
            ReactiveKind::Capacitor => i.value("capac")?,
            ReactiveKind::Inductor => i.value("induct")?,
        };
        let effective = match self.kind {
            ReactiveKind::Capacitor => value * m,
            ReactiveKind::Inductor => value / m,
        };
        if !effective.is_finite() {
            return Err(SpiceError::Numerical {
                context: format!("sensitivity of {}", self.name),
                message: format!("nonfinite perturbed value {effective}"),
            });
        }
        Ok(AcSensitivityLoad::stamp(ReactiveStandIn {
            kind: self.kind,
            terminals: self.terminals,
            value,
            m,
            hard_branch: self.hard_branch,
            derived: self.derived_load(current)?,
        }))
    }
}

/// The AC stand-in of a perturbed capacitor or inductor.
#[derive(Debug)]
struct ReactiveStandIn {
    kind: ReactiveKind,
    terminals: [NodeId; 2],
    /// `CAPcapac` or `INDinduct`.
    value: Real,
    /// The instance multiplier.
    m: Real,
    hard_branch: bool,
    derived: Option<DerivedSensitivityStamp>,
}

impl AcSensitivityStamp for ReactiveStandIn {
    fn stamp_ac(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        match self.kind {
            ReactiveKind::Capacitor => {
                crate::devices::passive_bias::release_capacitor_branch(self.hard_branch, context)?;
                crate::devices::rlc::assemble_capacitor_ac(
                    self.terminals,
                    self.value,
                    self.m,
                    context,
                )
            }
            ReactiveKind::Inductor => crate::devices::rlc::assemble_inductor_ac(
                self.terminals,
                self.value,
                self.m,
                context,
            ),
        }?;
        if let Some(derived) = &self.derived {
            derived.spec.assemble(context, derived.values, true)?;
        }
        Ok(())
    }
}

/// A dependent shunt contribution of a single storage perturbation. The
/// ordinary shunt retains its own physical current identity, but the
/// sensitivity replay stamps it with the primary's perturbed coefficient.
#[derive(Debug)]
struct DerivedSensitivityStamp {
    name: String,
    terminals: [NodeId; 2],
    spec: Arc<StorageDampingSpec>,
    values: StorageValues,
}

impl Device for DerivedSensitivityStamp {
    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'r'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        self.spec.stamp(context, self.values)
    }
}
