//! Native BSIM3 v3.0, v3.2.x and v3.3 device backend and validated parameter interface.
//!
//! Generated `IFparm` facts describe model and instance setters. The input
//! projection retains ordered setters and provenance; defaults, temperature
//! and setup implement model checks and effective geometry before device
//! loading. DC, charge, small-signal and noise equations use the prepared
//! instance, with explicit errors for unsupported combinations.

use crate::devices::ifparam::{Device, ParameterTable, version_text};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity,
    bsim3v33::{InstanceSetup, ModelDefaults, SelectedVersion},
};
use std::sync::Arc;

use crate::devices::bsim_model_inputs::{self, OrderedModelInputs};
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::schema::temperature_kelvin;
use crate::netlist::ast::{DeviceInstance, ModelCard, ParameterAssignment};
use crate::primitives::{Real, SourceLoc, SpiceError, SpiceResult};

pub use crate::devices::ifparam::{
    Access, AppliedParameter, Diagnostic, InputType, Inputs, Parameter, Value,
};

/// The BSIM3v3.3 interface descriptor the shared input plumbing uses.
pub(in crate::devices) static DEVICE: Device = Device {
    reference: "bsim3/b3.c",
    model: ParameterTable::new(parameters::MODEL),
    instance: ParameterTable::new(parameters::INSTANCE),
    uninteresting: parameters::UNINTERESTING,
    ic_names: ["icvds", "icvgs", "icvbs"],
    model_real: bsim3_model_real,
};

/// Native v3.0 source table; VERSION is a directory selector, not a setter.
pub(in crate::devices) static DEVICE_V0: Device = Device {
    reference: "bsim3v0/b3v0.c",
    model: ParameterTable::new(parameters_v0::MODEL),
    instance: ParameterTable::new(parameters_v0::INSTANCE),
    uninteresting: parameters_v0::UNINTERESTING,
    ic_names: ["icvds", "icvgs", "icvbs"],
    model_real: bsim3_v0_model_real,
};

/// Native v3.2 source table; IDs and access differ from v3.3.
pub(in crate::devices) static DEVICE_V32: Device = Device {
    reference: "bsim3v32/b3v32.c",
    model: ParameterTable::new(parameters_v32::MODEL),
    instance: ParameterTable::new(parameters_v32::INSTANCE),
    uninteresting: parameters_v32::UNINTERESTING,
    ic_names: ["icvds", "icvgs", "icvbs"],
    model_real: bsim3_model_real,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NativeFamily {
    V0,
    V32,
    V33(SelectedVersion),
}

impl NativeFamily {
    const fn variant(self) -> ModelVariant {
        match self {
            Self::V0 => ModelVariant::Bsim3V0,
            Self::V32 => ModelVariant::Bsim3V32,
            Self::V33(_) => ModelVariant::Bsim3V33,
        }
    }

    const fn device(self) -> &'static Device {
        match self {
            Self::V0 => &DEVICE_V0,
            Self::V32 => &DEVICE_V32,
            Self::V33(_) => &DEVICE,
        }
    }

    fn from_card(card: &ModelCard) -> SpiceResult<Self> {
        let version = select_version(card)?;
        match ModelVariant::from_level_version(8, Some(version)) {
            Ok(ModelVariant::Bsim3V0) => Ok(Self::V0),
            Ok(ModelVariant::Bsim3V32) => Ok(Self::V32),
            _ => SelectedVersion::select(Some(version))
                .map(Self::V33)
                .map_err(|error| producer::physical_error(&error, &card.location)),
        }
    }
}

/// C's `IF_UNINTERESTING` rows, as `TABLE:keyword` pairs.
#[must_use = "the returned table identifies reference interface rows excluded from ordinary parameter reporting"]
pub const fn uninteresting() -> &'static [&'static str] {
    DEVICE.uninteresting
}

/// `b3mpar.c`: TNOM adds `CONSTCtoK`; NPEAK/NGATE and their L/W/P
/// coefficients use distinct thresholds before a cm^-3 conversion.
fn bsim3_model_real(p: &Parameter, value: Real, location: &SourceLoc) -> SpiceResult<Real> {
    let threshold = match p.canonical {
        "nch" | "lnch" | "wnch" | "pnch" => 1e20,
        "ngate" => 1.000_001e24,
        "lngate" | "wngate" | "pngate" => 1e23,
        _ => Real::INFINITY,
    };
    if p.canonical == "tnom" {
        temperature_kelvin(value, location)
    } else {
        Ok(if value > threshold {
            value * 1e-6
        } else {
            value
        })
    }
}

// v3.0 has a different NGATE threshold from v3.3. Physical preparation
// receives the original input, not these converted interface values.
fn bsim3_v0_model_real(p: &Parameter, value: Real, location: &SourceLoc) -> SpiceResult<Real> {
    if p.canonical == "ngate" {
        Ok(if value > 1e23 { value * 1e-6 } else { value })
    } else {
        bsim3_model_real(p, value, location)
    }
}

/// Exact native v3.0 input and ask schema.
pub mod parameters_v0;
/// Native v3.0 prepared-device adapter.
pub(crate) mod v0;

/// Candidate-scoped binding of externally prepared physical occurrences.
pub(crate) mod binding;
/// Native solver state and loading policy.
pub mod device;
mod fingerprint;
/// Generated `IFparm` order, identifiers and setter/given-field mappings.
pub mod parameters;
/// Exact native v3.2 input and ask schema.
pub mod parameters_v32;
/// Source binding for the accepted native physical artifact.
pub mod producer;

/// Select the BSIM3 version.
///
/// Selection uses the first `VERSION` token.
///
/// Directory selection follows `inpdomod.c`/`INPfindVer`. The eventual
/// string setter uses last-set precedence.
///
/// The 3.0, 3.2 and 3.3 families have distinct prepared physical laws.
///
/// # Errors
/// Unsupported versions, or nonliteral version input.
pub fn select_version(card: &ModelCard) -> SpiceResult<&str> {
    let version = card
        .parameters
        .iter()
        .find(|p| p.name.eq_ignore_ascii_case("version"));
    let Some(p) = version else {
        return Ok("3.3.0");
    };
    let text = version_text(p)?;
    if matches!(
        ModelVariant::from_level_version(8, Some(text)),
        Ok(ModelVariant::Bsim3V0 | ModelVariant::Bsim3V32 | ModelVariant::Bsim3V33)
    ) {
        return Ok(text);
    }
    let reference = if text.starts_with("3.1") {
        "src/spicelib/devices/bsim3v1/"
    } else {
        "src/spicelib/parser/inpdomod.c, inpfindv.c (no supported BSIM3 VERSION)"
    };
    Err(SpiceError::not_yet_ported(
        format!("{}: model '{}' BSIM3 version {text}", p.location, card.name),
        reference,
    ))
}

pub(in crate::devices) fn is_v0(card: &ModelCard) -> SpiceResult<bool> {
    Ok(NativeFamily::from_card(card)? == NativeFamily::V0)
}

/// Validated explicit model inputs, distinct from a setup/defaulted model.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelParameters {
    /// Applied model setters; unset/defaulted values are deliberately absent.
    pub inputs: Inputs,
    /// Last effective polarity flag, initially the model family (+1 NMOS/-1 PMOS).
    pub polarity: i8,
    instance_defaults: Arc<[ParameterAssignment]>,
    producer_model: PhysicalInputs,
    selected: NativeFamily,
    location: SourceLoc,
}

#[derive(Debug, Clone, PartialEq)]
enum PhysicalInputs {
    V0(Arc<[(&'static str, model_compact_intrinsic::ParameterValue)]>),
    Later(Arc<BoundParameters>),
}

impl ModelParameters {
    /// Prepare a model-local context for compiling native physical occurrences.
    /// # Errors
    /// Invalid model or temperature context.
    pub fn physical_model(
        &self,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<producer::PhysicalModel> {
        producer::PhysicalModel::new(self, context)
    }

    /// Apply the model-only defaults from `b3set.c`, preserving given bits.
    /// This does not allocate instances or perform effective-size/temperature
    /// processing; only model-local TOX/TOXM/IJTH checks are included.
    ///
    /// # Errors
    /// Invalid context, nonpositive oxide thickness, negative IJTH, or a
    /// nonfinite dependent default. Geometry-dependent checks remain pending.
    pub fn model_defaults(
        &self,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<ModelDefaults> {
        context.validate(&self.location)?;
        let polarity = if self.polarity > 0 {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let nominal = context.nominal_temperature + 273.15;
        match (&self.producer_model, self.selected) {
            (PhysicalInputs::Later(bound), NativeFamily::V32) => {
                ModelDefaults::prepare_v32(bound, polarity, nominal)
            }
            (PhysicalInputs::Later(bound), NativeFamily::V33(version)) => {
                ModelDefaults::prepare(bound, polarity, nominal, version)
            }
            _ => {
                return Err(SpiceError::parse(
                    self.location.clone(),
                    "BSIM3 v3.0 uses its distinct physical setup",
                ));
            }
        }
        .map_err(|error| producer::physical_error(&error, &self.location))
    }

    /// Full setup for one instance: `b3set.c` model defaults, `b3temp.c`
    /// model temperature pass, instance defaults/geometry and `b3check.c`
    /// diagnostics. No nodes, states or load terms are created.
    ///
    /// # Errors
    /// Invalid scale/instance shape, ACM geometry, fatal `b3check.c`
    /// diagnostics or nonfinite derived parameters.
    pub fn setup_instance(
        &self,
        instance: &DeviceInstance,
        scale: Real,
        context: &crate::devices::ModelContext,
    ) -> SpiceResult<InstanceSetup> {
        let mut context = *context;
        context.geometry_scale = scale;
        self.physical_model(&context)?.setup_occurrence(instance)
    }

    /// Apply reversed model-level instance defaults, then instance setters
    /// (`inpgmod.c`/`inpdpar.c`). C discards model-level M, not instance M.
    /// `scale` is the caller's explicit geometry scale; deck options which the
    /// port does not support remain refused before factory dispatch.
    ///
    /// # Errors
    /// Unknown/ask-only setters, invalid shapes, nonfinite input, integer or
    /// scaled-geometry overflow. Physical setup checks are not performed here.
    pub fn instance_parameters(
        &self,
        instance: &DeviceInstance,
        scale: Real,
    ) -> SpiceResult<Inputs> {
        if instance.designator != 'm'
            || instance.nodes.len() != 4
            || !scale.is_finite()
            || scale <= 0.
        {
            return Err(SpiceError::parse(
                instance.location.clone(),
                "BSIM3 needs four-terminal M input and a finite positive scale",
            ));
        }
        bsim_model_inputs::instance_inputs(
            self.selected.device(),
            &self.instance_defaults,
            instance,
            scale,
        )
    }
}

/// Validate explicit BSIM3 model setters, including their instance-default
/// fallback, in C order. This does **not** apply `b3set.c` defaults or claim
/// that `b3check.c`'s effective-geometry diagnostics have run.
///
/// # Errors
/// Wrong family/level/version, unknown/read-only setters or invalid typed input.
pub fn model_parameters(model: &ResolvedModel<'_>) -> SpiceResult<ModelParameters> {
    model
        .prepare(PreparationKey::Inputs, || parse_model_parameters(model))
        .map(|parameters| (*parameters).clone())
}

fn parse_model_parameters(model: &ResolvedModel<'_>) -> SpiceResult<ModelParameters> {
    if model.levels().backend != crate::devices::ModelBackend::Bsim3
        || !matches!(
            model.family(),
            crate::devices::ModelFamily::Nmos | crate::devices::ModelFamily::Pmos
        )
    {
        return Err(SpiceError::parse(
            model.card().location.clone(),
            "BSIM3 input schema requires NMOS/PMOS level 8 or 49",
        ));
    }
    let selected = NativeFamily::from_card(model.card())?;
    let OrderedModelInputs {
        inputs,
        polarity,
        instance_defaults,
    } = bsim_model_inputs::dispatch(selected.device(), model)?;
    let raw = producer::ordered_model_inputs(model, &inputs, selected)?;
    let producer_model = if selected == NativeFamily::V0 {
        PhysicalInputs::V0(raw.into())
    } else {
        PhysicalInputs::Later(Arc::new(
            BoundParameters::bind(
                selected.variant(),
                model_compact_intrinsic::ParameterScope::Model,
                raw,
            )
            .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))?,
        ))
    };
    Ok(ModelParameters {
        producer_model,
        selected,
        inputs,
        polarity,
        instance_defaults,
        location: model.card().location.clone(),
    })
}

/// Schema-only dispatch target. Never creates a dummy Device or a partial
/// circuit: the missing setup/load is an explicit factory error.
pub(crate) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut crate::primitives::NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &crate::devices::ModelContext,
    physical: &mut producer::PhysicalModel,
) -> SpiceResult<Box<dyn crate::devices::Device>> {
    device::Bsim3::instantiate(instance, nodes, model, context, physical)
}

#[cfg(test)]
mod tests {
    use super::{DEVICE, bsim3_model_real};
    use crate::primitives::SourceLoc;
    use std::path::PathBuf;

    #[test]
    fn doping_setters_use_strict_binary64_thresholds_not_textual_approximations() {
        let location = SourceLoc::new(PathBuf::from("threshold.cir"), 1, 1);
        for (name, threshold) in [
            ("nch", 1e20_f64),
            ("lnch", 1e20),
            ("wnch", 1e20),
            ("pnch", 1e20),
            ("ngate", 1.000_001e24),
            ("lngate", 1e23),
            ("wngate", 1e23),
            ("pngate", 1e23),
        ] {
            let parameter = DEVICE.model.get(name).unwrap();
            let below = f64::from_bits(threshold.to_bits() - 1);
            let above = f64::from_bits(threshold.to_bits() + 1);
            assert_eq!(
                bsim3_model_real(parameter, below, &location).unwrap(),
                below,
                "{name}"
            );
            assert_eq!(
                bsim3_model_real(parameter, threshold, &location).unwrap(),
                threshold,
                "{name}"
            );
            assert_eq!(
                bsim3_model_real(parameter, above, &location).unwrap(),
                above * 1e-6,
                "{name}"
            );
        }
    }
}
