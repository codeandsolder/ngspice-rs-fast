//! Bind the source-selected physical diode kernels without reimplementing
//! conduction, charge, geometry, or noise in the solver.
use std::sync::Arc;

use model_kernel_api::{Artifact, Kernel};
use model_kernel_diode::{
    artifact::{fowler_nordheim as fn_artifact, ltspice as semiconductor_artifact},
    compile_ltspice, fowler_nordheim as tunnelling, ltspice_semiconductor as junction,
};
use sha2::{Digest, Sha256};

use super::{
    Device, ModelContext, ResolvedModel,
    models::PreparationKey,
    prepared_model::{
        AmbientTemperature, InstanceTemperature, PreparedDevice, SourceBinding, SourceParameter,
    },
    schema::finite_literal,
};
use crate::{
    netlist::ast::{DeviceInstance, ParameterAssignment, ParameterKind},
    primitives::{NodeAppend, SpiceError, SpiceResult},
};

const KELVIN_OFFSET: f64 = 273.15;

const fn parameter(name: &'static str, slot: usize, offset: f64) -> SourceParameter {
    SourceParameter::numeric(name, slot, offset)
}

const FN_PARAMETERS: &[SourceParameter] = &[
    parameter("l", 0, 0.),
    parameter("w", 1, 0.),
    parameter("m", 2, 0.),
    parameter("n", 3, 0.),
];
const JUNCTION_PARAMETERS: &[SourceParameter] = &[
    parameter("area", 0, 0.),
    parameter("perim", 1, 0.),
    parameter("m", 2, 0.),
    parameter("n", 3, 0.),
];
const JUNCTION_ABSOLUTE_PARAMETERS: &[SourceParameter] = &[
    parameter("area", 0, 0.),
    parameter("perim", 1, 0.),
    parameter("m", 2, 0.),
    parameter("n", 3, 0.),
    parameter("temp", 5, KELVIN_OFFSET),
];

fn unsupported(field: &ParameterAssignment) -> SpiceError {
    SpiceError::Unsupported {
        feature: format!("LTspice diode parameter {}", field.name),
        location: Some(field.location.clone()),
    }
}

fn model_fingerprint(model: &ResolvedModel<'_>, family: &[u8]) -> SpiceResult<Sha256> {
    let mut hash = Sha256::new();
    hash.update(family);
    for field in &model.card().parameters {
        hash.update(Sha256::digest(field.name.as_bytes()));
        hash.update(finite_literal(field)?.to_bits().to_le_bytes());
    }
    Ok(hash)
}

fn fingerprint(hash: Sha256) -> [u8; 16] {
    let digest = hash.finalize();
    let mut result = [0; 16];
    result.copy_from_slice(&digest[..16]);
    result
}

fn fn_model(model: &ResolvedModel<'_>) -> SpiceResult<tunnelling::Model> {
    let mut result = tunnelling::Model::default();
    for field in &model.card().parameters {
        let value = finite_literal(field)?;
        match field.name.as_str() {
            "tox" => result.oxide_thickness = value,
            "l" => result.length = value,
            "w" => result.width = value,
            // Independently measured inert setters in this selected family.
            "level" | "ron" | "roff" | "vfwd" | "vrev" | "rrev" | "is" | "n" | "cjo" | "tt"
            | "rs" | "bv" | "ibv" | "area" | "vj" | "m" | "d" | "tnom" | "kf" | "af" | "perim"
            | "isw" | "ns" | "rsw" | "cjsw" | "vjsw" | "mjsw" | "fcs" | "vp" | "ilimit"
            | "revilimit" | "epsilon" | "revepsilon" | "vpk" | "ipk" | "iave" | "irms" | "diss" => {
            }
            name if model_kernel_diode::SOURCE_PARAMETERS.contains(&name) => {}
            _ => return Err(unsupported(field)),
        }
    }
    Ok(result)
}

fn fn_instance(instance: &DeviceInstance) -> SpiceResult<tunnelling::Instance> {
    let mut result = tunnelling::Instance::default();
    for field in &instance.parameters {
        if field.name == "off" && field.kind == ParameterKind::Flag {
            continue;
        }
        let value = finite_literal(field)?;
        match field.name.as_str() {
            "l" => result.length = Some(value),
            "w" => result.width = Some(value),
            "m" => result.multiplier = value,
            "n" => result.series = value,
            "area" | "temp" | "d" => {}
            _ => return Err(unsupported(field)),
        }
    }
    Ok(result)
}

fn bind<K: Kernel + 'static>(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    artifact: &Arc<Artifact<K>>,
    values: &[f64],
    source: SourceBinding,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>>
where
    K::Prepared: 'static,
{
    nodes.transaction(|nodes| {
        let terminals = nodes.intern_array::<2>(&instance.nodes)?;
        let device = PreparedDevice::bind_nodes(
            nodes,
            artifact,
            &instance.name,
            &terminals,
            values,
            InstanceTemperature::circuit(context.temperature),
            None,
        )?
        .with_source(source);
        Ok(Box::new(device) as Box<dyn Device>)
    })
}

pub(super) fn instantiate_fn(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let inputs = fn_instance(instance)?;
    let physical = model.prepare(PreparationKey::Inputs, || fn_model(model))?;
    let artifact = model.prepare(
        PreparationKey::PreparedTopology {
            series: false,
            absolute_temperature: false,
        },
        || {
            fn_artifact::artifact(
                *physical,
                fingerprint(model_fingerprint(model, b"ltspice-fn/v1")?),
            )
            .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
        },
    )?;
    let values = [
        inputs.length.unwrap_or(physical.length),
        inputs.width.unwrap_or(physical.width),
        inputs.multiplier,
        inputs.series,
    ];
    let source = SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'd',
        setup_type: super::setup::CDeviceType::Dio,
        parameters: FN_PARAMETERS.into(),
        gmin_slot: None,
        default_nominal_temperature: None,
        model_ambient: AmbientTemperature::Circuit,
        relative_temperature_slot: None,
        start: None,
        absolute_temperature_slot: None,
    };
    bind(instance, nodes, artifact.as_ref(), &values, source, context)
}

fn junction_model(
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<junction::SourceModel> {
    let mut fields = model
        .card()
        .parameters
        .iter()
        .map(|field| Ok((field.name.as_str(), finite_literal(field)?)))
        .collect::<SpiceResult<Vec<_>>>()?;
    fields.insert(0, ("tnom", context.nominal_temperature));
    compile_ltspice(fields)
        .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
}

fn junction_instance(
    instance: &DeviceInstance,
    context: &ModelContext,
) -> SpiceResult<(junction::Instance, bool)> {
    let mut result = junction::Instance {
        temperature: context.temperature + KELVIN_OFFSET,
        gmin: context.gmin,
        ..junction::Instance::default()
    };
    let mut absolute = false;
    for field in &instance.parameters {
        if field.name == "off" && field.kind == ParameterKind::Flag {
            continue;
        }
        let value = finite_literal(field)?;
        match field.name.as_str() {
            "area" => result.area = value,
            "perim" => result.perimeter = Some(value),
            "pj" => {}
            "m" => result.multiplier = value,
            "n" => result.series = value,
            "temp" => {
                result.temperature = value + KELVIN_OFFSET;
                absolute = true;
            }
            _ => return Err(unsupported(field)),
        }
    }
    Ok((result, absolute))
}

fn topology(branch: Option<&junction::PreparedBranch>) -> u8 {
    match branch {
        None => 0,
        Some(branch) if branch.resistance() == 0. => 1,
        Some(_) => 2,
    }
}

pub(super) fn instantiate_semiconductor(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let (input, absolute) = junction_instance(instance, context)?;
    let nominal = context.nominal_temperature.to_bits();
    let physical = model.prepare(PreparationKey::Nominal(nominal), || {
        junction_model(model, context)
    })?;
    // Check occurrence-specific domains before caching the immutable shape.
    let prepared = physical
        .bind(input)
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    let bulk = topology(prepared.bulk.as_ref());
    let sidewall = topology(prepared.sidewall.as_ref());
    let recovery = prepared.recovery.is_some();
    let artifact = model.prepare(
        PreparationKey::LtspiceJunctionTopology {
            nominal,
            bulk,
            sidewall,
            absolute_temperature: absolute,
            recovery,
        },
        || {
            let mut hash = model_fingerprint(model, b"ltspice-junction/v2")?;
            hash.update(nominal.to_le_bytes());
            hash.update([bulk, sidewall, u8::from(absolute), u8::from(recovery)]);
            semiconductor_artifact::artifact(&physical, input, absolute, fingerprint(hash))
                .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))
        },
    )?;
    let mut values = vec![
        input.area,
        input.perimeter.unwrap_or(0.),
        input.multiplier,
        input.series,
        input.gmin,
    ];
    if absolute {
        values.push(input.temperature);
    }
    let source = SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'd',
        setup_type: super::setup::CDeviceType::Dio,
        parameters: if absolute {
            JUNCTION_ABSOLUTE_PARAMETERS
        } else {
            JUNCTION_PARAMETERS
        }
        .into(),
        gmin_slot: Some(4),
        default_nominal_temperature: (!model
            .card()
            .parameters
            .iter()
            .any(|field| field.name == "tnom"))
        .then_some(context.nominal_temperature),
        model_ambient: AmbientTemperature::Circuit,
        relative_temperature_slot: None,
        start: None,
        absolute_temperature_slot: absolute.then_some(5),
    };
    bind(instance, nodes, artifact.as_ref(), &values, source, context)
}
