//! Native BSIM3 v3.0 source binding to the distinct conservative producer.
//! Model setters, occurrence coordinates and contextual values cross the
//! producer boundary once; the prepared-device engine owns all DAE state.

use model_compact_intrinsic::{
    ModelVariant, MosPolarity, ParameterScope, bsim3v0::Bsim3V0ModelSetup,
};
use model_kernel_api::Descriptor;
use model_kernel_bsim::bsim3v0::{Bsim3V0Metadata, artifact};
use sha2::{Digest, Sha256};

use super::{
    Inputs, ModelParameters, PhysicalInputs, device::hash_inputs, producer::parameter_value,
};
use crate::devices::{
    Device, ModelContext, ModelFamily, ResolvedModel,
    models::PreparationKey,
    prepared_model::{
        AmbientTemperature, InstanceTemperature, PreparedDevice, SourceBinding, SourceParameter,
        SourceStart,
    },
    setup::CDeviceType,
};
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, Real, SpiceError, SpiceResult};

fn prepare_model(
    model: &ResolvedModel<'_>,
    params: &ModelParameters,
    context: &ModelContext,
) -> SpiceResult<Bsim3V0ModelSetup> {
    let PhysicalInputs::V0(raw) = &params.producer_model else {
        return Err(SpiceError::parse(
            model.card().location.clone(),
            "foreign BSIM3 v3.0 input schema",
        ));
    };
    Bsim3V0ModelSetup::prepare(
        raw.iter().cloned(),
        if model.family() == ModelFamily::Nmos {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        },
        context.nominal_temperature + 273.15,
    )
    .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
}

fn occurrence_fingerprint(
    params: &ModelParameters,
    inputs: &Inputs,
    context: &ModelContext,
) -> [u8; 16] {
    let mut hash = Sha256::new();
    hash.update(b"bsim3/native/v0");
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
    fingerprint
}

fn source_binding(
    model: &ResolvedModel<'_>,
    params: &ModelParameters,
    inputs: &Inputs,
    context: &ModelContext,
    descriptor: &Descriptor,
    metadata: Bsim3V0Metadata,
) -> SourceBinding {
    let parameters = ModelVariant::Bsim3V0
        .parameters(ParameterScope::Instance)
        .iter()
        .filter_map(|spec| {
            // Length/width can change model bin selection; sheet-square
            // edits can change the descriptor's hidden rows.
            let route = (!matches!(spec.name, "l" | "w" | "nrd" | "nrs"))
                .then(|| crate::devices::sweep::GeometryScale::mos(spec.name));
            let slot = descriptor
                .parameters
                .iter()
                .position(|parameter| parameter.name == spec.name)?;
            Some(SourceParameter {
                name: spec.name,
                slot,
                offset: 0.,
                route,
            })
        })
        .collect::<Vec<_>>();
    SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'm',
        setup_type: CDeviceType::Bsim,
        parameters: parameters.into(),
        gmin_slot: descriptor
            .parameters
            .iter()
            .position(|parameter| parameter.name == "gmin"),
        default_nominal_temperature: params
            .inputs
            .get("tnom")
            .is_none()
            .then_some(context.nominal_temperature),
        model_ambient: AmbientTemperature::Circuit,
        relative_temperature_slot: None,
        absolute_temperature_slot: None,
        start: Some(SourceStart {
            external: [0, 1, 2, 3],
            intrinsic: metadata.intrinsic_rows,
            voltages: inputs.initial_conditions(),
            // b3v0ld.c MODEINITJCT uses normalized Vds=0.1 and
            // Vgs=Vth0+0.1, then maps them into physical coordinates.
            junction_default: Some([
                0.1 * Real::from(metadata.polarity),
                (metadata.vth0 + 0.1) * Real::from(metadata.polarity),
                0.,
            ]),
            equilibrium_coordinate: metadata.deficit_row,
            off: metadata.off,
        }),
    }
}

pub(in crate::devices) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let params = super::model_parameters(model)?;
    let physical = model.prepare(
        PreparationKey::Nominal(context.nominal_temperature.to_bits()),
        || prepare_model(model, &params, context),
    )?;
    let inputs = params.instance_parameters(instance, context.geometry_scale)?;
    let template: Vec<_> = inputs
        .applied()
        .iter()
        .map(|field| (field.parameter.name, parameter_value(&field.value)))
        .collect();
    let fingerprint = occurrence_fingerprint(&params, &inputs, context);
    let (artifact, prepared) = artifact(
        &physical,
        &template,
        context.temperature + 273.15,
        context.gmin,
        fingerprint,
    )
    .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    let metadata = artifact
        .metadata(&prepared)
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    let descriptor = artifact.descriptor();
    let values: Vec<_> = descriptor
        .parameters
        .iter()
        .map(|parameter| parameter.default)
        .collect();
    let source = source_binding(model, &params, &inputs, context, descriptor, metadata);
    nodes.transaction(|nodes| {
        let terminals = nodes.intern_array::<4>(&instance.nodes)?;
        let device = PreparedDevice::bind_nodes(
            nodes,
            &artifact,
            &instance.name,
            &terminals,
            &values,
            InstanceTemperature::circuit(context.temperature),
            Some(prepared),
        )?
        .with_source(source);
        Ok(Box::new(device) as Box<dyn Device>)
    })
}
