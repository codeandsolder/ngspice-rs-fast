//! Bind source-selected EKV 2.6 through the shared physical artifact.
//! Model equations, geometry, parasitics and temperature stay in the producer.

use model_kernel_ekv::{
    Polarity,
    pspice::{CircuitDefaults, OperatingTemperature, PspiceModel},
};
use sha2::{Digest, Sha256};

use super::{
    Device, ModelContext, ModelFamily, ResolvedModel,
    models::PreparationKey,
    prepared_model::{
        AmbientTemperature, InstanceTemperature, PreparedDevice, SourceBinding, SourceParameter,
    },
    schema::finite_literal,
    sweep::GeometryScale,
};
use crate::{
    netlist::ast::DeviceInstance,
    primitives::{NodeAppend, SpiceError, SpiceResult},
};

const KELVIN_OFFSET: f64 = 273.15;

const PARAMETERS: &[SourceParameter] = &[
    SourceParameter {
        name: "l",
        slot: 0,
        offset: 0.,
    },
    SourceParameter {
        name: "w",
        slot: 1,
        offset: 0.,
    },
    SourceParameter {
        name: "m",
        slot: 2,
        offset: 0.,
    },
    SourceParameter {
        name: "np",
        slot: 2,
        offset: 0.,
    },
    SourceParameter {
        name: "n",
        slot: 3,
        offset: 0.,
    },
    SourceParameter {
        name: "ns",
        slot: 3,
        offset: 0.,
    },
];

struct Compiled {
    model: PspiceModel,
    identity: [u8; 32],
}

fn hash_fields(hash: &mut Sha256, fields: &[(&str, f64)]) {
    for &(name, value) in fields {
        hash.update(Sha256::digest(name.to_ascii_lowercase().as_bytes()));
        hash.update(value.to_bits().to_le_bytes());
    }
}

fn compile(model: &ResolvedModel<'_>, context: &ModelContext) -> SpiceResult<Compiled> {
    let polarity = match model.family() {
        ModelFamily::EkvNmos => Polarity::N,
        ModelFamily::EkvPmos => Polarity::P,
        _ => return Err(SpiceError::circuit("invalid EKV model family")),
    };
    let card = model.card();
    let fields = card
        .parameters
        .iter()
        .map(|field| Ok((field.name.as_str(), finite_literal(field)?)))
        .collect::<SpiceResult<Vec<_>>>()?;
    let nominal_temperature = context.nominal_temperature + KELVIN_OFFSET;
    let defaults = CircuitDefaults {
        nominal_temperature,
        ..CircuitDefaults::default()
    };
    let compiled = PspiceModel::compile(polarity, fields.iter().copied(), defaults)
        .map_err(|error| SpiceError::parse(card.location.clone(), error.to_string()))?;
    let mut hash = Sha256::new();
    hash.update(b"ekv26/pspice/full-device/v1");
    hash.update(card.base.as_bytes());
    hash.update(nominal_temperature.to_bits().to_le_bytes());
    hash_fields(&mut hash, &fields);
    Ok(Compiled {
        model: compiled,
        identity: hash.finalize().into(),
    })
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    if instance.nodes.len() != 4 {
        return Err(SpiceError::parse(
            instance.location.clone(),
            "EKV requires four terminals",
        ));
    }
    let compiled = model.prepare(
        PreparationKey::Nominal(context.nominal_temperature.to_bits()),
        || compile(model, context),
    )?;
    let fields = instance
        .parameters
        .iter()
        .map(|field| {
            let value = GeometryScale::mos(&field.name)
                .resolve(finite_literal(field)?, context.geometry_scale)?;
            Ok((field.name.as_str(), value))
        })
        .collect::<SpiceResult<Vec<_>>>()?;
    let error = |err: model_kernel_api::Error| {
        SpiceError::parse(instance.location.clone(), err.to_string())
    };
    let bound = compiled.model.bind(fields.iter().copied()).map_err(error)?;
    // The full artifact owns occurrence-specific geometry-derived data. Its
    // identity includes every input used to construct that data, not merely
    // the hidden-node topology or the model name.
    let mut hash = Sha256::new();
    hash.update(compiled.identity);
    hash_fields(&mut hash, &fields);
    let digest = hash.finalize();
    let mut fingerprint = [0; 16];
    fingerprint.copy_from_slice(&digest[..16]);
    let artifact = bound.artifact(fingerprint).map_err(error)?;
    let model_ambient = match bound.device.temperature {
        OperatingTemperature::Ambient => AmbientTemperature::Circuit,
        OperatingTemperature::Absolute(value) => AmbientTemperature::AbsoluteKelvin(value),
        OperatingTemperature::Offset(delta) => AmbientTemperature::DeltaKelvin(delta),
    };
    // Temperature is resolved by the producer. This records the equivalent
    // observation policy only; never apply it a second time at preparation.
    let source = SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'm',
        parameters: PARAMETERS,
        gmin_slot: None,
        default_nominal_temperature: (!model.card().parameters.iter().any(|field| {
            field.name.eq_ignore_ascii_case("tnom") || field.name.eq_ignore_ascii_case("t_measured")
        }))
        .then_some(context.nominal_temperature),
        model_ambient,
        relative_temperature_slot: None,
        absolute_temperature_slot: None,
        start: None,
    };
    nodes.transaction(|nodes| {
        let terminals = nodes.intern_array::<4>(&instance.nodes)?;
        let device = PreparedDevice::bind_nodes(
            nodes,
            &artifact,
            &instance.name,
            &terminals,
            &bound.slots(),
            InstanceTemperature::circuit(context.temperature),
        )?
        .with_source(source);
        Ok(Box::new(device) as Box<dyn Device>)
    })
}
