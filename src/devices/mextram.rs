//! Explicit `PSpice` level-2 bipolar binding. The producer owns all equations,
//! model defaults, aliases, topology and occurrence scaling.

use model_kernel_mextram::{OperatingTemperature, Polarity, artifact};
use model_normalize_ngspice::mextram_card::MextramModel;
use sha2::{Digest, Sha256};

use super::{
    Device, ModelContext, ModelFamily, ResolvedModel,
    models::PreparationKey,
    prepared_model::{AmbientTemperature, InstanceTemperature, PreparedDevice, SourceBinding},
    schema::finite_literal,
};
use crate::{
    netlist::ast::DeviceInstance,
    primitives::{NodeAppend, NodeId, SpiceError, SpiceResult},
};

struct Compiled {
    model: MextramModel,
    identity: [u8; 32],
    circuit_gmin: bool,
}

fn hash_fields(hash: &mut Sha256, fields: &[(&str, f64)]) {
    for &(name, value) in fields {
        hash.update(Sha256::digest(name.to_ascii_lowercase().as_bytes()));
        hash.update(value.to_bits().to_le_bytes());
    }
}

fn compile(model: &ResolvedModel<'_>) -> SpiceResult<Compiled> {
    let polarity = match model.family() {
        ModelFamily::MextramNpn => Polarity::Npn,
        ModelFamily::MextramPnp => Polarity::Pnp,
        _ => return Err(SpiceError::circuit("invalid MEXTRAM family")),
    };
    let card = model.card();
    let fields = card
        .parameters
        .iter()
        .map(|field| Ok((field.name.as_str(), finite_literal(field)?)))
        .collect::<SpiceResult<Vec<_>>>()?;
    // The circuit gmin is bound at occurrence preparation, unless explicitly
    // set by the source model. Do not cache a mutable analysis context.
    let compiled = MextramModel::compile(polarity, fields.iter().copied(), 0.)
        .map_err(|error| SpiceError::parse(card.location.clone(), error.to_string()))?;
    let mut hash = Sha256::new();
    hash.update(b"mextram50412p1/pspice/full-device/v1");
    hash.update(card.base.as_bytes());
    hash_fields(&mut hash, &fields);
    Ok(Compiled {
        model: compiled,
        identity: hash.finalize().into(),
        circuit_gmin: !fields
            .iter()
            .any(|(name, _)| name.eq_ignore_ascii_case("gmin")),
    })
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    if !(3..=4).contains(&instance.nodes.len()) {
        return Err(SpiceError::parse(
            instance.location.clone(),
            "MEXTRAM requires three or four electrical terminals",
        ));
    }
    let compiled = model.prepare(PreparationKey::Inputs, || compile(model))?;
    let fields = instance
        .parameters
        .iter()
        .map(|field| Ok((field.name.as_str(), finite_literal(field)?)))
        .collect::<SpiceResult<Vec<_>>>()?;
    let mut bound = compiled
        .model
        .bind(fields.iter().copied())
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    if compiled.circuit_gmin {
        bound.occurrence.gmin = context.gmin;
    }
    let (kind, bits, model_ambient) = match bound.occurrence.temperature {
        OperatingTemperature::Ambient => (0, 0, AmbientTemperature::Circuit),
        OperatingTemperature::AbsoluteKelvin(value) => (
            1,
            value.to_bits(),
            AmbientTemperature::AbsoluteKelvin(value),
        ),
        OperatingTemperature::RelativeKelvin(delta) => {
            (2, delta.to_bits(), AmbientTemperature::DeltaKelvin(delta))
        }
    };
    // Multiplicity and GMIN are explicit candidate slots, not structural
    // inputs. All occurrences of a declaration with the same temperature
    // law can share a single immutable artifact and use the generic tiles.
    let artifact = model.prepare(PreparationKey::MextramTemperature { kind, bits }, || {
        let mut hash = Sha256::new();
        hash.update(compiled.identity);
        hash.update([kind]);
        hash.update(bits.to_le_bytes());
        let digest = hash.finalize();
        let mut fingerprint = [0; 16];
        fingerprint.copy_from_slice(&digest[..16]);
        let mut recipe = bound.occurrence;
        recipe.multiplicity = 1.;
        recipe.gmin = 0.;
        artifact(&bound.model, recipe, fingerprint)
            .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
    })?;
    let source = SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'q',
        setup_type: super::setup::CDeviceType::Bjt,
        parameters: std::borrow::Cow::Borrowed(&[]),
        gmin_slot: compiled.circuit_gmin.then_some(1),
        default_nominal_temperature: None,
        model_ambient,
        relative_temperature_slot: None,
        absolute_temperature_slot: None,
        start: None,
    };
    nodes.transaction(|nodes| {
        let mut terminals = [NodeId::GROUND; 4];
        for (row, name) in terminals.iter_mut().zip(&instance.nodes) {
            *row = nodes.intern(name)?;
        }
        let device = PreparedDevice::bind_nodes(
            nodes,
            &artifact,
            &instance.name,
            &terminals,
            &[bound.occurrence.multiplicity, bound.occurrence.gmin],
            InstanceTemperature::circuit(context.temperature),
            None,
        )?
        .with_source(source);
        Ok(Box::new(device) as Box<dyn Device>)
    })
}
