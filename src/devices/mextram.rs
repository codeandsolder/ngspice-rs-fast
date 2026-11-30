//! Bind the explicit MEXTRAM physical artifact without duplicating its laws.

use model_kernel_mextram::{OperatingTemperature, Polarity, artifact};
use model_normalize_ngspice::mextram_card::MextramModel;
use sha2::{Digest, Sha256};

use super::{
    Device, ModelContext, ModelFamily, ResolvedModel,
    models::PreparationKey,
    prepared_model::{
        AmbientTemperature, InstanceTemperature, PreparedDevice, SourceBinding, hash_source_fields,
    },
    schema::finite_literal,
};
use crate::{
    netlist::ast::{DeviceInstance, ParameterAssignment},
    primitives::{NodeAppend, NodeId, SpiceError, SpiceResult},
};

struct Compiled {
    model: MextramModel,
    identity: [u8; 32],
    contextual_gmin: bool,
}

fn fields(parameters: &[ParameterAssignment]) -> SpiceResult<Vec<(&str, f64)>> {
    parameters
        .iter()
        .map(|field| Ok((field.name.as_str(), finite_literal(field)?)))
        .collect()
}

fn compile(model: &ResolvedModel<'_>, context: &ModelContext) -> SpiceResult<Compiled> {
    let polarity = match model.family() {
        ModelFamily::MextramNpn => Polarity::Npn,
        ModelFamily::MextramPnp => Polarity::Pnp,
        _ => return Err(SpiceError::circuit("invalid MEXTRAM model family")),
    };
    let card = model.card();
    let fields = fields(&card.parameters)?;
    let compiled = MextramModel::compile(polarity, fields.iter().copied(), context.gmin)
        .map_err(|error| SpiceError::parse(card.location.clone(), error.to_string()))?;
    let mut hash = Sha256::new();
    hash.update(b"mextram50412p1/source/v1");
    hash.update(card.base.as_bytes());
    hash_source_fields(&mut hash, &fields);
    let contextual_gmin = !fields
        .iter()
        .any(|(name, _)| name.eq_ignore_ascii_case("gmin"));
    if contextual_gmin {
        hash.update(context.gmin.to_bits().to_le_bytes());
    }
    Ok(Compiled {
        model: compiled,
        identity: hash.finalize().into(),
        contextual_gmin,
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
    let compiled = model.prepare(PreparationKey::Gmin(context.gmin.to_bits()), || {
        compile(model, context)
    })?;
    let fields = fields(&instance.parameters)?;
    let bound = compiled
        .model
        .bind(fields.iter().copied())
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    let mut hash = Sha256::new();
    hash.update(compiled.identity);
    hash_source_fields(&mut hash, &fields);
    let mut fingerprint = [0; 16];
    fingerprint.copy_from_slice(&hash.finalize()[..16]);
    let occurrence = bound.occurrence;
    let artifact = artifact(&bound.model, occurrence, fingerprint)
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
    // The producer has already resolved the complete temperature policy. The
    // engine passes raw circuit ambient and records the equivalent ask only.
    let model_ambient = match occurrence.temperature {
        OperatingTemperature::Ambient => AmbientTemperature::Circuit,
        OperatingTemperature::AbsoluteKelvin(value) => AmbientTemperature::AbsoluteKelvin(value),
        OperatingTemperature::RelativeKelvin(delta) => AmbientTemperature::DeltaKelvin(delta),
    };
    let source = SourceBinding {
        model_name: model.card().name.clone(),
        designator: 'q',
        // AREA and M are independent source factors of a combined physical
        // slot. Do not misrepresent either as the total multiplicity.
        parameters: &[],
        gmin_slot: compiled.contextual_gmin.then_some(1),
        default_nominal_temperature: None,
        model_ambient,
        relative_temperature_slot: None,
        absolute_temperature_slot: None,
        start: None,
    };
    nodes.transaction(|nodes| {
        let mut terminals = [NodeId::GROUND; 4];
        for (terminal, name) in terminals.iter_mut().zip(&instance.nodes) {
            *terminal = nodes.intern(name)?;
        }
        let device = PreparedDevice::bind_nodes(
            nodes,
            &artifact,
            &instance.name,
            &terminals,
            &[occurrence.multiplicity, occurrence.gmin],
            InstanceTemperature::circuit(context.temperature),
        )?
        .with_source(source);
        Ok(Box::new(device) as Box<dyn Device>)
    })
}
