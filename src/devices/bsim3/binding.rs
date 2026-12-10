//! Bind the producer's occurrence recipes once per elaborated candidate.
use std::collections::{BTreeMap, BTreeSet};

use model_prepare_mos::{HspiceMosCandidateContext, HspiceMosDeck, HspiceMosKind};
use sha2::{Digest, Sha256};

use super::device::BoundOccurrence;
use crate::devices::{ModelContext, subckt::ExpandedNetlist};
use crate::netlist::eval::{EvalBudget, ParamScope, ParamState};
use crate::primitives::{SpiceError, SpiceResult};

pub(in crate::devices) type BoundOccurrences = BTreeMap<String, BoundOccurrence>;

/// Binds source occurrence identity before hierarchy qualification changes the name.
pub(in crate::devices) struct OccurrenceIndex<'a> {
    deck: Option<&'a HspiceMosDeck>,
    names: BTreeMap<String, String>,
}

impl<'a> OccurrenceIndex<'a> {
    pub(in crate::devices) const fn new(deck: Option<&'a HspiceMosDeck>) -> Self {
        Self {
            deck,
            names: BTreeMap::new(),
        }
    }

    pub(in crate::devices) fn bind(
        &mut self,
        original: &crate::netlist::ast::DeviceInstance,
        expanded: &crate::netlist::ast::DeviceInstance,
    ) -> SpiceResult<()> {
        if let Some((anchor, recipe)) = expanded.model.as_ref().and_then(|anchor| {
            self.deck?
                .occurrences
                .get(anchor)
                .map(|recipe| (anchor, recipe))
        }) && (!recipe.instance_name.eq_ignore_ascii_case(&original.name)
            || self
                .names
                .insert(anchor.clone(), expanded.name.clone())
                .is_some())
        {
            return Err(SpiceError::parse(
                original.location.clone(),
                "prepared BSIM3 source occurrence identity mismatch",
            ));
        }
        Ok(())
    }

    pub(in crate::devices) fn into_names(self) -> BTreeMap<String, String> {
        self.names
    }
}

fn validated_declarations<'a>(
    declarations: Option<&'a HspiceMosDeck>,
    expanded: &ExpandedNetlist,
    source: &crate::netlist::ast::Netlist,
) -> SpiceResult<Option<&'a HspiceMosDeck>> {
    let location = &source.location;
    let markers: BTreeMap<_, _> = expanded
        .models
        .iter()
        .filter(|model| model.base == "prepared_bsim3_v1")
        .map(|model| (model.name.as_str(), model))
        .collect();
    // A prepared marker is a manifest declaration, not dormant electrical
    // material. Physical model pruning must not hide an orphaned marker.
    for model in source
        .models
        .iter()
        .filter(|model| model.base == "prepared_bsim3_v1")
    {
        if markers
            .get(model.name.as_str())
            .is_none_or(|expanded| expanded.location != model.location)
        {
            return Err(SpiceError::parse(
                model.location.clone(),
                "unused prepared BSIM3 marker",
            ));
        }
    }
    let mut names = BTreeSet::new();
    for model in &expanded.models {
        if markers.contains_key(model.name.as_str()) && !names.insert(model.name.as_str()) {
            return Err(SpiceError::parse(
                model.location.clone(),
                "duplicate prepared BSIM3 marker declaration",
            ));
        }
    }
    let Some(deck) = declarations else {
        if !markers.is_empty() {
            return Err(SpiceError::parse(
                location.clone(),
                "prepared BSIM3 model requires its occurrence declarations",
            ));
        }
        return Ok(None);
    };
    if markers.len() != deck.occurrences.len()
        || !markers
            .keys()
            .all(|key| deck.occurrences.contains_key(*key))
    {
        return Err(SpiceError::parse(
            location.clone(),
            "prepared BSIM3 marker/declaration identity mismatch",
        ));
    }
    if markers.is_empty() && deck.occurrence_order.is_empty() {
        return Ok(None);
    }
    let mut matched = BTreeSet::new();
    for instance in &expanded.devices {
        let Some(anchor) = instance
            .model
            .as_deref()
            .filter(|anchor| markers.contains_key(anchor))
        else {
            continue;
        };
        if instance.designator != 'm'
            || instance.nodes.len() != 4
            || !instance.parameters.is_empty()
            || expanded.prepared_bsim3_instances.get(anchor) != Some(&instance.name)
            || !markers[anchor].parameters.is_empty()
            || !matched.insert(anchor)
        {
            return Err(SpiceError::parse(
                instance.location.clone(),
                "prepared BSIM3 marker must identify exactly one unmodified four-terminal occurrence",
            ));
        }
    }
    if matched.len() != markers.len() {
        return Err(SpiceError::parse(
            location.clone(),
            "unused prepared BSIM3 occurrence",
        ));
    }
    Ok(Some(deck))
}

fn hash_text(hash: &mut Sha256, value: &str) {
    hash.update((value.len() as u64).to_le_bytes());
    hash.update(value.as_bytes());
}

fn fingerprint(deck: &HspiceMosDeck, scope: &ParamScope, context: &ModelContext) -> [u8; 16] {
    let mut hash = Sha256::new();
    hash.update(b"prepared-bsim3/v1");
    for (name, value) in &deck.options {
        hash_text(&mut hash, name);
        hash_text(&mut hash, value);
    }
    for (alias, selection) in &deck.models {
        hash_text(&mut hash, alias);
        match selection.kind {
            HspiceMosKind::Bsim3 { junction, release } => {
                hash.update([0, junction as u8, release as u8]);
            }
            HspiceMosKind::Bsim4 { release } => hash.update([1, release as u8, 0]),
            HspiceMosKind::LtspiceBsim3 => hash.update([2, 0, 0]),
        }
        hash.update([selection.polarity as u8]);
        for field in &selection.parameters {
            hash_text(&mut hash, &field.name);
            hash.update([u8::from(field.expression.is_some())]);
            if let Some(value) = &field.expression {
                hash_text(&mut hash, value);
            }
        }
    }
    for anchor in &deck.occurrence_order {
        hash_text(&mut hash, anchor);
        if let Some(recipe) = deck.occurrences.get(anchor) {
            hash_text(&mut hash, &recipe.instance_name);
            for candidate in &recipe.candidates {
                hash_text(&mut hash, &candidate.model);
                hash.update([u8::from(candidate.exact)]);
            }
            for field in &recipe.fields {
                hash_text(&mut hash, &field.name);
                hash.update([u8::from(field.expression.is_some())]);
                if let Some(value) = &field.expression {
                    hash_text(&mut hash, value);
                }
            }
        }
    }
    for entry in scope.entries() {
        if let ParamState::Resolved(value) = entry.state {
            hash_text(&mut hash, &entry.name);
            hash.update(value.to_bits().to_le_bytes());
        }
    }
    for value in [
        context.temperature,
        context.nominal_temperature,
        context.gmin,
    ] {
        hash.update(value.to_bits().to_le_bytes());
    }
    let mut fingerprint = [0; 16];
    fingerprint.copy_from_slice(&hash.finalize()[..16]);
    fingerprint
}

pub(in crate::devices) fn compile(
    declarations: Option<&HspiceMosDeck>,
    expanded: &ExpandedNetlist,
    scope: &ParamScope,
    context: &ModelContext,
    source: &crate::netlist::ast::Netlist,
) -> SpiceResult<BoundOccurrences> {
    let location = &source.location;
    let Some(deck) = validated_declarations(declarations, expanded, source)? else {
        return Ok(BTreeMap::new());
    };
    let fingerprint = fingerprint(deck, scope, context);
    let mut budget = EvalBudget::default();
    let artifacts = deck
        .compile_bsim3_candidate(
            HspiceMosCandidateContext {
                temperature_k: context.temperature + 273.15,
                nominal_temperature_k: context.nominal_temperature + 273.15,
                gmin: context.gmin,
                fingerprint,
            },
            |raw| {
                let raw = raw.trim();
                let expression = crate::netlist::parse_parameter_expression(
                    raw.strip_prefix('{')
                        .and_then(|text| text.strip_suffix('}'))
                        .unwrap_or(raw),
                    location,
                )?;
                Ok(scope.evaluate(&expression, &mut budget)?)
            },
        )
        .map_err(|error| {
            SpiceError::parse(
                location.clone(),
                format!("prepared BSIM3 candidate: {error:#}"),
            )
        })?;
    artifacts
        .into_iter()
        .map(|(anchor, (model, artifact))| {
            let bound = BoundOccurrence::new(
                expanded.prepared_bsim3_instances[&anchor].clone(),
                model,
                artifact.artifact,
                artifact.prepared,
                &artifact.instance,
                context,
            )?;
            Ok((anchor, bound))
        })
        .collect()
}
