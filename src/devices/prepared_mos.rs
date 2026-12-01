//! Source-neutral identity and candidate preparation shared by physical MOS recipes.

use std::collections::{BTreeMap, BTreeSet};

use model_prepare_mos::{HspiceMosDeck, HspiceMosKind};
use sha2::{Digest, Sha256};

use super::{ModelContext, subckt::ExpandedNetlist};
use crate::netlist::eval::{ParamScope, ParamState};
use crate::primitives::{SourceLoc, SpiceError, SpiceResult};

/// Binds source occurrence identity before hierarchy qualification changes the name.
pub(super) struct OccurrenceIndex<'a> {
    decks: [Option<&'a HspiceMosDeck>; 2],
    names: BTreeMap<String, String>,
}

impl<'a> OccurrenceIndex<'a> {
    pub(super) const fn new(decks: [Option<&'a HspiceMosDeck>; 2]) -> Self {
        Self {
            decks,
            names: BTreeMap::new(),
        }
    }

    pub(super) fn bind(
        &mut self,
        original: &crate::netlist::ast::DeviceInstance,
        expanded: &crate::netlist::ast::DeviceInstance,
    ) -> SpiceResult<()> {
        let Some(anchor) = expanded.model.as_ref() else {
            return Ok(());
        };
        for deck in self.decks.into_iter().flatten() {
            if let Some(recipe) = deck.occurrences.get(anchor)
                && (!recipe.instance_name.eq_ignore_ascii_case(&original.name)
                    || self
                        .names
                        .insert(anchor.clone(), expanded.name.clone())
                        .is_some())
            {
                return Err(SpiceError::parse(
                    original.location.clone(),
                    "prepared MOS source occurrence identity mismatch",
                ));
            }
        }
        Ok(())
    }

    pub(super) fn into_names(self) -> BTreeMap<String, String> {
        self.names
    }
}

pub(super) fn validated_declarations<'a>(
    marker: &str,
    declarations: Option<&'a HspiceMosDeck>,
    expanded: &ExpandedNetlist,
    location: &SourceLoc,
) -> SpiceResult<Option<&'a HspiceMosDeck>> {
    let markers: BTreeMap<_, _> = expanded
        .models
        .iter()
        .filter(|model| model.base == marker)
        .map(|model| (model.name.as_str(), model))
        .collect();
    let mut names = BTreeSet::new();
    for model in &expanded.models {
        if markers.contains_key(model.name.as_str()) && !names.insert(model.name.as_str()) {
            return Err(SpiceError::parse(
                model.location.clone(),
                format!("duplicate {marker} marker declaration"),
            ));
        }
    }
    let Some(deck) = declarations else {
        if !markers.is_empty() {
            return Err(SpiceError::parse(
                location.clone(),
                format!("{marker} model requires its occurrence declarations"),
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
            format!("{marker} marker/declaration identity mismatch"),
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
            || expanded.prepared_mos_instances.get(anchor) != Some(&instance.name)
            || !markers[anchor].parameters.is_empty()
            || !matched.insert(anchor)
        {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!(
                    "{marker} marker must identify exactly one unmodified four-terminal occurrence"
                ),
            ));
        }
    }
    if matched.len() != markers.len() {
        return Err(SpiceError::parse(
            location.clone(),
            format!("unused {marker} occurrence"),
        ));
    }
    Ok(Some(deck))
}

fn hash_text(hash: &mut Sha256, value: &str) {
    hash.update((value.len() as u64).to_le_bytes());
    hash.update(value.as_bytes());
}

pub(super) fn fingerprint(
    domain: &[u8],
    deck: &HspiceMosDeck,
    scope: &ParamScope,
    context: &ModelContext,
) -> [u8; 16] {
    let mut hash = Sha256::new();
    hash.update(domain);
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
