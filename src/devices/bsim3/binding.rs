//! Bind the producer's occurrence recipes once per elaborated candidate.
use std::collections::BTreeMap;

use model_prepare_mos::{HspiceMosCandidateContext, HspiceMosDeck};

use super::device::BoundOccurrence;
use crate::devices::{
    ModelContext,
    prepared_mos::{fingerprint, validated_declarations},
    subckt::ExpandedNetlist,
};
use crate::netlist::eval::{EvalBudget, ParamScope};
use crate::primitives::{SourceLoc, SpiceError, SpiceResult};

pub(in crate::devices) type BoundOccurrences = BTreeMap<String, BoundOccurrence>;

pub(in crate::devices) fn compile(
    declarations: Option<&HspiceMosDeck>,
    expanded: &ExpandedNetlist,
    scope: &ParamScope,
    context: &ModelContext,
    location: &SourceLoc,
) -> SpiceResult<BoundOccurrences> {
    let Some(deck) = validated_declarations("prepared_bsim3_v1", declarations, expanded, location)?
    else {
        return Ok(BTreeMap::new());
    };
    let fingerprint = fingerprint(b"prepared-bsim3/v1", deck, scope, context);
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
                expanded.prepared_mos_instances[&anchor].clone(),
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
