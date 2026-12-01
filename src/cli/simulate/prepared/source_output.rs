//! Source observation projection at the artifact execution boundary.
//!
//! The native parser owns the output grammar. Only dialect operations
//! whose semantics are qualified as native output operations enter it.

use model_analysis_plan::{AnalysisDialect, Directive, Disposition, PlanEntry};
use ngspice_rs_preprocess::PreparedBundle;

use crate::{
    analysis::prepared_plan::{
        PreparedInput, PreparedOutput, SourceOutput, SourceOutputBinding, location,
    },
    netlist::{
        Deck, LogicalLine, ParsedDeck, Parser,
        ast::{RequestedVector, ScopedCardKind},
    },
    primitives::{SpiceError, SpiceResult},
};

use super::resolve_device;

fn native_card(entry: &PlanEntry, auto_gnd: bool) -> SpiceResult<PreparedOutput> {
    let at = location(entry);
    let parsed = Parser::with_auto_gnd(auto_gnd).parse_deck_with_output(&Deck {
        path: at.path().to_path_buf(),
        title: String::new(),
        title_location: at.clone(),
        lines: vec![LogicalLine::single(at, entry.statement.clone())],
    })?;
    if parsed.output.len() + parsed.measurements.len() + parsed.fourier.len() != 1 {
        return Err(SpiceError::parse(
            location(entry),
            "source observation is not one native output card",
        ));
    }
    Ok(PreparedOutput {
        output: parsed.output,
        measurements: parsed.measurements,
        fourier: parsed.fourier,
    })
}

fn qualify(
    bundle: &PreparedBundle,
    parsed: &ParsedDeck,
    entry: &PlanEntry,
    auto_gnd: bool,
) -> SpiceResult<Option<PreparedOutput>> {
    if !entry.scope.is_empty()
        || entry.disposition != Disposition::RequiresBinding
        || !matches!(entry.directive, Directive::Observation { .. })
    {
        return Ok(None);
    }
    if entry.dialect == AnalysisDialect::Native
        && matches!(
            entry.command.as_str(),
            ".SAVE" | ".PRINT" | ".PLOT" | ".MEAS" | ".MEASURE" | ".FOUR"
        )
    {
        return native_card(entry, auto_gnd).map(Some);
    }
    if entry.dialect != AnalysisDialect::Ltspice || entry.command != ".SAVE" {
        return Ok(None);
    }
    // LTspice's direct voltage and current waveform selections have the
    // same physical meaning as native selections. Device names are mapped
    // through the admitted source identity table, never by guessing a
    // generated alias. Other observation syntax is not implicitly native.
    let mut output = native_card(entry, auto_gnd)?;
    for request in output
        .output
        .saves
        .iter_mut()
        .flat_map(|save| &mut save.requests)
    {
        match &mut request.vector {
            RequestedVector::Voltage { .. } => {}
            RequestedVector::Current { device } => {
                *device = resolve_device(bundle, &parsed.netlist, device)?
                    .name
                    .clone();
            }
            _ => {
                return Err(SpiceError::parse(
                    request.location.clone(),
                    "unqualified LTspice source output vector",
                ));
            }
        }
    }
    Ok(Some(output))
}

fn matches_card(
    parsed: &ParsedDeck,
    entry: &PlanEntry,
    output: &PreparedOutput,
    card: &crate::netlist::ast::ScopedCard,
) -> bool {
    match card.kind {
        ScopedCardKind::Save(index) => output.output.saves.first().is_some_and(|expected| {
            parsed.output.saves.get(index).is_some_and(|actual| {
                actual
                    .requests
                    .iter()
                    .map(|request| &request.vector)
                    .eq(expected.requests.iter().map(|request| &request.vector))
            })
        }),
        ScopedCardKind::Print(_) => {
            !output.output.prints.is_empty()
                && card.source.raw.eq_ignore_ascii_case(&entry.statement)
        }
        ScopedCardKind::Measure(_) => {
            !output.measurements.is_empty()
                && card.source.raw.eq_ignore_ascii_case(&entry.statement)
        }
        ScopedCardKind::Fourier(_) => {
            !output.fourier.is_empty() && card.source.raw.eq_ignore_ascii_case(&entry.statement)
        }
        _ => false,
    }
}

pub(super) fn bind(
    bundle: &PreparedBundle,
    parsed: ParsedDeck,
    auto_gnd: bool,
) -> SpiceResult<PreparedInput> {
    let mut bindings = Vec::new();
    if let Some(plan) = &bundle.analysis_plan {
        let mut used = std::collections::BTreeSet::new();
        for (index, entry) in plan.entries.iter().enumerate() {
            if let Some(output) = qualify(bundle, &parsed, entry, auto_gnd)? {
                let retained = parsed.netlist.cards.iter().enumerate().find(|(i, card)| {
                    !used.contains(i) && matches_card(&parsed, entry, &output, card)
                });
                let output = if let Some((ordinal, card)) = retained {
                    used.insert(ordinal);
                    SourceOutput::Retained(card.kind)
                } else {
                    SourceOutput::Extracted(output)
                };
                bindings.push(SourceOutputBinding {
                    entry_index: index,
                    output,
                });
            }
        }
    }
    Ok(PreparedInput {
        parsed,
        source_outputs: bindings,
    })
}
