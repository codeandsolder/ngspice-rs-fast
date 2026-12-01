//! Candidate-local output declarations. Electrical and frontend identities
//! share the same occurrence expansion and parameter scope.

use std::{collections::BTreeSet, sync::Arc};

use model_analysis_plan::{
    AnalysisDialect, AnalysisPlan as SourcePlan, Directive, Disposition, PlanEntry,
};
use model_preprocess_command::{Resource, WorkBudget};

use super::{at, location, native_kind, selection};

use super::super::{RunConfig, fourier, observations, optimization::parameters::CandidateDeckPlan};
use crate::{
    devices::{
        Circuit,
        subckt::{SubcircuitLimits, expand_with_prepared_output},
    },
    netlist::{
        ParsedDeck, Parser,
        ast::{
            FourierCard, MeasureCard, Netlist, OutputCards, SaveCard, ScopedCardKind, Subcircuit,
        },
        elaborate::literalize_with,
        eval::EvalBudget,
        source::{Deck, LogicalLine},
    },
    primitives::{AnalysisKind, SpiceError, SpiceResult},
};

/// Resolved frontend requests belonging to the actual electrical candidate.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PreparedOutput {
    /// Native save and print declarations, including occurrence-local requests.
    pub output: OutputCards,
    /// Native measurements, evaluated against the complete candidate plots.
    pub measurements: Vec<MeasureCard>,
    /// Native Fourier requests resolved in the candidate's scalar scope.
    pub fourier: Vec<FourierCard>,
    // Root source retention applies to the actual expanded circuit.
    retention: Vec<SaveCard>,
}

fn has_frontend(definition: &Subcircuit) -> bool {
    !definition.output.is_empty()
        || !definition.measurements.is_empty()
        || !definition.fourier.is_empty()
        || definition.subcircuits.iter().any(has_frontend)
}

/// The native grammar is the only frontend parser. Source plans carry
/// declarations removed from the electrical artifact, not executable scripts.
pub(super) fn source_frontend(entry: &PlanEntry) -> bool {
    matches!(&entry.directive, Directive::Measurement { .. })
        || matches!(&entry.directive, Directive::Observation { .. }
            if matches!(entry.command.as_str(), ".SAVE" | ".PRINT" | ".PLOT" | ".FOUR" | ".MEAS" | ".MEASURE"))
        || super::retention::is_retention(entry)
}

fn statement(entry: &PlanEntry, kinds: &BTreeSet<AnalysisKind>) -> SpiceResult<String> {
    if !entry
        .statement
        .split_whitespace()
        .next()
        .is_some_and(|command| command.eq_ignore_ascii_case(&entry.command))
    {
        return Err(at(entry, "prepared frontend command identity mismatch"));
    }
    let Directive::Measurement { intent } = &entry.directive else {
        if let Directive::Observation { arguments } = &entry.directive {
            let actual = if entry.dialect == AnalysisDialect::Pspice {
                model_normalize_ngspice::statement_comma_field_spans(&entry.statement).map(
                    |spans| {
                        spans
                            .into_iter()
                            .skip(1)
                            .map(|span| entry.statement[span].to_owned())
                            .collect()
                    },
                )
            } else {
                model_analysis_plan::arguments(&entry.statement)
            }
            .map_err(|error| at(entry, error.to_string()))?;
            if &actual != arguments {
                return Err(at(
                    entry,
                    "prepared observation declaration identity mismatch",
                ));
            }
        }
        return Ok(entry.statement.clone());
    };
    // Verify the typed measurement and source spelling agree. Never derive
    // an implicit analysis from whichever candidate happens to run first.
    let parsed =
        model_analysis_plan::measurement::MeasurementIntent::parse_ltspice(&entry.statement)
            .map_err(|error| at(entry, error.to_string()))?;
    if &parsed != intent {
        return Err(at(
            entry,
            "prepared measurement declaration identity mismatch",
        ));
    }
    if let Some(kind) = intent.analysis {
        native_kind(kind, entry)?;
        return Ok(entry.statement.clone());
    }
    if kinds.len() != 1 {
        return Err(at(entry, "implicit measurement analysis is ambiguous"));
    }
    let kind = kinds
        .first()
        .ok_or_else(|| at(entry, "measurement has no analysis"))?;
    let (_, body) = entry
        .statement
        .split_once(char::is_whitespace)
        .ok_or_else(|| at(entry, "missing measurement body"))?;
    Ok(format!(".measure {} {}", kind.as_str(), body.trim_start()))
}

fn source_card(
    entry: &PlanEntry,
    kinds: &BTreeSet<AnalysisKind>,
    auto_gnd: bool,
    work: &WorkBudget,
) -> SpiceResult<ParsedDeck> {
    if !entry.scope.is_empty() {
        return Err(at(
            entry,
            "source frontend requires explicit lexical occurrence binding",
        ));
    }
    let text = statement(entry, kinds)?;
    work.charge(Resource::EmittedBytes, text.len())
        .map_err(|error| at(entry, error.to_string()))?;
    work.charge(Resource::EvaluationSteps, 1)
        .map_err(|error| at(entry, error.to_string()))?;
    let loc = location(entry);
    let parsed = Parser::with_auto_gnd(auto_gnd).parse_deck_with_output(&Deck {
        path: loc.path().to_path_buf(),
        title: String::new(),
        title_location: loc.clone(),
        lines: vec![LogicalLine::single(loc, text)],
    })?;
    let valid = match entry.command.as_str() {
        ".SAVE" => parsed.output.saves.len() == 1,
        ".PRINT" | ".PLOT" => parsed.output.prints.len() == 1,
        ".FOUR" => parsed.fourier.len() == 1,
        ".MEAS" | ".MEASURE" => parsed.measurements.len() == 1,
        _ => false,
    };
    if !valid {
        return Err(at(entry, "prepared frontend command identity mismatch"));
    }
    Ok(parsed)
}

impl PreparedOutput {
    pub(super) fn split(
        mut parsed: ParsedDeck,
        plan: &SourcePlan,
        work: &WorkBudget,
    ) -> SpiceResult<(Netlist, Self)> {
        let kinds = plan
            .entries
            .iter()
            .filter(|entry| entry.is_analysis())
            .map(|entry| selection(entry).map(|(kind, _)| kind))
            .collect::<SpiceResult<BTreeSet<_>>>()?;
        let mut frontend = Self {
            output: parsed.output,
            measurements: parsed.measurements,
            fourier: parsed.fourier,
            retention: Vec::new(),
        };
        // A producer can retain native SAVE cards in the electrical deck.
        // Match their typed vector requests one-to-one, not their generated
        // source locations, so replay does not duplicate retained cards.
        let retained_saves = frontend.output.saves.len();
        let mut retained = 0;
        for entry in &plan.entries {
            if super::retention::is_retention(entry) {
                frontend.retention.push(super::retention::bind(
                    entry,
                    parsed.netlist.auto_gnd,
                    work,
                )?);
                continue;
            }
            if entry.disposition != Disposition::RequiresBinding || !source_frontend(entry) {
                continue;
            }
            let mut card = source_card(entry, &kinds, parsed.netlist.auto_gnd, work)?;
            let mut syntax = card
                .netlist
                .cards
                .pop()
                .ok_or_else(|| at(entry, "missing prepared frontend syntax"))?;
            syntax.kind = match syntax.kind {
                ScopedCardKind::Save(0) => {
                    let save = card
                        .output
                        .saves
                        .pop()
                        .ok_or_else(|| at(entry, "missing prepared SAVE payload"))?;
                    if retained < retained_saves {
                        let existing = &frontend.output.saves[retained];
                        if !existing
                            .requests
                            .iter()
                            .map(|request| &request.vector)
                            .eq(save.requests.iter().map(|request| &request.vector))
                        {
                            return Err(at(entry, "retained SAVE declaration identity mismatch"));
                        }
                        retained += 1;
                        continue;
                    }
                    let index = frontend.output.saves.len();
                    frontend.output.saves.push(save);
                    ScopedCardKind::Save(index)
                }
                ScopedCardKind::Print(0) => {
                    let index = frontend.output.prints.len();
                    frontend.output.prints.append(&mut card.output.prints);
                    ScopedCardKind::Print(index)
                }
                ScopedCardKind::Measure(0) => {
                    let index = frontend.measurements.len();
                    frontend.measurements.append(&mut card.measurements);
                    ScopedCardKind::Measure(index)
                }
                ScopedCardKind::Fourier(0) => {
                    let index = frontend.fourier.len();
                    frontend.fourier.append(&mut card.fourier);
                    ScopedCardKind::Fourier(index)
                }
                _ => return Err(at(entry, "unexpected prepared frontend syntax")),
            };
            let index = parsed.netlist.cards.len()
                - usize::from(
                    parsed
                        .netlist
                        .cards
                        .last()
                        .is_some_and(|card| card.kind == ScopedCardKind::End),
                );
            parsed.netlist.cards.insert(index, syntax);
        }
        frontend.validate_kinds(&kinds)?;
        Ok((parsed.netlist, frontend))
    }

    pub(super) fn resolve(
        &self,
        deck: &CandidateDeckPlan,
        config: &RunConfig,
        budget: &mut EvalBudget,
        kind: AnalysisKind,
        available: &BTreeSet<AnalysisKind>,
    ) -> SpiceResult<Self> {
        let scope = config.params().ok_or_else(|| {
            SpiceError::circuit("prepared frontend requires a candidate parameter scope")
        })?;
        let source = deck.source();
        let mut output = if source.subcircuits.iter().any(has_frontend) {
            let literal = literalize_with(source, Arc::new(scope.clone()), budget)?;
            let expanded = expand_with_prepared_output(
                &literal.netlist,
                &literal.scope,
                SubcircuitLimits::default(),
                &self.output,
                &self.measurements,
                &self.fourier,
                deck.bindings(),
            )?;
            Self {
                output: expanded.output,
                measurements: expanded.measurements,
                fourier: expanded.fourier,
                retention: self.retention.clone(),
            }
        } else {
            self.clone()
        };
        output.validate_kinds(available)?;
        output = output.for_analysis(kind);
        output.fourier = fourier::resolve_cards(&output.fourier, scope)?;
        Ok(output)
    }

    fn validate_kinds(&self, available: &BTreeSet<AnalysisKind>) -> SpiceResult<()> {
        for (kind, location) in self
            .output
            .prints
            .iter()
            .map(|card| (card.analysis, &card.location))
            .chain(
                self.measurements
                    .iter()
                    .map(|card| (card.analysis, &card.location)),
            )
            .chain(
                self.fourier
                    .iter()
                    .map(|card| (AnalysisKind::Transient, &card.location)),
            )
        {
            if !available.contains(&kind) {
                return Err(SpiceError::parse(
                    location.clone(),
                    format!(
                        "prepared output requests an analysis not present in the source plan: {}",
                        kind.as_str()
                    ),
                ));
            }
        }
        Ok(())
    }

    fn for_analysis(mut self, kind: AnalysisKind) -> Self {
        self.output.prints.retain(|card| card.analysis == kind);
        self.measurements.retain(|card| card.analysis == kind);
        if kind != AnalysisKind::Transient {
            self.fourier.clear();
        }
        self
    }

    pub(super) fn bind_observations(
        &mut self,
        circuit: &mut Circuit,
        kind: AnalysisKind,
    ) -> SpiceResult<()> {
        super::retention::append(circuit, &mut self.output.saves, &mut self.retention)?;
        observations::prepare(
            circuit,
            kind,
            &self.output,
            &self.measurements,
            &self.fourier,
        )
    }
}
