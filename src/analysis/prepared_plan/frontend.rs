//! Candidate-local output declarations. Electrical and frontend identities
//! share the same occurrence expansion and parameter scope.

use std::{collections::BTreeSet, sync::Arc};

use model_analysis_plan::{AnalysisPlan as SourcePlan, Directive, Disposition};

use super::super::{RunConfig, fourier, observations, optimization::parameters::CandidateDeckPlan};
use crate::{
    devices::{
        Circuit,
        subckt::{SubcircuitLimits, expand_with_prepared_output},
    },
    netlist::{
        ParsedDeck,
        ast::{FourierCard, MeasureCard, Netlist, OutputCards, ScopedCardKind, Subcircuit},
        elaborate::literalize_with,
        eval::EvalBudget,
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
}

fn has_frontend(definition: &Subcircuit) -> bool {
    !definition.output.is_empty()
        || !definition.measurements.is_empty()
        || !definition.fourier.is_empty()
        || definition.subcircuits.iter().any(has_frontend)
}

/// Electrical input plus explicit bindings of source-extracted frontend cards.
/// The producer's analysis declarations remain immutable.
pub struct PreparedInput {
    /// Native artifact parser result.
    pub parsed: ParsedDeck,
    /// Qualified bindings of source-plan observation/measurement entries.
    pub source_outputs: Vec<SourceOutputBinding>,
}

impl PreparedInput {
    /// An electrical artifact with no source-extracted output bindings.
    #[must_use = "the prepared input retains its parsed native frontend"]
    pub const fn new(parsed: ParsedDeck) -> Self {
        Self {
            parsed,
            source_outputs: Vec::new(),
        }
    }

    /// Programmatically constructed electrical-only input.
    #[must_use = "the returned input explicitly contains no root frontend cards"]
    pub const fn electrical_only(netlist: Netlist) -> Self {
        Self::new(ParsedDeck {
            netlist,
            output: OutputCards {
                saves: Vec::new(),
                prints: Vec::new(),
            },
            measurements: Vec::new(),
            fourier: Vec::new(),
        })
    }
}

/// A qualified native projection of one original source-plan declaration.
pub struct SourceOutputBinding {
    /// Exact declaration index in the source plan.
    pub entry_index: usize,
    /// Native frontend representation selected by the source-aware caller.
    pub output: SourceOutput,
}

/// Whether the native observation was emitted or extracted from the artifact.
pub enum SourceOutput {
    /// Already present at an exact root side-card index.
    Retained(ScopedCardKind),
    /// Qualified native cards for a declaration absent from the artifact.
    Extracted(PreparedOutput),
}

impl PreparedOutput {
    fn is_empty(&self) -> bool {
        self.output.is_empty() && self.measurements.is_empty() && self.fourier.is_empty()
    }

    fn extend(&mut self, other: Self) {
        self.output.saves.extend(other.output.saves);
        self.output.prints.extend(other.output.prints);
        self.measurements.extend(other.measurements);
        self.fourier.extend(other.fourier);
    }

    fn overlaps(&self, other: &Self) -> bool {
        (!self.output.saves.is_empty() && !other.output.saves.is_empty())
            || (!self.output.prints.is_empty() && !other.output.prints.is_empty())
            || (!self.measurements.is_empty() && !other.measurements.is_empty())
            || (!self.fourier.is_empty() && !other.fourier.is_empty())
    }

    fn retained(&self, kind: ScopedCardKind) -> Option<(u8, usize)> {
        match kind {
            ScopedCardKind::Save(index) if index < self.output.saves.len() => Some((0, index)),
            ScopedCardKind::Print(index) if index < self.output.prints.len() => Some((1, index)),
            ScopedCardKind::Measure(index) if index < self.measurements.len() => Some((2, index)),
            ScopedCardKind::Fourier(index) if index < self.fourier.len() => Some((3, index)),
            _ => None,
        }
    }
}

pub(super) struct Frontend {
    artifact: PreparedOutput,
    extracted: PreparedOutput,
    bound: BTreeSet<usize>,
}

impl Frontend {
    pub(super) fn split(input: PreparedInput, plan: &SourcePlan) -> SpiceResult<(Netlist, Self)> {
        let PreparedInput {
            parsed,
            mut source_outputs,
        } = input;
        let artifact = PreparedOutput {
            output: parsed.output,
            measurements: parsed.measurements,
            fourier: parsed.fourier,
        };
        let mut extracted = PreparedOutput::default();
        let mut bound = BTreeSet::new();
        let mut retained = BTreeSet::new();
        // Source declaration order controls extracted measurements and
        // vector requests, not the order an adapter happened to bind them.
        source_outputs.sort_by_key(|binding| binding.entry_index);
        for binding in source_outputs {
            let entry = plan
                .entries
                .get(binding.entry_index)
                .ok_or_else(|| SpiceError::circuit("invalid prepared output source entry"))?;
            if !entry.scope.is_empty()
                || entry.disposition != Disposition::RequiresBinding
                || !matches!(
                    entry.directive,
                    Directive::Observation { .. } | Directive::Measurement { .. }
                )
                || !bound.insert(binding.entry_index)
            {
                return Err(super::at(
                    entry,
                    "invalid or duplicate prepared output binding",
                ));
            }
            match binding.output {
                SourceOutput::Retained(kind) => {
                    let key = artifact
                        .retained(kind)
                        .ok_or_else(|| super::at(entry, "missing retained output card"))?;
                    if !retained.insert(key) {
                        return Err(super::at(entry, "duplicate retained output card"));
                    }
                }
                SourceOutput::Extracted(output) => {
                    if output.is_empty() {
                        return Err(super::at(entry, "empty extracted output binding"));
                    }
                    extracted.extend(output);
                }
            }
        }
        // Every mandatory source frontend declaration must have one explicit
        // binding. A regenerated candidate must satisfy the same contract.
        for (index, entry) in plan.entries.iter().enumerate() {
            if entry.disposition == Disposition::RequiresBinding
                && matches!(
                    entry.directive,
                    Directive::Observation { .. } | Directive::Measurement { .. }
                )
                && !bound.contains(&index)
            {
                return Err(super::at(
                    entry,
                    "unqualified prepared analysis or observation directive",
                ));
            }
        }
        Ok((
            parsed.netlist,
            Self {
                artifact,
                extracted,
                bound,
            },
        ))
    }

    pub(super) fn bound(&self, index: usize) -> bool {
        self.bound.contains(&index)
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
                &self.artifact.output,
                &self.artifact.measurements,
                &self.artifact.fourier,
                deck.bindings(),
            )?;
            Self {
                output: expanded.output,
                measurements: expanded.measurements,
                fourier: expanded.fourier,
            }
        } else {
            self.artifact.clone()
        };
        // A producer that retains and extracts the same ordered collection
        // needs an explicit unified ordering contract, not a guessed append.
        if output.overlaps(&self.extracted) {
            return Err(SpiceError::circuit(
                "mixed retained and extracted prepared output requires ordered binding",
            ));
        }
        output.extend(self.extracted.clone());
        output.validate_kinds(available)?;
        output = output.for_analysis(kind);
        output.fourier = fourier::resolve_cards(&output.fourier, scope)?;
        Ok(output)
    }
}

impl PreparedOutput {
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
        &self,
        circuit: &mut Circuit,
        kind: AnalysisKind,
    ) -> SpiceResult<()> {
        observations::prepare(
            circuit,
            kind,
            &self.output,
            &self.measurements,
            &self.fourier,
        )
    }
}
