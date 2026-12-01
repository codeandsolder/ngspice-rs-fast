//! Candidate-local output declarations. Electrical and frontend identities
//! share the same occurrence expansion and parameter scope.

use std::{collections::BTreeSet, sync::Arc};

use super::super::{RunConfig, fourier, observations, optimization::parameters::CandidateDeckPlan};
use crate::{
    devices::{
        Circuit,
        subckt::{SubcircuitLimits, expand_with_prepared_output},
    },
    netlist::{
        ParsedDeck,
        ast::{FourierCard, MeasureCard, Netlist, OutputCards, Subcircuit},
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

impl PreparedOutput {
    pub(super) fn split(parsed: ParsedDeck) -> (Netlist, Self) {
        (
            parsed.netlist,
            Self {
                output: parsed.output,
                measurements: parsed.measurements,
                fourier: parsed.fourier,
            },
        )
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
