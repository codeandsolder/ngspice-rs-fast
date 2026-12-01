//! Bind source retention requests to the native output-selection contract.

use model_analysis_plan::{AnalysisDialect, Directive, Disposition, PlanEntry};
use model_preprocess_command::{Resource, WorkBudget};

use super::{at, location};
use crate::{
    netlist::ast::{RequestedVector, SaveCard, VectorRequest},
    primitives::SpiceResult,
};

pub(super) fn is_retention(entry: &PlanEntry) -> bool {
    entry.dialect == AnalysisDialect::Simetrix
        && (entry.command == ".KEEP"
            || entry
                .statement
                .split_ascii_whitespace()
                .next()
                .is_some_and(|command| command.eq_ignore_ascii_case(".KEEP")))
}

/// The default retention set is additive: requesting an explicit node must
/// not narrow the existing plot. Native `all` still validates each individual
/// requested vector against the actual candidate plot.
///
/// More complex source selectors need typed occurrence/terminal bindings;
/// interpreting them as voltage names could select an unrelated native node.
pub(super) fn bind(entry: &PlanEntry, auto_gnd: bool, work: &WorkBudget) -> SpiceResult<SaveCard> {
    if entry.command != ".KEEP"
        || entry.disposition != Disposition::RequiresBinding
        || !entry
            .statement
            .split_ascii_whitespace()
            .next()
            .is_some_and(|command| command.eq_ignore_ascii_case(".KEEP"))
    {
        return Err(at(
            entry,
            "prepared retention command or disposition mismatch",
        ));
    }
    if !entry.scope.is_empty() {
        return Err(at(
            entry,
            "source retention requires lexical occurrence binding",
        ));
    }
    let Directive::Observation { arguments } = &entry.directive else {
        return Err(at(entry, "expected source retention declaration"));
    };
    if model_analysis_plan::arguments(&entry.statement)
        .map_err(|error| at(entry, error.to_string()))?
        != *arguments
    {
        return Err(at(
            entry,
            "prepared retention declaration identity mismatch",
        ));
    }
    if arguments.is_empty() {
        return Err(at(entry, ".KEEP requires a signal specification"));
    }
    for (resource, amount) in [
        (Resource::EmittedBytes, entry.statement.len()),
        (Resource::EvaluationSteps, arguments.len()),
        (Resource::GeneratedNodes, arguments.len().saturating_add(1)),
    ] {
        work.charge(resource, amount)
            .map_err(|error| at(entry, error.to_string()))?;
    }
    let location = location(entry);
    let mut requests = vec![VectorRequest {
        vector: RequestedVector::All,
        location: location.clone(),
    }];
    for signal in arguments {
        let canonical = signal.to_ascii_lowercase();
        let group = canonical
            .rsplit('.')
            .next()
            .is_some_and(|tail| matches!(tail, "*v" | "*i" | "*d" | "**v" | "**i" | "**d"));
        if signal.is_empty()
            || signal.starts_with(['/', '^', '\'', '"'])
            || signal
                .chars()
                .any(|ch| ch.is_whitespace() || ch.is_control() || ch == '#')
            || group
        {
            return Err(at(
                entry,
                format!("unqualified .KEEP signal specification '{signal}'"),
            ));
        }
        let positive = if auto_gnd && canonical == "gnd" {
            "0".to_owned()
        } else {
            canonical
        };
        requests.push(VectorRequest {
            vector: RequestedVector::Voltage {
                positive,
                negative: None,
            },
            location: location.clone(),
        });
    }
    Ok(SaveCard { requests, location })
}

/// Bind voltage identities against the finalized candidate, rather than a
/// nominal deck or an unrelated plot column with the same spelling.
pub(super) fn append(
    circuit: &crate::devices::Circuit,
    saves: &mut Vec<SaveCard>,
    retention: &mut Vec<SaveCard>,
) -> SpiceResult<()> {
    for request in retention.iter().flat_map(|card| &card.requests) {
        if let RequestedVector::Voltage { positive, .. } = &request.vector {
            let node = circuit
                .nodes()
                .get(positive)
                .and_then(|id| circuit.nodes().node(id));
            if !node.is_some_and(|node| {
                matches!(
                    node.kind,
                    crate::primitives::NodeKind::Ground | crate::primitives::NodeKind::Terminal
                )
            }) {
                return Err(crate::primitives::SpiceError::parse(
                    request.location.clone(),
                    format!("unbound source retention voltage '{positive}'"),
                ));
            }
        }
    }
    saves.append(retention);
    Ok(())
}
