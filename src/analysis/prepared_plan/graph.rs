//! Candidate-local graph operations. The producer owns curve applicability
//! and fixed-probe association; the shared vector and measurement engines
//! own numerical evaluation. Presentation-only graphs do not change output.

use std::collections::BTreeMap;

use model_analysis_plan::graph::{
    GraphIntent, GraphSetting, PostProcessIntent, bind_probe_measurements,
};
use model_analysis_plan::{
    AnalysisKind as SourceKind, AnalysisPlan, Directive, Disposition, PlanEntry,
};
use model_preprocess_command::{Resource, WorkBudget};

use super::{at, location};
use crate::analysis::{
    Plot, PlotFlags, Variable,
    control::vectors::{TransformBudget, VectorSemantics, evaluate_vector_in_namespace},
    measure::{self, Measurement},
};
use crate::netlist::{
    ast::{
        MeasureCard, MeasureRequest, MeasureStatistic, MeasureWindow, RequestedVector,
        VectorRequest,
    },
    expr::{ExprKind, ParameterExpression},
    parser::parse_control_expression,
};
use crate::primitives::{AnalysisKind, Complex, SpiceError, SpiceResult};

#[derive(Default)]
pub(super) struct GraphJob {
    curves: Vec<Curve>,
    count: usize,
}

struct Curve {
    expression: ParameterExpression,
    measures: Vec<IndexedMeasure>,
}

struct IndexedMeasure {
    order: usize,
    card: MeasureCard,
}

/// These operations have their own producer-validated applicability contract;
/// they never enter the ordinary native card parser.
pub(super) const fn is_graph_operation(entry: &PlanEntry) -> bool {
    matches!(
        entry.directive,
        Directive::Graph { .. } | Directive::PostProcess { .. }
    )
}

fn source_kind(entry: &PlanEntry) -> SpiceResult<SourceKind> {
    match &entry.directive {
        Directive::Analysis { analysis, .. } => Ok(*analysis),
        Directive::DcSweep { .. } => Ok(SourceKind::DcSweep),
        Directive::Transient { .. } | Directive::ScheduledTransient { .. } => {
            Ok(SourceKind::Transient)
        }
        _ => Err(at(entry, "graph binding requires a source analysis")),
    }
}

/// A source graph expression can explicitly select a signal from the current
/// data group with `:name`. Lower voltage operands to positioned native probes;
/// do not interpret terminal-current names or another data group as voltages.
fn signal(name: &str, entry: &PlanEntry) -> SpiceResult<String> {
    if name.is_empty()
        || !name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.' | b'$'))
    {
        return Err(at(entry, format!("unbound source graph signal {name:?}")));
    }
    Ok(format!("v({name})"))
}

fn normalize_expression(raw: &str, entry: &PlanEntry) -> SpiceResult<String> {
    let Some(expression) = raw
        .strip_prefix('"')
        .and_then(|value| value.strip_suffix('"'))
    else {
        return signal(raw.strip_prefix(':').unwrap_or(raw), entry);
    };
    let mut normalized = String::new();
    let mut rest = expression;
    while let Some((before, after)) = rest.split_once(':') {
        normalized.push_str(before);
        let end = after
            .find(|ch: char| ch.is_ascii_whitespace() || "+-*/^%,()<>!=&|?:".contains(ch))
            .unwrap_or(after.len());
        let (name, tail) = after.split_at(end);
        normalized.push_str(&signal(name, entry)?);
        rest = tail;
    }
    normalized.push_str(rest);
    Ok(normalized)
}

fn parse_curve(
    intent: &GraphIntent,
    entry: &PlanEntry,
    work: &WorkBudget,
) -> SpiceResult<ParameterExpression> {
    let text = normalize_expression(&intent.expression, entry)?;
    work.charge(Resource::EmittedBytes, text.len())
        .map_err(|error| at(entry, error.to_string()))?;
    let expression = parse_control_expression(&text, &location(entry))?;
    // The shared evaluator selects explicit source-language phase semantics.
    // Admit the documented vector operations with implemented numerical behavior.
    for node in expression.root.preorder() {
        let name = match &node.kind {
            ExprKind::Call { function, .. } => function.name(),
            ExprKind::UserCall { name, .. } => name,
            _ => continue,
        };
        if !matches!(
            name,
            "v" | "abs"
                | "mag"
                | "magnitude"
                | "db"
                | "real"
                | "re"
                | "imag"
                | "im"
                | "phase"
                | "ph"
                | "phase_rad"
                | "arg"
                | "arg_rad"
        ) {
            return Err(at(
                entry,
                format!("unqualified source graph function {name}"),
            ));
        }
    }
    Ok(expression)
}

fn statistic(expression: &str, entry: &PlanEntry) -> SpiceResult<MeasureStatistic> {
    // The documented graph attachment operand is cv(%curve%). Parse its
    // surrounding expression using the shared expression grammar, not string
    // matching particular whitespace/case spellings.
    const CURVE: &str = "__attached_graph_curve";
    if expression.contains(CURVE) {
        return Err(at(entry, "invalid graph measurement curve reference"));
    }
    let parsed = parse_control_expression(&expression.replace("%curve%", CURVE), &location(entry))?;
    let ExprKind::UserCall { name, arguments } = &parsed.root.kind else {
        return Err(at(
            entry,
            format!("unqualified graph measurement {expression:?}"),
        ));
    };
    let [argument] = arguments.as_slice() else {
        return Err(at(
            entry,
            "graph measurement requires one full-curve operand",
        ));
    };
    let ExprKind::UserCall {
        name: reference,
        arguments,
    } = &argument.kind
    else {
        return Err(at(entry, "graph measurement requires cv(%curve%)"));
    };
    if reference != "cv"
        || !matches!(arguments.as_slice(), [node] if matches!(&node.kind, ExprKind::Identifier(name) if name == CURVE))
    {
        return Err(at(entry, "graph measurement requires cv(%curve%)"));
    }
    match name.as_str() {
        "mean1" => Ok(MeasureStatistic::Avg),
        "maximum" => Ok(MeasureStatistic::Max),
        "minimum" => Ok(MeasureStatistic::Min),
        "peaktopeak" => Ok(MeasureStatistic::PeakToPeak),
        _ => Err(at(
            entry,
            format!("unqualified graph measurement function {name}"),
        )),
    }
}

fn measure_card(
    name: String,
    statistic: MeasureStatistic,
    entry: &PlanEntry,
    kind: AnalysisKind,
) -> MeasureCard {
    let loc = location(entry);
    MeasureCard {
        analysis: kind,
        analysis_location: loc.clone(),
        name,
        name_location: loc.clone(),
        request: MeasureRequest::Statistic {
            statistic,
            operand: VectorRequest {
                vector: RequestedVector::Named {
                    name: "__graph_curve".to_owned(),
                    component: None,
                },
                location: loc.clone(),
            },
            window: MeasureWindow::default(),
        },
        location: loc,
    }
}

/// The vendor's legacy predefined measurement encoding includes four
/// preprocessing fields. Only the independently qualified no-preprocessing
/// form is admitted; other settings cannot be silently discarded.
fn fixed_measure(entry: &PlanEntry, kind: AnalysisKind) -> SpiceResult<MeasureCard> {
    let Directive::PostProcess {
        intent:
            PostProcessIntent::ProbeMeasure {
                user_id,
                specification,
            },
    } = &entry.directive
    else {
        return Err(at(entry, "invalid bound probe measurement"));
    };
    let unsupported = || {
        at(
            entry,
            format!("unqualified fixed-probe measurement {user_id:?}: {specification}"),
        )
    };
    let (encoded, settings) = specification.split_once('|').ok_or_else(unsupported)?;
    if settings != "0|0|0|0" {
        return Err(unsupported());
    }
    let name = encoded.replace("\\s", " ");
    let statistic = match name.as_str() {
        "Maximum" => MeasureStatistic::Max,
        "Minimum" => MeasureStatistic::Min,
        "Mean" => MeasureStatistic::Avg,
        "Peak To Peak" => MeasureStatistic::PeakToPeak,
        _ => return Err(unsupported()),
    };
    Ok(measure_card(name, statistic, entry, kind))
}

fn measures(
    intent: &GraphIntent,
    entry: &PlanEntry,
    kind: AnalysisKind,
    work: &WorkBudget,
) -> SpiceResult<Vec<MeasureCard>> {
    let mut indexed = BTreeMap::new();
    let mut labels = BTreeMap::new();
    for setting in &intent.settings {
        match setting {
            GraphSetting::Measure { index, expression } => {
                indexed.insert(*index, expression);
            }
            GraphSetting::MeasureLabel { index, label } => {
                labels.insert(*index, label);
            }
            _ => {}
        }
    }
    indexed
        .into_iter()
        .map(|(index, expression)| {
            work.charge(Resource::GeneratedNodes, 1)
                .map_err(|error| at(entry, error.to_string()))?;
            let name = labels
                .get(&index)
                .map_or(expression.as_str(), |label| label.as_str())
                .to_owned();
            Ok(measure_card(
                name,
                statistic(expression, entry)?,
                entry,
                kind,
            ))
        })
        .collect()
}

impl GraphJob {
    pub(super) fn bind(
        plan: &AnalysisPlan,
        index: usize,
        kind: AnalysisKind,
        work: &WorkBudget,
    ) -> SpiceResult<Self> {
        if !plan.entries.iter().any(is_graph_operation) {
            return Ok(Self::default());
        }
        let analysis = &plan.entries[index];
        let source = source_kind(analysis)?;
        // Producer binding returns applicable, unambiguous fixed-probe
        // commands in source order. Merge them with inline graph declarations
        // in a single traversal; a reference is never resolved by label.
        let mut fixed = bind_probe_measurements(plan, index, work)
            .map_err(|error| at(analysis, error.to_string()))?
            .into_iter()
            .peekable();
        work.charge(
            Resource::EvaluationSteps,
            plan.entries.len().saturating_mul(2),
        )
        .map_err(|error| at(analysis, error.to_string()))?;
        let mut graph_indices = BTreeMap::new();
        for (index, entry) in plan.entries.iter().enumerate() {
            if matches!(entry.directive, Directive::Graph { .. }) {
                work.charge(Resource::GeneratedNodes, 1)
                    .map_err(|error| at(entry, error.to_string()))?;
                graph_indices.insert(std::ptr::from_ref(entry), index);
            }
        }
        let mut grouped = BTreeMap::<usize, Vec<IndexedMeasure>>::new();
        let mut count = 0;
        for (index, entry) in plan.entries.iter().enumerate() {
            let (graph, cards) = if fixed
                .peek()
                .is_some_and(|binding| std::ptr::eq(binding.measurement, entry))
            {
                let binding = fixed
                    .next()
                    .ok_or_else(|| at(entry, "missing fixed probe binding"))?;
                let graph = *graph_indices
                    .get(&std::ptr::from_ref(binding.graph))
                    .ok_or_else(|| at(entry, "fixed probe does not reference a graph"))?;
                work.charge(Resource::GeneratedNodes, 1)
                    .map_err(|error| at(entry, error.to_string()))?;
                (graph, vec![fixed_measure(entry, kind)?])
            } else if let Directive::Graph { intent } = &entry.directive
                && entry.disposition == Disposition::RequiresBinding
                && intent.applies_to(source)
                && intent
                    .settings
                    .iter()
                    .any(|setting| matches!(setting, GraphSetting::Measure { .. }))
            {
                (index, measures(intent, entry, kind, work)?)
            } else {
                continue;
            };
            let group = grouped.entry(graph).or_default();
            for card in cards {
                group.push(IndexedMeasure { order: count, card });
                count += 1;
            }
        }
        if fixed.next().is_some() {
            return Err(at(analysis, "unconsumed fixed probe binding"));
        }
        let curves = grouped
            .into_iter()
            .map(|(index, measures)| {
                let entry = &plan.entries[index];
                let Directive::Graph { intent } = &entry.directive else {
                    return Err(at(entry, "invalid bound graph"));
                };
                Curve::bind(intent, entry, measures, kind, work)
            })
            .collect::<SpiceResult<Vec<_>>>()?;
        Ok(Self { curves, count })
    }

    pub(super) fn evaluate(
        &self,
        plots: &[Plot],
        kind: AnalysisKind,
        work: &WorkBudget,
    ) -> SpiceResult<Vec<Measurement>> {
        if self.curves.is_empty() {
            return Ok(Vec::new());
        }
        let plot = plots
            .last()
            .ok_or_else(|| SpiceError::circuit("graph measurement has no analysis plot"))?;
        work.charge(Resource::GeneratedNodes, self.count)
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        let mut results = vec![None; self.count];
        for curve in &self.curves {
            curve.evaluate(plot, kind, work, &mut results)?;
        }
        results
            .into_iter()
            .map(|result| {
                result.ok_or_else(|| SpiceError::circuit("missing graph measurement result"))
            })
            .collect()
    }
}

impl Curve {
    fn bind(
        intent: &GraphIntent,
        entry: &PlanEntry,
        measures: Vec<IndexedMeasure>,
        kind: AnalysisKind,
        work: &WorkBudget,
    ) -> SpiceResult<Self> {
        if !entry.scope.is_empty()
            || !matches!(
                kind,
                AnalysisKind::Ac | AnalysisKind::DcSweep | AnalysisKind::Transient
            )
        {
            return Err(at(
                entry,
                "graph measurement has no qualified occurrence or analysis binding",
            ));
        }
        Ok(Self {
            expression: parse_curve(intent, entry, work)?,
            measures,
        })
    }

    fn evaluate(
        &self,
        plot: &Plot,
        kind: AnalysisKind,
        work: &WorkBudget,
        results: &mut [Option<Measurement>],
    ) -> SpiceResult<()> {
        let mut budget = TransformBudget {
            cells: work
                .remaining(Resource::GeneratedNodes)
                .map_err(|error| SpiceError::circuit(error.to_string()))?,
            work: work
                .remaining(Resource::EvaluationSteps)
                .map_err(|error| SpiceError::circuit(error.to_string()))?,
        };
        let before = budget.work;
        let trace = evaluate_vector_in_namespace(
            plot,
            &self.expression,
            |_| None,
            |name| plot.schema().voltage(name),
            VectorSemantics::Simetrix,
            &mut budget,
        )
        .map_err(|error| {
            SpiceError::parse(self.measures[0].card.location.clone(), error.to_string())
        })?
        .ok_or_else(|| {
            SpiceError::parse(
                self.measures[0].card.location.clone(),
                "graph expression has no bound source signal",
            )
        })?;
        work.charge(Resource::EvaluationSteps, before - budget.work)
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        work.charge(
            Resource::GeneratedNodes,
            trace.values.len().saturating_mul(3),
        )
        .map_err(|error| SpiceError::circuit(error.to_string()))?;
        work.charge(
            Resource::EvaluationSteps,
            trace
                .values
                .len()
                .saturating_mul(self.measures.len().saturating_add(1)),
        )
        .map_err(|error| {
            SpiceError::parse(self.measures[0].card.location.clone(), error.to_string())
        })?;
        let scale = measure::axis_name(plot, kind)?;
        let axis = plot
            .column(scale)
            .ok_or_else(|| SpiceError::circuit("missing graph measurement axis"))?;
        // SIMetrix Maximum/Minimum of complex vectors reduce magnitude;
        // the other admitted reductions require a real curve.
        if !trace.is_real
            && self.measures.iter().any(|card| {
                !matches!(
                    card.card.request,
                    MeasureRequest::Statistic {
                        statistic: MeasureStatistic::Max | MeasureStatistic::Min,
                        ..
                    }
                )
            })
        {
            return Err(SpiceError::parse(
                self.measures[0].card.location.clone(),
                "graph reduction requires a real curve",
            ));
        }
        let mut derived = Plot::new(
            "graph",
            "Graph measurement",
            PlotFlags::Real,
            vec![
                Variable::new(scale, scale),
                Variable::new("__graph_curve", "scalar"),
            ],
        );
        derived.reserve_points(trace.values.len())?;
        for (coordinate, value) in (&axis).into_iter().zip(trace.values) {
            let value = if trace.is_real {
                value
            } else {
                Complex::real(value.magnitude())
            };
            derived.push_point(&[*coordinate, value])?;
        }
        // Separate curve attachments do not share native .measure parameter
        // names. Evaluate each directly through the shared reducer so labels
        // may repeat or contain spaces without altering the scalar namespace.
        let axis = measure::Axis::of(&derived, kind)?;
        for indexed in &self.measures {
            results[indexed.order] = Some(measure::evaluate(&derived, &axis, &indexed.card)?);
        }
        Ok(())
    }
}
