//! Bind source analysis intent to a prepared circuit without depending on the
//! source translator.
//!
//! Physical occurrence names are supplied by the caller;
//! the solver must not infer them from the original source spelling.
use std::collections::BTreeSet;
use std::path::PathBuf;

use model_analysis_plan::sweep::{SweepExecution, SweepTarget};
use model_analysis_plan::timing::{IntegrationCeiling, SavedOutput, StepControl};
use model_analysis_plan::{
    AnalysisDialect, AnalysisKind as SourceKind, AnalysisPlan as SourcePlan, BoundCoordinate,
    BoundIndependentSweeps, Directive, DirectiveOrigin, Disposition, PlanEntry, PlanKind,
};
use model_normalize_ngspice::ltspice::transient::TransientModifier;
use model_preprocess_command::{Resource, WorkBudget};

use super::optimization::parameters::{CandidateDeckPlan, IndependentCandidate};
use super::sweep::{DcAxisTarget, DcSweepAxis};
use super::{
    AnalysisInput, AnalysisPlan, OutputSampling, PlanningLimits, Plot, RunConfig, TimingSegment,
    TransientSchedule,
};
use crate::devices::circuit::CandidateEdit;
use crate::devices::subckt::PreparedDeclarations;
use crate::netlist::eval::{EvalBudget, ParamScope};
use crate::netlist::{ParsedDeck, ast::Netlist};
use crate::primitives::{AnalysisKind, Real, SourceLoc, SpiceError, SpiceResult};

mod frontend;
mod graph;
mod retention;
pub use frontend::PreparedOutput;

/// An explicitly resolved target in the electrical artifact's namespace.
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum NativeTarget {
    /// Independent root parameter.
    Parameter(String),
    /// Circuit temperature in Celsius.
    Temperature,
    /// Expanded independent voltage or current source.
    Source(String),
    /// Expanded resistance setter in ohms.
    Resistance(String),
    /// Expanded instance and native parameter.
    Instance {
        /// Expanded native device name.
        name: String,
        /// Native scalar setter name.
        parameter: String,
    },
    /// A native model declaration and scalar parameter.
    Model {
        /// Lexical declaration path.
        scope: Vec<String>,
        /// Native model name.
        name: String,
        /// Native scalar setter name.
        parameter: String,
    },
    /// Binding index in the caller's immutable physical preparation recipe.
    PreparedModel(usize),
}

impl NativeTarget {
    fn canonical(self) -> Self {
        match self {
            Self::Parameter(name) => Self::Parameter(name.to_ascii_lowercase()),
            Self::Source(name) => Self::Source(name.to_ascii_lowercase()),
            Self::Resistance(name) => Self::Resistance(name.to_ascii_lowercase()),
            Self::Instance { name, parameter } => Self::Instance {
                name: name.to_ascii_lowercase(),
                parameter: parameter.to_ascii_lowercase(),
            },
            Self::Model {
                scope,
                name,
                parameter,
            } => Self::Model {
                scope: scope
                    .into_iter()
                    .map(|name| name.to_ascii_lowercase())
                    .collect(),
                name: name.to_ascii_lowercase(),
                parameter: parameter.to_ascii_lowercase(),
            },
            Self::Temperature | Self::PreparedModel(_) => self,
        }
    }

    fn continuation(&self) -> DcAxisTarget {
        match self {
            Self::Source(name) => DcAxisTarget::Source(name.clone()),
            Self::Resistance(name) => DcAxisTarget::Resistance(name.clone()),
            Self::Temperature => DcAxisTarget::Temperature,
            Self::Instance { name, parameter } => DcAxisTarget::Instance {
                instance: name.clone(),
                parameter: parameter.clone(),
            },
            Self::Parameter(name) => DcAxisTarget::Parameter(name.clone()),
            Self::Model {
                scope,
                name,
                parameter,
            } => DcAxisTarget::Model {
                scope: scope.clone(),
                name: name.clone(),
                parameter: parameter.clone(),
            },
            Self::PreparedModel(binding) => DcAxisTarget::PreparedModel(*binding),
        }
    }

    const fn structural(&self) -> bool {
        matches!(
            self,
            Self::Parameter(_) | Self::Model { .. } | Self::PreparedModel(_)
        )
    }

    fn edit(&self, value: Real) -> Option<CandidateEdit<'_>> {
        match self {
            Self::Parameter(_) | Self::Temperature | Self::PreparedModel(_) => None,
            Self::Source(name) => Some(CandidateEdit::Source { name, value }),
            Self::Resistance(name) => Some(CandidateEdit::Instance {
                name,
                parameter: "resistance",
                value,
            }),
            Self::Instance { name, parameter } => Some(CandidateEdit::Instance {
                name,
                parameter,
                value,
            }),
            Self::Model {
                scope,
                name,
                parameter,
            } => Some(CandidateEdit::Model {
                scope,
                name,
                parameter,
                value,
            }),
        }
    }
}

/// One source declaration coordinate, before physical lowering.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedModelCoordinate {
    /// Stable index in the immutable recipe's binding table.
    pub binding: usize,
    /// Exact source parameter value.
    pub value: Real,
}

/// Fresh electrical preparation, including all occurrence-bound declarations.
pub struct PreparedElectricalCandidate {
    /// Exact coordinates represented by this electrical preparation.
    pub coordinates: Vec<PreparedModelCoordinate>,
    /// Candidate-specific parsed electrical deck, frontend and attached initialization policy.
    pub parsed: ParsedDeck,
    /// Candidate-specific waveform declarations.
    pub waveforms: Vec<model_normalize_ngspice::waveform::PreparedWaveform>,
    /// Candidate-specific piecewise-linear resistor declarations.
    pub pwl_resistors: Vec<model_normalize_ngspice::pwl_resistor::PreparedPwlResistor>,
    /// Candidate-specific occurrence-bound physical MOS recipes.
    pub bsim3: Option<model_prepare_mos::HspiceMosDeck>,
}

/// Source-neutral interface to immutable physical candidate preparation.
/// Implementations must not reread mutable source or reuse a nominal artifact.
pub trait ModelCandidateRecipe {
    /// Resolve a source model target to its original declaration identity.
    fn binding(&self, target: &SweepTarget) -> Option<usize>;

    /// Prepare the complete electrical candidate from the combined coordinates.
    /// # Errors
    /// Invalid bindings, physical preparation failure, or exhausted work.
    fn prepare(
        &self,
        coordinates: &[PreparedModelCoordinate],
        work: &WorkBudget,
    ) -> SpiceResult<PreparedElectricalCandidate>;
}

fn location(entry: &PlanEntry) -> SourceLoc {
    let (path, line) = match &entry.origin {
        DirectiveOrigin::Source {
            path, first_line, ..
        }
        | DirectiveOrigin::SourceOccurrence {
            path, first_line, ..
        } => (path.clone(), *first_line),
        DirectiveOrigin::Generated {
            artifact,
            first_line,
            ..
        } => (PathBuf::from(artifact), *first_line),
    };
    SourceLoc::new(path, u32::try_from(line).unwrap_or(u32::MAX), 1)
}

fn at(entry: &PlanEntry, message: impl Into<String>) -> SpiceError {
    SpiceError::parse(location(entry), message)
}

fn map_target(
    entry: &PlanEntry,
    target: &SweepTarget,
    resolve: &mut impl FnMut(&PlanEntry, &SweepTarget) -> SpiceResult<NativeTarget>,
    recipe: Option<&dyn ModelCandidateRecipe>,
) -> SpiceResult<NativeTarget> {
    if matches!(target, SweepTarget::ModelParameter { .. }) {
        if let Some(recipe) = recipe {
            return recipe
                .binding(target)
                .map(NativeTarget::PreparedModel)
                .ok_or_else(|| at(entry, "unbound source model recipe target"));
        }
        if entry.dialect != model_analysis_plan::AnalysisDialect::Native {
            return Err(at(
                entry,
                "source model axis requires immutable physical preparation",
            ));
        }
    }
    let bound = resolve(entry, target)?.canonical();
    // Reject a resolver that changes the declared physical quantity.
    let compatible = matches!(
        (target, &bound),
        (SweepTarget::Parameter { .. }, NativeTarget::Parameter(_))
            | (SweepTarget::Temperature, NativeTarget::Temperature)
            | (SweepTarget::Source { .. }, NativeTarget::Source(_))
            | (
                SweepTarget::Device { .. },
                NativeTarget::Instance { .. }
                    | NativeTarget::Resistance(_)
                    | NativeTarget::Source(_)
            )
            | (
                SweepTarget::ModelParameter { .. },
                NativeTarget::Model { .. }
            )
    );
    if !compatible {
        return Err(at(
            entry,
            format!("incompatible native binding for {target:?}"),
        ));
    }
    Ok(bound)
}

fn native_kind(kind: SourceKind, entry: &PlanEntry) -> SpiceResult<AnalysisKind> {
    match kind {
        SourceKind::OperatingPoint => Ok(AnalysisKind::OperatingPoint),
        SourceKind::DcSweep => Ok(AnalysisKind::DcSweep),
        SourceKind::Ac => Ok(AnalysisKind::Ac),
        SourceKind::Transient => Ok(AnalysisKind::Transient),
        SourceKind::Noise => Ok(AnalysisKind::Noise),
        SourceKind::TransferFunction => Ok(AnalysisKind::TransferFunction),
        _ => Err(at(entry, "source analysis has no qualified native driver")),
    }
}

/// Collect the enclosing native analysis kinds and bias selection needed when
/// attaching a source-prepared initialization sidecar to an electrical deck.
///
/// # Errors
/// A source request has no qualified native analysis kind.
pub fn initialization_selection(plan: &SourcePlan) -> SpiceResult<BTreeSet<(AnalysisKind, bool)>> {
    plan.entries
        .iter()
        .filter(|entry| entry.is_analysis())
        .map(selection)
        .collect()
}

fn selection(entry: &PlanEntry) -> SpiceResult<(AnalysisKind, bool)> {
    match &entry.directive {
        Directive::Analysis { analysis, uic, .. } => Ok((native_kind(*analysis, entry)?, *uic)),
        Directive::DcSweep { .. } => Ok((AnalysisKind::DcSweep, false)),
        Directive::Transient { intent } => Ok((
            AnalysisKind::Transient,
            intent.modes.contains(TransientModifier::Uic),
        )),
        Directive::ScheduledTransient { intent } => Ok((AnalysisKind::Transient, intent.uic)),
        _ => Err(at(entry, "expected prepared analysis request")),
    }
}

fn validate_initialization(source: &Netlist, plan: &SourcePlan) -> SpiceResult<()> {
    for entry in &plan.entries {
        let requires_initialization = (entry.is_analysis()
            && entry.dialect == AnalysisDialect::Simplis)
            || entry.disposition == Disposition::Initialization
            || matches!(&entry.directive, Directive::Options { settings } if settings.iter().any(|setting| setting.disposition == Disposition::Initialization));
        if requires_initialization && source.prepared_initialization.is_none() {
            return Err(at(
                entry,
                "source initialization requires the prepared initialization sidecar",
            ));
        }
        if entry.is_analysis() {
            let (kind, uic) = selection(entry)?;
            if let Some(policy) = &source.prepared_initialization {
                policy.validate_selection(kind, uic)?;
            }
        }
    }
    Ok(())
}

fn bind_continuation_targets(
    entry: &PlanEntry,
    resolve: &mut impl FnMut(&PlanEntry, &SweepTarget) -> SpiceResult<NativeTarget>,
    seen: &mut BTreeSet<NativeTarget>,
    parameters: &mut BTreeSet<String>,
    recipe: Option<&dyn ModelCandidateRecipe>,
) -> SpiceResult<Vec<NativeTarget>> {
    Ok(match &entry.directive {
        Directive::DcSweep { axes } => {
            let mut targets = Vec::with_capacity(axes.len());
            for axis in axes {
                if axis.execution != SweepExecution::Continuation {
                    return Err(at(entry, "DC axis is not a continuation"));
                }
                let target = map_target(entry, &axis.target, resolve, recipe)?;
                if !seen.insert(target.clone()) {
                    return Err(at(entry, "duplicate independent or continuation target"));
                }
                if let NativeTarget::Parameter(name) = &target {
                    parameters.insert(name.clone());
                }
                targets.push(target);
            }
            targets
        }
        Directive::Analysis {
            analysis: SourceKind::DcSweep,
            ..
        } if entry.disposition != Disposition::NativeRequest => {
            return Err(at(
                entry,
                "source DC operands require typed occurrence binding",
            ));
        }
        _ => Vec::new(),
    })
}

#[derive(Clone)]
struct Repetition<'a> {
    values: Vec<Real>,
    temperature: Option<Real>,
    edits: Vec<CandidateEdit<'a>>,
    models: Vec<PreparedModelCoordinate>,
}

impl<'a> Repetition<'a> {
    fn apply(
        &mut self,
        circuit: &CandidateDeckPlan,
        target: &'a NativeTarget,
        value: Real,
        entry: &PlanEntry,
    ) -> SpiceResult<()> {
        match target {
            NativeTarget::Parameter(name) => {
                let index = circuit
                    .inputs()
                    .iter()
                    .position(|input| &input.name == name)
                    .ok_or_else(|| at(entry, "unbound root parameter"))?;
                self.values[index] = value;
            }
            NativeTarget::Temperature => self.temperature = Some(value),
            NativeTarget::PreparedModel(binding) => self.models.push(PreparedModelCoordinate {
                binding: *binding,
                value,
            }),
            _ => {
                if let Some(edit) = target.edit(value) {
                    self.edits.push(edit);
                }
            }
        }
        Ok(())
    }
}

struct Job<'a> {
    entry_index: usize,
    entry: &'a PlanEntry,
    sweeps: BoundIndependentSweeps<'a>,
    targets: Vec<NativeTarget>,
    dc_targets: Vec<NativeTarget>,
    graph: graph::GraphJob,
}

impl Job<'_> {
    fn validate_recipe_axes(&self) -> SpiceResult<()> {
        let mut targets = self.targets.iter().chain(&self.dc_targets);
        if targets
            .clone()
            .any(|target| matches!(target, NativeTarget::PreparedModel(_)))
            && targets.any(|target| {
                matches!(
                    target,
                    NativeTarget::Parameter(_)
                        | NativeTarget::Temperature
                        | NativeTarget::Model { .. }
                )
            })
        {
            return Err(at(
                self.entry,
                "source model recipe cannot prepare parameter or temperature axes",
            ));
        }
        Ok(())
    }
}

/// The original declaration and resolved coordinates remain attached to each
/// repetition, including duplicate coordinates in source order.
pub struct PreparedResult<'a> {
    /// Index in the original source plan.
    pub entry_index: usize,
    /// Original analysis declaration.
    pub entry: &'a PlanEntry,
    /// Zero-based repetition ordinal, innermost axis fastest.
    pub ordinal: usize,
    /// Source-axis identities and physical coordinates.
    pub coordinates: Vec<BoundCoordinate<'a>>,
    /// Bound DC continuation grids, in inner-to-outer order. Each axis
    /// corresponds to the original typed declaration in `entry.directive`.
    pub continuation_axes: Vec<DcSweepAxis>,
    /// Native analysis kind of this independent repetition.
    pub kind: AnalysisKind,
    /// Whether its first plot is a retained bias point.
    pub retains_bias: bool,
    /// Configuration and resolved scalar scope of this repetition.
    pub config: RunConfig,
    /// Candidate-specific expanded output declarations.
    pub output: PreparedOutput,
    /// Every plot produced by this one independent run, in driver order.
    pub plots: Vec<Plot>,
    /// Graph-linked scalar measurements for the actual requested analysis.
    pub graph_measurements: Vec<super::measure::Measurement>,
}

/// A validated source-coordinate plan. Only the current candidate circuit and
/// its plots are materialized during execution; prior candidates never
/// supply mutable device, Newton, or integration state.
pub struct PreparedAnalysisPlan<'a> {
    circuit: CandidateDeckPlan,
    jobs: Vec<Job<'a>>,
    source: &'a SourcePlan,
    recipe: Option<&'a dyn ModelCandidateRecipe>,
    frontend: PreparedOutput,
    kinds: BTreeSet<AnalysisKind>,
    transient_work_budget: Option<super::TransientWorkBudget>,
}

fn validate_executable_deck(plan: &SourcePlan) -> SpiceResult<()> {
    plan.validate_supported()
        .map_err(|error| SpiceError::circuit(error.to_string()))?;
    if plan.kind != PlanKind::Deck || plan.statistical_sample.is_some() {
        return Err(SpiceError::circuit(
            "prepared analysis requires an executable nonsampled deck",
        ));
    }
    Ok(())
}

impl<'a> PreparedAnalysisPlan<'a> {
    /// Bind independent grids against the nominal electrical lexical scope.
    /// The resolver maps native targets to explicit electrical identities;
    /// source-model axes instead require an immutable physical recipe.
    /// for unchanged root parameters and temperature it can simply return
    /// the corresponding native target. Source declarations requiring
    /// unimplemented observation or execution policies are rejected.
    ///
    /// # Errors
    /// Invalid plan or electrical artifact, unqualified directive or target,
    /// invalid coordinate grid, duplicate target or exceeded job budget.
    pub fn bind(
        parsed: ParsedDeck,
        plan: &'a SourcePlan,
        declarations: PreparedDeclarations<'_>,
        mut resolve: impl FnMut(&PlanEntry, &SweepTarget) -> SpiceResult<NativeTarget>,
        recipe: Option<&'a dyn ModelCandidateRecipe>,
        work: &WorkBudget,
    ) -> SpiceResult<Self> {
        validate_executable_deck(plan)?;
        let (source, frontend) = PreparedOutput::split(parsed, plan, work)?;
        validate_initialization(&source, plan)?;
        let nominal = ParamScope::for_netlist(&source)?;
        let mut budget = EvalBudget::for_netlist(&source)?;
        let mut jobs = Vec::new();
        let mut kinds = BTreeSet::new();
        let mut parameters = BTreeSet::new();
        let mut total = 0usize;
        for (index, entry) in plan.entries.iter().enumerate() {
            if !entry.is_analysis() {
                if entry.disposition == Disposition::RequiresBinding
                    && !matches!(&entry.directive, Directive::Sweep { axis } if axis.execution == SweepExecution::Independent)
                    && !frontend::source_frontend(entry)
                    && !graph::is_graph_operation(entry)
                {
                    return Err(at(
                        entry,
                        "unqualified prepared analysis or observation directive",
                    ));
                }
                if let Directive::Options { settings } = &entry.directive
                    && settings
                        .iter()
                        .any(|setting| setting.disposition == Disposition::RequiresBinding)
                {
                    return Err(at(entry, "unqualified prepared analysis option"));
                }
                continue;
            }
            if !entry.scope.is_empty() {
                return Err(at(entry, "scoped analysis requires occurrence binding"));
            }
            let sweeps = plan
                .bind_independent_sweeps(
                    index,
                    |decl, _, raw| {
                        if !decl.scope.is_empty() {
                            return Err(at(decl, "scoped sweep requires occurrence binding").into());
                        }
                        Ok(crate::netlist::prepared_initialization::evaluate_scalar(
                            raw,
                            &location(decl),
                            &nominal,
                            None,
                            &mut budget,
                        )?)
                    },
                    work,
                )
                .map_err(|error| at(entry, format!("{error:#}")))?;
            total = total
                .checked_add(sweeps.count())
                .filter(|&count| count <= PlanningLimits::default().max_jobs)
                .ok_or_else(|| at(entry, "prepared analysis job limit exceeded"))?;
            let mut seen = BTreeSet::new();
            let mut targets = Vec::new();
            for axis in sweeps.axes() {
                let target = map_target(axis.entry, &axis.axis.target, &mut resolve, recipe)?;
                if !seen.insert(target.clone()) {
                    return Err(at(axis.entry, "duplicate independent sweep target"));
                }
                if let NativeTarget::Parameter(name) = &target {
                    parameters.insert(name.clone());
                }
                targets.push(target);
            }
            let dc_targets =
                bind_continuation_targets(entry, &mut resolve, &mut seen, &mut parameters, recipe)?;
            kinds.insert(selection(entry)?.0);
            let job = Job {
                entry_index: index,
                entry,
                sweeps,
                targets,
                dc_targets,
                graph: graph::GraphJob::bind(plan, index, selection(entry)?.0, work)?,
            };
            job.validate_recipe_axes()?;
            jobs.push(job);
        }
        if jobs.is_empty() {
            return Err(SpiceError::circuit(
                "prepared plan has no executable analysis",
            ));
        }
        let names = parameters.iter().map(String::as_str).collect::<Vec<_>>();
        let circuit = CandidateDeckPlan::new(source, &names, declarations)?;
        Ok(Self {
            circuit,
            jobs,
            source: plan,
            recipe,
            frontend,
            kinds,
            transient_work_budget: None,
        })
    }

    /// Apply a caller-owned finite transient ceiling to every independent
    /// prepared analysis candidate. Physical timing and source fields remain
    /// unchanged; PSS shares the ceiling across all of its shooting maps.
    #[must_use = "the returned prepared plan carries the caller's execution budget"]
    pub const fn with_transient_work_budget(mut self, budget: super::TransientWorkBudget) -> Self {
        self.transient_work_budget = Some(budget);
        self
    }

    fn external_deck(
        &self,
        candidate: &Repetition<'_>,
        work: &WorkBudget,
        budget: &mut EvalBudget,
    ) -> SpiceResult<Option<(CandidateDeckPlan, PreparedOutput)>> {
        if candidate.models.is_empty() {
            return Ok(None);
        }
        let recipe = self
            .recipe
            .ok_or_else(|| SpiceError::circuit("missing source model recipe"))?;
        work.charge(Resource::EvaluationSteps, candidate.models.len())
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        let prepared = recipe.prepare(&candidate.models, work)?;
        work.check()
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        if prepared.coordinates.len() != candidate.models.len()
            || !prepared
                .coordinates
                .iter()
                .zip(&candidate.models)
                .all(|(actual, expected)| {
                    actual.binding == expected.binding
                        && actual.value.to_bits() == expected.value.to_bits()
                })
        {
            return Err(SpiceError::circuit(
                "prepared candidate coordinate identity mismatch",
            ));
        }
        let (netlist, frontend) = PreparedOutput::split(prepared.parsed, self.source, work)?;
        validate_initialization(&netlist, self.source)?;
        CandidateDeckPlan::compile(
            netlist,
            &[],
            PreparedDeclarations {
                waveforms: &prepared.waveforms,
                pwl_resistors: &prepared.pwl_resistors,
                bsim3: prepared.bsim3.as_ref(),
            },
            budget,
        )
        .map(|deck| Some((deck, frontend)))
    }

    fn prepare_candidate(
        &self,
        candidate: &Repetition<'_>,
        session: &mut IndependentCandidate<'_>,
        work: &WorkBudget,
        budget: &mut EvalBudget,
        kind: AnalysisKind,
    ) -> SpiceResult<CandidateExecution> {
        let (mut circuit, config, mut output) =
            if let Some((deck, frontend)) = self.external_deck(candidate, work, budget)? {
                let (circuit, config) =
                    deck.session()
                        .prepare(&[], None, &candidate.edits, budget)?;
                let output = frontend.resolve(&deck, &config, budget, kind, &self.kinds)?;
                (circuit, config, output)
            } else {
                let (circuit, config) = session.prepare(
                    &candidate.values,
                    candidate.temperature,
                    &candidate.edits,
                    budget,
                )?;
                let output =
                    self.frontend
                        .resolve(&self.circuit, &config, budget, kind, &self.kinds)?;
                (circuit, config, output)
            };
        output.bind_observations(&mut circuit, kind)?;
        let config = match self.transient_work_budget {
            Some(limit) => config.with_transient_work_budget(limit),
            None => config,
        };
        Ok(CandidateExecution {
            circuit,
            config,
            output,
        })
    }

    fn candidate_config(
        &self,
        candidate: &Repetition<'_>,
        session: &IndependentCandidate<'_>,
        work: &WorkBudget,
        budget: &mut EvalBudget,
    ) -> SpiceResult<RunConfig> {
        if let Some((deck, _)) = self.external_deck(candidate, work, budget)? {
            deck.session().resolve_config(&[], None, budget)
        } else {
            session.resolve_config(&candidate.values, candidate.temperature, budget)
        }
    }

    /// Execute each candidate independently, delivering its plots and original
    /// coordinates before preparing the next candidate. Bounds and timing are
    /// resolved against that candidate, not the nominal parameter snapshot.
    ///
    /// # Errors
    /// Candidate preparation, unsupported timing or analysis policy, numerical
    /// failure, or result consumer failure. Previously delivered results remain valid.
    pub fn run(
        &self,
        work: &WorkBudget,
        mut result: impl FnMut(PreparedResult<'_>) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let mut session = self.circuit.session();
        let mut budget = EvalBudget::for_netlist(self.circuit.source())?;
        let defaults = self
            .circuit
            .inputs()
            .iter()
            .map(|input| input.default)
            .collect::<Vec<_>>();
        let mut total_points = 0usize;
        for job in &self.jobs {
            for ordinal in 0..job.sweeps.count() {
                let coordinates = job
                    .sweeps
                    .candidate(ordinal)
                    .and_then(Iterator::collect::<anyhow::Result<Vec<_>>>)
                    .map_err(|error| at(job.entry, error.to_string()))?;
                let mut candidate = Repetition {
                    values: defaults.clone(),
                    temperature: None,
                    edits: Vec::new(),
                    models: Vec::new(),
                };
                for (target, coordinate) in job.targets.iter().zip(&coordinates) {
                    candidate.apply(&self.circuit, target, coordinate.value, coordinate.entry)?;
                }
                let completed = self.run_repetition(
                    job,
                    &candidate,
                    &mut session,
                    work,
                    &mut budget,
                    &mut total_points,
                )?;
                let graph_measurements =
                    job.graph.evaluate(&completed.plots, completed.kind, work)?;
                result(PreparedResult {
                    entry_index: job.entry_index,
                    entry: job.entry,
                    ordinal,
                    coordinates,
                    continuation_axes: completed.continuation_axes,
                    kind: completed.kind,
                    retains_bias: completed.retains_bias,
                    config: completed.config,
                    output: completed.output,
                    plots: completed.plots,
                    graph_measurements,
                })?;
            }
        }
        Ok(())
    }

    fn run_repetition(
        &self,
        job: &Job<'_>,
        candidate: &Repetition<'_>,
        session: &mut IndependentCandidate<'_>,
        work: &WorkBudget,
        budget: &mut EvalBudget,
        total_points: &mut usize,
    ) -> SpiceResult<CompletedRepetition> {
        let kind = selection(job.entry)?.0;
        if matches!(&job.entry.directive, Directive::DcSweep { .. })
            && job.dc_targets.iter().any(NativeTarget::structural)
        {
            return self.run_structural_dc(job, candidate, session, work, budget, total_points);
        }
        let CandidateExecution {
            mut circuit,
            config,
            output,
        } = self.prepare_candidate(candidate, session, work, budget, kind)?;
        let (request, continuation_axes) =
            if matches!(&job.entry.directive, Directive::DcSweep { .. }) {
                let axes = bind_dc_axes(job, &config, work, budget)?;
                (dc_plan(job.entry, &config, axes.clone())?, axes)
            } else {
                (bind_request(job, &config, budget)?, Vec::new())
            };
        *total_points = charge_points(*total_points, &request, job.entry)?;
        let plots = request.run_plots(&mut circuit, &config.context())?;
        Ok(CompletedRepetition {
            kind: request.kind(),
            retains_bias: request.retains_bias(),
            config,
            output,
            plots,
            continuation_axes,
        })
    }

    fn run_structural_dc(
        &self,
        job: &Job<'_>,
        candidate: &Repetition<'_>,
        session: &mut IndependentCandidate<'_>,
        work: &WorkBudget,
        budget: &mut EvalBudget,
        total_points: &mut usize,
    ) -> SpiceResult<CompletedRepetition> {
        let nominal = self.candidate_config(candidate, session, work, budget)?;
        let axes = bind_dc_axes(job, &nominal, work, budget)?;
        let request = dc_plan(job.entry, &nominal, axes.clone())?;
        *total_points = charge_points(*total_points, &request, job.entry)?;
        let mut frontend = None;
        let plot = super::sweep::structural::run(&request, |point| {
            let mut next = candidate.clone();
            for (target, value) in job.dc_targets.iter().zip(point) {
                next.apply(&self.circuit, target, value, job.entry)?;
            }
            let CandidateExecution {
                circuit,
                config,
                output,
            } = self.prepare_candidate(&next, session, work, budget, AnalysisKind::DcSweep)?;
            // One continuation plot has one frontend schema. Re-preparation
            // may change the electrical topology but not the requested vectors
            // or objectives between rows of that same plot.
            if let Some(expected) = &frontend {
                if expected != &output {
                    return Err(at(
                        job.entry,
                        "prepared DC output changes between continuation points",
                    ));
                }
            } else {
                frontend = Some(output);
            }
            let plan = dc_plan(job.entry, &config, axes.clone())?;
            Ok((circuit, plan, config.context()))
        })?;
        let output =
            frontend.ok_or_else(|| at(job.entry, "missing prepared DC continuation point"))?;
        Ok(CompletedRepetition {
            kind: AnalysisKind::DcSweep,
            retains_bias: false,
            config: nominal,
            output,
            plots: vec![plot],
            continuation_axes: axes,
        })
    }
}

struct CandidateExecution {
    circuit: crate::devices::Circuit,
    config: RunConfig,
    output: PreparedOutput,
}

struct CompletedRepetition {
    kind: AnalysisKind,
    retains_bias: bool,
    config: RunConfig,
    output: PreparedOutput,
    plots: Vec<Plot>,
    continuation_axes: Vec<DcSweepAxis>,
}

fn charge_points(total: usize, request: &AnalysisPlan, entry: &PlanEntry) -> SpiceResult<usize> {
    total
        .checked_add(request.requested_grid_points())
        .filter(|&count| count <= PlanningLimits::default().max_grid_points)
        .ok_or_else(|| at(entry, "aggregate prepared analysis grid limit exceeded"))
}

fn bind_dc_axes(
    job: &Job<'_>,
    config: &RunConfig,
    work: &WorkBudget,
    budget: &mut EvalBudget,
) -> SpiceResult<Vec<DcSweepAxis>> {
    let Directive::DcSweep { axes } = &job.entry.directive else {
        return Err(at(job.entry, "missing typed DC axes"));
    };
    let location = location(job.entry);
    axes.iter()
        .zip(&job.dc_targets)
        .map(|(axis, target)| {
            let values = axis
                .bind(
                    |raw| Ok(config.prepared_scalar(raw, &location, budget)?),
                    work,
                )
                .map_err(|error| at(job.entry, error.to_string()))?;
            let coordinates = (0..values.len())
                .map(|index| {
                    values
                        .value(index)
                        .ok_or_else(|| at(job.entry, "missing continuation coordinate"))
                })
                .collect::<SpiceResult<Vec<_>>>()?;
            Ok(DcSweepAxis {
                target: target.continuation(),
                coordinates: coordinates.into(),
            })
        })
        .collect()
}

fn dc_plan(
    entry: &PlanEntry,
    config: &RunConfig,
    axes: Vec<DcSweepAxis>,
) -> SpiceResult<AnalysisPlan> {
    let mut input = AnalysisInput::new(AnalysisKind::DcSweep);
    input.dc_axes = Some(axes);
    input.set_location(location(entry));
    config.plan(input)
}

fn scheduled_input(
    entry: &PlanEntry,
    intent: &model_analysis_plan::timing::ScheduleIntent,
    scalar: &mut impl FnMut(&str) -> SpiceResult<Real>,
) -> SpiceResult<AnalysisInput> {
    let bound = intent
        .bind(|raw| Ok(scalar(raw)?))
        .map_err(|error| at(entry, format!("{error:#}")))?;
    // This is native integration with an explicit physical ceiling.
    // No arbitrary hard cap may replace the source automatic algorithm.
    if !matches!(bound.step_control, StepControl::RunLevel { level: 3, .. }) {
        return Err(at(
            entry,
            "source-specific RUNLVL or legacy minimum timestep not qualified",
        ));
    }
    let IntegrationCeiling::Explicit(ceiling) = bound.ceiling else {
        return Err(at(
            entry,
            "automatic source integration ceiling not qualified",
        ));
    };
    let output = bound
        .output
        .iter()
        .map(|segment| TimingSegment {
            until: segment.until,
            step: segment.step,
        })
        .collect();
    let ceiling = ceiling
        .iter()
        .map(|segment| TimingSegment {
            until: segment.until,
            step: segment.step,
        })
        .collect();
    let sampling = match bound.saved_output {
        SavedOutput::AcceptedSteps => OutputSampling::Accepted,
        SavedOutput::LinearInterpolation => OutputSampling::Interpolate,
    };
    let hint = bound
        .output
        .first()
        .ok_or_else(|| at(entry, "missing timing segment"))?
        .step;
    let mut input = AnalysisInput::new(AnalysisKind::Transient);
    input.uic = bound.uic;
    input.transient_schedule = Some(TransientSchedule::new(
        bound.start,
        output,
        ceiling,
        hint,
        sampling,
    )?);
    Ok(input)
}

fn simplis_transient_input(
    entry: &PlanEntry,
    arguments: &[String],
    uic: bool,
    scalar: &mut impl FnMut(&str) -> SpiceResult<Real>,
) -> SpiceResult<AnalysisInput> {
    let [stop, save] = arguments else {
        return Err(at(entry, "SIMPLIS .TRAN requires stop and save times"));
    };
    if entry.command != ".TRAN" || entry.disposition != Disposition::RequiresBinding || uic {
        return Err(at(entry, "invalid SIMPLIS transient source intent"));
    }
    let stop = scalar(stop)?;
    let start = scalar(save)?;
    let mut input = AnalysisInput::new(AnalysisKind::Transient);
    // SIMPLIS .TRAN tstop tsave starts physically at zero. Explicit
    // initial conditions have already been translated to the producer's
    // hard bias constraints. Do not select SPICE UIC: omitted ICs must
    // still acquire their physical startup state from the bias solution.
    input.transient_schedule = Some(
        TransientSchedule::adaptive_window(start, stop)
            .map_err(|error| at(entry, error.to_string()))?,
    );
    Ok(input)
}

fn bind_request(
    job: &Job<'_>,
    config: &RunConfig,
    budget: &mut EvalBudget,
) -> SpiceResult<AnalysisPlan> {
    let entry = job.entry;
    let location = location(entry);
    let mut scalar = |raw: &str| config.prepared_scalar(raw, &location, budget);
    let mut input = match &entry.directive {
        Directive::ScheduledTransient { intent } => scheduled_input(entry, intent, &mut scalar)?,
        Directive::Transient { intent } => {
            let bound = intent
                .bind(|raw| Ok(scalar(raw)?))
                .map_err(|error| at(entry, format!("{error:#}")))?;
            let timing = bound
                .native_timing()
                .map_err(|error| at(entry, format!("{error:#}")))?;
            let mut input = AnalysisInput::with_arguments(
                AnalysisKind::Transient,
                timing.map(|value| value.to_string()),
            );
            input.uic = bound.modes.contains(TransientModifier::Uic);
            input
        }
        Directive::Analysis {
            analysis: SourceKind::Transient,
            arguments,
            uic,
        } if entry.dialect == AnalysisDialect::Simplis => {
            simplis_transient_input(entry, arguments, *uic, &mut scalar)?
        }
        Directive::Analysis {
            analysis,
            arguments,
            uic,
        } => {
            let kind = native_kind(*analysis, entry)?;
            let mut arguments = arguments.clone();
            match kind {
                AnalysisKind::OperatingPoint => {}
                AnalysisKind::Ac
                    if arguments.len() == 4
                        && ["lin", "dec", "oct"]
                            .iter()
                            .any(|mode| arguments[0].eq_ignore_ascii_case(mode)) =>
                {
                    for argument in &mut arguments[1..] {
                        *argument = scalar(argument)?.to_string();
                    }
                }
                AnalysisKind::DcSweep
                    if entry.disposition == Disposition::NativeRequest
                        && matches!(arguments.len(), 4 | 8) =>
                {
                    for axis in arguments.as_chunks_mut::<4>().0 {
                        for argument in &mut axis[1..] {
                            *argument = scalar(argument)?.to_string();
                        }
                    }
                }
                AnalysisKind::Transient if entry.disposition == Disposition::NativeRequest => {
                    for argument in &mut arguments {
                        *argument = scalar(argument)?.to_string();
                    }
                }
                _ if entry.disposition == Disposition::NativeRequest => {}
                _ => {
                    return Err(at(
                        entry,
                        "source analysis operands require a qualified native binding",
                    ));
                }
            }
            let mut input = AnalysisInput::with_arguments(kind, arguments);
            input.uic = *uic;
            input
        }
        _ => return Err(at(entry, "expected prepared analysis request")),
    };
    // Preserve the original source location through native plan diagnostics.
    input.set_location(location);
    config.plan(input)
}
