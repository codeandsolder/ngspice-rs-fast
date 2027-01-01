//! Current-version prepared-bundle execution, sharing the native batch sink.

use std::{collections::BTreeSet, path::Path};

use model_analysis_plan::{PlanEntry, sweep::SweepTarget};
use ngspice_rs_preprocess::{
    Cancellation, CodeModelRuntime, ConditioningPolicy, InputFormat, ModelBindingKind,
    ModelSweepCoordinate, ModelSweepRecipe, ModelTarget, Options, PowerTarget, PreparedBundle,
    WorkBudget, bundle::read_bundle,
};

use crate::{
    analysis::{
        BinaryByteOrder, PointSink, RawFileTransaction, RawFormat, TransientWorkBudget,
        batch::{OutputRoutes, PlotNames},
        prepared_plan::{
            ModelCandidateRecipe, NativeTarget, PreparedAnalysisPlan, PreparedElectricalCandidate,
            PreparedModelCoordinate, initialization_selection,
        },
    },
    devices::subckt::PreparedDeclarations,
    netlist::{
        ParsedDeck, Parser, SourceLimits,
        ast::{DeviceInstance, Netlist, Subcircuit},
        prepared_initialization::PreparedInitialConditions,
    },
    primitives::{SpiceError, SpiceResult},
};

use super::{BatchOutput, Report, now_header, prepare_parsed, resolve_format, run_native};

fn unsupported(feature: impl Into<String>) -> SpiceError {
    SpiceError::Unsupported {
        feature: feature.into(),
        location: None,
    }
}

fn artifact_error(error: &anyhow::Error) -> SpiceError {
    SpiceError::circuit(format!("{error:#}"))
}

fn validate_capabilities(bundle: &PreparedBundle) -> SpiceResult<()> {
    match bundle.format {
        InputFormat::NativeDeck
        | InputFormat::HspiceDeck
        | InputFormat::TinaDeck
        | InputFormat::LtspiceDeck
        | InputFormat::LtspiceSchematic
        | InputFormat::PspiceDeck
        | InputFormat::QspiceDeck
        | InputFormat::SimplisDeck
        | InputFormat::SimetrixDeck
        | InputFormat::ExpandedDeck => {}
        _ => return Err(unsupported("prepared library is not an executable deck")),
    }
    match bundle.power_target {
        PowerTarget::NativeNgspice | PowerTarget::PreparedSolverV1 => {}
    }
    match bundle.model_target {
        // BSIM3 source recipes predate the explicit BSIM4 target;
        // even a native-target HSPICE bundle can carry BSIM3.
        ModelTarget::NativeNgspice | ModelTarget::PreparedSolverV1 => {}
    }
    for runtime in bundle.required_code_models() {
        // These source schemas are implemented by the built-in native
        // code-model registry. Circuit elaboration validates each instance.
        match runtime {
            CodeModelRuntime::Logic => {}
        }
    }
    if bundle.bsim4 != model_prepare_mos::HspiceMosDeck::default() {
        return Err(unsupported(
            "prepared BSIM4 occurrence binding is not available",
        ));
    }
    if bundle
        .artifacts()
        .any(|artifact| !artifact.current_scalings.is_empty())
    {
        return Err(unsupported(
            "prepared current-coordinate scaling is not available",
        ));
    }
    if bundle
        .analysis_plan
        .as_ref()
        .is_some_and(|plan| plan.statistical_sample.is_some())
    {
        return Err(unsupported(
            "prepared statistical realization binding is not available",
        ));
    }
    Ok(())
}

fn declarations(bundle: &PreparedBundle) -> PreparedDeclarations<'_> {
    PreparedDeclarations {
        waveforms: &bundle.waveforms,
        pwl_resistors: &bundle.pwl_resistors,
        bsim3: Some(&bundle.bsim3),
    }
}

fn model_aliases<'a>(definitions: &'a [Subcircuit], aliases: &mut BTreeSet<&'a str>) {
    for definition in definitions {
        aliases.extend(definition.models.iter().map(|model| model.name.as_str()));
        model_aliases(&definition.subcircuits, aliases);
    }
}

fn parse(bundle: &PreparedBundle, auto_gnd: bool) -> SpiceResult<ParsedDeck> {
    validate_capabilities(bundle)?;
    let mut parsed = Parser::with_auto_gnd(auto_gnd)
        .parse_prepared_artifacts(bundle, SourceLimits::default())?;
    if bundle.analysis_plan.is_some() && !parsed.netlist.analyses.is_empty() {
        return Err(unsupported(
            "prepared artifact also contains native analysis requests",
        ));
    }
    if let Some(policy) = &bundle.initial_conditions {
        let selection = if let Some(plan) = &bundle.analysis_plan {
            initialization_selection(plan)?
        } else {
            parsed
                .netlist
                .analyses
                .iter()
                .map(|card| (card.kind, card.uic))
                .collect()
        };
        PreparedInitialConditions::attach(&mut parsed.netlist, policy.clone(), selection)?;
    }
    let mut aliases = parsed
        .netlist
        .models
        .iter()
        .map(|model| model.name.as_str())
        .collect::<BTreeSet<_>>();
    model_aliases(&parsed.netlist.subcircuits, &mut aliases);
    for binding in &bundle.model_bindings {
        let bound = match binding.kind {
            ModelBindingKind::Native | ModelBindingKind::ProjectedMos => aliases
                .iter()
                .any(|name| name.eq_ignore_ascii_case(&binding.alias)),
            ModelBindingKind::PreparedBsim3 => bundle.bsim3.models.contains_key(&binding.alias),
            ModelBindingKind::PreparedBsim4 => false,
        };
        if !bound {
            return Err(unsupported(format!(
                "unbound prepared model alias {}",
                binding.alias
            )));
        }
    }
    Ok(parsed)
}

fn resolve_device<'a>(
    bundle: &PreparedBundle,
    netlist: &'a Netlist,
    name: &str,
) -> SpiceResult<&'a DeviceInstance> {
    let mut mapped = bundle.device_identities.iter().filter(|identity| {
        identity.scope.is_empty()
            && [
                identity.declared.as_str(),
                identity.displayed.as_str(),
                identity.linked.as_str(),
            ]
            .iter()
            .any(|spelling| spelling.eq_ignore_ascii_case(name))
    });
    let linked = mapped
        .next()
        .map_or(name, |identity| identity.linked.as_str());
    if mapped.any(|identity| !identity.linked.eq_ignore_ascii_case(linked)) {
        return Err(unsupported(format!(
            "ambiguous prepared device target {name}"
        )));
    }
    netlist
        .device(linked)
        .ok_or_else(|| unsupported(format!("unbound prepared device target {name}")))
}

fn resolve(
    bundle: &PreparedBundle,
    netlist: &Netlist,
    entry: &PlanEntry,
    target: &SweepTarget,
) -> SpiceResult<NativeTarget> {
    match target {
        SweepTarget::Parameter { name } => Ok(NativeTarget::Parameter(name.clone())),
        SweepTarget::Temperature => Ok(NativeTarget::Temperature),
        SweepTarget::Source { name } | SweepTarget::Device { name } => {
            let device = resolve_device(bundle, netlist, name)?;
            match device.designator {
                'v' | 'i' => Ok(NativeTarget::Source(device.name.clone())),
                'r' if matches!(target, SweepTarget::Device { .. }) => {
                    Ok(NativeTarget::Resistance(device.name.clone()))
                }
                _ => Err(unsupported(format!(
                    "unsupported prepared sweep quantity for {name}"
                ))),
            }
        }
        SweepTarget::ModelParameter {
            model, parameter, ..
        } if entry.dialect == model_analysis_plan::AnalysisDialect::Native => {
            let model = netlist
                .model(model)
                .ok_or_else(|| unsupported(format!("unbound native model target {model}")))?;
            Ok(NativeTarget::Model {
                scope: Vec::new(),
                name: model.name.clone(),
                parameter: parameter.clone(),
            })
        }
        _ => Err(unsupported(format!(
            "unbound prepared sweep target {target:?}"
        ))),
    }
}

struct Recipe<'a> {
    source: &'a ModelSweepRecipe,
    model_target: ModelTarget,
    power_target: PowerTarget,
    auto_gnd: bool,
}

impl ModelCandidateRecipe for Recipe<'_> {
    fn binding(&self, target: &SweepTarget) -> Option<usize> {
        self.source.binding_index(target)
    }

    fn prepare(
        &self,
        coordinates: &[PreparedModelCoordinate],
        work: &WorkBudget,
    ) -> SpiceResult<PreparedElectricalCandidate> {
        work.check().map_err(|error| artifact_error(&error))?;
        let points = coordinates
            .iter()
            .map(|point| ModelSweepCoordinate {
                binding: point.binding,
                value: point.value,
            })
            .collect::<Vec<_>>();
        let bundle = self
            .source
            .prepare_candidate(
                &points,
                &Options {
                    model_target: self.model_target,
                    power_target: self.power_target,
                    conditioning: ConditioningPolicy::Disabled,
                    ..Options::default()
                },
                &Cancellation::default(),
            )
            .map_err(|error| artifact_error(&error))?;
        let parsed = parse(&bundle, self.auto_gnd)?;
        Ok(PreparedElectricalCandidate {
            coordinates: coordinates.to_vec(),
            parsed,
            waveforms: bundle.waveforms,
            pwl_resistors: bundle.pwl_resistors,
            bsim3: Some(bundle.bsim3),
        })
    }
}

/// Execute a complete current-version prepared bundle and publish one rawfile
/// only after all electrical candidates and frontend requests succeed.
///
/// # Errors
/// Invalid manifest, artifact graph, unbound or unsupported execution metadata,
/// analysis or output failure. There is no ordinary-file admission fallback.
pub fn run_bundle(
    directory: &Path,
    output: &Path,
    auto_gnd: bool,
    format: Option<RawFormat>,
    transient_work_budget: Option<TransientWorkBudget>,
) -> SpiceResult<Report> {
    let work = WorkBudget::default();
    let bundle = read_bundle(directory, &work).map_err(|error| artifact_error(&error))?;
    let parsed = parse(&bundle, auto_gnd)?;
    let Some(source) = &bundle.analysis_plan else {
        if bundle.model_sweep_recipe.is_some() {
            return Err(unsupported(
                "prepared model sweep recipe has no analysis plan",
            ));
        }
        let declarations = declarations(&bundle);
        let (parsed, scope) = prepare_parsed(parsed, declarations)?;
        let mut report = run_native(
            &parsed,
            &scope,
            output,
            format,
            transient_work_budget,
            |config, netlist| config.prepared_circuit(netlist, declarations),
        )?;
        report.deck = directory.to_path_buf();
        return Ok(report);
    };
    let recipe = bundle.model_sweep_recipe.as_deref().map(|recipe| Recipe {
        source: recipe,
        model_target: bundle.model_target,
        power_target: bundle.power_target,
        auto_gnd,
    });
    let title = parsed.netlist.title.clone();
    let identity = parsed.netlist.clone();
    let mut plan = PreparedAnalysisPlan::bind(
        parsed,
        source,
        declarations(&bundle),
        |entry, target| resolve(&bundle, &identity, entry, target),
        recipe
            .as_ref()
            .map(|recipe| recipe as &dyn ModelCandidateRecipe),
        &work,
    )?;
    if let Some(budget) = transient_work_budget {
        plan = plan.with_transient_work_budget(budget);
    }
    execute(&plan, directory, output, &title, format, &work)
}

fn execute(
    plan: &PreparedAnalysisPlan<'_>,
    directory: &Path,
    output: &Path,
    title: &str,
    format: Option<RawFormat>,
    work: &WorkBudget,
) -> SpiceResult<Report> {
    let mut transaction = None;
    let mut plots = Vec::new();
    let mut spool = None;
    let mut names = PlotNames::default();
    let date = now_header();
    plan.run(work, |result| {
        let candidate_format = resolve_format(format, &result.config);
        if transaction.is_none() {
            transaction = Some((
                candidate_format,
                RawFileTransaction::create(
                    output,
                    candidate_format,
                    BinaryByteOrder::LittleEndian,
                )?,
            ));
        }
        let (actual, writer) = transaction
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("missing prepared output transaction"))?;
        if *actual != candidate_format {
            return Err(unsupported(
                "rawfile encoding changes between prepared candidates",
            ));
        }
        let mut entry = names.analysis(
            result.entry_index,
            result.kind,
            result.plots.len(),
            result.retains_bias,
        );
        entry.last_of_kind = true;
        let routes = OutputRoutes::new(
            std::slice::from_ref(&entry),
            &result.output.output,
            &result.output.measurements,
            &result.output.fourier,
        )?;
        let planned = routes.plan_outputs(&entry);
        let scope = result.config.params().ok_or_else(|| {
            SpiceError::circuit("prepared candidate has no output parameter scope")
        })?;
        let mut sink = BatchOutput {
            planned: &planned,
            next: 0,
            active: None,
            reports: &mut plots,
            title,
            date: &date,
            writer,
            spool: &mut spool,
            output,
            scope,
            fourier_settings: result.config.fourier_settings(),
        };
        for plot in result.plots {
            sink.complete(plot)?;
        }
        sink.finish()?;
        if !result.graph_measurements.is_empty() {
            let report = plots
                .last_mut()
                .ok_or_else(|| unsupported("missing graph measurement report"))?;
            report.measurements.extend(result.graph_measurements);
            report.measured = Some(crate::analysis::measure::to_text(&report.measurements));
        }
        Ok(())
    })?;
    let (format, writer) = transaction
        .ok_or_else(|| SpiceError::circuit("prepared plan produced no analysis results"))?;
    if let Some(spool) = &mut spool {
        spool.flush()?;
    }
    writer.publish()?;
    Ok(Report {
        deck: directory.to_path_buf(),
        title: title.trim().to_owned(),
        output: output.to_path_buf(),
        format,
        plots,
        spool,
    })
}
