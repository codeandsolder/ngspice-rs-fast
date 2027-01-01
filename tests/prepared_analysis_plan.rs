//! Exercise the actual producer/solver analysis artifact boundary.

use ngspice_conformance::arithmetic as oracle_math;

use std::fs;

use model_analysis_plan::sweep::SweepTarget;
use model_preprocess_command::WorkBudget;
use ngspice_rs::analysis::prepared_plan::{NativeTarget, PreparedAnalysisPlan};
use ngspice_rs::devices::subckt::PreparedDeclarations;
use ngspice_rs::netlist::{Parser, SourceLimits, ast::Netlist};
use ngspice_rs::primitives::{SpiceError, SpiceResult};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Request, SourceInput, prepare,
};

fn produce(
    text: &str,
    format: InputFormat,
) -> anyhow::Result<(tempfile::TempDir, PreparedBundle, Netlist)> {
    let dir = tempfile::tempdir()?;
    let original = dir.path().join("source.sp");
    fs::write(&original, text)?;
    let bundle = prepare(
        &Request {
            format,
            input: SourceInput::File(original),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    let netlist = Parser::new()
        .parse_prepared_artifacts(&bundle, SourceLimits::default())?
        .netlist;
    Ok((dir, bundle, netlist))
}

fn resolve(_: &model_analysis_plan::PlanEntry, target: &SweepTarget) -> SpiceResult<NativeTarget> {
    match target {
        SweepTarget::Parameter { name } => Ok(NativeTarget::Parameter(name.clone())),
        SweepTarget::Temperature => Ok(NativeTarget::Temperature),
        SweepTarget::Source { name } => Ok(NativeTarget::Source(name.clone())),
        _ => Err(SpiceError::circuit(
            "no explicit test mapping for source target",
        )),
    }
}

fn declarations(bundle: &PreparedBundle) -> PreparedDeclarations<'_> {
    PreparedDeclarations {
        waveforms: &bundle.waveforms,
        pwl_resistors: &bundle.pwl_resistors,
        bsim3: Some(&bundle.bsim3),
    }
}

#[test]
fn hspice_nested_transient_rebinds_timing_and_keeps_source_order() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Nested source timing\n.param duration=10n\nv1 in 0 1\nr1 in out 1k\nc1 out 0 1p\n.tran 1n 'duration' 2n 30n START=12n SWEEP duration LIN 3 10n 20n SWEEP TEMP 25 75 25\n.option DELMAX=.25n INTERP=1\n.end\n",
        InputFormat::HspiceDeck,
    )?;
    let source = bundle.analysis_plan.as_ref().unwrap();
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        source,
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        assert_eq!(result.ordinal, count);
        assert_eq!(result.entry_index, 0);
        let duration = (oracle_math::add_product(
            10.,
            5.,
            oracle_math::exact_integer(count % 3).expect("reference integer fits binary64"),
        )) * 1e-9;
        let temp = oracle_math::add_product(
            25.,
            25.,
            oracle_math::exact_integer(count / 3).expect("reference integer fits binary64"),
        );
        assert!((result.coordinates[0].value - duration).abs() < 1e-22);
        assert!((result.coordinates[1].value - temp).abs() < 1e-12);
        let plot = &result.plots[0];
        let time = plot
            .column("time")
            .unwrap()
            .iter()
            .map(|value| value.re)
            .collect::<Vec<_>>();
        assert!(time[0] >= 12e-9 - 1e-22);
        assert!((time.last().unwrap() - 30e-9).abs() < 1e-22);
        assert_eq!(
            time.iter().any(|&value| (value - duration).abs() < 1e-22),
            (duration >= 12e-9)
        );
        assert!(
            plot.column("v(out)")
                .unwrap()
                .iter()
                .all(|value| (value.re - 1.).abs() < 1e-8)
        );
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 9);
    Ok(())
}

#[test]
fn ltspice_step_rebinds_electrical_parameter_and_dc_continuation() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Independent and continuation\n.param r=1k\nv1 in 0 1\nr1 in 0 {r}\n.step param r list 1k 2k\n.dc v1 0 2 1\n.end\n",
        InputFormat::LtspiceDeck,
    )?;
    let source = bundle.analysis_plan.as_ref().unwrap();
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        source,
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let r = result.coordinates[0].value;
        let plot = &result.plots[0];
        for (index, voltage) in [0., 1., 2.].into_iter().enumerate() {
            assert!((plot.value("v(in)", index).unwrap().re - voltage).abs() < 1e-12);
            assert!((plot.value("i(v1)", index).unwrap().re + voltage / r).abs() < 1e-12);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 2);
    Ok(())
}

#[test]
fn unresolved_source_automatic_integration_is_not_replaced_by_native_guess() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Automatic ceiling\nv1 in 0 1\nr1 in 0 1k\n.tran 1n 10n\n.end\n",
        InputFormat::HspiceDeck,
    )?;
    let source = bundle.analysis_plan.as_ref().unwrap();
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        source,
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut emitted = false;
    let error = plan
        .run(&work, |_| {
            emitted = true;
            Ok(())
        })
        .unwrap_err();
    assert!(!emitted);
    assert!(
        error
            .to_string()
            .contains("automatic source integration ceiling"),
        "{error}"
    );
    Ok(())
}

#[test]
fn hspice_nested_ac_binds_shared_device_parameters_and_temperature() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Nested AC\n.param r=1k\nv1 in 0 0 AC 1\nr1 in out {r}\nr2 out 0 {r}\nc1 out 0 1u\n.ac LIN 3 1k 3k SWEEP r LIN 2 1k 2k SWEEP TEMP 25 75 50\n.end\n",
        InputFormat::HspiceDeck,
    )?;
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        bundle.analysis_plan.as_ref().unwrap(),
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let r = 1000. * f64::from(1 + count % 2);
        assert!((result.coordinates[0].value - r).abs() < 1e-12);
        assert!(
            (result.coordinates[1].value
                - (oracle_math::add_product(25., 50., f64::from(count / 2))))
            .abs()
                < 1e-12
        );
        check_rc(&result.plots[0], r);
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 4);
    Ok(())
}

fn check_rc(plot: &ngspice_rs::analysis::Plot, resistance: f64) {
    let f = plot.column("frequency").unwrap();
    assert_eq!(f.len(), 3);
    for (index, frequency) in f.iter().enumerate() {
        let x = std::f64::consts::TAU * frequency.re * 1e-6 * resistance;
        let actual = plot.value("v(out)", index).unwrap();
        assert!((actual.re - 2. / (oracle_math::add_product(4., x, x))).abs() < 1e-10);
        assert!((actual.im + x / (oracle_math::add_product(4., x, x))).abs() < 1e-10);
    }
}

#[test]
fn native_typed_ac_axes_recompute_temperature_sensitive_shared_model() -> anyhow::Result<()> {
    use model_analysis_plan::{
        AnalysisKind, Directive, Disposition,
        sweep::{Cardinality, CoordinateLaw, CoordinateOrder, SweepAxis, SweepExecution},
    };
    let source = native_deck(
        "Thermal AC\n.param r=1k\nv1 in 0 0 AC 1\nr1 in out rm {r}\nr2 out 0 rm {r}\n.model rm r(tc1=0.01 tnom=25)\nc1 out 0 1u\n.end\n",
    )?;
    let mut plan = structural_plan(SweepTarget::Parameter { name: "r".into() }, &["1k"]);
    let entry = &mut plan.entries[0];
    entry.command = ".AC".into();
    entry.statement = "Typed thermal AC witness".into();
    entry.disposition = Disposition::NativeRequest;
    entry.directive = Directive::Analysis {
        analysis: AnalysisKind::Ac,
        arguments: ["lin", "3", "1k", "3k"].map(str::to_owned).to_vec(),
        uic: false,
    };
    entry.independent_axes = [
        (SweepTarget::Parameter { name: "r".into() }, ["1k", "2k"]),
        (SweepTarget::Temperature, ["25", "75"]),
    ]
    .into_iter()
    .map(|(target, values)| SweepAxis {
        target,
        law: CoordinateLaw::List {
            values: values.map(str::to_owned).to_vec(),
        },
        execution: SweepExecution::Independent,
        order: CoordinateOrder::Declared,
        cardinality: Cardinality::Nonempty,
    })
    .collect();
    let work = WorkBudget::default();
    let bound = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(source),
        &plan,
        PreparedDeclarations::default(),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    bound.run(&work, |result| {
        let r = 1000. * f64::from(1 + count % 2);
        let temperature = oracle_math::add_product(25., 50., f64::from(count / 2));
        assert!((result.coordinates[0].value - r).abs() < 1e-12);
        assert!((result.coordinates[1].value - temperature).abs() < 1e-12);
        check_rc(
            &result.plots[0],
            r * (oracle_math::add_product(1., 0.01, temperature - 25.)),
        );
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 4);
    Ok(())
}

#[test]
fn source_initialization_cannot_be_omitted_or_bound_for_the_wrong_analysis() -> anyhow::Result<()> {
    use ngspice_rs::analysis::prepared_plan::initialization_selection;
    use ngspice_rs::netlist::prepared_initialization::PreparedInitialConditions;
    use ngspice_rs::primitives::AnalysisKind;
    let (_dir, bundle, mut netlist) = produce(
        include_str!("fixtures/passive-ic/analysis-op.net"),
        InputFormat::SimetrixDeck,
    )?;
    let source = bundle.analysis_plan.as_ref().unwrap();
    let work = WorkBudget::default();
    assert!(
        PreparedAnalysisPlan::bind(
            ngspice_rs::netlist::ParsedDeck::electrical_only(netlist.clone()),
            source,
            declarations(&bundle),
            resolve,
            None,
            &work
        )
        .is_err()
    );
    PreparedInitialConditions::attach(
        &mut netlist,
        bundle.initial_conditions.clone().unwrap(),
        [(AnalysisKind::Ac, false)],
    )?;
    assert!(
        PreparedAnalysisPlan::bind(
            ngspice_rs::netlist::ParsedDeck::electrical_only(netlist.clone()),
            source,
            declarations(&bundle),
            resolve,
            None,
            &work
        )
        .is_err()
    );
    PreparedInitialConditions::attach(
        &mut netlist,
        bundle.initial_conditions.clone().unwrap(),
        initialization_selection(source)?,
    )?;
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        source,
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let plot = &result.plots[0];
        for (name, expected) in [
            ("v(cp)", 7.8125),
            ("v(cn)", 4.375),
            ("v(lp)", -19.999_999_8),
        ] {
            assert!((plot.value(name, 0).unwrap().re - expected).abs() < 1e-5);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 1);
    Ok(())
}

fn structural_plan(target: SweepTarget, values: &[&str]) -> model_analysis_plan::AnalysisPlan {
    use model_analysis_plan::{
        AnalysisDialect, AnalysisPlan, Directive, DirectiveOrigin, Disposition, PlanEntry,
        PlanKind,
        sweep::{Cardinality, CoordinateLaw, CoordinateOrder, SweepAxis, SweepExecution},
    };
    let mut plan = AnalysisPlan::new(
        AnalysisDialect::Native,
        PlanKind::Deck,
        Some("Structural DC".into()),
    );
    plan.entries.push(PlanEntry {
        origin: DirectiveOrigin::Generated {
            artifact: "structural.cir".into(),
            first_line: 1,
            last_line: 1,
        },
        dialect: AnalysisDialect::Native,
        scope: Vec::new(),
        command: ".DC".into(),
        statement: "Typed continuation witness".into(),
        directive: Directive::DcSweep {
            axes: vec![SweepAxis {
                target,
                law: CoordinateLaw::List {
                    values: values.iter().map(|value| (*value).to_owned()).collect(),
                },
                execution: SweepExecution::Continuation,
                order: CoordinateOrder::Declared,
                cardinality: Cardinality::Nonempty,
            }],
        },
        independent_axes: Vec::new(),
        parallelism_hint: None,
        disposition: Disposition::RequiresBinding,
    });
    plan
}

fn native_deck(text: &str) -> SpiceResult<Netlist> {
    use ngspice_rs::netlist::source::parse_deck_text;
    Parser::new().parse_deck(&parse_deck_text(
        std::path::Path::new("structural.cir"),
        text,
    ))
}

#[test]
fn structural_parameter_continuation_retains_switch_hysteresis() -> anyhow::Result<()> {
    let source = native_deck(
        "Structural DC\n.param control=0\nvc c 0 {control}\nvin in 0 1\nr1 in a 1k\ns1 a 0 c 0 sm\n.model sm sw(vt=1 vh=0.5 ron=10 roff=1meg)\n.end\n",
    )?;
    let plan = structural_plan(
        SweepTarget::Parameter {
            name: "control".into(),
        },
        &["0", "1", "2", "1", "1", "0", "1", "2"],
    );
    let work = WorkBudget::default();
    let bound = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(source),
        &plan,
        PreparedDeclarations::default(),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    bound.run(&work, |result| {
        let plot = &result.plots[0];
        let open = 1e6 / 1_001_000.;
        let closed = 10. / 1010.;
        assert_eq!(plot.point_count(), 8);
        assert_eq!(result.continuation_axes.len(), 1);
        assert_eq!(
            &*result.continuation_axes[0].coordinates,
            &[0., 1., 2., 1., 1., 0., 1., 2.]
        );
        for (index, expected) in [open, open, closed, closed, closed, open, open, closed]
            .into_iter()
            .enumerate()
        {
            assert!((plot.value("v(a)", index).unwrap().re - expected).abs() < 1e-10);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 1);
    Ok(())
}

#[test]
fn structural_model_continuation_rebuilds_every_model_use() -> anyhow::Result<()> {
    let source =
        native_deck("Model DC\nv1 in 0 1\nr1 in 0 rm\nr2 in 0 rm\n.model rm r(r=1k)\n.end\n")?;
    let plan = structural_plan(
        SweepTarget::ModelParameter {
            family: Some("r".into()),
            model: "rm".into(),
            parameter: "r".into(),
        },
        &["1k", "2k", "500", "1k"],
    );
    let work = WorkBudget::default();
    let bound = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(source),
        &plan,
        PreparedDeclarations::default(),
        |entry, target| match target {
            SweepTarget::ModelParameter {
                model, parameter, ..
            } => Ok(NativeTarget::Model {
                scope: Vec::new(),
                name: model.clone(),
                parameter: parameter.clone(),
            }),
            _ => resolve(entry, target),
        },
        None,
        &work,
    )?;
    bound.run(&work, |result| {
        let plot = &result.plots[0];
        assert_eq!(plot.point_count(), 4);
        assert_eq!(result.continuation_axes.len(), 1);
        assert_eq!(
            &*result.continuation_axes[0].coordinates,
            &[1000., 2000., 500., 1000.]
        );
        for (index, r) in [1000., 2000., 500., 1000.].into_iter().enumerate() {
            assert!((plot.value("i(v1)", index).unwrap().re + 2. / r).abs() < 1e-12);
            assert!((plot.value("param-sweep", index).unwrap().re - r).abs() < 1e-12);
        }
        Ok(())
    })?;
    Ok(())
}

#[test]
fn hspice_parameter_dc_continuation_inside_independent_sweeps() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Nested DC\n.param drive=0 r=1k\nv1 in 0 {drive}\nr1 in 0 {r}\nr2 in 0 {r}\n.dc drive POI 5 0 1 2 1 0 SWEEP r LIN 2 1k 2k SWEEP TEMP 25 75 50\n.end\n",
        InputFormat::HspiceDeck,
    )?;
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        bundle.analysis_plan.as_ref().unwrap(),
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        assert_eq!(result.ordinal, count);
        let resistance = 1000.
            * oracle_math::exact_integer(1 + count % 2).expect("reference integer fits binary64");
        assert!((result.coordinates[0].value - resistance).abs() < 1e-12);
        assert!(
            (result.coordinates[1].value
                - (oracle_math::add_product(
                    25.,
                    50.,
                    oracle_math::exact_integer(count / 2).expect("reference integer fits binary64")
                )))
            .abs()
                < 1e-12
        );
        assert_eq!(result.continuation_axes.len(), 1);
        assert_eq!(
            &*result.continuation_axes[0].coordinates,
            &[0., 1., 2., 1., 0.]
        );
        let plot = &result.plots[0];
        for (index, voltage) in [0., 1., 2., 1., 0.].into_iter().enumerate() {
            assert!((plot.value("v(in)", index).unwrap().re - voltage).abs() < 1e-12);
            assert!(
                (plot.value("i(v1)", index).unwrap().re + 2. * voltage / resistance).abs() < 1e-12
            );
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 4);
    Ok(())
}

#[test]
fn hspice_nested_ac_uses_level_three_junction_temperature_and_model_rebind() -> anyhow::Result<()> {
    let (_dir, bundle, netlist) = produce(
        "Nested diode AC\n.param isat=1e-14\nv1 a 0 dc .6 ac 1\nd1 a 0 dm area=2\n.model dm D(IS='isat' N=1 CJO=1p)\n.ac LIN 3 1k 3k SWEEP isat LIN 2 1e-14 2e-14 SWEEP TEMP 25 75 50\n.option TNOM=25 RELTOL=1e-10\n.end\n",
        InputFormat::HspiceDeck,
    )?;
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        bundle.analysis_plan.as_ref().unwrap(),
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    // Independent ngspice-47 LEVEL=3 decks at each nominal/actual
    // temperature and saturation-current pair; 1 kHz branch admittance.
    // Use emitted VJ=PHP=0.8 and DCAP=2 (FC=FCS=0), not native defaults.
    let expected = [
        (-1.079_754_939_368_119_4e-2, -1.727_875_959_474_386e-8),
        (-2.159_509_878_636_238_5e-2, -1.727_875_959_474_386e-8),
        (-2.547_261_813_395_175e-1, -1.889_437_189_278_249e-8),
        (-5.094_523_626_780_351e-1, -1.889_437_189_278_249e-8),
    ];
    let mut count = 0;
    plan.run(&work, |result| {
        assert_eq!(result.ordinal, count);
        let (g, b) = expected[count];
        let plot = &result.plots[0];
        assert_eq!(plot.point_count(), 3);
        for (row, factor) in [1., 2., 3.].into_iter().enumerate() {
            let actual = plot.value("i(v1)", row).unwrap();
            assert!(
                (actual.re - g).abs() <= oracle_math::product_add(1e-9, g.abs(), 1e-15),
                "{actual:?} vs {g} at {count}/{row}"
            );
            assert!(
                (oracle_math::sub_product(actual.im, factor, b)).abs()
                    <= oracle_math::product_add(1e-9, (factor * b).abs(), 1e-20),
                "{actual:?} vs {} at {count}/{row}",
                factor * b
            );
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, expected.len());
    Ok(())
}

fn source_model_target(parameter: &str) -> SweepTarget {
    SweepTarget::ModelParameter {
        family: Some("r".into()),
        model: "original".into(),
        parameter: parameter.into(),
    }
}

struct TopologyRecipe {
    wrong_identity: bool,
}

impl ngspice_rs::analysis::prepared_plan::ModelCandidateRecipe for TopologyRecipe {
    fn binding(&self, target: &SweepTarget) -> Option<usize> {
        let SweepTarget::ModelParameter { parameter, .. } = target else {
            return None;
        };
        match parameter.as_str() {
            "rg" => Some(0),
            "load" => Some(1),
            _ => None,
        }
    }

    fn prepare(
        &self,
        coordinates: &[ngspice_rs::analysis::prepared_plan::PreparedModelCoordinate],
        _: &WorkBudget,
    ) -> SpiceResult<ngspice_rs::analysis::prepared_plan::PreparedElectricalCandidate> {
        use ngspice_rs::analysis::prepared_plan::PreparedElectricalCandidate;
        let mut rg = 0.;
        let mut load = 1000.;
        for coordinate in coordinates {
            match coordinate.binding {
                0 => rg = coordinate.value,
                1 => load = coordinate.value,
                _ => return Err(SpiceError::circuit("invalid recipe binding")),
            }
        }
        if rg < 0. || load <= 0. {
            return Err(SpiceError::circuit("invalid physical recipe coordinate"));
        }
        let input = if rg == 0. {
            "v1 out 0 DC 1 AC 1\n".into()
        } else {
            format!("v1 in 0 DC 1 AC 1\nrseries in out {rg}\n")
        };
        let netlist = native_deck(&format!(
            "Physical candidate\n{input}rload out 0 {load}\nc1 out 0 1u\n.end\n"
        ))?;
        let mut identity = coordinates.to_vec();
        if self.wrong_identity {
            identity.clear();
        }
        Ok(PreparedElectricalCandidate {
            coordinates: identity,
            parsed: ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
            waveforms: Vec::new(),
            pwl_resistors: Vec::new(),
            bsim3: None,
        })
    }
}

fn model_axis(parameter: &str, values: &[&str]) -> model_analysis_plan::sweep::SweepAxis {
    use model_analysis_plan::sweep::{
        Cardinality, CoordinateLaw, CoordinateOrder, SweepAxis, SweepExecution,
    };
    SweepAxis {
        target: source_model_target(parameter),
        law: CoordinateLaw::List {
            values: values.iter().map(|value| (*value).to_owned()).collect(),
        },
        execution: SweepExecution::Independent,
        order: CoordinateOrder::Declared,
        cardinality: Cardinality::Nonempty,
    }
}

fn nominal_recipe_deck() -> SpiceResult<Netlist> {
    native_deck("Nominal\nv1 out 0 DC 1 AC 1\nrload out 0 1k\nc1 out 0 1u\n.end\n")
}

#[test]
fn source_model_continuation_reprepares_combined_axes_and_aligns_topology() -> anyhow::Result<()> {
    let mut source = structural_plan(source_model_target("rg"), &["0", "120", "0"]);
    source.entries[0].independent_axes = vec![model_axis("load", &["1k", "2k"])];
    let recipe = TopologyRecipe {
        wrong_identity: false,
    };
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(nominal_recipe_deck()?),
        &source,
        PreparedDeclarations::default(),
        resolve,
        Some(&recipe),
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let load = result.coordinates[0].value;
        let plot = &result.plots[0];
        assert_eq!(result.ordinal, count);
        assert_eq!(plot.point_count(), 3);
        assert_eq!(&*result.continuation_axes[0].coordinates, &[0., 120., 0.]);
        for (index, rg) in [0., 120., 0.].into_iter().enumerate() {
            assert!((plot.value("v(out)", index).unwrap().re - load / (load + rg)).abs() < 1e-10);
            assert!((plot.value("i(v1)", index).unwrap().re + 1. / (load + rg)).abs() < 1e-12);
            assert_eq!(plot.value("v(in)", index).unwrap().re.is_nan(), rg == 0.);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 2);
    Ok(())
}

#[test]
fn source_model_independent_ac_matches_explicit_rc_transfer() -> anyhow::Result<()> {
    use model_analysis_plan::{AnalysisKind, Directive};
    let mut source = structural_plan(source_model_target("rg"), &["0"]);
    let entry = &mut source.entries[0];
    entry.command = ".AC".into();
    entry.directive = Directive::Analysis {
        analysis: AnalysisKind::Ac,
        arguments: ["lin", "3", "100", "300"].map(str::to_owned).to_vec(),
        uic: false,
    };
    entry.independent_axes = vec![
        model_axis("rg", &["0", "120", "0"]),
        model_axis("load", &["1k", "2k"]),
    ];
    let recipe = TopologyRecipe {
        wrong_identity: false,
    };
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(nominal_recipe_deck()?),
        &source,
        PreparedDeclarations::default(),
        resolve,
        Some(&recipe),
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let rg = result.coordinates[0].value;
        let load = result.coordinates[1].value;
        assert_eq!(result.ordinal, count);
        assert_eq!(rg, [0., 120., 0.][count % 3]);
        assert_eq!(load, [1000., 2000.][count / 3]);
        for (index, f) in [100., 200., 300.].into_iter().enumerate() {
            let a = 1. + rg / load;
            let b = std::f64::consts::TAU * f * rg * 1e-6;
            let norm = oracle_math::product_add(a, a, b * b);
            let value = result.plots[0].value("v(out)", index).unwrap();
            assert!((value.re - a / norm).abs() < 1e-10);
            assert!((value.im + b / norm).abs() < 1e-10);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 6);
    Ok(())
}

#[test]
fn source_model_failures_do_not_emit_partial_continuations() -> anyhow::Result<()> {
    let source = structural_plan(source_model_target("rg"), &["0", "120", "-1"]);
    for wrong_identity in [false, true] {
        let recipe = TopologyRecipe { wrong_identity };
        let work = WorkBudget::default();
        let plan = PreparedAnalysisPlan::bind(
            ngspice_rs::netlist::ParsedDeck::electrical_only(nominal_recipe_deck()?),
            &source,
            PreparedDeclarations::default(),
            resolve,
            Some(&recipe),
            &work,
        )?;
        let mut emitted = false;
        let error = plan
            .run(&work, |_| {
                emitted = true;
                Ok(())
            })
            .unwrap_err();
        assert!(!emitted);
        let expected = if wrong_identity {
            "coordinate identity mismatch"
        } else {
            "invalid physical recipe coordinate"
        };
        assert!(error.to_string().contains(expected), "{error}");
    }
    Ok(())
}

#[test]
fn source_model_binding_rejects_unqualified_and_duplicate_axes() -> anyhow::Result<()> {
    use model_analysis_plan::AnalysisDialect;
    let mut source = structural_plan(source_model_target("rg"), &["0", "120"]);
    source.dialect = AnalysisDialect::Pspice;
    source.entries[0].dialect = AnalysisDialect::Pspice;
    let recipe = TopologyRecipe {
        wrong_identity: false,
    };
    let work = WorkBudget::default();
    let error = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(nominal_recipe_deck()?),
        &source,
        PreparedDeclarations::default(),
        resolve,
        None,
        &work,
    )
    .err()
    .unwrap();
    assert!(
        error
            .to_string()
            .contains("requires immutable physical preparation"),
        "{error}"
    );
    source.entries[0].independent_axes = vec![model_axis("rg", &["0"])];
    let error = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(nominal_recipe_deck()?),
        &source,
        PreparedDeclarations::default(),
        resolve,
        Some(&recipe),
        &work,
    )
    .err()
    .unwrap();
    assert!(error.to_string().contains("duplicate"), "{error}");
    Ok(())
}

/// Source-facing test adapter. The execution plan receives only parsed
/// electrical artifacts and typed candidate declarations.
struct ProducerRecipe(ngspice_rs_preprocess::ModelSweepRecipe);

fn parse_producer_candidate(
    bundle: &PreparedBundle,
) -> anyhow::Result<ngspice_rs::netlist::ParsedDeck> {
    use ngspice_rs::analysis::prepared_plan::initialization_selection;
    use ngspice_rs::netlist::prepared_initialization::PreparedInitialConditions;

    let mut deck = Parser::new().parse_prepared_artifacts(bundle, SourceLimits::default())?;
    if let Some(policy) = &bundle.initial_conditions {
        let plan = bundle
            .analysis_plan
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("prepared initialization requires an analysis plan"))?;
        PreparedInitialConditions::attach(
            &mut deck.netlist,
            policy.clone(),
            initialization_selection(plan)?,
        )?;
    }
    Ok(deck)
}

impl ngspice_rs::analysis::prepared_plan::ModelCandidateRecipe for ProducerRecipe {
    fn binding(&self, target: &SweepTarget) -> Option<usize> {
        self.0.binding_index(target)
    }

    fn prepare(
        &self,
        coordinates: &[ngspice_rs::analysis::prepared_plan::PreparedModelCoordinate],
        work: &WorkBudget,
    ) -> SpiceResult<ngspice_rs::analysis::prepared_plan::PreparedElectricalCandidate> {
        use ngspice_rs::analysis::prepared_plan::PreparedElectricalCandidate;
        use ngspice_rs_preprocess::ModelSweepCoordinate;

        work.check()
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
        let coordinates_for_producer = coordinates
            .iter()
            .map(|coordinate| ModelSweepCoordinate {
                binding: coordinate.binding,
                value: coordinate.value,
            })
            .collect::<Vec<_>>();
        let bundle = self
            .0
            .prepare_candidate(
                &coordinates_for_producer,
                &Options::default(),
                &Cancellation::default(),
            )
            .map_err(|error| SpiceError::circuit(format!("{error:#}")))?;
        Ok(PreparedElectricalCandidate {
            coordinates: coordinates.to_vec(),
            parsed: parse_producer_candidate(&bundle)
                .map_err(|error| SpiceError::circuit(format!("{error:#}")))?,
            waveforms: bundle.waveforms,
            pwl_resistors: bundle.pwl_resistors,
            bsim3: Some(bundle.bsim3),
        })
    }
}

fn produce_model_recipe(
    format: InputFormat,
    directives: &str,
) -> anyhow::Result<(PreparedBundle, Netlist, ProducerRecipe)> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("sim.lib");
    fs::write(
        &child,
        r"*#SIMETRIX
.model global NMOS(LEVEL=1 VTO=.6 KP=180u CGSO=100p CGDO=100p)
.subckt cell d g
M1 d g 0 0 global L=2u W=3u
.ends cell
.subckt local d g
.model global NMOS(LEVEL=1 VTO=.6 KP=180u RG=40 CGSO=100p CGDO=100p)
M1 d g 0 0 global L=2u W=3u
.ends local
",
    )?;
    fs::write(
        &root,
        format!(
            r"Mixed model sweep
.inc sim.lib
Vd1 d1 0 2
Vd2 d2 0 2
Vg1 g1 0 DC 1.5 AC 1
Vg2 g2 0 DC 1.5 AC 1
X1 d1 g1 cell
X2 d2 g2 local
{directives}
.end
"
        ),
    )?;
    let bundle = prepare(
        &Request {
            format,
            input: SourceInput::File(root.clone()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    let recipe = bundle
        .model_sweep_recipe
        .as_ref()
        .ok_or_else(|| anyhow::anyhow!("missing model recipe"))?;
    let serialized = serde_json::to_vec(recipe)?;
    let recipe = ProducerRecipe(serde_json::from_slice(&serialized)?);
    let deck = parse_producer_candidate(&bundle)?.netlist;
    fs::remove_file(root)?;
    fs::remove_file(child)?;
    Ok((bundle, deck, recipe))
}

fn explicit_mos_reference(
    rg: f64,
    kp: f64,
    kind: ngspice_rs::primitives::AnalysisKind,
) -> SpiceResult<ngspice_rs::analysis::Plot> {
    use ngspice_rs::analysis::{AnalysisInput, RunConfig};
    use ngspice_rs::primitives::AnalysisKind;
    let (gate, network) = if rg == 0. {
        ("g1", String::new())
    } else {
        ("ga", format!("Rg1 g1 ga {rg}\n"))
    };
    let deck = native_deck(&format!(
        r"Explicit native reference
.temp 27
Vd1 d1 0 2
Vd2 d2 0 2
Vg1 g1 0 DC 1.5 AC 1
Vg2 g2 0 DC 1.5 AC 1
{network}Rg2 g2 gb 40
.model ma NMOS(LEVEL=1 VTO=.6 KP={kp} CGSO=100p CGDO=100p TNOM=27)
.model mb NMOS(LEVEL=1 VTO=.6 KP=180u CGSO=100p CGDO=100p TNOM=27)
M1 d1 {gate} 0 0 ma L=2u W=3u
M2 d2 gb 0 0 mb L=2u W=3u
.end
"
    ))?;
    let config = RunConfig::from_netlist(&deck)?;
    let mut circuit = config.circuit(&deck)?;
    let input = match kind {
        AnalysisKind::Ac => {
            AnalysisInput::with_arguments(kind, ["dec", "3", "1k", "100meg"].map(str::to_owned))
        }
        _ => AnalysisInput::new(kind),
    };
    let mut plots = config
        .plan(input)?
        .run_plots(&mut circuit, &config.context())?;
    assert_eq!(plots.len(), 1);
    Ok(plots.remove(0))
}

fn compare_mos_current(
    actual: &ngspice_rs::analysis::Plot,
    expected: &ngspice_rs::analysis::Plot,
    actual_row: usize,
    expected_row: usize,
    names: [&str; 2],
) {
    for name in names {
        let actual = actual.value(name, actual_row).unwrap();
        let expected = expected.value(name, expected_row).unwrap();
        for (a, e) in [(actual.re, expected.re), (actual.im, expected.im)] {
            assert!(
                (a - e).abs() <= oracle_math::add_product(1e-12, e.abs(), 1e-8),
                "{name}: {a:e} != {e:e}"
            );
        }
    }
}

#[test]
fn actual_serialized_model_recipe_replays_topology_and_local_scope_for_op_and_ac()
-> anyhow::Result<()> {
    use ngspice_rs::primitives::AnalysisKind;
    // The first LTspice STEP is sorted; subsequent axes retain declared order.
    // PSpice instead requires monotonic lists.
    for (format, steps, points) in [
        (
            InputFormat::LtspiceDeck,
            ".step NMOS global(KP) LIST 180u 220u\n.step NMOS global(RG) LIST 0 120 0",
            vec![
                (0., 180e-6),
                (0., 220e-6),
                (120., 180e-6),
                (120., 220e-6),
                (0., 180e-6),
                (0., 220e-6),
            ],
        ),
        (
            InputFormat::PspiceDeck,
            ".step NMOS global(RG) LIST 0 120",
            vec![(0., 180e-6), (120., 180e-6)],
        ),
    ] {
        for (kind, directive, names) in [
            (AnalysisKind::OperatingPoint, ".op", ["i(vd1)", "i(vd2)"]),
            (
                AnalysisKind::Ac,
                ".ac dec 3 1k 100meg",
                ["i(vg1)", "i(vg2)"],
            ),
        ] {
            let (bundle, deck, recipe) =
                produce_model_recipe(format, &format!("{steps}\n{directive}"))?;
            let work = WorkBudget::default();
            let plan = PreparedAnalysisPlan::bind(
                ngspice_rs::netlist::ParsedDeck::electrical_only(deck),
                bundle.analysis_plan.as_ref().unwrap(),
                declarations(&bundle),
                resolve,
                Some(&recipe),
                &work,
            )?;
            let mut count = 0;
            plan.run(&work, |result| {
                let (rg, kp) = points[count];
                assert_eq!(result.ordinal, count);
                for coordinate in &result.coordinates {
                    let SweepTarget::ModelParameter { parameter, .. } = &coordinate.axis.target
                    else {
                        panic!("expected model target")
                    };
                    let expected = if parameter.eq_ignore_ascii_case("RG") {
                        rg
                    } else {
                        kp
                    };
                    assert!((coordinate.value - expected).abs() < 1e-15);
                }
                let expected = explicit_mos_reference(rg, kp, kind)?;
                let actual = &result.plots[0];
                assert_eq!(actual.point_count(), expected.point_count());
                for row in 0..actual.point_count() {
                    compare_mos_current(actual, &expected, row, row, names);
                }
                count += 1;
                Ok(())
            })?;
            assert_eq!(count, points.len());
        }
    }
    Ok(())
}

#[test]
fn actual_model_recipe_combines_pspice_step_and_dc_axes() -> anyhow::Result<()> {
    use ngspice_rs::primitives::AnalysisKind;
    let (bundle, deck, recipe) = produce_model_recipe(
        InputFormat::PspiceDeck,
        ".step NMOS global(KP) LIST 180u 220u\n.dc NMOS global(RG) LIST 0 120",
    )?;
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(deck),
        bundle.analysis_plan.as_ref().unwrap(),
        declarations(&bundle),
        resolve,
        Some(&recipe),
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let kp = [180e-6, 220e-6][count];
        assert!((result.coordinates[0].value - kp).abs() < 1e-15);
        assert_eq!(&*result.continuation_axes[0].coordinates, &[0., 120.]);
        let actual = &result.plots[0];
        assert_eq!(actual.point_count(), 2);
        for (row, rg) in [0., 120.].into_iter().enumerate() {
            let expected = explicit_mos_reference(rg, kp, AnalysisKind::OperatingPoint)?;
            compare_mos_current(actual, &expected, row, 0, ["i(vd1)", "i(vd2)"]);
        }
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 2);
    Ok(())
}

#[test]
fn candidate_frontend_observations_and_scope_are_not_nominal() -> anyhow::Result<()> {
    use ngspice_rs::netlist::eval::EvalBudget;
    use ngspice_rs::primitives::{AnalysisKind, SourceLoc};
    use std::path::Path;

    let (_dir, bundle, _) = produce(
        "Candidate frontend\n.param r=1k\nV1 a 0 2\nR1 a 0 {r}\n.step param r list 1k 2k\n.tran 0 .002 0 .0001\n.end\n",
        InputFormat::LtspiceDeck,
    )?;
    let parsed = Parser::new().parse_text(
        Path::new("deck.cir"),
        "Candidate frontend\n.param r=1k\nV1 a 0 2\nR1 a 0 {r}\n.save @r1[i]\n.measure tran scaled param='r'\n.end\n",
        SourceLimits::default(),
    )?;
    let work = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        parsed,
        bundle.analysis_plan.as_ref().unwrap(),
        declarations(&bundle),
        resolve,
        None,
        &work,
    )?;
    let mut count = 0;
    plan.run(&work, |result| {
        let expected = 1000. * f64::from(count + 1);
        assert_eq!(result.kind, AnalysisKind::Transient);
        assert_eq!(result.output.output.saves.len(), 1);
        assert_eq!(result.output.measurements.len(), 1);
        let location = SourceLoc::new(Path::new("deck.cir").to_path_buf(), 2, 1);
        let value = result
            .config
            .prepared_scalar("r", &location, &mut EvalBudget::default())?;
        assert!((value - expected).abs() < 1e-10);
        let current = result.plots[0].value("@r1[i]", 0).unwrap().re;
        assert!((current - 2. / expected).abs() < 1e-10);
        count += 1;
        Ok(())
    })?;
    assert_eq!(count, 2);
    Ok(())
}

#[test]
fn simetrix_retention_cannot_be_forged_in_prepared_plan() -> anyhow::Result<()> {
    use model_analysis_plan::{Directive, Disposition, retention::RetentionIntent};
    let (_dir, bundle, netlist) = produce(
        "Divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.KEEP out\n.op\n.end\n",
        InputFormat::SimetrixDeck,
    )?;
    // Neither legacy observation arguments nor an authentic-looking typed
    // intent for a different signal may override ".KEEP out".
    let forged = [
        Some(Directive::Observation {
            arguments: vec!["out".to_owned()],
        }),
        Some(Directive::Retention {
            intent: RetentionIntent::parse(".KEEP in")?,
        }),
        None,
    ];
    for directive in forged {
        let mut source = bundle.analysis_plan.clone().unwrap();
        let keep = source
            .entries
            .iter_mut()
            .find(|entry| entry.command == ".KEEP")
            .unwrap();
        if let Some(directive) = directive {
            keep.directive = directive;
        } else {
            keep.disposition = Disposition::Metadata;
        }
        let work = WorkBudget::default();
        let result = PreparedAnalysisPlan::bind(
            ngspice_rs::netlist::ParsedDeck::electrical_only(netlist.clone()),
            &source,
            declarations(&bundle),
            resolve,
            None,
            &work,
        );
        assert!(result.is_err());
    }
    Ok(())
}
