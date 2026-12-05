//! Independent ngspice 47 witnesses for lexical declaration and occurrence identity.
use std::{collections::BTreeMap, path::Path};

use ngspice_rs::{
    analysis::RunConfig,
    devices::subckt::{SubcircuitLimits, expand_subcircuits},
    netlist::{Parser, elaborate, source::parse_deck_text},
};
use serde_json::{Value, from_value};

struct Witness {
    case: String,
    deck: String,
    accepted: bool,
    values: BTreeMap<String, f64>,
    models: Vec<String>,
    devices: Vec<String>,
    selected: BTreeMap<String, String>,
    passive: Option<(String, String, String, f64)>,
}

impl Witness {
    fn from_json(mut value: Value) -> Self {
        Self {
            case: from_value(value["case"].take()).unwrap(),
            deck: from_value(value["deck"].take()).unwrap(),
            accepted: from_value(value["accepted"].take()).unwrap(),
            values: from_value(value["values"].take()).unwrap(),
            models: value
                .get_mut("models")
                .map_or_else(Vec::new, |v| from_value(v.take()).unwrap()),
            devices: value
                .get_mut("devices")
                .map_or_else(Vec::new, |v| from_value(v.take()).unwrap()),
            passive: value
                .get_mut("passive")
                .map(|v| from_value(v.take()).unwrap()),
            selected: value
                .get_mut("selected")
                .map_or_else(BTreeMap::new, |v| from_value(v.take()).unwrap()),
        }
    }
}

fn qualify(w: &Witness) -> anyhow::Result<()> {
    let source = parse_deck_text(Path::new("lexical.cir"), &w.deck);
    let netlist = Parser::new().parse_deck(&source)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    if !w.models.is_empty() || !w.devices.is_empty() || w.passive.is_some() {
        let literal = elaborate::literalize(&netlist)?;
        let expanded = expand_subcircuits(
            &literal.netlist,
            &literal.scope,
            SubcircuitLimits::default(),
        )?;
        if let Some((device, model, parameter, expected)) = &w.passive {
            let actual_model = expanded
                .devices
                .iter()
                .find(|d| d.name == *device)
                .and_then(|d| d.model.as_deref());
            anyhow::ensure!(
                actual_model == Some(model.as_str()),
                "{device}: expected model {model}, found {actual_model:?}"
            );
            anyhow::ensure!(
                expanded.models.iter().any(|m| m.name == *model),
                "missing model {model}"
            );
            let actual = circuit
                .device(device)
                .ok_or_else(|| anyhow::anyhow!("missing device {device}"))?
                .observation_parameter(parameter, &config.context().model_context())?
                .ok_or_else(|| anyhow::anyhow!("missing {device}[{parameter}]"))?;
            anyhow::ensure!(
                (actual - expected).abs() <= expected.abs() * 1e-14,
                "{device}[{parameter}]: expected {expected:e}, found {actual:e}"
            );
        }
        for model in &w.models {
            anyhow::ensure!(
                expanded.models.iter().any(|m| &m.name == model),
                "missing model {model}"
            );
        }
        for device in &w.devices {
            anyhow::ensure!(
                expanded.devices.iter().any(|d| &d.name == device),
                "missing device {device}"
            );
        }
    }
    for (device, model) in &w.selected {
        let actual = circuit.device(device).and_then(|d| d.model_name());
        anyhow::ensure!(
            actual == Some(model.as_str()),
            "{device}: expected {model}, found {actual:?}"
        );
    }
    let plot = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())?;
    for (name, expected) in &w.values {
        let actual = plot
            .value(name, 0)
            .ok_or_else(|| anyhow::anyhow!("missing {name}"))?
            .re;
        // MOS witnesses use the physical-model conformance scale; resistor
        // and controlled-source hierarchy witnesses are linear identities.
        let tolerance = if w.case.starts_with("mos/")
            || w.case.contains("retained-suffix-nmos")
            || w.case.contains("retained-suffix-d-")
        {
            expected.abs().mul_add(2e-6, 1e-12)
        } else {
            expected.abs().mul_add(1e-12, 1e-13)
        };
        anyhow::ensure!(
            (actual - expected).abs() <= tolerance,
            "{name}: expected {expected:e}, found {actual:e}"
        );
    }
    Ok(())
}

#[test]
fn lexical_declarations_match_independent_expansion_and_operating_points() {
    let records: Vec<Value> =
        serde_json::from_str(include_str!("fixtures/lexical_models/ngspice47.json")).unwrap();
    let witnesses: Vec<_> = records.into_iter().map(Witness::from_json).collect();
    let mut failures = Vec::new();
    for w in &witnesses {
        match (w.accepted, qualify(w)) {
            (true, Err(error)) => failures.push(format!("{}: {error:#}", w.case)),
            (false, Ok(())) => failures.push(format!("{}: unexpectedly accepted", w.case)),
            _ => {}
        }
    }
    assert_eq!(witnesses.len(), 261);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn passive_source_retention_matches_independent_native_witnesses() {
    let records: Vec<Value> = serde_json::from_str(include_str!(
        "fixtures/lexical_models/passive-retention-ngspice47.json"
    ))
    .unwrap();
    let witnesses: Vec<_> = records.into_iter().map(Witness::from_json).collect();
    let mut failures = Vec::new();
    for w in &witnesses {
        match (w.accepted, qualify(w)) {
            (true, Err(error)) => failures.push(format!("{}: {error:#}", w.case)),
            (false, Ok(())) => failures.push(format!("{}: unexpectedly accepted", w.case)),
            _ => {}
        }
    }
    assert_eq!(witnesses.len(), 30);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn dormant_physical_pruning_does_not_hide_prepared_manifest_markers() {
    let source = parse_deck_text(
        Path::new("prepared-marker.cir"),
        "marker witness\n.model unused prepared_bsim3_v1\nv1 in 0 1\nr1 in 0 1k\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&source).unwrap();
    let error = RunConfig::from_netlist(&netlist)
        .and_then(|config| config.circuit(&netlist))
        .unwrap_err();
    assert!(
        error.to_string().contains("unused prepared BSIM3 marker"),
        "{error}"
    );
}

#[test]
fn nested_prepared_waveforms_bind_full_lexical_identity_and_occurrence_parameters() {
    use model_normalize_ngspice::waveform::{
        Period, PreparedWaveform, PulseEdges, PulseSpec, WaveformSpec,
    };
    use ngspice_rs::devices::{Limit, subckt::PreparedDeclarations};

    let source = parse_deck_text(
        Path::new("nested-prepared.cir"),
        "prepared scope\n\
         .subckt outer a b height=1\n\
         .subckt inner p n\nv1 p n 0\n.ends inner\n\
         xi a b inner\n.ends outer\n\
         .subckt sibling p n\n.subckt inner a b\nv1 a b 0\n.ends inner\n\
         xi p n inner\n.ends sibling\n\
         x1 out1 0 outer height=2\nx2 out2 0 outer height=3\n\
         x3 out3 0 sibling\nr1 out1 0 1k\nr2 out2 0 1k\nr3 out3 0 1k\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&source).unwrap();
    let declaration = PreparedWaveform {
        artifact: "nested-prepared.cir".into(),
        scope: vec!["outer".into(), "inner".into()],
        source: "v1".into(),
        spec: WaveformSpec::Pulse(PulseSpec {
            first: "0".into(),
            second: "{height}".into(),
            period: Period::Seconds("1m".into()),
            delay: "0".into(),
            hold_before_delay: "0".into(),
            edges: PulseEdges::Rectangular { duty: "0.5".into() },
        }),
        dc_override: None,
        idle_in_pop: "0".into(),
    };
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config
        .prepared_circuit(
            &netlist,
            PreparedDeclarations {
                waveforms: std::slice::from_ref(&declaration),
                ..Default::default()
            },
        )
        .unwrap();
    let system = circuit.linear_system().unwrap();
    assert_eq!(system.sources.len(), 3);
    for (name, expected) in [
        ("v.x1.v.xi.v1", 2.),
        ("v.x2.v.xi.v1", 3.),
        ("v.x3.v.xi.v1", 0.),
    ] {
        let source = system
            .sources
            .iter()
            .find(|source| source.name.as_str() == name)
            .unwrap();
        assert_eq!(
            source.waveform.value_at(0., Limit::Right).unwrap(),
            expected,
            "{name}"
        );
    }
}

#[test]
fn nested_prepared_resistors_bind_only_the_matching_source_definition() {
    use model_normalize_ngspice::pwl_resistor::{Axis, Knot, NativeBinding, PreparedPwlResistor};
    use ngspice_rs::devices::subckt::PreparedDeclarations;

    let source = parse_deck_text(
        Path::new("nested-law.cir"),
        "prepared resistor scope\n\
         .subckt outer a b\n.subckt inner p n\nb1 p n i={0}\n.ends inner\n\
         xi a b inner\n.ends outer\n\
         .subckt sibling p n\n.subckt inner a b\nb1 a b i={0}\n.ends inner\n\
         xi p n inner\n.ends sibling\n\
         v1 out1 0 1\nv2 out2 0 2\nv3 out3 0 3\n\
         x1 out1 0 outer\nx2 out2 0 outer\nx3 out3 0 sibling\n.op\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&source).unwrap();
    let declaration = PreparedPwlResistor {
        artifact: "nested-law.cir".into(),
        scope: vec!["outer".into(), "inner".into()],
        device: "r1".into(),
        positive: "p".into(),
        negative: "n".into(),
        axis: Axis::Voltage,
        knots: vec![
            Knot {
                voltage: 0.,
                current: 0.,
            },
            Knot {
                voltage: 1.,
                current: 0.002,
            },
        ],
        initial_segment: None,
        binding: NativeBinding::CurrentLaw {
            source: "b1".into(),
        },
        series_sensor: None,
    };
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config
        .prepared_circuit(
            &netlist,
            PreparedDeclarations {
                pwl_resistors: std::slice::from_ref(&declaration),
                ..Default::default()
            },
        )
        .unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut circuit, &config.context())
        .unwrap();
    for (name, expected) in [("i(v1)", -0.002), ("i(v2)", -0.004), ("i(v3)", 0.)] {
        let actual = plot.value(name, 0).unwrap().re;
        assert!((actual - expected).abs() <= 1e-12, "{name}: {actual:e}");
    }
}

#[test]
fn candidate_rebinding_preserves_active_colon_collision_order() {
    use ngspice_rs::{
        analysis::{AnalysisInput, optimization::parameters::CircuitParameterPlan},
        netlist::eval::EvalBudget,
        primitives::AnalysisKind,
    };
    for early in [true, false] {
        let local = ".subckt outer a b\n.model dm r(r=1k)\nr1 a b dm\n.ends outer\n";
        let root = ".model x1:dm r(r={1000*x})\n";
        let instances =
            "v1 in 0 10\nx1 in out outer\nr2 out 0 1k\nr3 in other x1:dm\nr4 other 0 1k\n";
        let body = if early {
            format!("{root}{local}{instances}")
        } else {
            format!("{local}{instances}{root}")
        };
        let source = parse_deck_text(
            Path::new("candidate-lexical.cir"),
            &format!("candidate witness\n.param x=2\n{body}.op\n.end\n"),
        );
        let netlist = Parser::new().parse_deck(&source).unwrap();
        let plan = CircuitParameterPlan::new(netlist, &["x"]).unwrap();
        let mut candidate = plan.session().unwrap();
        for x in [2., 4., 2.] {
            candidate.update(&[x], &mut EvalBudget::default()).unwrap();
            let context = candidate.analysis_context();
            let plot = AnalysisInput::new(AnalysisKind::OperatingPoint)
                .resolve()
                .unwrap()
                .run(candidate.circuit_mut(), &context)
                .unwrap();
            let expected = if early { 10. / (1. + x) } else { 5. };
            for name in ["v(out)", "v(other)"] {
                let actual = plot.value(name, 0).unwrap().re;
                assert!((actual - expected).abs() <= 1e-12, "{name}: {actual:e}");
            }
        }
    }
}
