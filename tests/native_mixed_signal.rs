//! Deck-bound mixed-signal execution, checked against Boolean truth tables
//! and explicitly specified receiver and propagation timing.
use std::path::Path;

use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};

fn circuit(body: &str) -> SpiceResult<Circuit> {
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("mixed.cir"),
        &format!("native mixed test\n{body}\n.end\n"),
    ))?;
    Circuit::from_netlist(&deck)
}

fn run(circuit: &mut Circuit, kind: AnalysisKind, args: &[&str]) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, args.iter().copied())
        .resolve()?
        .run(circuit, &AnalysisContext::default())
}

fn output(plot: &Plot, index: usize) -> f64 {
    plot.value("v(out)", index).unwrap().re
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-8, "{actual} != {expected}");
}

#[test]
fn native_truth_tables_and_initial_latch_state() -> SpiceResult<()> {
    for op in 0..7 {
        for a in [false, true] {
            for b in [false, true] {
                for ic in [false, true] {
                    let expected = match op {
                        0 => a && b,
                        1 => a || b,
                        2 => !(a && b),
                        3 => !(a || b),
                        4 => {
                            if b {
                                false
                            } else {
                                a || ic
                            }
                        }
                        5 => {
                            if a {
                                true
                            } else {
                                !b && ic
                            }
                        }
                        _ => {
                            if a == b {
                                ic
                            } else {
                                a
                            }
                        }
                    };
                    let mut c = circuit(&format!(
                        "va a ref {}\nvb b ref {}\nvref ref 0 7\n\
                         a1 %vd[a ref b ref] logic gate\n\
                         .model gate preprocess_logic_event(operation={op} delay=1u ic={} low=2 high=3)\n\
                         a2 logic %vd(out ref) bridge\n\
                         .model bridge preprocess_logic_voltage(out_low=-2 out_high=5)\n\
                         r1 out ref 1k",
                        if a { 4 } else { 0 },
                        if b { 4 } else { 0 },
                        u8::from(ic)
                    ))?;
                    for _ in 0..2 {
                        let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
                        close(output(&plot, 0), if expected { 12. } else { 5. });
                        assert!(c.last_digital_stats().unwrap().evaluations > 0);
                        assert!(c.nodes().get("logic").is_none());
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn equality_initial_receivers_and_inverted_rails() -> SpiceResult<()> {
    let mut c = circuit(
        "va a 0 3\nvb b 0 2\n\
         a1 %v[a b] logic gate\n\
         .model gate preprocess_logic_event(operation=0 low=2 high=3 inverted=[true false] rx_ic=[1 1])\n\
         a2 logic out bridge\n\
         .model bridge preprocess_logic_voltage(out_low=4 out_high=-1)\n\
         r1 out 0 1k",
    )?;
    close(
        output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0),
        -1.,
    );
    assert!(run(&mut c, AnalysisKind::Ac, &["lin", "1", "1", "1"]).is_err());
    Ok(())
}

#[test]
fn source_transient_distinguishes_inertial_and_transport() -> SpiceResult<()> {
    for inertial in [false, true] {
        let mut c = circuit(&format!(
            "va a 0 pwl(0 0 1u 0 1.1u 4 1.4u 4 1.5u 0 4u 0)\n\
             a1 %v[a] logic gate\n\
             .model gate preprocess_logic_event(operation=0 delay=1u inertial={inertial} low=2 high=3)\n\
             a2 logic out bridge\n\
             .model bridge preprocess_logic_voltage(out_low=0 out_high=5)\n\
             r1 out 0 1k"
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["10n", "4u", "0", "10n"])?;
        let mut high_samples = 0;
        for i in 0..plot.point_count() {
            let time = plot.value("time", i).unwrap().re;
            if (2.12e-6..2.42e-6).contains(&time) {
                close(output(&plot, i), if inertial { 0. } else { 5. });
                high_samples += 1;
            } else if time < 2.06e-6 || time > 2.48e-6 {
                close(output(&plot, i), 0.);
            }
        }
        assert!(high_samples > 10);
    }
    Ok(())
}

#[test]
fn nested_formals_keep_digital_ground_names_distinct() -> SpiceResult<()> {
    let mut c = circuit(
        ".subckt gate in state\n\
         a1 %v[in] state gate_model\n\
         .model gate_model preprocess_logic_event(operation=0)\n\
         .ends\n\
         .subckt outer in state\n\
         x1 in state gate\n\
         .ends\n\
         va a 0 4\nvb b 0 0\n\
         xhi a gnd outer\nxlo b 0 outer\n\
         a2 gnd out bridge\na3 0 other bridge\n\
         .model bridge preprocess_logic_voltage(out_low=0 out_high=5)\n\
         r1 out 0 1k\nr2 other 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
    close(output(&plot, 0), 5.);
    close(plot.value("v(other)", 0).unwrap().re, 0.);
    Ok(())
}

#[test]
fn native_logic_matches_independent_reference_matrix() -> SpiceResult<()> {
    let body = include_str!("fixtures/native-logic/matrix.cir");
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("matrix.cir"), body))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "9u", "0", "1n"])?;
    let times: Vec<_> = (0..plot.point_count())
        .map(|i| plot.value("time", i).unwrap().re)
        .collect();
    let mut max_error: f64 = 0.;
    for row in include_str!("fixtures/native-logic/matrix-levels.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        let time: f64 = fields[1].parse().unwrap();
        let expected: f64 = fields[2].parse().unwrap();
        let i = times.partition_point(|t| *t < time).min(times.len() - 1);
        let actual = plot.value(&format!("v({})", fields[0]), i).unwrap().re;
        max_error = max_error.max((actual - expected).abs());
        assert!(
            (actual - expected).abs() < 1e-8,
            "{} at {time}: {actual} != {expected}",
            fields[0]
        );
    }
    let mut max_edge_error: f64 = 0.;
    for op in 0..7 {
        for ic in 0..2 {
            for inv in 0..2 {
                let node = format!("g{op}{ic}{inv}");
                let name = format!("v({node})");
                let expected: Vec<_> = include_str!("fixtures/native-logic/matrix-transitions.csv")
                    .lines()
                    .skip(1)
                    .filter_map(|row| {
                        let fields: Vec<_> = row.split(',').collect();
                        (fields[0] == node).then(|| {
                            (
                                fields[1].parse::<f64>().unwrap(),
                                fields[2].parse::<f64>().unwrap(),
                            )
                        })
                    })
                    .collect();
                let midpoint = 2.113_636_363_636_363_8;
                let actual: Vec<_> = (1..times.len())
                    .filter_map(|i| {
                        let prev = plot.value(&name, i - 1).unwrap().re;
                        let value = plot.value(&name, i).unwrap().re;
                        ((prev > midpoint) != (value > midpoint)).then_some((times[i], value))
                    })
                    .collect();
                assert_eq!(
                    actual.len(),
                    expected.len(),
                    "{node}: actual {actual:?}, expected {expected:?}"
                );
                for ((t, v), (reference_t, reference_v)) in actual.into_iter().zip(expected) {
                    close(v, reference_v);
                    max_edge_error = max_edge_error.max((t - reference_t).abs());
                    assert!(
                        (t - reference_t).abs() <= 2e-9,
                        "{node}: {t} != {reference_t}"
                    );
                }
            }
        }
    }
    eprintln!(
        "reference matrix: maximum settled error {max_error:e} V, transition error {max_edge_error:e} s"
    );
    Ok(())
}

#[test]
fn scoped_arrays_and_typed_port_validation() -> SpiceResult<()> {
    let mut c = circuit(
        ".subckt gate in out params: inv=0 rail=5\n\
         .model logic preprocess_logic_event(operation={inv*0} inverted=[ {inv} ] rx_ic=[ {inv} ] inertial={1-inv})\n\
         .model bridge preprocess_logic_voltage(out_low=0 out_high={rail})\n\
         a1 %v[in] logic_net logic\na2 logic_net out bridge\n.ends\n\
         vin in 0 4\nx1 in out gate inv=0 rail=7\nx2 in other gate inv=1 rail=9\n\
         r1 out 0 1k\nr2 other 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
    close(output(&plot, 0), 7.);
    close(plot.value("v(other)", 0).unwrap().re, 0.);
    for params in [
        "operation=0.5",
        "operation=17",
        "operation=4",
        "delay=-1n",
        "delay_paths=[1n 2n 3n]",
        "delay_gate=[1n 2n]",
        "delay_preset=[1n 2n]",
        "delay_clear=[1n -2n]",
        "delay_paths=[1n 2n 3n 4n 5n -6n]",
        "delay=1n delay_paths=[1n 2n 3n 4n 5n 6n]",
        "low=4 high=3",
        "ic=3",
        "strength=0",
        "strength=3",
        "strength_paths=[1 2]",
        "strength_paths=[0 64 1]",
        "strength=1 strength_paths=[0 1 1]",
        "override_margin=0",
        "override_margin=65",
        "load_resistance=[1 2]",
        "load_resistance=[1 2 -3]",
        "input_capacitance=[1p]",
        "output_capacitance=-1p",
        "async_policy=[1 1 2 2]",
        "async_policy=[1 1 3 2]",
        "inverted=[1 0]",
        "inverted=[2]",
        "rx_ic=[2]",
        "inertial=2",
        "pulse_reject=-1n",
        "inertial=0 pulse_reject=1n",
        "unknown=1",
    ] {
        let result = circuit(&format!(
            "v1 in 0 4\na1 %v[in] net gate\n.model gate preprocess_logic_event({params})\n\
             a2 net out bridge\n.model bridge preprocess_logic_voltage\nr1 out 0 1k"
        ));
        assert!(result.is_err(), "accepted invalid {params}");
    }
    for ports in [
        "%v(in) net",
        "%gd[in 0] net",
        "%v[in] %v(net)",
        "%v[] net",
        "%v[in] net extra",
    ] {
        assert!(
            circuit(&format!(
                "v1 in 0 4\na1 {ports} gate\n.model gate preprocess_logic_event"
            ))
            .is_err(),
            "accepted {ports}"
        );
    }
    assert!(circuit("v1 in 0 4\na1 %v[in] net missing").is_err());
    Ok(())
}

#[test]
fn mixed_resource_limits_and_analog_fast_path() -> SpiceResult<()> {
    use ngspice_rs::devices::{ElaborationLimits, ModelContext, MutualLimits};
    let body = "Mixed limits\nv1 in 0 4\na1 %v[in in in in] net gate\n.model gate preprocess_logic_event\n.end\n";
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("limits.cir"), body))?;
    let result = Circuit::from_netlist_with_limits(
        &deck,
        &ModelContext::default(),
        MutualLimits::default(),
        ElaborationLimits {
            nodes: 3,
            ..ElaborationLimits::default()
        },
    );
    assert!(result.is_err());
    let mut analog = circuit("v1 in 0 pulse(0 1 1u 10n 10n 1u 4u)\nr1 in out 1k\nc1 out 0 1n")?;
    let a = run(&mut analog, AnalysisKind::Transient, &["10n", "4u"])?;
    assert!(analog.last_digital_stats().is_none());
    let b = run(&mut analog, AnalysisKind::Transient, &["10n", "4u"])?;
    assert!(analog.last_digital_stats().is_none());
    assert_eq!(a.point_count(), b.point_count());
    for i in 0..a.point_count() {
        assert_eq!(a.value("time", i), b.value("time", i));
        assert_eq!(a.value("v(out)", i), b.value("v(out)", i));
    }
    Ok(())
}

#[test]
fn native_delay_and_rc_feedback_match_independent_reference() -> SpiceResult<()> {
    let body = include_str!("fixtures/native-logic/pulse.cir");
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("pulse.cir"), body))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "8u", "0", "1n"])?;
    let times: Vec<_> = (0..plot.point_count())
        .map(|i| plot.value("time", i).unwrap().re)
        .collect();
    let mut max_cap_error: f64 = 0.;
    for row in include_str!("fixtures/native-logic/pulse-levels.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        let time: f64 = fields[1].parse().unwrap();
        let expected: f64 = fields[2].parse().unwrap();
        let i = times.partition_point(|t| *t < time).min(times.len() - 1);
        let actual = plot.value(&format!("v({})", fields[0]), i).unwrap().re;
        if fields[0] == "cap" {
            max_cap_error = max_cap_error.max((actual - expected).abs());
            // 1 ns sampling / 1 us RC, plus reference integration error.
            assert!(
                (actual - expected).abs() <= 0.01,
                "cap at {time}: {actual} != {expected}"
            );
        } else {
            close(actual, expected);
        }
    }
    let mut max_edge_error: f64 = 0.;
    for node in ["o1", "o2", "fb"] {
        let name = format!("v({node})");
        let expected: Vec<_> = include_str!("fixtures/native-logic/pulse-transitions.csv")
            .lines()
            .skip(1)
            .filter_map(|row| {
                let f: Vec<_> = row.split(',').collect();
                (f[0] == node).then(|| (f[1].parse::<f64>().unwrap(), f[2].parse::<f64>().unwrap()))
            })
            .collect();
        let actual: Vec<_> = (1..times.len())
            .filter_map(|i| {
                let prev = plot.value(&name, i - 1).unwrap().re;
                let value = plot.value(&name, i).unwrap().re;
                ((prev > 2.5) != (value > 2.5)).then_some((times[i], value))
            })
            .collect();
        assert_eq!(
            actual.len(),
            expected.len(),
            "{node}: actual {actual:?}, expected {expected:?}"
        );
        for ((t, v), (reference_t, reference_v)) in actual.into_iter().zip(expected) {
            close(v, reference_v);
            max_edge_error = max_edge_error.max((t - reference_t).abs());
            assert!(
                (t - reference_t).abs() <= 2e-9,
                "{node}: {t} != {reference_t}"
            );
        }
    }
    eprintln!(
        "delay/feedback: max capacitor error {max_cap_error:e} V, transition error {max_edge_error:e} s"
    );
    Ok(())
}

#[test]
fn mixed_vector_type_changes_inherit_within_group() -> SpiceResult<()> {
    let mut c = circuit(
        "v1 a 0 4\nv2 b ref 4\nv3 c ref 4\nvref ref 0 7\nv4 d 0 4\n\
         a1 %v[a %vd(b ref) (c ref) %v d] bus gate\n\
         .model gate preprocess_logic_event(operation=0)\n\
         a2 bus out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    close(
        output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0),
        5.,
    );
    Ok(())
}

#[test]
fn clocked_and_enabled_logic_match_independent_reference() -> SpiceResult<()> {
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("sequential.cir"),
        include_str!("fixtures/native-logic/sequential.cir"),
    ))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "7u", "0", "1n"])?;
    let times: Vec<_> = (0..plot.point_count())
        .map(|i| plot.value("time", i).unwrap().re)
        .collect();
    let mut nodes = std::collections::BTreeSet::new();
    for row in include_str!("fixtures/native-logic/sequential-levels.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        nodes.insert(fields[0]);
        let time: f64 = fields[1].parse().unwrap();
        let expected: f64 = fields[2].parse().unwrap();
        let index = times.partition_point(|t| *t < time).min(times.len() - 1);
        let actual = plot.value(&format!("v({})", fields[0]), index).unwrap().re;
        assert!(
            (actual - expected).abs() < 1e-8,
            "{} at {time}: {actual} != {expected}",
            fields[0]
        );
    }
    let mut max_edge_error: f64 = 0.;
    for node in nodes {
        let name = format!("v({node})");
        let expected: Vec<_> = include_str!("fixtures/native-logic/sequential-transitions.csv")
            .lines()
            .skip(1)
            .filter_map(|row| {
                let fields: Vec<_> = row.split(',').collect();
                (fields[0] == node).then(|| {
                    (
                        fields[1].parse::<f64>().unwrap(),
                        fields[2].parse::<f64>().unwrap(),
                    )
                })
            })
            .collect();
        let actual: Vec<_> = (1..times.len())
            .filter_map(|i| {
                let prev = plot.value(&name, i - 1).unwrap().re;
                let value = plot.value(&name, i).unwrap().re;
                ((prev > 2.5) != (value > 2.5)).then_some((times[i], value))
            })
            .collect();
        assert_eq!(
            actual.len(),
            expected.len(),
            "{node}: actual {actual:?}, expected {expected:?}"
        );
        for ((time, voltage), (reference_time, reference_voltage)) in
            actual.into_iter().zip(expected)
        {
            close(voltage, reference_voltage);
            max_edge_error = max_edge_error.max((time - reference_time).abs());
            assert!(
                (time - reference_time).abs() <= 2e-9,
                "{node}: {time} != {reference_time}"
            );
        }
    }
    eprintln!("sequential reference: maximum edge error {max_edge_error:e} s");
    Ok(())
}

#[test]
fn clocked_inertial_capture_survives_intervening_receiver_changes() -> SpiceResult<()> {
    // At 1.015 us, D is high. D falls at 1.050 us and the clock falls
    // before the 1.115 us deadline. Neither is a rising sampling edge.
    let mut c = circuit(
        "vd d 0 pwl(0 4 1.04u 4 1.06u 0 4u 0)\n\
         vc clk 0 pulse(0 4 1u 20n 20n 40n 2u)\n\
         a1 %v[d clk] bit ff\n.model ff preprocess_logic_event(operation=11 delay=100n inertial=true)\n\
         a2 bit out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "4u", "0", "1n"])?;
    let mut edges = Vec::new();
    for i in 1..plot.point_count() {
        let before = output(&plot, i - 1);
        let after = output(&plot, i);
        if (before > 2.5) != (after > 2.5) {
            edges.push((plot.value("time", i).unwrap().re, after));
        }
    }
    assert_eq!(edges.len(), 2, "{edges:?}");
    for ((time, voltage), (expected_time, expected_voltage)) in
        edges.into_iter().zip([(1.115e-6, 5.), (3.115e-6, 0.)])
    {
        close(voltage, expected_voltage);
        assert!(
            (time - expected_time).abs() <= 1e-9,
            "{time} != {expected_time}"
        );
    }
    Ok(())
}

#[test]
fn prepared_clocked_hierarchy_preserves_occurrence_initialization_and_complement()
-> anyhow::Result<()> {
    use ngspice_rs::analysis::RunConfig;
    use ngspice_rs_preprocess::{
        Cancellation, CodeModelRuntime, InputFormat, Options, Request, SourceInput, prepare,
    };
    use std::fs;

    let dir = tempfile::tempdir()?;
    let path = dir.path().join("clocked.net");
    fs::write(
        &path,
        r"* prepared clocked state
Vd d 0 5
Vc clk 0 PWL(0 0 1u 0 1.02u 5 2u 5)
X1 a ab d clk CELL
X2 b bb d clk CELL
.INIT X1.!D1=1 X2.!D1=0
.subckt CELL q qb d c
!D1 q qb 0 d c M IC=0
.MODEL M CLK_DFF TH=2.5 HYSTWD=1 VOL=0.5 VOH=4.5 RIN=10Meg ROUT=10 LOGIC=POS TRIG_COND=0_TO_1
.ends CELL
R1 a 0 100
R2 ab 0 100
R3 b 0 100
R4 bb 0 100
.end
",
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::SimplisDeck,
            input: SourceInput::File(path),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    assert_eq!(bundle.required_code_models(), [CodeModelRuntime::Logic]);
    for artifact in bundle.artifacts() {
        fs::write(dir.path().join(&artifact.filename), &artifact.bytes)?;
    }
    let deck = Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?;
    let config = RunConfig::from_netlist(&deck)?;
    let mut c = config.prepared_circuit(
        &deck,
        ngspice_rs::devices::subckt::PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
            bsim3: Some(&bundle.bsim3),
        },
    )?;
    let op =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut c, &config.context())?;
    for (node, rail) in [("a", 4.5), ("ab", 0.5), ("b", 0.5), ("bb", 4.5)] {
        close(op.value(&format!("v({node})"), 0).unwrap().re, rail / 1.1);
    }
    let tran = AnalysisInput::with_arguments(AnalysisKind::Transient, ["1n", "2u", "0", "1n"])
        .resolve()?
        .run(&mut c, &config.context())?;
    for (node, rail) in [("a", 4.5), ("ab", 0.5), ("b", 4.5), ("bb", 0.5)] {
        close(
            tran.value(&format!("v({node})"), tran.point_count() - 1)
                .unwrap()
                .re,
            rail / 1.1,
        );
    }
    assert!(c.last_digital_stats().unwrap().evaluations > 0);
    Ok(())
}

#[test]
fn source_bound_digital_bus_resolves_strength_and_unknown() -> SpiceResult<()> {
    for data in [0, 4] {
        for enable in [0, 4] {
            for pull in [0, 4] {
                let mut c = circuit(&format!(
                    "vdata d 0 {data}\nvenable e 0 {enable}\nvpull p 0 {pull}\n                    a1 %v[d e] bus tri\n.model tri preprocess_logic_event(operation=21 delay_paths=[1n 2n 3n 4n 5n 6n])\n                    a2 %v[p] bus weak\n.model weak preprocess_logic_event(operation=25 strength=1)\n                    a3 %d[bus] direct buf\n.model buf preprocess_logic_event(operation=25)\n                    a4 direct out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
                ))?;
                let expected = if enable == 4 { data } else { pull };
                close(
                    output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0),
                    if expected == 4 { 5. } else { 0. },
                );
                assert!(c.nodes().get("bus").is_none());
                assert!(c.nodes().get("direct").is_none());
            }
        }
    }
    // A disconnected input is unknown, but AND with a decisive zero is
    // still zero. Invert the second digital terminal after net resolution.
    let mut c = circuit(
        "vzero zero 0 0\na1 %v[zero zero] floating tri\n.model tri preprocess_logic_event(operation=21)\n         a2 %v[zero] known buf\n.model buf preprocess_logic_event(operation=25)\n         a3 %d[floating known] result gate\n.model gate preprocess_logic_event(operation=0)\n         a4 %d[floating ~known] uncertain gate\n         a5 result out bridge\na6 uncertain other bridge\n.model bridge preprocess_logic_voltage(out_high=5)\n         r1 out 0 1k\nr2 other 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
    close(output(&plot, 0), 0.);
    close(plot.value("v(other)", 0).unwrap().re, 2.5);
    Ok(())
}

#[test]
fn source_bound_asymmetric_tristate_delivery() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 4\nve en 0 PWL(0 0 1u 0 1002n 4 3u 4 3002n 0 5u 0)\n         vp pull 0 0\n         a1 %v[data en] bus tri\n.model tri preprocess_logic_event(operation=21 delay_paths=[10n 20n 30n 40n 50n 60n])\n         a2 %v[pull] bus weak\n.model weak preprocess_logic_event(operation=25 strength=1)\n         a3 %d[bus] result copy\n.model copy preprocess_logic_event(operation=25)\n         a4 result out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "5u", "0", "10n"])?;
    let edges: Vec<_> = (1..plot.point_count())
        .filter(|&i| (output(&plot, i) > 2.5) != (output(&plot, i - 1) > 2.5))
        .map(|i| (plot.value("time", i).unwrap().re, output(&plot, i)))
        .collect();
    assert_eq!(edges.len(), 2, "{edges:?}");
    // Qualified ADC strict crossing: rising at 3 V, falling at 2 V.
    // The existing one-sided plot convention shows a new voltage at the
    // first sample after the event (within the 10 ns maximum step).
    for ((time, voltage), (at, expected)) in
        edges.into_iter().zip([(1.0615e-6, 5.), (3.041e-6, 0.)])
    {
        close(voltage, expected);
        assert!((time - at).abs() <= 10e-9, "{time:e} != {at:e}");
    }
    Ok(())
}

#[test]
fn source_bound_sequential_timing_policies() -> SpiceResult<()> {
    for (policy, expected) in [(0, None), (1, Some(2.5)), (2, Some(5.))] {
        let mut c = circuit(&format!(
            "vd d 0 PWL(0 0 1u 0 1002n 4 3u 4)\nvc clk 0 PWL(0 0 1050n 0 1052n 4 3u 4)\n\
             a1 %v[d clk] q ff\n.model ff preprocess_logic_event(operation=11 timing_setup=[100n] timing_hold=[0] timing_violation=[{policy} {policy} {policy} {policy} {policy}])\n\
             a2 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
        ))?;
        let result = run(&mut c, AnalysisKind::Transient, &["1n", "3u", "0", "25n"]);
        if let Some(expected) = expected {
            let plot = result?;
            close(output(&plot, plot.point_count() - 1), expected);
            let warnings = c.last_digital_diagnostics();
            assert_eq!(warnings.len(), 1, "{warnings:?}");
            assert_eq!(warnings[0].model.as_ref(), "a1");
            assert_eq!(warnings[0].timing().unwrap().kind, "setup");
            assert_eq!(warnings[0].timing().unwrap().input, 0);
            assert!((warnings[0].timing().unwrap().elapsed - 50e-9).abs() <= 1e-12);
        } else {
            assert!(result.unwrap_err().to_string().contains("setup violation"));
            assert_eq!(c.last_digital_diagnostics(), []);
        }
    }
    Ok(())
}

#[test]
fn powered_digital_output_conductance_and_supply_current() -> SpiceResult<()> {
    for (data, enable, strength, conflict, high, low) in [
        (4, 4, 2, false, 0.01, 0.),
        (0, 4, 2, false, 0., 0.02),
        (4, 4, 1, false, 0.001, 0.),
        (0, 4, 1, false, 0., 0.002),
        (4, 4, 2, true, 0.002, 0.003),
        (4, 0, 2, false, 0., 0.),
    ] {
        let conflicting_driver = if conflict {
            "a4 %v[0] q opposite\n.model opposite preprocess_logic_event(operation=25)"
        } else {
            ""
        };
        let mut c = circuit(&format!(
            "vhi hi 0 7\nvlo lo 0 -2\nvd data 0 {data}\nve en 0 {enable}\n\
             a1 %v[data en] q tri\n.model tri preprocess_logic_event(operation=21 strength={strength})\n\
             a2 q %gd(out hi) high\n.model high preprocess_logic_conductance(conductance=[0 .01 .002 0 .001 .0002 0])\n\
             a3 q %gd(out lo) low\n.model low preprocess_logic_conductance(conductance=[.02 0 .003 .002 0 .0003 0])\n\
             {conflicting_driver}\nrload out 0 1k"
        ))?;
        let expected = 2.0_f64.mul_add(-low, 7. * high) / (high + low + 0.001);
        let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
        close(output(&plot, 0), expected);
        close(plot.value("i(vhi)", 0).unwrap().re, high * (expected - 7.));
        close(plot.value("i(vlo)", 0).unwrap().re, low * (expected + 2.));
    }
    Ok(())
}

#[test]
fn powered_output_reacts_to_strength_only_transitions() -> SpiceResult<()> {
    let mut c = circuit(
        "vhi hi 0 5\nvd data 0 4\nve en 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 4u 0)\n\
         a1 %v[data en] q tri\n.model tri preprocess_logic_event(operation=21)\n\
         a2 %v[data] q pull\n.model pull preprocess_logic_event(operation=25 strength=1)\n\
         a3 q %gd(out hi) drive\n.model drive preprocess_logic_conductance(conductance=[0 .01 0 0 .001 0 0])\n\
         rload out 0 1k\ncload out 0 1n",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "4u", "0", "1n"])?;
    let rise = 1.0015e-6;
    let fall = 2.001e-6;
    let strong = 5. * 0.01 / 0.011;
    let weak = 2.5;
    let at_fall = f64::mul_add(
        weak - strong,
        (-0.011_f64 * (fall - rise) / 1e-9).exp(),
        strong,
    );
    for index in 0..plot.point_count() {
        let time = plot.value("time", index).unwrap().re;
        let expected = if time <= rise {
            weak
        } else if time <= fall {
            f64::mul_add(weak - strong, (-0.011 * (time - rise) / 1e-9).exp(), strong)
        } else {
            (at_fall - weak).mul_add((-0.002 * (time - fall) / 1e-9).exp(), weak)
        };
        assert!(
            (output(&plot, index) - expected).abs() < 0.005,
            "t={time:e}: {} != {expected}",
            output(&plot, index)
        );
    }
    Ok(())
}

#[test]
fn level_specific_strength_and_net_margin() -> SpiceResult<()> {
    // Each high output can disconnect without changing its logical state;
    // a weak high then wins over the open-drain output, but not a low.
    for (input, rank, expected) in [(0, 40, 0.), (4, 40, 5.), (0, 29, 2.5), (0, 26, 5.)] {
        let mut c = circuit(&format!(
            "vd data 0 {input}\n             a1 %v[data] bus open\n.model open preprocess_logic_event(operation=25 strength_paths=[{rank} 0 {rank}] override_margin=3)\n             a2 %v[high] bus pull\n.model pull preprocess_logic_event(operation=25 strength_paths=[29 29 29] override_margin=3)\n             vh high 0 4\na3 bus out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
        ))?;
        close(
            output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0),
            expected,
        );
    }
    let body = "vhi hi 0 4\na1 %v[hi] bus m1\n.model m1 preprocess_logic_event(operation=25 override_margin=3)\n                a2 %v[hi] bus m2\n.model m2 preprocess_logic_event(operation=25 override_margin=4)\n                a3 bus out b\n.model b preprocess_logic_voltage\nrload out 0 1k";
    assert!(
        circuit(body)
            .unwrap_err()
            .to_string()
            .contains("strength margin")
    );
    Ok(())
}

#[test]
fn rank_zero_contention_in_scalar_and_guarded_networks() -> SpiceResult<()> {
    for (competing, margin, rank, expected) in [
        (0, 8, 4, 5.),
        (1, 8, 4, 2.5),
        (1, 8, 8, 5.),
        (1, 64, 63, 2.5),
        (1, 8, 0, 2.5),
    ] {
        for (timing, latent) in [
            ("delay=0", 0),
            ("delay=0", 1),
            ("delay_windows=[0 1n 0 1n]", 0),
            ("delay_windows=[0 1n 0 1n]", 1),
        ] {
            let mut c = circuit(&format!(
                "a1 bus low\n.model low preprocess_logic_constant(ic={latent} strength_paths=[0 0 0] override_margin={margin} zero_rank_competes={competing})\n\
                 a2 bus high\n.model high preprocess_logic_constant(ic=1 strength_paths=[{rank} {rank} {rank}] override_margin={margin} zero_rank_competes={competing})\n\
                 a3 %d[bus] q buf\n.model buf preprocess_logic_event(operation=25 {timing})\n\
                 a4 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
            ))?;
            let actual = output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0);
            assert!(
                (actual - expected).abs() < 1e-8,
                "competing={competing} margin={margin} rank={rank} timing={timing} latent={latent}: {actual} != {expected}"
            );
        }
    }
    Ok(())
}

#[test]
fn explicit_receiver_policy_and_driver_loading_share_event_nets() -> SpiceResult<()> {
    for (rank, expected) in [(16, 0.), (40, 2.5), (63, 5.)] {
        let mut c = circuit(&format!(
            "vd data 0 5\na1 %v(data) %d bus recv\n.model recv preprocess_logic_range(ranges=[0 6 1 {rank}] override_margin=8 zero_rank_competes=1 output_capacitance=2p)\na2 bus low\n.model low preprocess_logic_constant(ic=0 strength_paths=[40 40 40])\na3 bus out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
        ))?;
        close(
            output(&run(&mut c, AnalysisKind::OperatingPoint, &[])?, 0),
            expected,
        );
    }
    let mut c = circuit(
        "vd data 0 PWL(0 0 100n 0 102n 4 200n 4)\n         a1 %v[data] bus gate\n.model gate preprocess_logic_event(operation=25 delay=10n load_resistance=[100 100 0] output_capacitance=2p)\n         a2 %v(data) %d bus receiver\n.model receiver preprocess_logic_range(ranges=[0 5 1 0] output_capacitance=3p)\n         a3 %d bus %gd(loadnode 0) load\n.model load preprocess_logic_conductance(conductance_by_state=[0 1 1 1] input_capacitance=20p)\n         a4 bus out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(
        &mut c,
        AnalysisKind::Transient,
        &["0.1n", "200n", "0", "0.1n"],
    )?;
    let edge = (1..plot.point_count())
        .find(|&i| output(&plot, i) > 2.5)
        .expect("missing loaded output edge");
    let time = plot.value("time", edge).unwrap().re;
    let expected = f64::mul_add(100. * 25e-12, std::f64::consts::LN_2, 111.5e-9);
    assert!(
        (time - expected).abs() <= 0.11e-9,
        "{time:e} != {expected:e}"
    );
    Ok(())
}

#[test]
fn digital_fanout_loading_is_occurrence_based_and_respects_zero_paths() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 PWL(0 0 1u 0 1002n 4 3u 4 3002n 0 5u 0)\n         a1 %v[data] bus driver\n.model driver preprocess_logic_event(operation=25 delay_paths=[10n 0] output_capacitance=2n load_resistance=[100 20 0])\n         a2 %v[data 0] bus off\n.model off preprocess_logic_event(operation=21 output_capacitance=4n)\n         a3 %d[bus bus] q load\n.model load preprocess_logic_event(operation=0 input_capacitance=[3n 5n])\n         a4 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "5u", "0", "1n"])?;
    let expected_rise = f64::mul_add(20. * 14e-9, std::f64::consts::LN_2, 1.0015e-6 + 10e-9);
    let expected_fall = 3.001e-6;
    let edges: Vec<_> = (1..plot.point_count())
        .filter(|&i| (output(&plot, i) > 2.5) != (output(&plot, i - 1) > 2.5))
        .map(|i| (plot.value("time", i).unwrap().re, output(&plot, i)))
        .collect();
    assert_eq!(edges.len(), 2, "{edges:?}");
    for ((time, voltage), (at, expected)) in edges
        .into_iter()
        .zip([(expected_rise, 5.), (expected_fall, 0.)])
    {
        close(voltage, expected);
        assert!((time - at).abs() <= 1e-9, "{time:e} != {at:e}");
    }
    Ok(())
}

#[test]
fn native_propagation_grid_rounds_before_adding_fanout_load() -> SpiceResult<()> {
    for (nominal, load, expected) in [
        (0.5, 0.8, 0.),
        (0.51, 0.4, 1.),
        (1., 0.51, 2.),
        (2., 0.51, 3.),
        (2.5, 0.49, 2.),
        (3.5, 0.49, 4.),
    ] {
        for timing in [
            format!("delay_paths=[{nominal}n {nominal}n]"),
            format!("delay_windows=[{nominal}n {nominal}n {nominal}n {nominal}n]"),
        ] {
            let cap = load * 1e-9 / (100. * std::f64::consts::LN_2);
            let mut c = circuit(&format!(
                "vd data 0 PWL(0 0 100n 0 102n 4 200n 4)\n a1 %v[data] bus driver\n.model driver preprocess_logic_event(operation=25 {timing} delay_grid_frequency=1e9 load_resistance=[100 100 0] output_capacitance={cap:e})\n a2 bus out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
            ))?;
            let plot = run(
                &mut c,
                AnalysisKind::Transient,
                &["0.1n", "200n", "0", "0.1n"],
            )?;
            let edge = (1..plot.point_count())
                .find(|&i| output(&plot, i) > 2.5)
                .expect("missing grid output edge");
            let time = plot.value("time", edge).unwrap().re;
            // Native analog threshold at 3 V is 101.5ns; only the
            // propagation components, not receiver time, are quantized.
            assert!(
                f64::mul_add(101.5 + expected, -1e-9, time).abs() <= 0.11e-9,
                "nominal={nominal} load={load} {timing}: {time}"
            );
        }
    }
    Ok(())
}

#[test]
fn common_clock_reconvergence_has_no_artificial_xor_pulse() -> SpiceResult<()> {
    for stride in [1, 3, 7] {
        for mode in ["inertial=1", "inertial=0"] {
            for guarded in [false, true] {
                let paths = |n: usize| {
                    if guarded {
                        format!("delay_windows=[{n}n {n}n {n}n {n}n]")
                    } else {
                        format!("delay={n}n")
                    }
                };
                let body = format!(
                    "vd data 0 PWL(0 0 .1n 0 .2n 5 21.1n 5 21.2n 0 42n 0)
a1 %v(data) d r
.model r preprocess_logic_range(ranges=[-1 2.5 0 63 2.5 6 1 63] sample_frequency=1e9 sample_stride={stride})
a2 %d[d] a g1
a3 %d[a] b g4
a4 %d[d] c g5
a5 %d[b c] q gx
.model g1 preprocess_logic_event(operation=25 {} delay_grid_frequency=1e9 {mode})
.model g4 preprocess_logic_event(operation=25 {} delay_grid_frequency=1e9 {mode})
.model g5 preprocess_logic_event(operation=25 {} delay_grid_frequency=1e9 {mode})
.model gx preprocess_logic_event(operation=23 {} delay_grid_frequency=1e9 {mode})
a6 q out bridge
a7 b left bridge
a8 c right bridge
.model bridge preprocess_logic_voltage(out_high=5)
r1 out 0 1k
r2 left 0 1k
r3 right 0 1k",
                    paths(1), paths(4), paths(5), paths(0)
                );
                let mut c = circuit(&body)?;
                let plot = run(&mut c, AnalysisKind::Transient, &[".1n", "42n", "0", ".1n"])?;
                let mut high = false;
                for i in 0..plot.point_count() {
                    let left = plot.value("v(left)", i).unwrap().re;
                    let right = plot.value("v(right)", i).unwrap().re;
                    close(left, right);
                    close(output(&plot, i), 0.);
                    high |= left > 2.5;
                }
                assert!(high, "stride={stride}, {mode}, guarded={guarded}");
            }
        }
    }
    Ok(())
}

#[test]
fn sampled_digital_events_preserve_unrelated_capacitor_current() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 PWL(0 0 10.1n 0 20.1n 5 30.1n 5 40.1n 0 50n 0)
rinput data 0 30k
cinput data 0 2p
vhi hi 0 5
a1 %v(data) d r
.model r preprocess_logic_range(ranges=[-1 1.5 0 41 2.5 6 1 41] gap_drive=[2 41] sample_frequency=1e9)
a2 %d[d] q g
.model g preprocess_logic_event(operation=25 delay=1n delay_grid_frequency=1e9 inertial=1)
a3 q %gd(out 0) lo
a4 q %gd(out hi) up
.model lo preprocess_logic_conductance(conductance_by_state=[0 .1 1 1u 2 .01] resistance_duration=[2n 3n 1n 1n 1n 1n] resistance_geometric=1 resistance_clock_frequency=1e9)
.model up preprocess_logic_conductance(conductance_by_state=[0 1u 1 .05 2 .01] resistance_duration=[2n 3n 1n 1n 1n 1n] resistance_geometric=1 resistance_clock_frequency=1e9)
cout out 0 3p
rload out 0 1k",
    )?;
    for step in [".1n", ".01n", ".001n"] {
        let plot = run(&mut c, AnalysisKind::Transient, &[step, "50n", "0", step])?;
        for i in 0..plot.point_count() {
            let time = plot.value("time", i).unwrap().re;
            let slope = if (12e-9..19e-9).contains(&time) {
                5e8
            } else if (32e-9..39e-9).contains(&time) {
                -5e8
            } else {
                continue;
            };
            let voltage = plot.value("v(data)", i).unwrap().re;
            let current = plot.value("i(vd)", i).unwrap().re;
            let expected = -2e-12_f64.mul_add(slope, voltage / 30_000.);
            assert!(
                (current - expected).abs() < 1e-6,
                "step={step}, time={time:e}, current={current:e}, expected={expected:e}"
            );
        }
    }
    Ok(())
}

#[test]
fn short_pulse_direction_reaches_explicit_physical_interface() -> SpiceResult<()> {
    for (operation, base, phase) in [(25, 0., 2.5), (26, 5. * 0.01 / 0.011, 4.)] {
        for (delays, latest) in [
            ("delay=20n", 0.),
            ("delay_windows=[20n 20n 20n 20n]", 0.),
            ("delay_windows=[20n 22n 20n 22n]", 2e-9),
        ] {
            let mut c = circuit(&format!(
                "vhi hi 0 5\nvd data 0 PWL(0 0 1u 0 1002n 4 1008n 4 1010n 0 2u 0)\n             a1 %v[data] q pulse\n.model pulse preprocess_logic_event(operation={operation} {delays} pulse_reject=5n)\n             a2 q %gd(out hi) drive\n.model drive preprocess_logic_conductance(conductance=[0 .01 .003 0 0 0 0 .001 .004 0 0])\n             rload out 0 1k"
            ))?;
            let plot = run(
                &mut c,
                AnalysisKind::Transient,
                &["0.5n", "2u", "0", "0.5n"],
            )?;
            let mut seen = 0;
            for index in 0..plot.point_count() {
                let time = plot.value("time", index).unwrap().re;
                if (1.022e-6 + latest..1.0285e-6).contains(&time) {
                    close(output(&plot, index), phase);
                    seen += 1;
                } else if !(1.021e-6..1.0295e-6 + latest).contains(&time) {
                    close(output(&plot, index), base);
                }
            }
            assert!(seen >= 6, "missing directional pulse samples: {delays}");
        }
    }
    let mut c = circuit(
        "vhi hi 0 5\nvd data 0 PWL(0 0 1u 0 1002n 4 1008n 4 1010n 0 2u 0)\n         a1 %v[data] q pulse\n.model pulse preprocess_logic_event(operation=25 delay=20n pulse_reject=5n)\n         a2 q %gd(out hi) drive\n.model drive preprocess_logic_conductance(conductance=[0 .01 .003 0 0 0 0])\n         rload out 0 1k",
    )?;
    let result = run(&mut c, AnalysisKind::Transient, &["1n", "2u", "0", "1n"]);
    assert!(
        result
            .unwrap_err()
            .to_string()
            .contains("R/F conductance entries")
    );
    Ok(())
}

#[test]
fn source_bound_window_propagates_both_causal_boundaries_to_physical_output() -> SpiceResult<()> {
    let mut c = circuit(
        "vhi hi 0 5\nvd data 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 3u 0)\n\
         a1 %v[data] first bounded\n.model bounded preprocess_logic_event(operation=25 delay_windows=[10n 30n 20n 40n])\n\
         a2 %d[first] q second\n.model second preprocess_logic_event(operation=25 delay_windows=[5n 15n 2n 12n])\n\
         a3 q %gd(out hi) drive\n.model drive preprocess_logic_conductance(conductance=[0 .01 .003 0 0 0 0 .001 .004 0 0])\n\
         rload out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "3u", "0", "1n"])?;
    let rise_min = 1.0015e-6 + 15e-9;
    let rise_max = 1.0015e-6 + 45e-9;
    let fall_min = 2.001e-6 + 22e-9;
    let fall_max = 2.001e-6 + 52e-9;
    let mut samples = [0; 5];
    for index in 0..plot.point_count() {
        let t = plot.value("time", index).unwrap().re;
        if [rise_min, rise_max, fall_min, fall_max]
            .iter()
            .any(|&edge| (t - edge).abs() <= 1.1e-9)
        {
            continue;
        }
        let (region, expected) = if t < rise_min {
            (0, 0.)
        } else if t < rise_max {
            (1, 2.5)
        } else if t < fall_min {
            (2, 5. * 0.01 / 0.011)
        } else if t < fall_max {
            (3, 4.)
        } else {
            (4, 0.)
        };
        close(output(&plot, index), expected);
        samples[region] += 1;
    }
    assert!(samples.iter().all(|&count| count > 10), "{samples:?}");
    Ok(())
}

#[test]
fn ordered_receiver_preserves_range_identity_through_equal_logic_and_differential_reference()
-> SpiceResult<()> {
    let mut c = circuit(
        "vref ref 0 7\n\
         vd data ref PWL(0 1.5 1u 1.5 1.1u 2.5 2u 2.5 2.1u 1.5 3u 1.5 3.1u 4.5 4u 4.5 4.1u 3.5 5u 3.5)\n\
         a1 %vd(data ref) q r\n\
         .model r preprocess_logic_range(ranges=[0 2 0 63 3 5 1 63 1 4 0 63 4 6 3 63] initial_range=0 gap_policy=0)\n\
         a2 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    for _ in 0..2 {
        let plot = run(&mut c, AnalysisKind::Transient, &["5n", "5u", "0", "50n"])?;
        let mut seen = [false; 3];
        for i in 0..plot.point_count() {
            let time = plot.value("time", i).unwrap().re;
            let (region, expected) = if time < 3.07e-6 {
                (0, 0.)
            } else if (3.09e-6..4.04e-6).contains(&time) {
                (1, 2.5)
            } else if time > 4.06e-6 {
                (2, 5.)
            } else {
                continue;
            };
            close(output(&plot, i), expected);
            seen[region] = true;
        }
        assert!(seen.into_iter().all(|value| value));
        assert_eq!(c.last_digital_diagnostics(), []);
    }
    Ok(())
}

#[test]
fn sampled_receiver_rejects_subtick_pulses_and_lands_on_observation_grid() -> SpiceResult<()> {
    for delay in [
        "delay=1n",
        "delay=1n inertial=0",
        "delay_windows=[1n 1n 1n 1n]",
        "delay_windows=[1n 1n 1n 1n] inertial=1",
    ] {
        let mut c = circuit(&format!(
            "vd data 0 PWL(0 0 10.1n 0 10.2n 5 10.4n 5 10.5n 0 20.1n 0 20.2n 5 21.3n 5 21.4n 0 30n 0 31n 5 35n 5 36n 0 40n 0)\n\
             a1 %v(data) d r\n.model r preprocess_logic_range(ranges=[-1 2.5 0 63 2.5 6 1 63] gap_policy=0 sample_frequency=1e9)\n\
             a2 %d[d] q g\n.model g preprocess_logic_event(operation=25 {delay})\n\
             a3 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k\na4 d observed b\nr2 observed 0 1k"
        ))?;
        let plot = run(
            &mut c,
            AnalysisKind::Transient,
            &["0.05n", "40n", "0", "0.2n"],
        )?;
        let mut edges = Vec::new();
        let mut last = None;
        for i in 0..plot.point_count() {
            let values = (plot.value("v(observed)", i).unwrap().re, output(&plot, i));
            if last.is_none_or(|(a, b): (f64, f64)| {
                (values.0 - a).abs() > 1e-8 || (values.1 - b).abs() > 1e-8
            }) {
                edges.push((plot.value("time", i).unwrap().re, values));
                last = Some(values);
            }
        }
        let mut seen = [false; 5];
        for i in 0..plot.point_count() {
            let t = plot.value("time", i).unwrap().re;
            if [22e-9, 23e-9, 32e-9, 37e-9]
                .iter()
                .any(|edge| (t - edge).abs() <= 0.21e-9)
            {
                continue;
            }
            let (region, expected) = if t < 22e-9 {
                (0, 0.)
            } else if t < 23e-9 {
                (1, 5.)
            } else if t < 32e-9 {
                (2, 0.)
            } else if t < 37e-9 {
                (3, 5.)
            } else {
                (4, 0.)
            };
            assert!(
                (output(&plot, i) - expected).abs() < 1e-8,
                "{delay}: t={t:e}, region={region}, out={}, expected={expected}; stats={:?}; edges={edges:?}",
                output(&plot, i),
                c.last_digital_stats()
            );
            seen[region] = true;
        }
        assert!(seen.into_iter().all(|value| value), "{delay}: {seen:?}");
        assert_eq!(c.last_digital_diagnostics(), []);
    }
    Ok(())
}

#[test]
fn ordered_receiver_gap_diagnostics_and_nearest_midpoint_are_transactional() -> SpiceResult<()> {
    use ngspice_rs::analysis::digital::DiagnosticDetail;
    for (policy, expected) in [("gap_policy=1", 5.), ("gap_drive=[2 63]", 2.5)] {
        let mut c = circuit(&format!(
            "vd data 0 PWL(0 -1.5 1u -1.5 2u 0.5 3u 0.5 4u 1.5 5u 1.5)\n\
             a1 %v(data) q r\n.model r preprocess_logic_range(ranges=[-2 -1 0 63 1 2 1 63] {policy})\n\
             a2 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["2n", "5u", "0", "100n"])?;
        for i in 0..plot.point_count() {
            let time = plot.value("time", i).unwrap().re;
            if (2.1e-6..3.9e-6).contains(&time) && time < 3.45e-6 {
                close(output(&plot, i), expected);
            }
            if time > 4.05e-6 {
                close(output(&plot, i), 5.);
            }
        }
        let warnings = c.last_digital_diagnostics();
        let count = if policy == "gap_policy=1" { 2 } else { 1 };
        assert_eq!(warnings.len(), count, "{warnings:?}");
        for record in warnings {
            assert_eq!(record.model.as_ref(), "a1");
            assert!(matches!(record.detail, DiagnosticDetail::RangeGap { .. }));
        }
        assert_eq!(c.last_digital_stats().unwrap().diagnostics, count);
    }
    let mut c = circuit(
        "vd data 0 0\na1 data q r\n.model r preprocess_logic_range(ranges=[-2 -1 0 63 1 2 1 63] gap_policy=0)\n\
         a2 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    assert!(
        run(&mut c, AnalysisKind::OperatingPoint, &[])
            .unwrap_err()
            .to_string()
            .contains("outside all ranges")
    );
    assert_eq!(c.last_digital_diagnostics(), []);
    Ok(())
}

#[test]
fn deck_bound_causal_clock_cancels_common_path_uncertainty() -> SpiceResult<()> {
    use ngspice_rs::analysis::digital::timing::Certainty;
    for (setup, policy, expected, classification) in [
        (9, 2, 5., None),
        (11, 2, 5., Some(Certainty::PossibleViolation)),
        (11, 1, 2.5, Some(Certainty::PossibleViolation)),
        (51, 2, 5., Some(Certainty::DefiniteViolation)),
    ] {
        let mut c = circuit(&format!(
            "vd data 0 PWL(0 0 1u 0 1002n 4 2u 4)\n\
             a0 %v[data] root common\n.model common preprocess_logic_event(operation=25 delay_windows=[15n 30n 15n 30n])\n\
             a1 %d[root] d data_delay\n.model data_delay preprocess_logic_event(operation=25 delay_windows=[10n 30n 10n 30n])\n\
             a2 %d[root] clk clock_delay\n.model clock_delay preprocess_logic_event(operation=25 delay_windows=[40n 60n 40n 60n])\n\
             a3 %d[d clk] q ff\n.model ff preprocess_logic_event(operation=11 delay_windows=[1n 2n 1n 2n] timing_setup=[{setup}n] timing_violation=[{policy} {policy} {policy} {policy} {policy}])\n\
             a4 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k"
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["1n", "2u", "0", "5n"])?;
        close(output(&plot, plot.point_count() - 1), expected);
        let diagnostics = c.last_digital_diagnostics();
        if let Some(classification) = classification {
            assert_eq!(diagnostics.len(), 1, "{diagnostics:?}");
            let timing = diagnostics[0].timing().expect("timing diagnostic");
            assert_eq!((timing.kind, timing.certainty), ("setup", classification));
            assert!((timing.elapsed - 10e-9).abs() < 1e-18);
            assert!((timing.maximum_elapsed - 50e-9).abs() < 1e-18);
        } else {
            assert!(diagnostics.is_empty(), "{diagnostics:?}");
        }
    }
    Ok(())
}

#[test]
fn ranked_electrical_drive_table_distinguishes_intermediate_strengths() -> SpiceResult<()> {
    // All five logic states and each connected rank have explicit
    // electrical values. Keep the receiver's ordinal rank through binding.
    let values = std::iter::once("0".to_owned())
        .chain((1..=63).flat_map(|rank| {
            (0..5).map(move |logic| format!("{}", f64::from(rank * 5 + logic) * 1e-5))
        }))
        .collect::<Vec<_>>()
        .join(" ");
    let mut c = circuit(&format!(
        "vhi hi 0 5\nvd data 0 0\n\
         a1 data q r\n.model r preprocess_logic_range(ranges=[-1 1 1 17])\n\
         a2 q %gd(out hi) b\n.model b preprocess_logic_conductance(conductance_by_rank=[{values}])\n\
         r1 out 0 1k"
    ))?;
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
    let g = 86. * 1e-5;
    close(output(&plot, 0), 5. * g / (g + 0.001));
    Ok(())
}

fn exponential_resistance(from: f64, to: f64, u: f64) -> f64 {
    let w = -(-2. * u.clamp(0., 1.)).exp_m1() / -(-2_f64).exp_m1();
    (to - from).mul_add(w, from)
}

fn geometric_resistance(from: f64, to: f64, u: f64) -> f64 {
    from * (to / from).powf(u.clamp(0., 1.))
}

#[test]
fn resistance_slews_match_analytic_interrupted_waveforms() -> SpiceResult<()> {
    for (selector, blend) in [
        (
            "resistance_shape=2",
            exponential_resistance as fn(f64, f64, f64) -> f64,
        ),
        ("resistance_geometric=1", geometric_resistance),
    ] {
        let mut c = circuit(&format!(
            "vhi hi 0 5\nvd data 0 PWL(0 0 1u 0 1002n 4 1200n 4 1202n 0 2u 0)\n\
         a1 %v[data] q r\n.model r preprocess_logic_event(operation=25)\n\
         a2 q %gd(out hi) b\n.model b preprocess_logic_conductance(conductance=[.01 .001 .002 .01 .001 .002 .0001] resistance_duration=[200n 400n 300n 0 0 0] {selector})\n\
         r1 out 0 1k",
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["2n", "2u", "0", "2n"])?;
        let t0 = 1.0015e-6;
        let t1 = 1.201e-6;
        let mid = blend(100., 1000., (t1 - t0) / 400e-9);
        let mut samples = [0; 4];
        for i in 0..plot.point_count() {
            let t = plot.value("time", i).unwrap().re;
            let (region, r) = if t < t0 {
                (0, 100.)
            } else if t < t1 {
                (1, blend(100., 1000., (t - t0) / 400e-9))
            } else if t < t1 + 200e-9 {
                (2, blend(mid, 100., (t - t1) / 200e-9))
            } else {
                (3, 100.)
            };
            let expected = 5000. / (1000. + r);
            assert!(
                (output(&plot, i) - expected).abs() < 2e-6,
                "{selector}, {t:e}: {} != {expected}",
                output(&plot, i)
            );
            samples[region] += 1;
        }
        assert!(samples.iter().all(|&n| n > 20), "{samples:?}");
    }
    Ok(())
}

#[test]
fn explicit_driver_state_table_bias_override_and_unmodeled_state() -> SpiceResult<()> {
    for (selector, initial) in [("", 100.), ("initial_state=1", 1000.)] {
        let mut c = circuit(&format!(
            "vhi hi 0 5\nvd data 0 PWL(0 0 10n 0 11n 5 20n 5 21n 0 30n 0)\n\
             a1 %v(data) q r\n.model r preprocess_logic_range(ranges=[-1 2.5 0 63 2.5 6 1 17] sample_frequency=1e9)\n\
             a2 q %gd(out hi) b\n.model b preprocess_logic_conductance(conductance_by_state=[0 .01 1 .001] {selector})\n\
             r1 out 0 1k"
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &[".1n", "30n", "0", ".2n"])?;
        for i in 0..plot.point_count() {
            let time = plot.value("time", i).unwrap().re;
            if [11e-9, 21e-9]
                .iter()
                .any(|edge| (time - edge).abs() <= 0.21e-9)
            {
                continue;
            }
            let resistance = if time < 11e-9 {
                initial
            } else if time < 21e-9 {
                1000.
            } else {
                100.
            };
            close(output(&plot, i), 5000. / (1000. + resistance));
        }
    }
    let mut invalid = circuit(
        "vhi hi 0 5\nvd data 0 2\n\
         a1 %v(data) q r\n.model r preprocess_logic_range(ranges=[-1 1 0 63 1 3 2 63 3 6 1 63])\n\
         a2 q %gd(out hi) b\n.model b preprocess_logic_conductance(conductance_by_state=[0 .01 1 .001])\n\
         r1 out 0 1k",
    )?;
    let result = run(&mut invalid, AnalysisKind::OperatingPoint, &[]);
    assert!(
        matches!(result, Err(error) if error.to_string().contains("unmodeled electrical drive state"))
    );
    Ok(())
}

#[test]
fn independent_physical_driver_branches_retain_charge_after_disconnect() -> SpiceResult<()> {
    // Driver occurrences are electrically realized BEFORE resolution.
    // The analog node, not an arbitrary digital latch, retains charge.
    let mut c = circuit(
        "vhi hi 0 5\nvd highdata 0 4\nvl lowdata 0 0\n\
         ve1 e1 0 PWL(0 4 1u 4 1002n 0 12u 0)\n\
         ve2 e2 0 PWL(0 0 6u 0 6002n 4 12u 4)\n\
         a1 %v[highdata e1] highdrv tri\na2 %v[lowdata e2] lowdrv tri\n\
         .model tri preprocess_logic_event(operation=21)\n\
         a3 highdrv %gd(out hi) up\n.model up preprocess_logic_conductance(conductance=[0 .01 0 0 .01 0 0])\n\
         a4 lowdrv %gd(out 0) down\n.model down preprocess_logic_conductance(conductance=[.01 0 0 .01 0 0 0])\n\
         cleak out 0 1n\nrleak out 0 10k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["5n", "12u", "0", "5n"])?;
    let released = 1.001e-6;
    let connected = 6.0015e-6;
    let initial = 5. * 10000. / 10100.;
    let held = initial * (-(connected - released) / 10e-6_f64).exp();
    let mut samples = [0; 3];
    for i in 0..plot.point_count() {
        let t = plot.value("time", i).unwrap().re;
        let (region, expected) = if t < released {
            (0, initial)
        } else if t < connected {
            (1, initial * (-(t - released) / 10e-6).exp())
        } else {
            (2, held * (-(t - connected) / (1e-9 / 0.0101)).exp())
        };
        assert!(
            (output(&plot, i) - expected).abs() <= 0.002_f64.mul_add(expected.abs(), 20e-6),
            "{t:e}: {} != {expected}",
            output(&plot, i)
        );
        samples[region] += 1;
    }
    assert!(samples.iter().all(|&n| n > 20), "{samples:?}");
    Ok(())
}

#[test]
fn bounded_async_paths_are_independent_of_primary_clock_delay() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 0\nvc clk 0 0\n\
         vp p 0 PWL(0 0 1u 0 1002n 4 1500n 4 1502n 0 3u 0)\n\
         vr reset 0 PWL(0 0 2u 0 2002n 4 3u 4)\n\
         a1 %v[data clk p reset] q ff\n.model ff preprocess_logic_event(operation=11 async_policy=[1 1 2 2] delay=0 delay_preset_windows=[10n 20n 30n 40n] delay_clear_windows=[50n 60n 70n 80n])\n\
         a2 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "3u", "0", "1n"])?;
    let boundaries = [1.0115e-6, 1.0215e-6, 2.0715e-6, 2.0815e-6];
    let mut samples = [0; 5];
    for i in 0..plot.point_count() {
        let t = plot.value("time", i).unwrap().re;
        if boundaries.iter().any(|b| (t - b).abs() <= 1.1e-9) {
            continue;
        }
        let region = boundaries.iter().filter(|&&b| t > b).count();
        close(output(&plot, i), [0., 2.5, 5., 2.5, 0.][region]);
        samples[region] += 1;
    }
    assert!(samples.iter().all(|&n| n > 4), "{samples:?}");
    Ok(())
}

#[test]
fn bounded_tristate_uses_declared_impedance_paths() -> SpiceResult<()> {
    let mut c = circuit(
        "vhi hi 0 5\nvd data 0 4\nve en 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 3u 0)\n\
         a1 %v[data en] q tri\n.model tri preprocess_logic_event(operation=21 delay_windows=[1n 2n 3n 4n 5n 6n 7n 8n 9n 10n 11n 12n])\n\
         a2 q %gd(out hi) b\n.model b preprocess_logic_conductance(conductance=[0 .01 .003 0 0 0 0])\nr1 out 0 1k",
    )?;
    let plot = run(
        &mut c,
        AnalysisKind::Transient,
        &["0.1n", "3u", "0", "0.1n"],
    )?;
    let boundaries = [1.0125e-6, 1.0135e-6, 2.008e-6, 2.009e-6];
    let mut samples = [0; 5];
    for i in 0..plot.point_count() {
        let t = plot.value("time", i).unwrap().re;
        if boundaries.iter().any(|b| (t - b).abs() <= 0.11e-9) {
            continue;
        }
        let region = boundaries.iter().filter(|&&b| t > b).count();
        close(
            output(&plot, i),
            [0., 3.75, 5. * 0.01 / 0.011, 3.75, 0.][region],
        );
        samples[region] += 1;
    }
    assert!(samples.iter().all(|&n| n > 4), "{samples:?}");
    Ok(())
}

#[test]
fn causal_descendants_preserve_uncertainty_through_exact_transport_and_zero_delay()
-> SpiceResult<()> {
    // Deliberately declare receivers in reverse signal-flow order.
    // Exact paths need not repeat the bounded timing declaration.
    for inertial in [0, 1] {
        let mut c = circuit(&format!(
            "vd data 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 3u 0)\n\
         a3 %d[middle] q zero\n.model zero preprocess_logic_event(operation=25 delay=0)\n\
         a2 %d[first] middle exact\n.model exact preprocess_logic_event(operation=25 delay_paths=[5n 7n] inertial={inertial})\n\
         a1 %v[data] first bounded\n.model bounded preprocess_logic_event(operation=25 delay_windows=[10n 30n 20n 40n])\n\
         a4 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["1n", "3u", "0", "1n"])?;
        let boundaries = [1.0165e-6, 1.0365e-6, 2.028e-6, 2.048e-6];
        let mut samples = [0; 5];
        for i in 0..plot.point_count() {
            let t = plot.value("time", i).unwrap().re;
            if boundaries.iter().any(|b| (t - b).abs() <= 1.1e-9) {
                continue;
            }
            let region = boundaries.iter().filter(|&&b| t > b).count();
            close(output(&plot, i), [0., 2.5, 5., 2.5, 0.][region]);
            samples[region] += 1;
        }
        assert!(samples.iter().all(|&n| n > 10), "{samples:?}");
    }
    Ok(())
}

#[test]
fn bounded_latch_paths_preserve_transparency_hold_and_async_controls() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 PWL(0 4 1500n 4 1502n 0 2500n 0 2502n 4 4u 4)\n\
         vg gate 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 4u 0)\n\
         vp preset 0 PWL(0 0 3u 0 3002n 4 4u 4)\nvc clear 0 0\n\
         a1 %v[data gate preset clear] q latch\n.model latch preprocess_logic_event(operation=15 async_policy=[1 1 2 2] delay_windows=[5n 15n 30n 40n] delay_gate_windows=[10n 20n 10n 20n] delay_preset_windows=[50n 60n 70n 80n])\n\
         a2 q out b\n.model b preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "4u", "0", "1n"])?;
    let boundaries = [
        1.0115e-6, 1.0215e-6, 1.531e-6, 1.541e-6, 3.0515e-6, 3.0615e-6,
    ];
    let mut samples = [0; 7];
    for i in 0..plot.point_count() {
        let t = plot.value("time", i).unwrap().re;
        if boundaries.iter().any(|b| (t - b).abs() <= 1.1e-9) {
            continue;
        }
        let region = boundaries.iter().filter(|&&b| t > b).count();
        close(output(&plot, i), [0., 2.5, 5., 2.5, 0., 2.5, 5.][region]);
        samples[region] += 1;
    }
    assert!(samples.iter().all(|&n| n > 4), "{samples:?}");
    Ok(())
}

#[test]
fn bounded_inertial_windows_cancel_pending_pulses() -> SpiceResult<()> {
    let mut c = circuit(
        "vd data 0 PWL(0 0 1u 0 1002n 4 1008n 4 1010n 0 2u 0 2002n 4 2200n 4 2202n 0 3u 0)\n\
         a1 %v[data] q model1\n.model model1 preprocess_logic_event(operation=25 delay_windows=[10n 30n 20n 40n] inertial=1)\n\
         a2 q out bridge\n.model bridge preprocess_logic_voltage(out_high=5)\nr1 out 0 1k",
    )?;
    let plot = run(&mut c, AnalysisKind::Transient, &["1n", "3u", "0", "1n"])?;
    let mut checked = [0; 3];
    for i in 0..plot.point_count() {
        let t = plot.value("time", i).unwrap().re;
        if t < 2e-6 {
            close(output(&plot, i), 0.);
            checked[0] += 1;
        } else if (2.035e-6..2.2e-6).contains(&t) {
            close(output(&plot, i), 5.);
            checked[1] += 1;
        } else if t > 2.245e-6 {
            close(output(&plot, i), 0.);
            checked[2] += 1;
        }
    }
    assert!(checked.iter().all(|&n| n > 10), "{checked:?}");
    Ok(())
}

#[test]
fn gated_sr_conflict_output_and_retention_are_independent() -> SpiceResult<()> {
    for timing in ["delay_paths=[2n 3n]", "delay_windows=[2n 4n 3n 5n]"] {
        let mut c = circuit(&format!(
            "vs sr 0 PWL(0 0 1u 0 1002n 4 2u 4 2002n 0 6u 0)\n\
             vg gate 0 4\n\
             va async 0 PWL(0 4 3u 4 3002n 0 4u 0 4002n 4 6u 4)\n\
             a1 %v[sr sr gate async async] q m1\n\
             a2 %v[sr sr gate async async] qb m2\n\
             .model m1 preprocess_logic_event(operation=27 {timing} ic=0 async_policy=[0 0 1 2] delay_preset=[6n 7n] delay_clear=[6n 7n] inertial=1)\n\
             .model m2 preprocess_logic_event(operation=27 {timing} ic=1 async_policy=[0 0 1 2] delay_preset=[6n 7n] delay_clear=[6n 7n] inertial=1)\n\
             a3 q out bridge\n\
             a4 qb outb bridge\n\
             .model bridge preprocess_logic_voltage(out_high=5)\n\
             r1 out 0 1k\n\
             r2 outb 0 1k"
        ))?;
        let plot = run(&mut c, AnalysisKind::Transient, &["5n", "5u", "0", "5n"])?;
        for (start, end, expected) in [
            (0., 0.9e-6, [0., 5.]),
            (1.05e-6, 1.9e-6, [5., 5.]),
            (2.05e-6, 2.9e-6, [2.5, 2.5]),
            (3.05e-6, 3.9e-6, [5., 5.]),
            (4.05e-6, 4.9e-6, [2.5, 2.5]),
        ] {
            let mut observed = 0;
            for index in 0..plot.point_count() {
                let t = plot.value("time", index).unwrap().re;
                if (start..end).contains(&t) {
                    close(output(&plot, index), expected[0]);
                    close(plot.value("v(outb)", index).unwrap().re, expected[1]);
                    observed += 1;
                }
            }
            assert!(observed > 10, "missing retained-state region at {start:e}");
        }
    }
    Ok(())
}

#[test]
fn compound_gate_single_stage_and_constant_sources() -> SpiceResult<()> {
    for (operation, expected) in [(29, 1.), (30, 0.), (31, 0.), (32, 1.)] {
        for (enable, active) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
            for bounded in [false, true] {
                let timing = if bounded {
                    "delay_windows=[0 1n 0 1n]"
                } else {
                    "delay=1n"
                };
                let mut c = circuit(&format!(
                    "a1 hi high\n.model high preprocess_logic_constant(ic=1)\n\
                     a2 lo low\n.model low preprocess_logic_constant(ic=0)\n\
                     a3 en ctl\n.model ctl preprocess_logic_constant(ic={enable})\n\
                     a4 %d[hi hi lo lo en] q grouped\n\
                     .model grouped preprocess_logic_event(operation={operation} group_width=2 gate_enable={active} {timing})\n\
                     a5 %d[lo] q weak\n.model weak preprocess_logic_event(operation=25 strength=1)\n\
                     a6 q out bridge\n.model bridge preprocess_logic_voltage(out_high=1)\nr1 out 0 1k"
                ))?;
                let plot = run(&mut c, AnalysisKind::OperatingPoint, &[])?;
                close(
                    output(&plot, 0),
                    if enable == active { expected } else { 0. },
                );
            }
        }
    }
    for (ports, params) in [
        ("%d[a b c] q", "operation=29 group_width=2"),
        ("%d[a b] q", "operation=29"),
        ("%d[a b] q", "operation=0 group_width=2"),
        ("%d[a b] q", "operation=29 group_width=0"),
        ("%d[a b] q", "operation=29 group_width=1.5"),
        ("%d[a b] q", "operation=11 gate_enable=1"),
        ("%d[a b] q", "operation=21 gate_enable=1"),
    ] {
        assert!(
            circuit(&format!(
                "a1 {ports} m\n.model m preprocess_logic_event({params})"
            ))
            .is_err(),
            "{params}"
        );
    }
    Ok(())
}

#[path = "native_mixed_signal/clocked_interfaces.rs"]
mod clocked_interfaces;
