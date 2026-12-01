//! Independent power, polarity and loading checks for exact transformer constraints.
use std::path::Path;

use ngspice_rs::devices::{Circuit, Device, nport::PortTerminals, transformer::Transformer};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{NodeId, Real};

fn close(actual: Real, expected: Real) {
    assert!(
        (actual - expected).abs() <= 1e-12 * expected.abs().max(1.),
        "{actual} != {expected}"
    );
}

fn circuit(body: &str) -> Circuit {
    let deck = parse_deck_text(
        Path::new("transformer.cir"),
        &format!("ideal transformer\n{body}\n.end\n"),
    );
    Circuit::from_netlist(&Parser::new().parse_deck(&deck).unwrap()).unwrap()
}

fn port(positive: NodeId, negative: NodeId) -> PortTerminals {
    PortTerminals { positive, negative }
}

#[test]
fn signed_three_winding_ratios_and_power_balance() {
    let mut device_circuit = circuit("vin p 0 3\nr1 s 0 1k\nr2 t 0 2k");
    let primary = device_circuit.add_node("p").unwrap();
    let secondary = device_circuit.add_node("s").unwrap();
    let tertiary = device_circuit.add_node("t").unwrap();
    let ground = NodeId::GROUND;
    let transformer = Transformer::new(
        "atr",
        &[
            (port(primary, ground), 2.),
            (port(secondary, ground), 4.),
            (port(tertiary, ground), -1.),
        ],
    )
    .unwrap();
    assert_eq!(transformer.ratios(), &[1., 2., -0.5]);
    assert_eq!(transformer.state_count(), 0);
    device_circuit.add_device(Box::new(transformer)).unwrap();
    let system = device_circuit.linear_system().unwrap();
    let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
    let voltage = |node| solution.as_slice()[device_circuit.unknowns().node_row(node).unwrap()];
    let index = device_circuit
        .devices()
        .iter()
        .position(|d| d.name() == "atr")
        .unwrap();
    let rows = device_circuit.branch_rows(index).unwrap();
    let currents = &solution.as_slice()[rows];
    close(voltage(primary), 3.);
    close(voltage(secondary), 6.);
    close(voltage(tertiary), -1.5);
    for (&actual, expected) in currents.iter().zip([0.012_375, -0.006, 0.000_75]) {
        close(actual, expected);
    }
    close(
        f64::mul_add(
            voltage(tertiary),
            currents[2],
            f64::mul_add(
                voltage(secondary),
                currents[1],
                voltage(primary) * currents[0],
            ),
        ),
        0.,
    );
    assert_eq!(system.e.nnz(), 0);
}

#[test]
fn invalid_turns_and_degenerate_ports_are_rejected() {
    let p = port(NodeId::new(1), NodeId::GROUND);
    let s = port(NodeId::new(2), NodeId::GROUND);
    for turns in [0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(Transformer::new("atr", &[(p, 1.), (s, turns)]).is_err());
    }
    assert!(Transformer::new("atr", &[(p, 1.)]).is_err());
    assert!(Transformer::new("atr", &[(p, f64::MIN_POSITIVE), (s, f64::MAX)]).is_err());
    assert!(Transformer::new("atr", &[(p, f64::MAX), (s, f64::MIN_POSITIVE)]).is_err());
    assert!(
        Transformer::new(
            "atr",
            &[(p, 1.), (port(NodeId::GROUND, NodeId::GROUND), 1.)]
        )
        .is_err()
    );
}

#[test]
fn native_deck_op_dc_ac_and_transient() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("native-transformer.cir"),
        "native transformer
Vin p 0 DC 3 AC 1 PULSE(0 3 0 1u 1u 4u 10u)
Atra %gd[(p 0) (s 0) (t 0)] tr
.model tr ideal_transformer(turns=[2 4 -1])
R1 s 0 1k
R2 t 0 2k
F1 measure 0 Atra 1
Rmeasure measure 0 1k
.op
.dc vin -3 3 0.5
.ac lin 2 1k 1Meg
.tran 1u 10u
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    for analysis in &netlist.analyses {
        let mut c = config.circuit(&netlist).unwrap();
        let plot = config
            .plan_for(analysis)
            .unwrap()
            .run(&mut c, &config.context())
            .unwrap();
        assert!(plot.point_count() > 0);
        for index in 0..plot.point_count() {
            let value = |name| plot.value(name, index).unwrap();
            let input = value("v(p)");
            for (name, factor) in [
                ("v(s)", 2.),
                ("v(t)", -0.5),
                ("i(atra)", 0.004_125),
                ("i(atra:winding1)", -0.002),
                ("i(atra:winding2)", 0.000_25),
                ("v(measure)", -4.125),
            ] {
                let actual = value(name);
                close(actual.re, input.re * factor);
                close(actual.im, input.im * factor);
            }
        }
    }
}

#[test]
fn hierarchical_and_shared_terminal_windings() {
    let mut c = circuit(
        "Vin p 0 3\nX1 p s t tr\nR1 s p 1k\nR2 t 0 2k\n.subckt tr a b c\nA1 %gd[(a 0) (b a) (c 0)] m\n.model m ideal_transformer(turns=[2 4 -1])\n.ends",
    );
    let system = c.linear_system().unwrap();
    let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
    let v =
        |name| solution.as_slice()[c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap()];
    close(v("p"), 3.);
    close(v("s"), 9.);
    close(v("t"), -1.5);
}

#[test]
fn invalid_native_model_declarations() {
    for parameters in [
        "",
        "turns=[1]",
        "turns=[1 0]",
        "turns=[1 2 3]",
        "turns=[1 2] leakage=1",
        "turns=[1 0] turns=[1 2]",
        "turns=[1 2 3] turns=[1 2]",
    ] {
        let body = format!(
            "Vin p 0 1\nR1 s 0 1k\nA1 %gd[(p 0) (s 0)] tr\n.model tr ideal_transformer({parameters})"
        );
        let text = format!("invalid transformer\n{body}\n.end\n");
        let deck = parse_deck_text(Path::new("invalid.cir"), &text);
        let result = Parser::new()
            .parse_deck(&deck)
            .and_then(|netlist| Circuit::from_netlist(&netlist));
        assert!(result.is_err(), "{parameters}");
    }
}

#[test]
fn isolated_secondary_preserves_common_mode_and_requires_a_reference() {
    let body = "Vin p 0 3\nAtra %gd[(p 0) (s t)] tr\n.model tr ideal_transformer(turns=[1 -2])\nRload s t 1k";
    let mut biased = circuit(&format!("{body}\nVbias t 0 7"));
    let system = biased.linear_system().unwrap();
    let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
    let voltage = |name| {
        solution.as_slice()[biased
            .unknowns()
            .node_row(biased.nodes().get(name).unwrap())
            .unwrap()]
    };
    close(voltage("s"), 1.);
    close(voltage("t"), 7.);
    let index = biased
        .devices()
        .iter()
        .position(|d| d.name() == "atra")
        .unwrap();
    let currents = &solution.as_slice()[biased.branch_rows(index).unwrap()];
    close(currents[0], 0.012);
    close(currents[1], 0.006);
    let index = biased
        .devices()
        .iter()
        .position(|d| d.name() == "vbias")
        .unwrap();
    close(
        solution.as_slice()[biased.branch_rows(index).unwrap().start],
        0.,
    );
    let mut floating = circuit(body);
    let system = floating.linear_system().unwrap();
    assert!(system.a.solve(&system.dc_rhs(None).unwrap()).is_err());
}

#[test]
fn primary_current_transfer_uses_series_voltage_excitation() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("transformer-tf.cir"),
        "transformer impedance\nVin p 0 3\nAtra %gd[(p 0) (s 0) (t 0)] tr\n.model tr ideal_transformer(turns=[2 4 -1])\nR1 s 0 1k\nR2 t 0 2k\n.tf i(atra) vin\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    let row = plot.row(0).unwrap();
    close(row[0].re, 0.004_125);
    close(row[1].re, 1. / 0.004_125);
    close(row[2].re, 1. / 0.004_125);
}

#[test]
fn secondary_winding_currents_bind_controls_and_saved_vectors() {
    use ngspice_rs::analysis::{RunConfig, selection::Selection};
    use ngspice_rs::primitives::AnalysisKind;
    let deck = parse_deck_text(
        Path::new("winding-controls.cir"),
        "winding control
Vin p 0 3
Atra %gd[(p 0) (s 0) (t 0)] tr
.model tr ideal_transformer(turns=[2 4 -1])
R1 s 0 1k
R2 t 0 2k
F1 measure 0 Atra:winding1 1
Rmeasure measure 0 1k
H1 sense 0 Atra:winding2 1k
B1 expr 0 V={i(Atra:winding1)*1000}
B2 branch 0 V={branch_or_sampled_current(i(Atra:winding2))*1000}
.save i(atra:winding1) i(atra:winding2) v(measure) v(sense) v(expr) v(branch)
.op
.end
",
    );
    let parsed = Parser::new().parse_deck_with_output(&deck).unwrap();
    let netlist = &parsed.netlist;
    let config = RunConfig::from_netlist(netlist).unwrap();
    let mut c = config.circuit(netlist).unwrap();
    c.set_observations(&["i(atra:winding1)".to_owned(), "i(atra:winding2)".to_owned()])
        .unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    let selected = Selection::resolve(
        &plot,
        AnalysisKind::OperatingPoint,
        &parsed.output.saves[0].requests,
    )
    .unwrap()
    .apply(&plot)
    .unwrap();
    for (name, value) in [
        ("i(atra:winding1)", -0.006),
        ("i(atra:winding2)", 0.000_75),
        ("v(measure)", 6.),
        ("v(sense)", 0.75),
        ("v(expr)", -6.),
        ("v(branch)", 0.75),
    ] {
        close(selected.value(name, 0).unwrap().re, value);
    }
}

#[test]
fn secondary_current_transfer_has_physical_series_impedance() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("secondary-tf.cir"),
        "secondary impedance
Vin p 0 3
Atra %gd[(p 0) (s 0)] tr
.model tr ideal_transformer(turns=[1 2])
R1 s 0 1k
.tf i(atra:winding1) vin
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    let row = plot.row(0).unwrap();
    close(row[0].re, -0.002);
    close(row[1].re, 250.);
    close(row[2].re, 1000.);
}

#[test]
fn hierarchical_winding_controls_and_invalid_aliases() {
    let mut c = circuit(
        "Vin p 0 3\nX1 p s tr\nR1 s 0 1k\nF1 m 0 X1::Atra:winding1 1\nRm m 0 1k\n.subckt tr a b\nAtra %gd[(a 0) (b 0)] m\n.model m ideal_transformer(turns=[1 2])\n.ends",
    );
    let system = c.linear_system().unwrap();
    let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
    close(
        solution.as_slice()[c.unknowns().node_row(c.nodes().get("m").unwrap()).unwrap()],
        6.,
    );
    for reference in [
        "atra:winding0",
        "atra:winding01",
        "atra:winding2",
        "vin:winding1",
    ] {
        let text = format!(
            "invalid winding\nVin p 0 3\nAtra %gd[(p 0) (s 0)] tr\n.model tr ideal_transformer(turns=[1 2])\nR1 s 0 1k\nF1 m 0 {reference} 1\nRm m 0 1k\n.end\n"
        );
        let deck = parse_deck_text(Path::new("invalid-winding.cir"), &text);
        let result = Parser::new()
            .parse_deck(&deck)
            .and_then(|netlist| Circuit::from_netlist(&netlist));
        assert!(result.is_err(), "{reference}");
    }
}

#[test]
fn reactive_four_winding_ac_matches_independent_c_reference() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("four-winding-native.cir"),
        "four winding reactive loads
Vin source 0 dc 3 ac 1
Rs source p 47
Atra %gd[(p 0) (s 0) (t cm) (q 0)] tr
.model tr ideal_transformer(turns=[1 2 -0.5 3])
Rsec s 0 1k
Csec s 0 10n
Rter t cm 2k
Cter t cm 22n
Vcm cm 0 7
Rqua q 0 4k
Cqua q 0 3n
.ac dec 1 1k 1Meg
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    let reference = include_str!("fixtures/ideal_transformer/reference.tsv");
    let lines = reference.lines().skip(1);
    assert_eq!(plot.point_count(), lines.clone().count());
    for (index, line) in lines.enumerate() {
        let expected = line
            .split_whitespace()
            .map(|word| word.parse::<Real>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(expected.len(), 17);
        let value = |name| plot.value(name, index).unwrap();
        close(value("frequency").re, expected[0]);
        let voltages = [
            value("v(p)"),
            value("v(s)"),
            value("v(t)") - value("v(cm)"),
            value("v(q)"),
        ];
        let currents = [
            value("i(atra)"),
            value("i(atra:winding1)"),
            value("i(atra:winding2)"),
            value("i(atra:winding3)"),
        ];
        for (actual, pair) in voltages
            .iter()
            .chain(&currents)
            .zip(expected[1..].as_chunks::<2>().0)
        {
            close(actual.re, pair[0]);
            close(actual.im, pair[1]);
        }
        let mut real_power = 0.;
        let mut reactive_power = 0.;
        for (voltage, current) in voltages.iter().zip(currents) {
            real_power += f64::mul_add(voltage.im, current.im, voltage.re * current.re);
            reactive_power += f64::mul_add(voltage.re, -current.im, voltage.im * current.re);
        }
        close(real_power, 0.);
        close(reactive_power, 0.);
    }
}

#[test]
fn secondary_charge_initialization_and_reflected_time_constant() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("secondary-uic.cir"),
        "secondary charge
Vin src 0 0
Rs src p 1k
Atra %gd[(p 0) (s 0)] tr
.model tr ideal_transformer(turns=[1 2])
Csec s 0 1u ic=2
.options reltol=1e-7 abstol=1e-12 vntol=1e-9
.tran 10u 2m uic
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    assert!(plot.point_count() > 2);
    // Reflected capacitance is n² C = 4 µF. The memoryless transformer
    // stores no part of the capacitor energy. The independent stock C
    // dependent-source deck's maximum error against this analytic witness
    // was 2.97e-7 V; allow 2 µV for differences in adaptive time grids.
    for index in 0..plot.point_count() {
        let value = |name| plot.value(name, index).unwrap().re;
        let time = value("time");
        let primary = value("v(p)");
        let secondary = value("v(s)");
        assert!(2.0f64.mul_add(-(-time / 0.004).exp(), secondary).abs() <= 2e-6);
        close(secondary, 2. * primary);
        close(value("i(atra)"), -primary / 1e3);
        close(value("i(atra:winding1)"), secondary / 4e3);
    }
    close(
        plot.value("time", plot.point_count() - 1).unwrap().re,
        0.002,
    );
}

#[test]
fn reflected_capacitance_pole_and_noiseless_transformer() {
    use ngspice_rs::analysis::RunConfig;
    use ngspice_rs::devices::noise::BOLTZMANN;
    let deck = parse_deck_text(
        Path::new("transformer-pz-noise.cir"),
        "transformer pz and noise
Vin src 0 dc 0 ac 1
Rs src p 1k
Atra %gd[(p 0) (s 0)] tr
.model tr ideal_transformer(turns=[1 2])
Csec s 0 1u
.pz src 0 s 0 vol pz
.noise v(s) vin lin 3 10 1000
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let pole = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    assert_eq!(pole.variable_count(), 1);
    let value = pole.value("v(pole(1))", 0).unwrap();
    close(value.re, -250.);
    close(value.im, 0.);
    let plots = config
        .plan_for(&netlist.analyses[1])
        .unwrap()
        .run_plots(&mut c, &config.context())
        .unwrap();
    let spectrum = &plots[0];
    assert_eq!(spectrum.point_count(), 3);
    for index in 0..spectrum.point_count() {
        let frequency = spectrum.value("frequency", index).unwrap().re;
        let gain = 2. / (std::f64::consts::TAU * frequency * 0.004).hypot(1.);
        let expected_input = (4. * BOLTZMANN * 300.15 * 1e3).sqrt();
        let input = spectrum.value("inoise_spectrum", index).unwrap().re;
        let output = spectrum.value("onoise_spectrum", index).unwrap().re;
        assert!((input - expected_input).abs() <= expected_input * 1e-10);
        assert!(expected_input.mul_add(-gain, output).abs() <= expected_input * gain * 1e-10);
    }
}

#[test]
fn shared_model_material_does_not_share_instance_terminals() {
    let c = circuit(
        "Vin p 0 3
A1 %gd[(p 0) (s 0)] tr
A2 %gd[(p 0) (t 0)] tr
A3 %gd[(p 0) (q 0)] other
.model tr ideal_transformer(turns=[1 2])
.model other ideal_transformer(turns=[1 2])
R1 s 0 1k
R2 t 0 1k
R3 q 0 1k",
    );
    let device = |name| {
        (c.device(name).unwrap() as &dyn std::any::Any)
            .downcast_ref::<Transformer>()
            .unwrap()
    };
    let first = device("a1");
    let second = device("a2");
    let third = device("a3");
    assert!(std::ptr::eq(first.ratios(), second.ratios()));
    assert!(!std::ptr::eq(first.ratios(), third.ratios()));
    assert_ne!(first.terminals(), second.terminals());
}

#[test]
fn scalar_sensitivity_replay_preserves_winding_constraints() {
    use ngspice_rs::analysis::RunConfig;
    let deck = parse_deck_text(
        Path::new("transformer-sensitivity.cir"),
        "transformer sensitivity
Vin src 0 dc 3 ac 1
Rs src p 1k
Atra %gd[(p 0) (s 0)] tr
.model tr ideal_transformer(turns=[1 2])
Rl s 0 4k
.sens i(atra:winding1) rs rl dc
.sens v(s) rs rl ac lin 2 10 100
.end
",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let dc = config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    // i_secondary = -2 Vin / (Rl + 4 Rs).
    for (name, expected) in [("v(rs)", 24. / 64e6), ("v(rl)", 6. / 64e6)] {
        let value = dc.value(name, 0).unwrap();
        assert!((value.re - expected).abs() <= 2e-6 * expected.abs());
        close(value.im, 0.);
    }
    let ac = config
        .plan_for(&netlist.analyses[1])
        .unwrap()
        .run(&mut c, &config.context())
        .unwrap();
    // H = 2 Rl / (Rl + 4 Rs); exact real derivatives at every frequency.
    for index in 0..ac.point_count() {
        for (name, expected) in [("v(rs)", -32e3 / 64e6), ("v(rl)", 8e3 / 64e6)] {
            let value = ac.value(name, index).unwrap();
            assert!(
                (value.re - expected).abs() <= 2e-6 * expected.abs(),
                "{name}: {value:?}"
            );
            close(value.im, 0.);
        }
    }
}
