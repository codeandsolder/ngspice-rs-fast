//! Independent power, polarity and loading checks for exact transformer constraints.
use std::path::Path;

use ngspice_rs::devices::{Circuit, Device, nport::PortTerminals, transformer::IdealTransformer};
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
    let mut c = circuit("vin p 0 3\nr1 s 0 1k\nr2 t 0 2k");
    let p = c.add_node("p").unwrap();
    let s = c.add_node("s").unwrap();
    let t = c.add_node("t").unwrap();
    let g = NodeId::GROUND;
    let transformer = IdealTransformer::new(
        "atr",
        &[(port(p, g), 2.), (port(s, g), 4.), (port(t, g), -1.)],
    )
    .unwrap();
    assert_eq!(transformer.ratios(), &[1., 2., -0.5]);
    assert_eq!(transformer.state_count(), 0);
    c.add_device(Box::new(transformer)).unwrap();
    let system = c.linear_system().unwrap();
    let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
    let v = |node| solution.as_slice()[c.unknowns().node_row(node).unwrap()];
    let index = c.devices().iter().position(|d| d.name() == "atr").unwrap();
    let rows = c.branch_rows(index).unwrap();
    let currents = &solution.as_slice()[rows];
    close(v(p), 3.);
    close(v(s), 6.);
    close(v(t), -1.5);
    for (&actual, expected) in currents.iter().zip([0.012_375, -0.006, 0.000_75]) {
        close(actual, expected);
    }
    close(
        v(p) * currents[0] + v(s) * currents[1] + v(t) * currents[2],
        0.,
    );
    assert_eq!(system.e.nnz(), 0);
}

#[test]
fn invalid_turns_and_degenerate_ports_are_rejected() {
    let p = port(NodeId::new(1), NodeId::GROUND);
    let s = port(NodeId::new(2), NodeId::GROUND);
    for turns in [0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(IdealTransformer::new("atr", &[(p, 1.), (s, turns)]).is_err());
    }
    assert!(IdealTransformer::new("atr", &[(p, 1.)]).is_err());
    assert!(IdealTransformer::new("atr", &[(p, f64::MIN_POSITIVE), (s, f64::MAX)]).is_err());
    assert!(IdealTransformer::new("atr", &[(p, f64::MAX), (s, f64::MIN_POSITIVE)]).is_err());
    assert!(
        IdealTransformer::new(
            "atr",
            &[(p, 1.), (port(NodeId::GROUND, NodeId::GROUND), 1.)]
        )
        .is_err()
    );
}

#[test]
fn native_deck_op_ac_and_transient() {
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
