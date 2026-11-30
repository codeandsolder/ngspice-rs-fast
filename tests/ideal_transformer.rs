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
