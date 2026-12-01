//! Independent measurements and dynamic checks of finite winding constraints.
use ngspice_rs::primitives::numeric::exact_real_from_unsigned;
use std::{fmt::Write as _, path::Path};

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{
    Circuit, Device,
    nport::PortTerminals,
    transformer::{Regularization, Transformer},
};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{Complex, NodeId, Real};

fn close(actual: Real, expected: Real) {
    assert!(
        (actual - expected).abs() <= 2e-11 * expected.abs().max(1.),
        "{actual:.17e} != {expected:.17e}"
    );
}

fn circuit(body: &str) -> Circuit {
    let deck = parse_deck_text(
        Path::new("finite-transformer.cir"),
        &format!("finite transformer\n{body}\n.end\n"),
    );
    Circuit::from_netlist(&Parser::new().parse_deck(&deck).unwrap()).unwrap()
}

#[test]
fn loaded_winding_reference_across_absolute_turns_and_loads() {
    for line in include_str!("fixtures/regularized_transformer/loaded.tsv")
        .lines()
        .skip(1)
    {
        let values = line
            .split_whitespace()
            .map(|word| word.parse::<Real>().unwrap())
            .collect::<Vec<_>>();
        let [primary, secondary, load, vp, vs, ip, secondary_current] = values.as_slice() else {
            panic!("invalid reference row")
        };
        let mut c = circuit(&format!(
            "Vin p 0 {vp}\nRload s 0 {load}\nAtra %gd[(p 0) (s 0)] tr\n.model tr regularized_transformer(turns=[{primary} {secondary}] edge_resistance=1e-9 shunt_conductance=1e-9)"
        ));
        let system = c.linear_system().unwrap();
        let solution = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
        let value = |node| {
            solution.as_slice()[c.unknowns().node_row(c.nodes().get(node).unwrap()).unwrap()]
        };
        close(value("p"), *vp);
        close(value("s"), *vs);
        let index = c.devices().iter().position(|d| d.name() == "atra").unwrap();
        let currents = &solution.as_slice()[c.branch_rows(index).unwrap()];
        assert_eq!(currents.len(), 3);
        close(currents[0], *ip);
        close(currents[1], *secondary_current);
        assert_eq!(system.e.nnz(), 0);
    }
}

#[test]
fn driven_windings_match_independent_terminal_current_measurements() {
    let data = include_str!("fixtures/regularized_transformer/driven.tsv")
        .lines()
        .skip(1)
        .map(|line| {
            line.split_whitespace()
                .map(|word| word.parse::<Real>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut offset = 0;
    for n in [2, 3, 4, 5, 8, 17] {
        let group = &data[offset..offset + n];
        offset += n;
        let mut body = String::new();
        let mut ports = String::new();
        let mut turns = String::new();
        for (i, row) in group.iter().enumerate() {
            let [_, _, turns_i, p, m, _] = row.as_slice() else {
                panic!("invalid reference row")
            };
            writeln!(body, "Vw{i} p{i} m{i} {}\nVcm{i} m{i} 0 {m}", p - m).unwrap();
            write!(ports, "(p{i} m{i}) ").unwrap();
            write!(turns, "{turns_i} ").unwrap();
        }
        let resistance = 1e-9
            / exact_real_from_unsigned(n - 1).expect("fixture integer is exactly representable");
        writeln!(body,"Atra %gd[{ports}] tr\n.model tr regularized_transformer(turns=[{turns}] edge_resistance={resistance:.17e} shunt_conductance=1e-9)").unwrap();
        let mut c = circuit(&body);
        let system = c.linear_system().unwrap();
        let sol = system.a.solve(&system.dc_rhs(None).unwrap()).unwrap();
        let device_index = |name: &str| c.devices().iter().position(|d| d.name() == name).unwrap();
        let currents = &sol.as_slice()[c.branch_rows(device_index("atra")).unwrap()];
        assert_eq!(currents.len(), 2 * n - 1);
        for (i, row) in group.iter().enumerate() {
            close(currents[i], row[5]);
            let cm = c
                .branch_rows(device_index(&format!("vcm{i}")))
                .unwrap()
                .start;
            close(sol.as_slice()[cm], 0.);
        }
    }
    assert_eq!(offset, data.len());
}

#[test]
fn regularized_winding_controls_and_dynamic_analyses() {
    let deck = parse_deck_text(
        Path::new("finite-dynamics.cir"),
        "finite winding dynamics\nVin p 0 DC 3 AC 1 PULSE(0 3 0 1u 1u 4u 10u)\nAtra %gd[(p 0) (s cm)] tr\n.model tr regularized_transformer(turns=[10000 -20000] edge_resistance=1e-9 shunt_conductance=1e-9)\nVcm cm 0 7\nRload s cm 1\nF1 meas 0 Atra:winding1 1\nRmeas meas 0 1\n.op\n.dc Vin -3 3 .5\n.ac lin 2 1k 1Meg\n.tran 1u 10u\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let shunt = 1e-9;
    let factor = -2. / 0.4f64.mul_add(1. + shunt, 1.);
    for analysis in &netlist.analyses {
        let mut c = config.circuit(&netlist).unwrap();
        let plot = config
            .plan_for(analysis)
            .unwrap()
            .run(&mut c, &config.context())
            .unwrap();
        assert!(plot.point_count() > 0);
        for i in 0..plot.point_count() {
            let v = |name| plot.value(name, i).unwrap();
            let p = v("v(p)");
            let secondary = v("v(s)") - v("v(cm)");
            for (actual, expected) in [
                (secondary, p * Complex::real(factor)),
                (v("i(atra:winding1)"), -secondary),
                (v("v(meas)"), secondary),
                (
                    v("i(atra)"),
                    p * Complex::real(shunt) + secondary * Complex::real(-2. * (1. + shunt)),
                ),
                (v("i(vcm)"), Complex::ZERO),
            ] {
                close(actual.re, expected.re);
                close(actual.im, expected.im);
            }
        }
    }
}

#[test]
fn invalid_regularization_does_not_turn_into_ideal_mode() {
    let p = PortTerminals {
        positive: NodeId::new(1),
        negative: NodeId::GROUND,
    };
    let s = PortTerminals {
        positive: NodeId::new(2),
        negative: NodeId::GROUND,
    };
    for settings in [
        Regularization {
            edge_resistance: 0.,
            shunt_conductance: 0.,
        },
        Regularization {
            edge_resistance: -1.,
            shunt_conductance: 0.,
        },
        Regularization {
            edge_resistance: 1.,
            shunt_conductance: -1.,
        },
        Regularization {
            edge_resistance: Real::INFINITY,
            shunt_conductance: 0.,
        },
        Regularization {
            edge_resistance: 1.,
            shunt_conductance: Real::NAN,
        },
    ] {
        assert!(Transformer::new_regularized("atr", &[(p, 1.), (s, 2.)], settings).is_err());
    }
    let transformer = Transformer::new_regularized(
        "atr",
        &[(p, 1.), (s, 2.)],
        Regularization {
            edge_resistance: 1e-9,
            shunt_conductance: 0.,
        },
    )
    .unwrap();
    assert_eq!(transformer.state_count(), 0);
    assert_eq!(transformer.branch_currents(), 3);
}

#[test]
fn finite_winding_thermal_noise_matches_vendor_spectra() {
    let rows = include_str!("fixtures/regularized_transformer/noise.tsv")
        .lines()
        .skip(1)
        .map(|line| {
            line.split_whitespace()
                .map(|word| word.parse::<Real>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for group in rows.as_chunks::<3>().0 {
        let [primary, secondary, load, temperature, ..] = group[0].as_slice() else {
            panic!("invalid reference row")
        };
        let deck = parse_deck_text(
            Path::new("finite-noise.cir"),
            &format!(
                "finite transformer noise\nVdrive p 0 AC 1\nRload s 0 {load}\nAtra %gd[(p 0) (s 0)] tr\n.model tr regularized_transformer(turns=[{primary} {secondary}] edge_resistance=1e-9 shunt_conductance=1e-9)\n.temp {temperature}\n.noise v(s) vdrive lin 3 100 10000\n.end\n"
            ),
        );
        let netlist = Parser::new().parse_deck(&deck).unwrap();
        let config = RunConfig::from_netlist(&netlist).unwrap();
        let mut c = config.circuit(&netlist).unwrap();
        let plots = config
            .plan_for(&netlist.analyses[0])
            .unwrap()
            .run_plots(&mut c, &config.context())
            .unwrap();
        let plot = &plots[0];
        assert_eq!(plot.point_count(), group.len());
        for (i, row) in group.iter().enumerate() {
            close(plot.value("frequency", i).unwrap().re, row[4]);
            for (name, expected_psd) in [("onoise_spectrum", row[5]), ("inoise_spectrum", row[6])] {
                let expected = expected_psd.sqrt();
                let actual = plot.value(name, i).unwrap().re;
                // The native C-compatible Boltzmann constant differs from
                // the vendor's modern SI value by about 0.35 ppm in PSD.
                assert!(
                    (actual - expected).abs() <= 1e-6 * expected.abs(),
                    "{name}: {actual:.17e} != {expected:.17e}"
                );
            }
        }
    }
}
