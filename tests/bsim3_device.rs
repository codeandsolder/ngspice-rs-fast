//! Offline BSIM3 device tests: DC `.op` through the solver, terminal/state
//! wiring and explicit refusals for the unported physics. C parity lives in the
//! opt-in `c_bsim3_device_reference` suite.
use std::path::Path;

use ngspice_rs::analysis::{Plot, RunConfig};
use ngspice_rs::devices::{Circuit, ModelContext};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::SpiceError;

fn deck(body: &str) -> ngspice_rs::netlist::ast::Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("bsim3-device.cir"),
            &format!("BSIM3 device\n{body}\n.end\n"),
        ))
        .unwrap()
}
fn circuit(body: &str) -> Circuit {
    Circuit::from_netlist(&deck(body)).unwrap()
}
fn operating(body: &str) -> Plot {
    let netlist = deck(&format!("{body}\n.op"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    request.run(&mut circuit, &config.context()).unwrap()
}

/// Bias of the fixed-point tests: C's bare BSIM3 default model is above
/// threshold at Vgs = 2.5 V.
const CORE: &str = "vd d 0 1\nvg g 0 2.5\nvs s 0 0\n";

#[test]
fn operating_point_solves_the_drain_current_in_both_polarities() {
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        let body = format!(
            "vd d 0 {}e\nvg g 0 {}e\nvs s 0 0\n\
             m1 d g s 0 nn l=1u w=10u\n.model nn {family} level=8",
            1.0 * polarity,
            2.5 * polarity
        );
        let plot = operating(&body);
        let current = plot.value("i(vd)", 0).unwrap().re;
        // C's bare BSIM3 default model conducts about 1.2e-4 A here; the sign
        // follows the polarity because the drain source value does.
        assert!(current.is_finite(), "{family}: {current}");
        // `i(vd)` is the current the source drives into the drain, so it is
        // negative of the device's drain current for both polarities.
        assert!(
            current * polarity < -1e-5 && current * polarity > -1e-3,
            "{family}: {current}"
        );
        assert!(plot.value("i(vg)", 0).unwrap().re.abs() < 1e-15, "{family}");
    }
}

#[test]
fn device_state_and_observations_expose_the_c_quantities() {
    let netlist = deck(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u\n.model nn nmos level=8"
    ));
    let circuit = Circuit::from_netlist(&netlist).unwrap();
    let device = circuit.device("m1").expect("m1");
    assert_eq!(device.designator(), 'm');
    assert_eq!(device.terminals().len(), 4);
    // The DC block plus C's charge slots (`qg`/`cqg`, `qb`/`cqb`, `qd`/`cqd`,
    // `qbs`, `qbd`, `qinv`).
    assert_eq!(device.state_count(), 28);
    assert!(device.is_nonlinear());
    assert!(!device.has_start_settings());

    let plot = operating(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u\n.model nn nmos level=8"
    ));
    let solution: Vec<f64> = circuit
        .nodes()
        .nodes()
        .iter()
        .map(|node| {
            plot.value(&format!("v({})", node.name), 0)
                .map_or(0., |value| value.re)
        })
        .collect();
    let voltage = |node: ngspice_rs::primitives::NodeId| solution[node.index()];
    let context = ModelContext::default();
    let device = circuit.device("m1").unwrap();
    let id = device
        .observation_operating("id", &context, &voltage, false, None)
        .unwrap()
        .unwrap();
    let gm = device
        .observation_operating("gm", &context, &voltage, false, None)
        .unwrap()
        .unwrap();
    let vth = device
        .observation_operating("vth", &context, &voltage, false, None)
        .unwrap()
        .unwrap();
    assert!(id > 0. && gm > 0.);
    assert!(vth > 1.0 && vth < 3.0, "{vth}");
    // The charge block's asks are available at `capMod=3`; the derivative
    // states (`cqg`/`cqb`/`cqd`) and the junction charges are not in C's
    // instance parameter table, so they are not askable.
    let ask = |name: &str| {
        device
            .observation_operating(name, &context, &voltage, false, None)
            .unwrap()
    };
    let qg = ask("qg").expect("qg");
    let qb = ask("qb").expect("qb");
    let qd = ask("qd").expect("qd");
    assert!(qg.is_finite() && qg != 0.);
    assert!(qb.is_finite() && qd.is_finite());
    // The gate/bulk/drain charges leave the source to balance them, so their
    // sum is the source charge, not zero.
    assert!((qg + qb + qd).abs() < 10. * qg.abs().max(qb.abs()));
    for name in [
        "cgg", "cgs", "cgd", "cbg", "cbs", "cbd", "cdg", "cds", "cdd",
    ] {
        assert!(ask(name).expect(name).is_finite(), "{name}");
    }
    assert_eq!(ask("capbd"), Some(0.0));
    assert_eq!(ask("capbs"), Some(0.0));
    for unavailable in ["cqg", "cqb", "cqd", "qbs", "qbd", "nonsense"] {
        assert!(ask(unavailable).is_none(), "{unavailable}");
    }
}

#[test]
fn series_resistance_creates_the_internal_primes() {
    let netlist = deck(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u nrd=2 nrs=3\n.model nn nmos level=8 rsh=10"
    ));
    let circuit = Circuit::from_netlist(&netlist).unwrap();
    let device = circuit.device("m1").unwrap();
    assert_eq!(device.terminals().len(), 6);
    let plot = operating(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u nrd=2 nrs=3\n.model nn nmos level=8 rsh=10"
    ));
    let current = plot.value("i(vd)", 0).unwrap().re;
    assert!(current.is_finite() && current.abs() > 1e-6, "{current}");
    // The internal nodes are unknowns of the solve.
    assert!(circuit.unknown_count() >= 6);
}

#[test]
fn unported_analyses_refuse_instead_of_loading_zero() {
    let body = "vd d 0 1 ac 1\nvg g 0 2.5\nvs s 0 0\nm1 d g s 0 nn l=1u w=10u\n\
                .model nn nmos level=8";
    // `.sens` is not ported and must say so instead of loading zero. (C's
    // BSIM3 has no DEVdisto, so `.disto` runs with the device linear.)
    let (analysis, reference) = (".sens v(d)", "cktsgen.c");
    let netlist = deck(&format!("{body}\n{analysis}"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let error = request.run(&mut circuit, &config.context()).unwrap_err();
    assert!(
        matches!(error, SpiceError::NotYetPorted { .. }),
        "{analysis}: {error}"
    );
    assert!(error.to_string().contains(reference), "{analysis}: {error}");
    // An invalid charge selector still admits DC but must refuse storage analyses.
    for analysis in [".ac dec 1 1k 10k", ".tran 1u 2u"] {
        let netlist = deck(&format!(
            "vd d 0 1 ac 1\nvg g 0 2.5\nvs s 0 0\nm1 d g s 0 nn l=1u w=10u\n\
             .model nn nmos level=8 capmod=4\n{analysis}"
        ));
        let config = RunConfig::from_netlist(&netlist).unwrap();
        let request = config.plan_for(&netlist.analyses[0]).unwrap();
        let mut circuit = config.circuit(&netlist).unwrap();
        let error = request.run(&mut circuit, &config.context()).unwrap_err();
        assert!(error.is_not_yet_ported(), "{analysis}: {error}");
        assert!(
            error.to_string().contains("capMod=4"),
            "{analysis}: {error}"
        );
    }
}

#[test]
fn off_and_ic_start_settings_are_reported() {
    let plain = circuit(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u\n.model nn nmos level=8"
    ));
    assert!(!plain.device("m1").unwrap().has_start_settings());
    for extra in ["off", "ic=(0.1,0.2,-0.3)", "icvds=0.1"] {
        let netlist = deck(&format!(
            "{CORE}\nm1 d g s 0 nn l=1u w=10u {extra}\n.model nn nmos level=8"
        ));
        let circuit = Circuit::from_netlist(&netlist).unwrap();
        assert!(
            circuit.device("m1").unwrap().has_start_settings(),
            "{extra}"
        );
    }
}

#[test]
fn acm_geometry_is_refused_by_the_factory() {
    let netlist = deck(&format!(
        "{CORE}\nm1 d g s 0 nn l=1u w=10u\n.model nn nmos level=8 acm=1"
    ));
    let error = Circuit::from_netlist(&netlist).unwrap_err();
    assert!(matches!(error, SpiceError::NotYetPorted { .. }), "{error}");
    assert!(
        error.to_string().contains("ACM_SourceDrainResistances"),
        "{error}"
    );
}

/// A deck whose small-signal behaviour is fixed by the operating-point asks:
/// a common-source stage with `rd`, a large load capacitor and a known gate
/// bias.
const SMALL_SIGNAL: &str = "vin g 0 dc 1.2 ac 1\nvdd vdd 0 1.8\nvs s 0 0\n\
                            rd vdd d 10k\ncl d 0 100p\n\
                            m1 d g s 0 nn l=0.25u w=2u\n\
                            .model nn nmos level=8\n.options reltol=1e-9";

/// `@m1[gm]` and `@m1[gds]` at the `.op` of [`SMALL_SIGNAL`].
fn op_asks() -> (f64, f64) {
    let netlist = deck(&format!("{SMALL_SIGNAL}\n.op"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let solution: Vec<f64> = circuit
        .nodes()
        .nodes()
        .iter()
        .map(|node| {
            plot.value(&format!("v({})", node.name), 0)
                .map_or(0., |value| value.re)
        })
        .collect();
    let voltage = |node: ngspice_rs::primitives::NodeId| solution[node.index()];
    let device = circuit.device("m1").unwrap();
    let ask = |name: &str| {
        device
            .observation_operating(name, &ModelContext::default(), &voltage, false, None)
            .unwrap()
            .unwrap()
    };
    (ask("gm"), ask("gds"))
}

#[test]
fn transfer_function_matches_the_small_signal_conductances() {
    // `v(d)/v(g) = -gm / (1/rd + gds)` and the output impedance is `rd || 1/gds`.
    let (gm, gds) = op_asks();
    assert!(gm > 0. && gds > 0.);
    let expected_gain = -gm / (1.0 / 10e3 + gds);
    let expected_impedance = 1.0 / (1.0 / 10e3 + gds);

    let netlist = deck(&format!("{SMALL_SIGNAL}\n.tf v(d) vin"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let gain = plot.value("v(Transfer_function)", 0).unwrap().re;
    let impedance = plot.value("v(output_impedance_at_V(d))", 0).unwrap().re;
    // `.tf` solves with the load matrix, which also carries the junction and
    // gmin conductances, so this is a 1e-6 identity rather than bit-exact.
    assert!(
        (gain - expected_gain).abs() <= 1e-6 * expected_gain.abs(),
        "gain {gain:e} vs {expected_gain:e}"
    );
    assert!(
        (impedance - expected_impedance).abs() <= 1e-6 * expected_impedance,
        "impedance {impedance:e} vs {expected_impedance:e}"
    );
}

#[test]
fn pole_zero_and_ac_agree_on_the_dominant_pole() {
    let (_, gds) = op_asks();
    // The 100 pF load dominates every device capacitance, so the pole of
    // `v(d)` is `-(1/rd + gds)/C` per the `b3acld.c`/`b3pzld.c` pencil.
    let expected_radians = -(1.0 / 10e3 + gds) / 100e-12;

    let netlist = deck(&format!("{SMALL_SIGNAL}\n.pz g 0 d 0 cur pol"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let pole = plot.value("v(pole(1))", 0).unwrap();
    assert!(
        (pole.re - expected_radians).abs() <= 1e-3 * expected_radians.abs(),
        "pole {pole:?} vs {expected_radians:e}"
    );
    assert!(pole.im.abs() <= 1e-6 * expected_radians.abs(), "{pole:?}");

    // The AC load is the same pencil: at 1 Hz the drain follows the
    // small-signal expression `-gm / (1/rd + gds)`.
    let netlist = deck(&format!("{SMALL_SIGNAL}\n.ac dec 2 1 100meg"));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let (gm, gds) = op_asks();
    let expected_gain = -gm / (1.0 / 10e3 + gds);
    let low = plot.value("v(d)", 0).unwrap();
    assert_eq!(plot.value("frequency", 0).unwrap().re, 1.0);
    assert!(
        (low.re - expected_gain).abs() <= 1e-6 * expected_gain.abs(),
        "|v(d)| {low:?} vs {expected_gain:e}"
    );
}

#[test]
fn linear_series_resistance_does_not_pollute_nonlinear_rhs() {
    use ngspice_rs::devices::{AnalysisMode, LoadRequest};
    use ngspice_rs::maths::{SparseMatrix, Vector};
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for vds in [-0.5_f64, 0.8] {
            let load = |rsh: f64, squares: [f64; 2]| {
                let device_circuit = circuit(&format!(
                    "m1 d g s b nn l=1u w=10u nrd={} nrs={}\n.model nn {family} level=8 rsh={rsh}",
                    squares[0], squares[1]
                ));
                let device = device_circuit.device("m1").unwrap();
                let [drain_node, gate_node, source_node, bulk_node] =
                    [0, 1, 2, 3].map(|i| device.terminals()[i]);
                let mut coordinates = [drain_node, gate_node, source_node, bulk_node];
                let mut next = 4;
                for (index, present) in [(0, squares[0] > 0.), (2, squares[1] > 0.)] {
                    if present && rsh > 0. {
                        coordinates[index] = device.terminals()[next];
                        next += 1;
                    }
                }
                let mut solution = Vector::zeros(device_circuit.unknown_count());
                // External drops are deliberately large, with tiny RSH. The
                // nonlinear RHS must not depend on these linear branch drops.
                for (node, value) in [drain_node, source_node].into_iter().zip([10., -7.]) {
                    solution
                        .set(
                            device_circuit.unknowns().node_row(node).unwrap(),
                            polarity * value,
                        )
                        .unwrap();
                }
                for (node, value) in coordinates
                    .into_iter()
                    .zip([vds, 2.5, 0., vds.min(0.) - 0.3])
                {
                    solution
                        .set(
                            device_circuit.unknowns().node_row(node).unwrap(),
                            polarity * value,
                        )
                        .unwrap();
                }
                let history = device_circuit.state_history().unwrap();
                let mut trial = history.trial();
                let mut matrix = SparseMatrix::new(
                    device_circuit.unknown_count(),
                    device_circuit.unknown_count(),
                );
                let mut rhs = Vector::zeros(device_circuit.unknown_count());
                device_circuit
                    .load(
                        &LoadRequest {
                            mode: AnalysisMode::OperatingPoint,
                            solution: &solution,
                            model_context: &ModelContext::default(),
                            integration: None,
                            history: &history,
                            forcing: None,
                        },
                        &mut matrix,
                        &mut rhs,
                        &mut trial,
                    )
                    .unwrap();
                for (index, node) in [(0, drain_node), (2, source_node)] {
                    if coordinates[index] != node {
                        assert_eq!(
                            rhs.as_slice()[device_circuit.unknowns().node_row(node).unwrap()]
                                .abs()
                                .to_bits(),
                            0_f64.to_bits()
                        );
                    }
                }
                coordinates
                    .map(|node| rhs.as_slice()[device_circuit.unknowns().node_row(node).unwrap()])
            };
            let expected = load(0., [0., 0.]);
            for squares in [[1., 0.], [0., 1.], [1., 2.]] {
                let actual = load(1e-12, squares);
                for (actual_value, expected_value) in actual.into_iter().zip(expected) {
                    assert!(
                        (actual_value - expected_value).abs()
                            <= 1e-12f64.mul_add(expected_value.abs(), 1e-16),
                        "{family} {vds} {squares:?}: {actual:?} vs {expected:?}"
                    );
                }
            }
        }
    }
}

/// The producer's independently qualified complex terminal response must
/// survive the solver's matrix binding, source referencing and state solve.
#[test]
fn nqs_ac_matches_prepared_admittance_in_all_selector_modes() {
    use ngspice_rs::devices::{ModelResolver, bsim3};
    use ngspice_rs::primitives::Complex;
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for vds in [-0.8_f64, 0.8] {
            for (nqs, acnqs) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                // Nonzero common-mode bias is essential: a charge state
                // coordinate must never be treated as a referenced voltage.
                let volts = [vds + 0.4, 2.5, 0.4, vds.min(0.) + 0.05].map(|v| v * polarity);
                let model = format!(
                    ".model nn {family} level=8 capmod=3 nqsmod={nqs} acnqsmod={acnqs} cgdo=1e-10 cgso=2e-10"
                );
                let mos = format!("m1 d g s b nn l=1u w=10u m=2\n{model}");
                let source = format!(
                    "vd d 0 {}\nvg g 0 {} ac 1\nvs s 0 {}\nvb b 0 {}",
                    volts[0], volts[1], volts[2], volts[3]
                );
                let netlist = deck(&format!(
                    "{mos}\n{source}\n.options reltol=1e-9\n.ac dec 1 1meg 1t"
                ));
                let model_catalog = ModelResolver::new(&netlist.models).unwrap();
                let instance = &netlist.devices[0];
                let resolved = model_catalog.resolve(instance).unwrap().unwrap();
                let context = ModelContext::default();
                let (artifact, prepared) = bsim3::model_parameters(&resolved)
                    .unwrap()
                    .physical_model(&context)
                    .unwrap()
                    .compile_occurrence(instance, [1; 16])
                    .unwrap();
                let meta = artifact.metadata(&prepared).unwrap();
                let config = RunConfig::from_netlist(&netlist).unwrap();
                let request = config.plan_for(&netlist.analyses[0]).unwrap();
                let mut circuit = config.circuit(&netlist).unwrap();
                let device = circuit.device("m1").unwrap();
                assert_eq!(device.constitutive_nodes().len(), usize::from(nqs == 1));
                assert_eq!(device.external_terminals().len(), 4);
                assert_eq!(device.state_count(), if nqs == 1 { 31 } else { 28 });
                let plot = request.run(&mut circuit, &config.context()).unwrap();
                let width = artifact.descriptor().equations.len();
                let mut coordinates = volts.to_vec();
                if nqs == 1 {
                    coordinates.push(0.);
                }
                for index in 0..plot.point_count() {
                    let freq = plot.value("frequency", index).unwrap().re;
                    let mut real = vec![0.; width * width];
                    let mut imaginary = real.clone();
                    artifact
                        .evaluate_ac(
                            &prepared,
                            &coordinates,
                            std::f64::consts::TAU * freq,
                            &mut model_kernel_api::ac::AcPoint {
                                real: &mut real,
                                imaginary: &mut imaginary,
                            },
                        )
                        .unwrap();
                    let y = |row: usize, col: usize| {
                        Complex::new(real[row * width + col], imaginary[row * width + col])
                    };
                    let deficit = meta
                        .deficit_row
                        .map_or(Complex::ZERO, |q| -y(q, 1) / y(q, q));
                    if nqs == 1 {
                        let got = plot.value("v(m1#charge)", index).unwrap();
                        assert!(
                            (got - deficit).magnitude()
                                < 1e-10f64.mul_add(deficit.magnitude(), 1e-14),
                            "{family} {vds} {nqs}/{acnqs} {freq}: deficit {got:?} != {deficit:?}"
                        );
                    }
                    let mut sum = Complex::ZERO;
                    for (row, name) in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"].into_iter().enumerate()
                    {
                        let expected = -y(row, 1)
                            - meta
                                .deficit_row
                                .map_or(Complex::ZERO, |q| y(row, q) * deficit);
                        let got = plot.value(name, index).unwrap();
                        assert!(
                            (got - expected).magnitude()
                                < 1e-7f64.mul_add(expected.magnitude(), 1e-12),
                            "{family} {vds} {nqs}/{acnqs} {freq}: {name} {got:?} != {expected:?}"
                        );
                        sum = sum + got;
                    }
                    assert!(sum.magnitude() < 1e-11);
                }
            }
        }
    }
}

#[test]
fn nqs_states_are_independent_and_not_electrical_shunt_targets() {
    let body = concat!(
        "vd d 0 1\nvg g 0 2.5\nvs s 0 0.2\n",
        "m1 d g s s nn l=1u w=10u nrd=2 nrs=3\n",
        "m2 d g s s nn l=2u w=10u nrd=0 nrs=0 m=3\n",
        "m3 d g s s nn l=1u w=10u nqsmod=0 acnqsmod=1\n",
        ".model nn nmos level=8 rsh=10 nqsmod=1\n",
        ".options rshunt=1e6"
    );
    let netlist = deck(body);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config.circuit(&netlist).unwrap();
    let one = circuit.device("m1").unwrap();
    let two = circuit.device("m2").unwrap();
    let three = circuit.device("m3").unwrap();
    assert_eq!(one.terminals().len(), 7);
    assert_eq!(two.terminals().len(), 5);
    assert_eq!(one.external_terminals().len(), 4);
    assert_eq!(one.constitutive_nodes().len(), 1);
    assert_eq!(two.constitutive_nodes().len(), 1);
    assert_ne!(one.constitutive_nodes(), two.constitutive_nodes());
    assert_eq!(three.constitutive_nodes(), []);
    for node in one
        .constitutive_nodes()
        .iter()
        .chain(two.constitutive_nodes())
    {
        assert!(
            circuit
                .device(&format!("r__rshunt_{}", node.index()))
                .is_none()
        );
    }
    let plot = operating(body);
    for name in ["v(m1#charge)", "v(m2#charge)"] {
        assert!(plot.value(name, 0).unwrap().re.abs() < 1e-15);
    }
}

#[test]
fn nqs_trial_history_isolated_across_rejected_steps_and_temperature_candidates() {
    use ngspice_rs::devices::{AnalysisMode, LoadRequest, StateHistory};
    use ngspice_rs::maths::{
        SparseMatrix, Vector,
        integrator::{IntegrationMethod, StepHistory},
    };
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        let circuit = circuit(&format!(
            "m1 d g s s nn l=1u w=10u m=2\n.model nn {family} level=8 nqsmod=1"
        ));
        let n = circuit.unknown_count();
        let row = |name| {
            circuit
                .unknowns()
                .node_row(circuit.nodes().get(name).unwrap())
                .unwrap()
        };
        let mut solution = Vector::zeros(n);
        solution.as_mut_slice()[row("d")] = 1.4 * polarity;
        solution.as_mut_slice()[row("g")] = 2.9 * polarity;
        solution.as_mut_slice()[row("s")] = 0.4 * polarity;
        let deficit = row("m1#charge");
        let a = ModelContext::default();
        let b = ModelContext {
            temperature: 85.,
            ..a
        };
        let dt = 0.25e-12;
        let coefficients = StepHistory::new()
            .trial(IntegrationMethod::Trapezoidal, 1, dt, 0.5)
            .unwrap();
        let mut history = circuit.state_history().unwrap();
        let load =
            |history: &StateHistory, solution: &Vector, context: &ModelContext, transient: bool| {
                let mut matrix = SparseMatrix::new(n, n);
                let mut rhs = Vector::zeros(n);
                let mut trial = history.trial();
                circuit
                    .load(
                        &LoadRequest {
                            mode: if transient {
                                AnalysisMode::Transient { time: dt, dt }
                            } else {
                                AnalysisMode::OperatingPoint
                            },
                            solution,
                            model_context: context,
                            integration: transient.then_some(&coefficients),
                            history,
                            forcing: None,
                        },
                        &mut matrix,
                        &mut rhs,
                        &mut trial,
                    )
                    .unwrap();
                (trial, matrix, rhs)
            };
        let (initial, _, _) = load(&history, &solution, &a, false);
        history.commit(initial).unwrap();
        let accepted = history.clone();
        solution.as_mut_slice()[row("g")] =
            f64::mul_add(polarity, 0.1, solution.as_mut_slice()[row("g")]);
        solution.as_mut_slice()[deficit] = -polarity * 1.8e-6;
        let (first, matrix, rhs) = load(&history, &solution, &a, true);
        assert_eq!(first.values()[28], solution.as_slice()[deficit]);
        assert_ne!(first.values()[29], accepted.accepted(1).unwrap()[29]);
        assert_ne!(first.values()[30], 0.);
        let (other, _, _) = load(&history, &solution, &b, true);
        assert_ne!(first.values()[29], other.values()[29]);
        assert_eq!(history, accepted);
        let (repeated, repeated_matrix, repeated_rhs) = load(&history, &solution, &a, true);
        assert_eq!(first.values(), repeated.values());
        assert_eq!(rhs.as_slice(), repeated_rhs.as_slice());
        for i in 0..n {
            for j in 0..n {
                assert_eq!(matrix.get(i, j), repeated_matrix.get(i, j));
            }
        }
        assert_eq!(history, accepted);
        history.commit(repeated).unwrap();
        assert_eq!(history.accepted(1).unwrap(), first.values());
        assert_eq!(history.accepted(2), accepted.accepted(1));
    }
}

#[test]
fn acnqs_only_keeps_the_quasi_static_transient_law() {
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        let solve = |acnqs| {
            let netlist = deck(&format!(
                "vd d 0 {}\nvg g 0 pwl(0 {} 0.4n {} 0.8n {})\nvs s 0 {}\nm1 d g s s nn l=1u w=10u m=2\n.model nn {family} level=8 capmod=3 nqsmod=0 acnqsmod={acnqs}\n.tran 1p 1n 0 1p",
                1.4 * polarity,
                1.2 * polarity,
                2.9 * polarity,
                1.8 * polarity,
                0.4 * polarity
            ));
            let config = RunConfig::from_netlist(&netlist).unwrap();
            let mut circuit = config.circuit(&netlist).unwrap();
            assert_eq!(circuit.device("m1").unwrap().constitutive_nodes(), []);
            config
                .plan_for(&netlist.analyses[0])
                .unwrap()
                .run(&mut circuit, &config.context())
                .unwrap()
        };
        let qs = solve(0);
        let ac = solve(1);
        assert_eq!(qs.point_count(), ac.point_count());
        for name in ["time", "v(d)", "v(g)", "v(s)", "i(vd)", "i(vg)", "i(vs)"] {
            assert_eq!(qs.column(name), ac.column(name), "{family} {name}");
        }
    }
}
