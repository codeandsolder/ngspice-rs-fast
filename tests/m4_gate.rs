//! M4 bounded production gate: independent equations, conservation and ownership.
//! C-golden DC/AC/common-time comparisons live in `xtask golden verify`.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::{
    AnalysisMode, Circuit, Forcing, Limit, LoadRequest, ModelContext, TransientTiming,
};
use ngspice_rs::maths::integrator::{DEFAULT_XMU, IntegrationMethod, StepHistory};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::AnalysisKind;
use std::path::Path;
const VT: f64 = (1.380_648_52e-23 / 1.602_176_620_8e-19) * 300.15;
fn circuit(body: &str) -> Circuit {
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("m4.cir"),
            &format!("M4\n{body}\n.end\n"),
        ))
        .unwrap();
    Circuit::from_netlist(&n).unwrap()
}
fn run(
    c: &mut Circuit,
    kind: AnalysisKind,
    args: &[&str],
) -> ngspice_rs::primitives::SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, args.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(c, &AnalysisContext::default()))
}
fn close(a: f64, b: f64, relative: f64, absolute: f64) {
    assert!(
        (a - b).abs() <= oracle_math::product_add(relative, b.abs(), absolute),
        "{a:e} != {b:e}"
    );
}
#[test]
fn diode_dc_obeys_junction_law_kcl_and_matches_c() {
    let path = ngspice_conformance::fixtures::workspace_root()
        .unwrap()
        .join("conformance/netlists/diode_dc.cir");
    let n = Parser::new().parse_file(path).unwrap();
    let mut c = Circuit::from_netlist(&n).unwrap();
    // Independent ngspice-47 sweep, reltol 1e-12 and vntol/abstol
    // 1e-15. The default-tolerance C golden contains prematurely accepted
    // iterates; the physical acceptance contract must not reproduce them.
    let reference = [
        (0., 0.),
        (0.249_999_842_102_342_5, -1.578_976_574_598_441e-10),
        (0.497_723_772_368_556_1, -2.276_227_631_443_917e-6),
        (0.605_146_108_055_574_3, -1.448_538_919_444_257e-4),
        (0.629_440_710_771_842_5, -3.705_592_892_281_575e-4),
    ];
    for (arguments, relative, absolute, tight) in [
        (vec!["v1", "0", "1", "0.25"], 1e-3_f64, 1e-12, false),
        (
            vec![
                "v1",
                "0",
                "1",
                "0.25",
                "rtol=1e-12",
                "vntol=1e-15",
                "abstol=1e-15",
            ],
            1e-9,
            1e-15,
            true,
        ),
    ] {
        let got = run(&mut c, AnalysisKind::DcSweep, &arguments).unwrap();
        assert_eq!(got.point_count(), reference.len());
        for (point, &(expected_v, expected_i)) in reference.iter().enumerate() {
            let vin = got.value("v(in)", point).unwrap().re;
            close(vin, [0., 0.25, 0.5, 0.75, 1.][point], 0., 1e-15);
            let v = got.value("v(out)", point).unwrap().re;
            let branch = got.value("i(v1)", point).unwrap().re;
            let diode = 1e-12_f64.mul_add(v, 1e-14 * (v / VT).exp_m1());
            let resistor = (vin - v) / 1e3;
            assert!(
                (resistor - diode).abs()
                    <= relative.mul_add(resistor.abs().max(diode.abs()), absolute),
                "Vin={vin}: resistor {resistor:e}, junction {diode:e}"
            );
            close(branch, -resistor, relative, absolute);
            if point == 0 {
                close(vin, 0., 0., 1e-30);
                close(v, 0., 0., 1e-30);
                close(branch, 0., 0., 1e-30);
            }
            if tight {
                close(branch, -diode, 1e-9, 1e-15);
                close(v, expected_v, 1e-9, 1e-30);
                close(branch, expected_i, 1e-9, 1e-30);
            }
        }
    }
}
#[test]
fn bjt_forward_reverse_gain_kcl_and_polarity_are_physical() {
    for (family, pol) in [("npn", 1.), ("pnp", -1.)] {
        let mut c = circuit(&format!(
            "vc c 0 {}\nvb b 0 {}\nve e 0 0\nq1 c b e qm\n.model qm {family}(is=1e-14 bf=80 br=2)",
            pol * 2.,
            pol * 0.62
        ));
        let p = run(&mut c, AnalysisKind::OperatingPoint, &[]).unwrap();
        let ibe = 1e-14 * (oracle_math::exp_delta(0.62 / VT));
        let vbc = 0.62 - 2.;
        let arg = (3. * VT / (vbc * std::f64::consts::E)).powi(3);
        let ibc = -1e-14 * (1. + arg);
        // bjtload.c: the default-geometry substrate junction is gmin from the
        // grounded substrate to the collector (vertical NPN) or the base
        // (lateral PNP); that current leaves through ground.
        let (substrate_c, substrate_b) = if pol > 0. {
            (1e-12 * 2., 0.)
        } else {
            (0., 1e-12 * -0.62)
        };
        let ic = oracle_math::product_add(
            pol,
            oracle_math::sub_product(oracle_math::sub_product(ibe, 1.5, ibc), 1e-12, vbc),
            substrate_c,
        );
        let ib = oracle_math::product_add(
            pol,
            oracle_math::add_product(ibe / 80. + ibc / 2., 1e-12, 0.62 + vbc),
            substrate_b,
        );
        close(-p.value("i(vc)", 0).unwrap().re, ic, 1e-8, 1e-12);
        close(-p.value("i(vb)", 0).unwrap().re, ib, 1e-8, 1e-12);
        close(
            p.value("i(vc)", 0).unwrap().re
                + p.value("i(vb)", 0).unwrap().re
                + p.value("i(ve)", 0).unwrap().re,
            -(substrate_c + substrate_b),
            0.,
            1e-15,
        );
    }
}
#[test]
fn mos1_cutoff_linear_saturation_reversal_and_polarity_follow_square_law() {
    for (family, pol) in [("nmos", 1.), ("pmos", -1.)] {
        for (vd, vg) in [(0.2_f64, 0.), (0.2, 2.), (2., 2.), (-0.2, 2.), (-2., 2.)] {
            let mut c = circuit(&format!(
                "vd d 0 {}\nvg g 0 {}\nvb bulk 0 {}\nm1 d g 0 bulk mm w=10u l=1u\n.model mm {family}(vto={pol} kp=1e-4 lambda=0.02)",
                pol * vd,
                pol * vg,
                pol * vd.min(0.)
            ));
            let p = run(&mut c, AnalysisKind::OperatingPoint, &[]).unwrap();
            let vds = f64::abs(vd);
            let vgs = vg - vd.min(0.);
            let over = vgs - 1.;
            let channel = if over <= 0. {
                0.
            } else if vds >= over {
                0.5 * 1e-3 * over * over * (oracle_math::add_product(1., 0.02, vds))
            } else {
                1e-3 * vds
                    * (oracle_math::sub_product(over, 0.5, vds))
                    * (oracle_math::add_product(1., 0.02, vds))
            };
            let body = if vd < 0. {
                0.
            } else if vd >= 3. * VT {
                1e-14
            } else {
                -1e-14 * (oracle_math::exp_delta(-vd / VT))
            };
            let expected = pol
                * (oracle_math::add_product(
                    oracle_math::product_add(vd.signum(), channel, body),
                    1e-12,
                    vd.max(0.),
                ));
            close(-p.value("i(vd)", 0).unwrap().re, expected, 1e-8, 1e-12);
            close(p.value("i(vg)", 0).unwrap().re, 0., 0., 1e-15);
        }
    }
}
#[test]
fn nonlinear_charge_companion_conserves_charge_on_accepted_timepoints() {
    let mut c = circuit(
        "v1 in 0 pulse(0.2 0.4 10u 20u 20u 20u 100u)\nd1 in 0 dm\n.model dm d(is=1e-14 cjo=1u vj=1 m=0.5)",
    );
    let p = run(
        &mut c,
        AnalysisKind::Transient,
        &["1u", "50u", "0", "0.05u", "rtol=1e-5"],
    )
    .unwrap();
    let charge = |v: f64| 2e-6 * (1. - (1. - v).sqrt());
    let dynamic = |row: usize| {
        let v = p.value("v(in)", row).unwrap().re;
        -p.value("i(v1)", row).unwrap().re
            - (oracle_math::product_add(1e-14, oracle_math::exp_delta(v / VT), 1e-12 * v))
    };
    let mut integrated = 0.;
    for row in 1..p.point_count() {
        let dt = p.value("time", row).unwrap().re - p.value("time", row - 1).unwrap().re;
        assert!(dt > 0.);
        integrated += oracle_math::product(0.5 * dt, dynamic(row) + dynamic(row - 1));
    }
    let charge_delta = charge(p.value("v(in)", p.point_count() - 1).unwrap().re) - charge(0.2);
    close(integrated, charge_delta, 1e-4, 1e-14);
}
#[test]
fn all_device_charge_pairs_are_disposable_and_integrate_actual_nonlinear_q() {
    for body in [
        "v1 a 0 0.3\nd1 a 0 dm\n.model dm d(cjo=1u vj=1)",
        "v1 a 0 0.3\nd1 a 0 dm\n.model dm d(cjo=1u vj=1 tt=100n vp=0.05)",
        "vc c 0 2\nvb a 0 0.3\nq1 c a 0 qm\n.model qm npn(cje=1u cjc=2u tf=1n)",
        "vd d 0 2\nvg a 0 0.3\nm1 d a 0 0 mm\n.model mm nmos(vto=1 cbd=1u cbs=2u cgso=0.01 cgdo=0.02)",
    ] {
        let c = circuit(body);
        let context = ModelContext::default();
        let solved = ngspice_rs::analysis::bias::solve_dc(
            &c,
            &context,
            &ngspice_rs::analysis::newton::NewtonOptions::default(),
            &[],
            None,
            None,
        )
        .unwrap();
        let mut history = c.state_history().unwrap();
        history.initialize(solved.trial).unwrap();
        let before = history.clone();
        let mut x = solved.values;
        let row = c.unknowns().node_row(c.nodes().get("a").unwrap()).unwrap();
        x.as_mut_slice()[row] += 0.01;
        // Independently change the active diode's private charge coordinate:
        // rejected trials must not advance either charge history.
        if let Some(node) = c.nodes().get("d1#qp") {
            let row = c.unknowns().node_row(node).unwrap();
            x.as_mut_slice()[row] += 1e-5;
        }
        let dt = 1e-6;
        let coeff = StepHistory::new()
            .trial(IntegrationMethod::Trapezoidal, 1, dt, DEFAULT_XMU)
            .unwrap();
        let load = || {
            let mut trial = history.trial();
            c.load(
                &LoadRequest {
                    mode: AnalysisMode::Transient { time: dt, dt },
                    solution: &x,
                    model_context: &context,
                    integration: Some(&coeff),
                    history: &history,
                    forcing: Some(Forcing {
                        limit: Limit::Right,
                        timing: TransientTiming::new(dt, 10. * dt, dt).unwrap(),
                    }),
                },
                &mut SparseMatrix::new(c.unknown_count(), c.unknown_count()),
                &mut Vector::zeros(c.unknown_count()),
                &mut trial,
            )
            .unwrap();
            trial
        };
        let first = load();
        let repeat = load();
        assert_eq!(first.values(), repeat.values());
        assert_eq!(history, before);
        for (index, device) in c.devices().iter().enumerate() {
            let base = c.state_rows(index).unwrap().start;
            for slot in device.truncation_slots() {
                let q = first.values()[base + slot];
                let old = history.accepted(1).unwrap()[base + slot];
                close(
                    first.values()[base + slot + 1],
                    (q - old) / dt,
                    1e-12,
                    1e-12,
                );
            }
        }
    }
}
#[test]
fn typed_nested_source_and_temperature_sweeps_are_bounded_and_nonmutating() {
    use ngspice_rs::analysis::sweep::SweepTarget;
    // Programmatic names need not use SPICE's first-letter convention:
    // target types come from physical source metadata, never string prefixes.
    let mut named = circuit("r1 a 0 1k");
    let a = named.nodes().get("a").unwrap();
    for (name, voltage) in [("bias", true), ("drive", false)] {
        named
            .add_device(Box::new(
                ngspice_rs::devices::IndependentSource::new(
                    name,
                    [a, ngspice_rs::primitives::NodeId::GROUND],
                    voltage,
                    1.,
                    ngspice_rs::primitives::Complex::ZERO,
                    ngspice_rs::devices::Waveform::Constant(1.),
                )
                .unwrap(),
            ))
            .unwrap();
    }
    named.finalize().unwrap();
    for (name, expected) in [
        ("bias", SweepTarget::VoltageSource("bias".into())),
        ("drive", SweepTarget::CurrentSource("drive".into())),
    ] {
        let axes = ngspice_rs::analysis::sweep::resolve(
            &named,
            &AnalysisInput::with_arguments(AnalysisKind::DcSweep, [name, "0", "1", "0.5"])
                .resolve()
                .unwrap(),
            &AnalysisContext::default(),
        )
        .unwrap();
        assert_eq!(axes[0].target, expected);
    }
    let mut c = circuit("v1 a 0 1\nv2 b 0 2\nr1 a b 1k");
    let p = run(
        &mut c,
        AnalysisKind::DcSweep,
        &["v1", "0", "1", "0.5", "v2", "1", "2", "1"],
    )
    .unwrap();
    assert_eq!(p.point_count(), 6);
    // C (dctrcurv.c) writes only the inner scale; v(b) carries the outer v2.
    assert_eq!(p.variables()[0].name, "v(v-sweep)");
    assert!(p.variable_index("sweep(v2)").is_none());
    for row in 0..6 {
        let inner =
            oracle_math::exact_integer(row % 3).expect("reference integer fits binary64") * 0.5;
        let outer =
            1. + oracle_math::exact_integer(row / 3).expect("reference integer fits binary64");
        close(
            p.value("i(v1)", row).unwrap().re,
            (outer - inner) / 1e3,
            1e-12,
            1e-15,
        );
        close(p.value("v(v-sweep)", row).unwrap().re, inner, 0., 0.);
        close(p.value("v(b)", row).unwrap().re, outer, 1e-12, 1e-15);
    }
    let original = run(&mut c, AnalysisKind::OperatingPoint, &[]).unwrap();
    close(original.value("v(a)", 0).unwrap().re, 1., 0., 1e-15);
    // Resistor targets are supported (tests/dc_sweeps.rs); only invalid axes fail.
    for args in [
        vec!["v1", "0", "1", "0.5", "v1", "1", "2", "1"],
        vec!["v1", "0", "1", "0"],
        vec!["v1", "0", "1000", "0.1", "v2", "0", "1000", "0.1"],
    ] {
        assert!(run(&mut c, AnalysisKind::DcSweep, &args).is_err());
    }
    let mut temp = circuit("v1 a 0 1\nr1 a 0 rm 1k\n.model rm r(tc1=0.001)");
    let p = run(
        &mut temp,
        AnalysisKind::DcSweep,
        &["temp", "27", "37", "10"],
    )
    .unwrap();
    close(p.value("i(v1)", 1).unwrap().re, -1. / 1010., 1e-12, 1e-15);
}
#[test]
fn unsupported_physics_and_initialization_are_explicit_not_successful_zero_stamps() {
    for body in [
        "d1 a 0 dm\n.model dm d(rsw=1)",
        // Gummel-Poon physics is ported (#87); quasi-saturation and excess
        // phase are not.
        "q1 c b 0 qm\n.model qm npn(rco=10)",
        "q1 c b 0 qm\n.model qm npn(tf=1n ptf=30)",
        "m1 d g 0 0 mm\n.model mm nmos(nlev=7)",
    ] {
        let n = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("unsupported.cir"),
                &format!("unsupported\n{body}\n.end\n"),
            ))
            .unwrap();
        assert!(Circuit::from_netlist(&n).is_err());
    }
    // BSIM3 (level 49) now elaborates to a DC device; its charge/AC/noise
    // analyses are the explicit gaps.
    let bsim3 = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("bsim3.cir"),
            "bsim3\nm1 d g 0 0 mm\n.model mm nmos(level=49)\n.end\n",
        ))
        .unwrap();
    assert!(Circuit::from_netlist(&bsim3).is_ok());
    let mut c = circuit("v1 a 0 0.3\nd1 a 0 dm\n.model dm d");
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("ic.cir"),
            "ic\nv1 a 0 0.3\nd1 a 0 dm\n.model dm d\n.ic v(a)=0.2\n.tran 1u 10u\n.end\n",
        ))
        .unwrap();
    let config = RunConfig::from_netlist(&n).unwrap();
    let request = config.plan_for(&n.analyses[0]).unwrap();
    // Nonlinear .ic (#99): the transient operating point forces v(a)=0.2
    // against the source, an explicit contradiction (C: a 1e10 compromise).
    let error = request.run(&mut c, &config.context()).unwrap_err();
    assert!(error.to_string().contains(".ic V(a)=0.2"), "{error}");
}
#[test]
fn transistor_small_signal_jacobians_are_derivatives_of_the_dc_equations() {
    for body in [
        "vc c 0 2\nvb b 0 0.62\nve e 0 0\nq1 c b e qm\n.model qm npn(is=1e-14 bf=80 br=2 cje=20p cjc=5p tf=1n)",
        "vc c 0 -2\nvb b 0 -0.62\nve e 0 0\nq1 c b e qm\n.model qm pnp(is=1e-14 bf=80 br=2 cje=20p cjc=5p tf=1n)",
        "vd c 0 0.2\nvg b 0 2\nvs e 0 0\nvb bulk 0 -0.5\nm1 c b e bulk mm w=10u l=1u\n.model mm nmos(vto=1 kp=1e-4 gamma=0.4 phi=0.6 lambda=0.02)",
        "vd c 0 -0.2\nvg b 0 -2\nvs e 0 0\nvb bulk 0 0.5\nm1 c b e bulk mm w=10u l=1u\n.model mm pmos(vto=-1 kp=1e-4 gamma=0.4 phi=0.6 lambda=0.02)",
    ] {
        let c = circuit(body);
        let context = ModelContext::default();
        let history = c.state_history().unwrap();
        let bias = ngspice_rs::analysis::bias::solve_dc(
            &c,
            &context,
            &ngspice_rs::analysis::newton::NewtonOptions::default(),
            &[],
            None,
            None,
        )
        .unwrap()
        .values;
        let system = c.small_signal_system(&context, &bias).unwrap();
        let row = c.unknowns().node_row(c.nodes().get("c").unwrap()).unwrap();
        let residual = |x: &Vector| {
            let mut a = SparseMatrix::new(c.unknown_count(), c.unknown_count());
            let mut b = Vector::zeros(c.unknown_count());
            let mut trial = history.trial();
            c.load(
                &LoadRequest {
                    mode: AnalysisMode::OperatingPoint,
                    solution: x,
                    model_context: &context,
                    integration: None,
                    history: &history,
                    forcing: None,
                },
                &mut a,
                &mut b,
                &mut trial,
            )
            .unwrap();
            a.triplets()
                .iter()
                .filter(|t| t.row == row)
                .map(|t| t.value * x.as_slice()[t.col])
                .sum::<f64>()
                - b.as_slice()[row]
        };
        for node in c.nodes().nodes() {
            let Some(col) = c.unknowns().node_row(node.id) else {
                continue;
            };
            let h = 1e-6;
            let mut low = bias.clone();
            let mut high = bias.clone();
            low.as_mut_slice()[col] -= h;
            high.as_mut_slice()[col] += h;
            let numerical = (residual(&high) - residual(&low)) / (2. * h);
            let analytic = system
                .a
                .triplets()
                .iter()
                .filter(|t| t.row == row && t.col == col)
                .map(|t| t.value)
                .sum::<f64>();
            close(numerical, analytic, 1e-6, 1e-10);
        }
    }
}

#[test]
fn source_stepping_rescues_a_bounded_iteration_budget_without_changing_physics() {
    let c = circuit("i1 0 a 1m\nd1 a 0 dm\n.model dm d(is=1m)");
    let context = ModelContext::default();
    let history = c.state_history().unwrap();
    let zero = Vector::zeros(c.unknown_count());
    // The legacy global-damping policy, whose iteration counts this bounded
    // budget was designed around (and which the unphased `newton::solve`
    // below always applies).
    let options = ngspice_rs::analysis::newton::NewtonOptions {
        max_iterations: 4,
        limiting: ngspice_rs::analysis::newton::StepLimiting::Global,
        ..Default::default()
    };
    let load = |x: &Vector, gmin: f64| {
        let mut a = SparseMatrix::new(1, 1);
        let mut b = Vector::zeros(1);
        let mut trial = history.trial();
        c.load(
            &LoadRequest {
                mode: AnalysisMode::OperatingPoint,
                solution: x,
                model_context: &context,
                integration: None,
                history: &history,
                forcing: None,
            },
            &mut a,
            &mut b,
            &mut trial,
        )?;
        a.add(0, 0, gmin)?;
        Ok::<_, ngspice_rs::primitives::SpiceError>((a, b, trial))
    };
    // Both direct Newton and the first full-source gmin stage exhaust the
    // budget. Successful solve_dc therefore necessarily used source stepping.
    for gmin in [0., 1e-3] {
        let error =
            ngspice_rs::analysis::newton::solve(&zero, &[false], &options, |x| load(x, gmin))
                .unwrap_err();
        assert!(error.to_string().contains("iteration limit"), "{error}");
    }
    let solved =
        ngspice_rs::analysis::bias::solve_dc(&c, &context, &options, &[], None, None).unwrap();
    // The full-source stage converges in NIiter's sense (update within
    // reltol |v| + vntol, 1e-3 relative here) and returns the last load's
    // iterate (CKTrhsOld): this one stops 3.3e-6 relative from vt ln 2, and
    // C ngspice's own 20-step source stepping on this diode
    // (`.options noopiter gminsteps=0 srcsteps=20`) stops 4.5e-4 away.
    close(solved.values.as_slice()[0], VT * 2_f64.ln(), 1e-3, 1e-12);
    assert_eq!(history.depth(), 0);
}

#[test]
fn gmin_stepping_resolves_a_singular_initial_jacobian_without_accepting_trials() {
    #[derive(Debug)]
    struct Cubic {
        nodes: [ngspice_rs::primitives::NodeId; 2],
        accepted: std::rc::Rc<std::cell::Cell<usize>>,
    }
    impl ngspice_rs::devices::Device for Cubic {
        /// Like a C `DEVsetup`, allocate the elements even though the load
        /// stamps zero at v = 0 (where `LoadGmin` then acts).
        fn setup_matrix(
            &self,
            setup: &mut ngspice_rs::devices::setup::MatrixSetup<'_>,
        ) -> ngspice_rs::primitives::SpiceResult<bool> {
            setup.conductance(self.nodes[0], self.nodes[1]);
            Ok(true)
        }
        fn name(&self) -> &'static str {
            "x1"
        }
        fn designator(&self) -> char {
            'x'
        }
        fn terminals(&self) -> &[ngspice_rs::primitives::NodeId] {
            &self.nodes
        }
        fn is_nonlinear(&self) -> bool {
            true
        }
        fn stamp(
            &self,
            context: &mut ngspice_rs::devices::StampContext<'_>,
        ) -> ngspice_rs::primitives::SpiceResult<()> {
            let [a, b] = self.nodes;
            let v = context.node_voltage(a) - context.node_voltage(b);
            let g = 3. * v * v;
            context.stamp(a, a, g)?;
            context.stamp(b, b, g)?;
            context.stamp(a, b, -g)?;
            context.stamp(b, a, -g)?;
            context.stamp_rhs(a, oracle_math::product_sub(g, v, v * v * v))?;
            context.stamp_rhs(b, oracle_math::product_sub(v * v, v, g * v))
        }
        fn assemble_small_signal(
            &self,
            context: &mut ngspice_rs::devices::LinearContext<'_>,
            bias: &Vector,
        ) -> ngspice_rs::primitives::SpiceResult<()> {
            let v = context
                .unknowns
                .node_row(self.nodes[0])
                .and_then(|r| bias.get(r))
                .unwrap_or(0.);
            context.nodal(self.nodes, 3. * v * v, false)
        }
        fn accept_notifier(&self) -> Option<&dyn ngspice_rs::devices::DeviceAcceptNotification> {
            Some(self)
        }
    }

    impl ngspice_rs::devices::DeviceAcceptNotification for Cubic {
        fn accept(&self, _: &ngspice_rs::devices::AcceptContext<'_>) {
            self.accepted.set(self.accepted.get() + 1);
        }
    }
    let mut c = circuit("i1 0 a 1");
    let a = c.nodes().get("a").unwrap();
    let accepted = std::rc::Rc::new(std::cell::Cell::new(0));
    c.add_device(Box::new(Cubic {
        nodes: [a, ngspice_rs::primitives::NodeId::GROUND],
        accepted: accepted.clone(),
    }))
    .unwrap();
    c.finalize().unwrap();
    let solved = ngspice_rs::analysis::bias::solve_dc(
        &c,
        &ModelContext::default(),
        &ngspice_rs::analysis::newton::NewtonOptions::default(),
        &[],
        None,
        None,
    )
    .unwrap();
    close(solved.values.as_slice()[0], 1., 1e-8, 1e-12);
    assert_eq!(accepted.get(), 0);
    c.accept_solution(&solved.values, None).unwrap();
    assert_eq!(accepted.get(), 1);
}

#[test]
fn continuation_never_accepts_a_regularized_nonunique_final_circuit() {
    let c = circuit("d1 a b dm\n.model dm d");
    assert!(
        ngspice_rs::analysis::bias::solve_dc(
            &c,
            &ModelContext::default(),
            &ngspice_rs::analysis::newton::NewtonOptions::default(),
            &[],
            None,
            None
        )
        .is_err()
    );
}

#[test]
fn new_m4_fixtures_parse_write_parse_with_a_fixed_point() {
    for name in [
        "m4_diode_ac",
        "m4_diode_tran",
        "m4_bjt_ac",
        "m4_bjt_tran",
        "m4_mos1_ac",
        "m4_mos1_tran",
    ] {
        let n = Parser::new()
            .parse_file(
                ngspice_conformance::fixtures::workspace_root()
                    .unwrap()
                    .join(format!("conformance/netlists/{name}.cir")),
            )
            .unwrap();
        let text = ngspice_rs::netlist::write_netlist(&n).unwrap();
        let round = Parser::new()
            .parse_deck(&parse_deck_text(Path::new("round.cir"), &text))
            .unwrap();
        assert!(ngspice_rs::netlist::semantic_eq(&n, &round));
        assert_eq!(text, ngspice_rs::netlist::write_netlist(&round).unwrap());
    }
}
