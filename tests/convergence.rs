//! #106 convergence parity: ngspice's device voltage limiting and its `CKTop`
//! continuation schedules, exercised without the C binary.
//!
//! The C-parity evidence is the `m7_conv_*` goldens (`cargo xtask golden
//! verify`); these tests pin the mechanisms: `DEVpnjlim`/`DEVfetlim`/
//! `DEVlimvds`, the `MODEINITJCT` start, the limiting-aware convergence test
//! (a returned point is always an exact evaluation), `.options noopiter`, the
//! stage sequences of `dynamic_gmin`, `spice3_gmin`, `gillespie_src` and
//! `spice3_src`, and the explicit failure that names the unported `optran.c`
//! fallback.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::bias::{
    AttemptOutcome, DcOutcome, DcReport, DcSettings, DcStrategy, OPTRAN_NOT_PORTED, solve_dc_with,
};
use ngspice_rs::analysis::newton::StepLimiting;
use ngspice_rs::analysis::{AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::limiting::{critical_voltage, fetlim, limvds, pnjlim};
use ngspice_rs::devices::{Circuit, ModelContext};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::Netlist;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};
use std::path::Path;

/// `kT/q` at 27 C with ngspice's constants.
const VT: f64 = (1.380_648_52e-23 / 1.602_176_620_8e-19) * 300.15;
/// A 10 V source into a 1e-14 A diode through 1 ohm: from the zero seed a
/// plain Newton step lands the junction near 10 V, where `exp(v/vt)` overflows.
const HARD_DIODE: &str = "v1 a 0 dc 10\nr1 a b 1\nd1 b 0 dm\n.model dm d(is=1e-14)";
/// The cross-coupled BJT pair of the `m7_conv_latch_*` fixtures.
const LATCH: &str = "vcc vcc 0 dc 5
rc1 vcc c1 1k
rc2 vcc c2 1.2k
rb1 c1 b2 10k
rb2 c2 b1 10k
rx1 b1 0 4.7k
rx2 b2 0 4.7k
q1 c1 b1 0 qmod
q2 c2 b2 0 qmod
.model qmod npn(is=1e-14 bf=100)";

fn parse(body: &str) -> Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("convergence.cir"),
            &format!("convergence\n{body}\n.end\n"),
        ))
        .unwrap()
}

fn request(arguments: &[&str]) -> AnalysisInput {
    AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, arguments.iter().copied())
}

fn resolved_dc(input: AnalysisInput) -> SpiceResult<DcSettings> {
    input.resolve().map(|plan| plan.dc_settings().clone())
}

/// A DC solve of `body` with request `arguments`, and its report.
fn solve(body: &str, arguments: &[&str]) -> (SpiceResult<Vector>, DcReport) {
    let circuit = Circuit::from_netlist(&parse(body)).unwrap();
    let settings = resolved_dc(request(arguments)).unwrap();
    match solve_dc_with(
        &circuit,
        &ModelContext::default(),
        &settings,
        &[],
        None,
        None,
    ) {
        Ok(solved) => (Ok(solved.solution.values), solved.report),
        Err(failure) => (Err(failure.error), *failure.report),
    }
}

/// `.op` of `body` through the deck's options, as `spice-rs simulate` runs it.
fn operating_point(body: &str) -> Plot {
    let netlist = parse(body);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let request = config.plan(request(&[])).unwrap();
    request.run(&mut circuit, &config.context()).unwrap()
}

fn value(plot: &Plot, name: &str) -> f64 {
    plot.value(name, 0).unwrap().re
}

fn attempts(report: &DcReport) -> Vec<(DcStrategy, AttemptOutcome)> {
    report
        .attempts
        .iter()
        .map(|attempt| (attempt.strategy, attempt.outcome))
        .collect()
}

fn assert_original_equations_solved(report: &DcReport) {
    let last = report.stages.last().unwrap();
    assert!(last.converged() && last.is_unregularized(), "{last:?}");
}

#[test]
fn pnjlim_compresses_forward_steps_and_bounds_reverse_ones() {
    let vcrit = critical_voltage(VT, 1e-14);
    // DIOtVcrit = vt ln(vt / (sqrt 2 Is)), about 0.73 V for 1e-14 A.
    assert!((oracle_math::sub_product(vcrit, VT, (VT / (2f64.sqrt() * 1e-14)).ln())).abs() < 1e-15);
    assert!((0.7..0.75).contains(&vcrit), "{vcrit}");
    // From a non-positive voltage a step above vcrit lands at vt ln(v / vt).
    let step = pnjlim(10., 0., VT, vcrit);
    assert!(step.limited);
    assert!((oracle_math::sub_product(step.value, VT, (10. / VT).ln())).abs() < 1e-15);
    // From a forward bias the step is logarithmic in the excess: a 9 V
    // request moves the junction by a few vt only.
    let step = pnjlim(10., 0.7, VT, vcrit);
    assert!(
        step.limited && step.value > 0.7 && step.value < oracle_math::add_product(0.7, 10., VT)
    );
    // Repeated limiting climbs monotonically and never overshoots.
    let mut v = 0.;
    for _ in 0..50 {
        let next = pnjlim(10., v, VT, vcrit).value;
        assert!(next >= v && next <= 10.);
        v = next;
    }
    // Small steps and steps below vcrit are untouched.
    assert!(!pnjlim(0.70, 0.69, VT, vcrit).limited);
    assert!(!pnjlim(0.5, -3., VT, vcrit).limited);
    // Gillespie's reverse limit: at most -(vold + 1) from a forward bias,
    // 2 vold - 1 from a reverse one.
    assert_eq!(pnjlim(-50., 0.6, VT, vcrit).value, -1.6);
    assert_eq!(pnjlim(-50., -2., VT, vcrit).value, -5.);
}

#[test]
fn fetlim_and_limvds_bound_gate_and_drain_steps() {
    let vto = 0.8;
    // An off device rising past threshold stops at vto + 0.5.
    assert_eq!(fetlim(5., 0., vto), vto + 0.5);
    // A strongly on device may not fall below vto + 2 in one step...
    assert_eq!(fetlim(0., 5., vto), vto + 2.);
    // ... nor rise by more than 2 |vold - vto| + 2.
    let vold = 5.;
    assert_eq!(
        fetlim(50., vold, vto),
        oracle_math::add_product(vold, 2., vold - vto) + 2.
    );
    // In the middle region the step is clamped to [vto - 0.5, vto + 4].
    assert_eq!(fetlim(-5., 1.5, vto), vto - 0.5);
    assert_eq!(fetlim(10., 1.5, vto), vto + 4.);
    // Drain-source: below 3.5 V the new value is clamped to [-0.5, 4].
    assert_eq!(limvds(10., 1.), 4.);
    assert_eq!(limvds(-10., 1.), -0.5);
    // Above 3.5 V growth is at most 3 vold + 2 and a fall stops at 2 V.
    assert_eq!(limvds(100., 5.), 17.);
    assert_eq!(limvds(0., 5.), 2.);
    assert_eq!(limvds(4., 5.), 4.);
}

#[test]
fn device_limiting_solves_an_overdriven_junction_directly_at_an_exact_point() {
    let (solution, report) = solve(HARD_DIODE, &[]);
    let x = solution.unwrap();
    assert_eq!(report.outcome, DcOutcome::Converged(DcStrategy::Direct));
    assert_eq!(
        attempts(&report),
        [(DcStrategy::Direct, AttemptOutcome::Converged)]
    );
    assert_original_equations_solved(&report);
    // C's itl1 default bounds the direct solve.
    assert!(report.stages[0].iterations <= 100, "{report:?}");
    // The returned point satisfies the unmodified KCL at the junction to
    // NIiter's accuracy: the limited loads never converge, so the last load
    // was exact, but NIiter returns that load's iterate (CKTrhsOld) once the
    // next update is within reltol 1e-3 / vntol 1e-6. C ngspice (SPARSE)
    // returns the same v(b) = 0.8909291905866813 bit for bit, where the diode
    // current exceeds the resistor's by 6.7e-6 relative.
    let circuit = Circuit::from_netlist(&parse(HARD_DIODE)).unwrap();
    let row = |name: &str| {
        circuit
            .unknowns()
            .node_row(circuit.nodes().get(name).unwrap())
            .unwrap()
    };
    let (va, vb): (f64, f64) = (x.as_slice()[row("a")], x.as_slice()[row("b")]);
    assert!((va - 10.).abs() < 1e-12);
    let diode = oracle_math::product_add(1e-14, oracle_math::exp_delta(vb / VT), 1e-12 * vb);
    let resistor = va - vb;
    assert!(
        (diode - resistor).abs() <= 1e-5 * resistor,
        "{diode} vs {resistor}"
    );
    // The port's legacy global damping reaches the same root, through other
    // iterates: the two stop within NIiter's tolerance of it (here
    // 1.7e-7 V apart, the device-limited point being C's above).
    let (global, report) = solve(HARD_DIODE, &["limiting=global"]);
    assert_original_equations_solved(&report);
    let global = global.unwrap().as_slice()[row("b")];
    assert!((global - vb).abs() < 1e-6, "{global} vs {vb}");
}

#[test]
fn the_modeinitjct_load_is_never_a_converged_load() {
    // Seeded with the exact solution, a device-limited solve still spends
    // the MODEINITJCT load (junctions at vcrit, flagged nonconvergent) and at
    // least one exact load after it; global damping may stop at once.
    let circuit = Circuit::from_netlist(&parse(HARD_DIODE)).unwrap();
    let context = ModelContext::default();
    let direct = |arguments: &[&str]| {
        let mut settings = resolved_dc(request(arguments)).unwrap();
        settings.continuation = ngspice_rs::analysis::bias::ContinuationPolicy::disabled();
        settings
    };
    let exact = solve_dc_with(&circuit, &context, &direct(&[]), &[], None, None)
        .unwrap()
        .solution
        .values;
    let seeded = solve_dc_with(&circuit, &context, &direct(&[]), &[], Some(&exact), None).unwrap();
    assert!(
        seeded.report.stages[0].iterations >= 2,
        "{:?}",
        seeded.report
    );
    let settings = direct(&["limiting=global"]);
    assert_eq!(settings.newton.limiting, StepLimiting::Global);
    let global = solve_dc_with(&circuit, &context, &settings, &[], Some(&exact), None).unwrap();
    assert!(global.report.stages[0].iterations <= seeded.report.stages[0].iterations);
    for (a, b) in seeded
        .solution
        .values
        .as_slice()
        .iter()
        .zip(exact.as_slice())
    {
        assert!((a - b).abs() <= 1e-9 * b.abs().max(1.));
    }
}

#[test]
fn noopiter_skips_direct_newton_and_dynamic_gmin_starts_at_1e_3() {
    let (solution, report) = solve(LATCH, &["noopiter=1"]);
    solution.unwrap();
    assert_eq!(
        attempts(&report),
        [
            (DcStrategy::Direct, AttemptOutcome::Disabled),
            (DcStrategy::GminStepping, AttemptOutcome::Converged),
        ]
    );
    // dynamic_gmin: OldGmin = 1e-2 S divided by gminfactor = 10, from the
    // zero vector, down to the junction gmin, then the original equations.
    let first = &report.stages[0];
    assert_eq!((first.source_scale, first.gmin), (1., 1e-3));
    let gmins: Vec<f64> = report.stages.iter().map(|stage| stage.gmin).collect();
    assert!(gmins.windows(2).all(|pair| pair[1] <= pair[0]), "{gmins:?}");
    let before_last = &report.stages[report.stages.len() - 2];
    assert!((before_last.gmin - 1e-12).abs() < 1e-24, "{before_last:?}");
    assert_original_equations_solved(&report);
}

#[test]
fn spice3_gmin_walks_gmin_times_factor_powers_down_to_gmin() {
    let (solution, report) = solve(LATCH, &["noopiter=1", "gminsteps=4", "srcsteps=0"]);
    solution.unwrap();
    assert_eq!(
        report.outcome,
        DcOutcome::Converged(DcStrategy::GminStepping)
    );
    let gmins: Vec<f64> = report.stages.iter().map(|stage| stage.gmin).collect();
    let expected = [1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 0.];
    assert_eq!(gmins.len(), expected.len(), "{gmins:?}");
    for (got, want) in gmins.iter().zip(expected) {
        assert!((got - want).abs() <= 1e-12 * want, "{gmins:?}");
    }
    assert!(
        report
            .stages
            .iter()
            .all(|stage| oracle_math::equal(stage.source_scale, 1.))
    );
    assert_original_equations_solved(&report);
}

#[test]
fn spice3_src_steps_the_sources_in_equal_increments_without_gmin() {
    let (solution, report) = solve(LATCH, &["noopiter=1", "gminsteps=0", "srcsteps=4"]);
    solution.unwrap();
    assert_eq!(
        attempts(&report),
        [
            (DcStrategy::Direct, AttemptOutcome::Disabled),
            (DcStrategy::GminStepping, AttemptOutcome::Disabled),
            (DcStrategy::SourceStepping, AttemptOutcome::Converged),
        ]
    );
    let scales: Vec<f64> = report.stages.iter().map(|s| s.source_scale).collect();
    assert_eq!(scales, [0., 0.25, 0.5, 0.75, 1.]);
    assert!(report.stages.iter().all(|stage| stage.gmin == 0.));
    assert_original_equations_solved(&report);
}

#[test]
fn gillespie_src_ramps_the_sources_adaptively_from_zero() {
    let (solution, report) = solve(LATCH, &["noopiter=1", "gminsteps=0", "srcsteps=1"]);
    solution.unwrap();
    assert_eq!(
        report.outcome,
        DcOutcome::Converged(DcStrategy::SourceStepping)
    );
    let scales: Vec<f64> = report.stages.iter().map(|s| s.source_scale).collect();
    // All sources off first, then C's first raise of 1e-3, growing by 1.5
    // after quick stages, up to full sources.
    assert_eq!(scales[0], 0.);
    assert!((scales[1] - 1e-3).abs() < 1e-15, "{scales:?}");
    assert!(
        scales.windows(2).all(|pair| pair[1] >= pair[0]),
        "{scales:?}"
    );
    assert!(scales.len() > 5, "{scales:?}");
    assert_original_equations_solved(&report);
}

#[test]
fn the_latch_state_depends_on_the_schedule_as_in_ngspice() {
    // MODEINITJCT starts both junctions at vcrit, and dynamic gmin keeps the
    // symmetric start: the nearly balanced (metastable) point, as C finds.
    let default = operating_point(&format!("{LATCH}\n.options reltol=1e-8"));
    let (c1, c2) = (value(&default, "v(c1)"), value(&default, "v(c2)"));
    assert!(
        (c1 - 2.3073).abs() < 1e-3 && (c2 - 2.3770).abs() < 1e-3,
        "{c1} {c2}"
    );
    // spice3_src tips it into the stable state with q1 saturated.
    let stepped = operating_point(&format!(
        "{LATCH}\n.options reltol=1e-8 noopiter gminsteps=0 srcsteps=4"
    ));
    let (c1, c2) = (value(&stepped, "v(c1)"), value(&stepped, "v(c2)"));
    assert!(c1 < 0.1 && c2 > 4.5, "{c1} {c2}");
}

#[test]
fn exhausted_continuation_names_the_unported_optran_fallback() {
    // Every CKTop strategy disabled: C would go on to OPtran.
    let (solution, report) = solve(LATCH, &["noopiter=1", "gminsteps=0", "srcsteps=0"]);
    let error = solution.unwrap_err();
    assert_eq!(report.outcome, DcOutcome::Exhausted);
    assert!(report.stages.is_empty(), "{report:?}");
    let text = error.to_string();
    assert!(text.contains(OPTRAN_NOT_PORTED), "{text}");
    assert!(text.contains("src/spicelib/analysis/optran.c"), "{text}");
    // A deck's own options reach the same failure.
    let netlist = parse(&format!(
        "{LATCH}\n.options noopiter gminsteps=0 srcsteps=0"
    ));
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let request = config.plan(request(&[])).unwrap();
    let error = request.run(&mut circuit, &config.context()).unwrap_err();
    assert!(error.to_string().contains("optran.c"), "{error}");
}

#[test]
fn noopiter_is_a_flag_and_the_limiting_key_is_validated() {
    let netlist = parse(&format!("{LATCH}\n.options noopiter"));
    assert!(RunConfig::from_netlist(&netlist).unwrap().dc().noopiter);
    assert!(RunConfig::from_netlist(&parse(&format!("{LATCH}\n.options noopiter=1"))).is_err());
    assert_eq!(
        resolved_dc(request(&[])).unwrap().newton.limiting,
        StepLimiting::Device
    );
    assert!(resolved_dc(request(&["limiting=sometimes"])).is_err());
    assert!(resolved_dc(request(&["noopiter=2"])).is_err());
}

/// The benchmark diode chain (`scripts/bench/bench.py`, `diode_chain`): `n`
/// stages of 100 ohm and a 1e-14 A diode from a 5 V source, 1 kohm load.
fn diode_chain(n: usize) -> String {
    let mut body = String::from("v1 n0 0 dc 5\n.model d1 d(is=1e-14 n=1)\n");
    for i in 0..n {
        std::fmt::Write::write_fmt(
            &mut body,
            format_args!("r{i} n{i} m{i} 100\nd{i} m{i} n{} d1\n", i + 1),
        )
        .expect("writing to a String succeeds");
    }
    std::fmt::Write::write_fmt(&mut body, format_args!("rl n{n} 0 1k"))
        .expect("writing to a String succeeds");
    body
}

/// Independent positive-bias diode law, with the configured junction
/// conductance, rather than a call into the implementation under test.
fn chain_current(drop: f64) -> f64 {
    1e-14_f64.mul_add((drop / VT).exp_m1(), 1e-12 * drop)
}

/// Solve the series circuit as a scalar monotone equation. Every device
/// carries the same current at the exact root of the original equations.
fn exact_chain_point(stages: u32) -> (f64, f64) {
    let stages = f64::from(stages);
    let series_resistance = 100_f64.mul_add(stages, 1000.);
    let (mut lo, mut hi) = (0., 5. / stages);
    for _ in 0..f64::MANTISSA_DIGITS {
        let mid = f64::midpoint(lo, hi);
        if stages.mul_add(mid, series_resistance * chain_current(mid)) <= 5. {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let drop = f64::midpoint(lo, hi);
    (drop, chain_current(drop))
}

/// Certify every physical KCL row, including the source branch and load.
/// The subtraction of two node voltages near 5 V to recover a resistor's
/// femtoampere current is ill-conditioned. Eight binary64 epsilons at
/// 5 V / 100 ohm bound the voltage representation and subtraction error.
/// This is much tighter than the default absolute current tolerance.
fn assert_chain_physics(
    plot: &Plot,
    stages: u32,
    drop_bound: f64,
    terminal_relative: f64,
    profile_bound: f64,
) {
    let (exact_drop, exact_current) = exact_chain_point(stages);
    let residual_bound = 8. * f64::EPSILON * 5. / 100.;
    let mut upstream = -value(plot, "i(v1)");
    let mut node = value(plot, "v(n0)");
    assert!((node - 5.).abs() <= 8. * f64::EPSILON * 5.);
    assert!(
        (upstream - exact_current).abs() <= terminal_relative * exact_current,
        "source {upstream:e} vs physical current {exact_current:e}"
    );
    for stage in 0..stages {
        let middle = value(plot, &format!("v(m{stage})"));
        let next = value(plot, &format!("v(n{})", stage + 1));
        let expected = f64::from(stages - stage).mul_add(
            oracle_math::add_product(exact_drop, 100., exact_current),
            1000. * exact_current,
        );
        assert!(
            (node - expected).abs() <= profile_bound,
            "stage {stage}: {node:e} vs {expected:e}"
        );
        assert!(
            (middle - (oracle_math::sub_product(expected, 100., exact_current))).abs()
                <= profile_bound,
            "stage {stage}: middle {middle:e} vs {expected:e}"
        );
        let drop = middle - next;
        let resistor = (node - middle) / 100.;
        let junction = chain_current(drop);
        assert!(resistor > 0. && junction > 0., "stage {stage}");
        assert!(
            (upstream - resistor).abs() <= residual_bound,
            "stage {stage}: upstream KCL: {upstream:e} vs {resistor:e}"
        );
        assert!(
            (resistor - junction).abs() <= residual_bound,
            "stage {stage}: junction KCL: {resistor:e} vs {junction:e}"
        );
        assert!(
            (drop - exact_drop).abs() <= drop_bound,
            "stage {stage}: {drop:e} vs physical drop {exact_drop:e}"
        );
        upstream = junction;
        node = next;
    }
    let tail = node / 1000.;
    assert!((upstream - tail).abs() <= residual_bound, "load KCL");
    assert!(
        (tail - exact_current).abs() <= terminal_relative * exact_current,
        "load {tail:e} vs physical current {exact_current:e}"
    );
}

/// Long diode chains once failed `.op` where C converges (M10 0.5h).
/// Preserve the continuation and physical solution requirements, not a
/// particular sequence of roundoff-sensitive sparse elimination updates.
/// See `docs/port/DIODE_CHAIN_CONVERGENCE.md` for the independent C capture,
/// scalar solution, and controlled cancellation-recovery ablation.
#[test]
fn long_diode_chains_converge_on_original_equations() {
    use AttemptOutcome::Converged;
    use DcStrategy::{Direct, GminStepping};

    let body = diode_chain(100);
    let (solution, report) = solve(&body, &[]);
    solution.unwrap();
    assert_eq!(
        attempts(&report),
        [(DcStrategy::Direct, AttemptOutcome::Converged)]
    );
    assert_eq!(report.total_iterations, 7);
    assert_original_equations_solved(&report);
    // Linux C's maximum diode-drop error is 5.22 µV; allow 10 µV.
    // The load current must still be within 100 ppm of the exact root.
    assert_chain_physics(&operating_point(&body), 100, 1e-5, 1e-4, 6e-5);

    let body = diode_chain(1000);
    let (solution, report) = solve(&body, &[]);
    solution.unwrap();
    assert_eq!(attempts(&report), [(Direct, Converged)]);
    assert!(report.total_iterations <= 24, "{report:?}");
    assert_original_equations_solved(&report);
    assert_chain_physics(&operating_point(&body), 1000, 1e-5, 1e-4, 1e-5);

    // Explicitly exercise the nodal continuation path independently of
    // the improved direct solve.
    let (solution, report) = solve(&body, &["noopiter=1"]);
    solution.unwrap();
    assert_eq!(
        attempts(&report),
        [
            (Direct, AttemptOutcome::Disabled),
            (GminStepping, Converged)
        ]
    );
    assert!(report.total_iterations <= 128, "{report:?}");
    assert_original_equations_solved(&report);
    assert_chain_physics(
        &operating_point(&format!("{body}\n.options noopiter")),
        1000,
        1.2e-4,
        1e-4,
        2e-4,
    );
}

#[test]
fn longer_diode_chains_recover_without_transient_fallback() {
    for (stages, profile_bound) in [(2000_u32, 2e-5), (5000, 2e-4)] {
        let body = diode_chain(stages as usize);
        let (solution, report) = solve(&body, &[]);
        solution.unwrap();
        assert_eq!(
            attempts(&report),
            [(DcStrategy::Direct, AttemptOutcome::Converged)]
        );
        assert_original_equations_solved(&report);
        assert_chain_physics(&operating_point(&body), stages, 1e-5, 2e-4, profile_bound);
    }
}

#[test]
fn recovered_long_chain_transfer_solves_the_original_operator() {
    for stages in [1000_u32, 2000, 5000, 10000] {
        let (junction, _) = exact_chain_point(stages);
        let conductance = (1e-14 / VT).mul_add((junction / VT).exp(), 1e-12);
        let resistance = f64::from(stages).mul_add(100. + conductance.recip(), 1000.);
        let netlist = parse(&format!(
            "{}\n.tf v(n{stages}) v1",
            diode_chain(stages as usize)
        ));
        let config = RunConfig::from_netlist(&netlist).unwrap();
        let mut circuit = config.circuit(&netlist).unwrap();
        let plans = config.plans_for(&netlist.analyses).unwrap();
        let plot = plans[0].run(&mut circuit, &config.context()).unwrap();
        let output_impedance = format!("v(output_impedance_at_V(n{stages}))");
        for (name, expected) in [
            ("v(Transfer_function)", 1000. / resistance),
            ("v(v1#Input_impedance)", resistance),
            (
                output_impedance.as_str(),
                1000. * (resistance - 1000.) / resistance,
            ),
        ] {
            let got = value(&plot, name);
            assert!(
                (got / expected - 1.).abs() <= 1e-6,
                "{stages} stages {name}: {got:e} != {expected:e}"
            );
        }
    }
}

// Independently authored reverse-breakdown witness, LTspice 24.0.12.
// A 10 V coordinate with RELTOL=1e-3 cannot be accepted just because its
// voltage change is smaller than 10 mV: the diode's exponential slope makes
// that allowance electrically unacceptable.
const BREAKDOWN_MODEL: &str =
    ".model dm ltspice_diode(IS=2p N=1.2 BV=10 IBV=3m NBV=0.6 RS=0 TBV1=0 TNOM=25)\n.temp 25";

#[test]
fn reverse_breakdown_constitutive_current_at_forced_voltage() {
    // At the incorrectly accepted old operating voltage, the independent
    // simulator's forced-bias current is 12.731390692645 mA.
    let p = operating_point(&format!(
        "v1 out 0 -10.02228255537664\nd1 out 0 dm\n{BREAKDOWN_MODEL}"
    ));
    let actual = value(&p, "i(v1)");
    assert!(
        (actual - 0.012_731_390_692_645).abs() <= 1e-12,
        "{actual:e}"
    );
}

#[test]
fn reverse_breakdown_bias_satisfies_physical_kcl() {
    for options in ["", ".options reltol=1e-8 abstol=1e-13 vntol=1e-9"] {
        let (reltol, abstol) = if options.is_empty() {
            (1e-3_f64, 1e-12_f64)
        } else {
            (1e-8_f64, 1e-13_f64)
        };
        // A series zero-volt current sensor must not make an otherwise
        // unconverged circuit appear converged (or vice versa).
        for sensor in ["d1 out 0 dm", "vsense out junction 0\nd1 junction 0 dm"] {
            let p = operating_point(&format!(
                "v1 supply 0 -24\nr1 supply out 1200\n{sensor}\n{BREAKDOWN_MODEL}\n{options}"
            ));
            let voltage = value(&p, "v(out)");
            let current = value(&p, "i(v1)");
            let forced = operating_point(&format!(
                "v1 out 0 {voltage:.17e}\nd1 out 0 dm\n{BREAKDOWN_MODEL}\n{options}"
            ));
            let physical = value(&forced, "i(v1)");
            let load = (24. + voltage) / 1200.;
            let limit = reltol.mul_add(physical.abs().max(load.abs()), abstol);
            assert!(
                (physical - load).abs() <= limit,
                "physical KCL: {physical:e} vs {load:e}, tolerance {limit:e}, v={voltage:e}, sensor={sensor}"
            );
            assert!((current - load).abs() <= limit);
            // The independently tightened vendor OP is -10.02091319400967 V.
            // Compare at the physical current tolerance, not a 10 mV
            // coordinate tolerance: dI/dV is about 0.76 S at this point.
            let expected = -10.020_913_194_009_67;
            assert!((voltage - expected).abs() <= limit / 0.7 + 1e-9);
        }
    }
}

/// Behavioral expressions can have the same high differential slope as a
/// compact model. Test the actual evaluated source law rather than its
/// affine linearization, at both ordinary and large common-mode voltage.
#[test]
fn behavioural_bias_uses_actual_current_and_voltage_equations() {
    for common in [0., 1000.] {
        let p = operating_point(&format!(
            "vref ref 0 {common}\nv1 supply ref 10.05\nr1 supply out 4.5\nb1 out ref i={{0.003*exp(60*(v(out,ref)-10))}}"
        ));
        let voltage = value(&p, "v(out)") - value(&p, "v(ref)");
        let physical = 0.003 * (60. * (voltage - 10.)).exp();
        let load = (10.05 - voltage) / 4.5;
        let tolerance = 1e-3_f64.mul_add(physical.abs().max(load.abs()), 1e-12);
        assert!(
            (physical - load).abs() <= tolerance,
            "common={common}: current law {physical:e}, load {load:e}"
        );
        let p = operating_point(&format!(
            "vref ref 0 {common}\nb1 out ref v={{1+0.1*tanh(10*(1-v(out,ref)))}}\nr1 out ref 1meg"
        ));
        let voltage = value(&p, "v(out)") - value(&p, "v(ref)");
        let physical = 0.1_f64.mul_add((10. * (1. - voltage)).tanh(), 1.);
        let tolerance = 1e-3_f64.mul_add(physical.abs().max(voltage.abs()), 1e-6);
        assert!(
            (physical - voltage).abs() <= tolerance,
            "common={common}: voltage law {physical:e}, actual {voltage:e}"
        );
    }
}
