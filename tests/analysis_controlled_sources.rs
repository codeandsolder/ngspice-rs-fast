//! Linear controlled sources E/F/G/H through the production analyses
//! (GitHub #78): analytic OP/DC/AC/transient results, an ideal op-amp feedback
//! circuit, branch-current exposure and explicit failures.
//!
//! The committed C goldens `controlled_op`, `controlled_ac` and
//! `controlled_tran` are compared by `cargo xtask golden verify`.
use std::path::Path;

use ngspice_rs::analysis::{
    AnalysisContext, AnalysisInput, Plot, RunConfig, Selection, write_requests,
};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};

fn circuit(body: &str) -> SpiceResult<Circuit> {
    let netlist = Parser::new().parse_deck(&parse_deck_text(
        Path::new("controlled.cir"),
        &format!("controlled\n{body}\n.end\n"),
    ))?;
    Circuit::from_netlist(&netlist)
}

fn run(c: &mut Circuit, kind: AnalysisKind, args: &[&str]) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, args.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(c, &AnalysisContext::default()))
}

fn op(body: &str) -> Plot {
    run(
        &mut circuit(body).unwrap(),
        AnalysisKind::OperatingPoint,
        &[],
    )
    .unwrap()
}

fn re(plot: &Plot, name: &str, point: usize) -> f64 {
    plot.value(name, point)
        .unwrap_or_else(|| panic!("no {name}"))
        .re
}

fn close(got: f64, want: f64, relative: f64) {
    assert!(
        (got - want).abs() <= relative.mul_add(want.abs(), 1e-15),
        "{got} != {want}"
    );
}

/// The four sources and their C sign conventions in one operating point.
const ALL_FOUR: &str = "vin in 0 dc 2\nrin in 0 1k\n\
    e1 o1 0 in 0 3\nr1 o1 0 1k\n\
    g1 0 o2 in 0 1m\nr2 o2 0 1k\n\
    f1 0 o3 vin 2\nr3 o3 0 1k\n\
    h1 o4 0 vin 100\nr4 o4 0 1k";

#[test]
fn operating_point_signs_follow_c() {
    let p = op(ALL_FOUR);
    // E: v(o1) = 3 v(in); its branch current flows out of n+ into the load,
    // so i(e1), positive from n+ through the source to n-, is -6 mA.
    close(re(&p, "v(o1)", 0), 6.0, 1e-12);
    close(re(&p, "i(e1)", 0), -6e-3, 1e-12);
    // G: 1 mS x 2 V flows from n+ (ground) through g1 into o2.
    close(re(&p, "v(o2)", 0), 2.0, 1e-12);
    // i(vin) = -2 mA (a source delivering power has a negative current).
    close(re(&p, "i(vin)", 0), -2e-3, 1e-12);
    // F: 2 i(vin) = -4 mA flows from ground through f1 into o3.
    close(re(&p, "v(o3)", 0), -4.0, 1e-12);
    // H: v(o4) = 100 i(vin); i(h1) = +0.2 mA from the load through h1.
    close(re(&p, "v(o4)", 0), -0.2, 1e-12);
    close(re(&p, "i(h1)", 0), 2e-4, 1e-12);
    // Only E and H carry a branch-current vector.
    assert!(p.variable_index("i(g1)").is_none());
    assert!(p.variable_index("i(f1)").is_none());
}

#[test]
fn an_ideal_op_amp_closes_inverting_and_non_inverting_loops() {
    let a = 1e6;
    // The 1e6 loop gain amplifies solver rounding (~1e-11 relative with SPARSE's
    // pivot order), so these are compared at 1e-9 relative.
    // Inverting amplifier, -R2/R1 = -10: KCL at the virtual ground gives
    // v(inv) = 10/(11 + A) and v(out) = -A v(inv).
    let p = op("vin in 0 dc 1\nr1 in inv 1k\nr2 inv out 10k\ne1 out 0 0 inv 1e6");
    close(re(&p, "v(out)", 0), -10.0 * a / (11.0 + a), 1e-9);
    close(re(&p, "v(inv)", 0), 10.0 / (11.0 + a), 1e-9);
    assert!((re(&p, "v(out)", 0) + 10.0).abs() < 1.2e-4);
    // Non-inverting amplifier, 1 + R2/R1 = 4.
    let p = op("vin in 0 dc 0.5\nrin in 0 1k\ne1 out 0 in fb 1e6\nr1 fb 0 1k\nr2 out fb 3k");
    close(re(&p, "v(out)", 0), 2.0 / (1.0 + 4.0 / a), 1e-9);
    // The op-amp supplies the feedback and load current through its branch.
    close(re(&p, "i(e1)", 0), -re(&p, "v(out)", 0) / 4e3, 1e-9);
    // A unity-gain follower driving a load from a high-impedance divider.
    let p = op("vin in 0 dc 1\nra in mid 1meg\nrb mid 0 1meg\ne1 out 0 mid out 1e6\nrl out 0 10");
    close(re(&p, "v(out)", 0), 0.5 * a / (1.0 + a), 1e-9);
}

#[test]
fn dc_sweeps_carry_controlled_sources_as_context_not_targets() {
    let mut c = circuit(ALL_FOUR).unwrap();
    let p = run(&mut c, AnalysisKind::DcSweep, &["vin", "-1", "1", "0.5"]).unwrap();
    assert_eq!(p.point_count(), 5);
    for point in 0..5 {
        let v = re(&p, "v(in)", point);
        close(re(&p, "v(o1)", point), 3.0 * v, 1e-12);
        close(re(&p, "v(o2)", point), 1e-3 * v * 1e3, 1e-12);
        close(re(&p, "v(o3)", point), 2.0 * (-v / 1e3) * 1e3, 1e-12);
        close(re(&p, "v(o4)", point), 100.0 * (-v / 1e3), 1e-12);
    }
    // Controlled sources are not sweep targets (C's .dc takes V/I/R/temp).
    for target in ["e1", "g1", "f1", "h1"] {
        let error = run(&mut c, AnalysisKind::DcSweep, &[target, "0", "1", "1"]).unwrap_err();
        assert!(!error.to_string().is_empty(), "{target}");
    }
}

#[test]
fn ac_gains_are_real_and_frequency_independent() {
    let body = "vin in 0 dc 0 ac 1\nrin in 0 1k\n\
        e1 o1 0 in 0 3\nr1 o1 0 1k\n\
        g1 0 o2 in 0 1m\nr2 o2 0 1k\n\
        f1 0 o3 vin 2\nr3 o3 0 1k\n\
        h1 o4 0 vin 100\nr4 o4 0 1k";
    let mut device_circuit = circuit(body).unwrap();
    let plot = run(
        &mut device_circuit,
        AnalysisKind::Ac,
        &["dec", "2", "1", "1meg"],
    )
    .unwrap();
    assert!(plot.point_count() >= 2);
    for point in 0..plot.point_count() {
        for (name, want) in [
            ("v(o1)", 3.0),
            ("v(o2)", 1.0),
            ("v(o3)", -2.0),
            ("v(o4)", -0.1),
            ("i(e1)", -3e-3),
            ("i(h1)", 1e-4),
        ] {
            let value = plot.value(name, point).unwrap();
            close(value.re, want, 1e-12);
            assert!(value.im.abs() < 1e-15, "{name}: {value:?}");
        }
    }
    // A capacitor makes the controlled response frequency dependent only
    // through the controlling quantity: an E-buffered RC pole.
    let mut device_circuit = circuit(
        "vin in 0 dc 0 ac 1\nr1 in a 1k\nc1 a 0 1u\ne1 b 0 a 0 2\nrb b 0 1k\nvs b c 0\n\
         rc c 0 1k\nh1 d 0 vs 1k\nrd d 0 1k",
    )
    .unwrap();
    let plot = run(
        &mut device_circuit,
        AnalysisKind::Ac,
        &["lin", "3", "100", "300"],
    )
    .unwrap();
    for point in 0..3 {
        let omega = 2.0 * std::f64::consts::PI * re(&plot, "frequency", point);
        let pole = ngspice_rs::primitives::Complex::new(1.0, omega * 1e-3);
        let va = ngspice_rs::primitives::Complex::real(1.0) / pole;
        let buffer_voltage = plot.value("v(b)", point).unwrap();
        close(buffer_voltage.re, 2.0 * va.re, 1e-12);
        close(buffer_voltage.im, 2.0 * va.im, 1e-12);
        let output_voltage = plot.value("v(d)", point).unwrap();
        // i(vs) = v(b)/1k, so v(d) = 1k i(vs) = v(b).
        close(output_voltage.re, buffer_voltage.re, 1e-12);
        close(output_voltage.im, buffer_voltage.im, 1e-12);
    }
}

/// E buffers an RC (tau = 1 ms), G turns the buffered voltage into a current
/// charging a second RC (tau = 1 ms) whose resistor current vs senses for an
/// F and an H. With s = t - 1 ms after the step,
/// v(a) = 1 - e^(-s/tau), v(b) = 2 v(a) and v(c) = 2 (1 - (1 + s/tau) e^(-s/tau)).
const TRANSIENT: &str = "vin in 0 pulse(0 1 1m 1n 1n 1 2)\nr1 in a 1k\nc1 a 0 1u\n\
    e1 b 0 a 0 2\nrb b 0 1k\ng1 0 c b 0 1m\nrc c d 1k\nvs d 0 0\nc2 c 0 1u\n\
    f1 0 o4 vs 2\nr4 o4 0 1k\nh1 o5 0 vs 100\nr5 o5 0 1k";

fn second_order(t: f64) -> f64 {
    let s = (t - 1e-3 - 0.5e-9).max(0.0) / 1e-3;
    2.0 * (1.0 + s).mul_add(-(-s).exp(), 1.0)
}

#[test]
fn transients_match_analytic_responses() {
    let mut device_circuit = circuit(TRANSIENT).unwrap();
    let args = vec!["10u", "6m"];
    let plot = run(&mut device_circuit, AnalysisKind::Transient, &args).unwrap();
    let mut worst: f64 = 0.0;
    for point in 0..plot.point_count() {
        let time = re(&plot, "time", point);
        let (first_voltage, buffer_voltage, cc) = (
            re(&plot, "v(a)", point),
            re(&plot, "v(b)", point),
            re(&plot, "v(c)", point),
        );
        let ivs = re(&plot, "i(vs)", point);
        let relative = 1e-9;
        let near = |got: f64, want: f64| {
            assert!(
                (got - want).abs() <= f64::mul_add(relative, want.abs(), 1e-12),
                "t={time}: {got} vs {want}"
            );
        };
        near(buffer_voltage, 2.0 * first_voltage);
        near(ivs, cc / 1e3);
        near(re(&plot, "v(o4)", point), 2e3 * ivs);
        near(re(&plot, "v(o5)", point), 100.0 * ivs);
        near(re(&plot, "i(e1)", point), -buffer_voltage / 1e3);
        near(re(&plot, "i(h1)", point), -100.0 * ivs / 1e3);
        worst = worst.max((cc - second_order(time)).abs());
    }
    // Integration error only: the default tolerances on a 10 us grid.
    assert!(worst < 2e-3, "worst {worst}");
    close(re(&plot, "time", plot.point_count() - 1), 6e-3, 1e-12);
}

#[test]
fn branch_currents_are_selectable_and_measurable() {
    let netlist = Parser::new()
        .parse_deck_with_output(&parse_deck_text(
            Path::new("save.cir"),
            "save\n.subckt buf in out\ne1 out 0 in 0 2\n.ends buf\nvin in 0 dc 1\nrin in 0 1k\n\
             x1 in o1 buf\nr1 o1 0 1k\nh1 o2 0 vin 10\nr2 o2 0 1k\n.op\n\
             .save i(e.x1.e1) i(h1) v(o2)\n.end\n",
        ))
        .unwrap();
    let mut c = Circuit::from_netlist(&netlist.netlist).unwrap();
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]).unwrap();
    let requests = write_requests(&netlist.output, AnalysisKind::OperatingPoint).unwrap();
    let selection = Selection::resolve(&plot, AnalysisKind::OperatingPoint, &requests).unwrap();
    let written = selection.apply(&plot).unwrap();
    let names: Vec<_> = written
        .variables()
        .iter()
        .map(|v| v.name.as_str())
        .collect();
    assert_eq!(names, ["i(e.x1.e1)", "i(h1)", "v(o2)"]);
    close(re(&written, "i(e.x1.e1)", 0), -2e-3, 1e-12);
    close(re(&written, "i(h1)", 0), 1e-5, 1e-12);
}

#[test]
fn branch_currents_are_measurable_over_a_dc_sweep() {
    let parsed = Parser::new()
        .parse_deck_with_output(&parse_deck_text(
            Path::new("meas.cir"),
            "meas\nvin in 0 dc 1\nrin in 0 1k\ne1 o1 0 in 0 2\nr1 o1 0 1k\nh1 o2 0 vin 10\n\
             r2 o2 0 1k\n.dc vin 0 2 0.5\n.meas dc emin min i(e1)\n.meas dc hmax max i(h1)\n.end\n",
        ))
        .unwrap();
    let mut c = Circuit::from_netlist(&parsed.netlist).unwrap();
    let plot = run(&mut c, AnalysisKind::DcSweep, &["vin", "0", "2", "0.5"]).unwrap();
    let results =
        ngspice_rs::analysis::measure::resolve(&plot, AnalysisKind::DcSweep, &parsed.measurements)
            .unwrap();
    // i(e1) = -2 vin / 1k is most negative at vin = 2. v(o2) = 10 i(vin) =
    // -vin/100, so i(h1) = -v(o2)/1k = vin/100k is largest at vin = 2.
    close(results[0].value, -4e-3, 1e-12);
    assert_eq!(results[0].at, Some(2.0));
    close(results[1].value, 2e-5, 1e-12);
    assert_eq!(results[1].at, Some(2.0));
}

#[test]
fn invalid_controlling_sources_fail_before_any_analysis() {
    for (body, message) in [
        (
            "vin in 0 dc 1\nrin in 0 1k\nf1 a 0 vx 2\nra a 0 1k",
            "unknown controlling source vx",
        ),
        (
            "vin in 0 dc 1\nl1 in b 1m\nrb b 0 1k\nh1 a 0 l1 2\nra a 0 1k",
            "has no findable branch current",
        ),
        (
            "vin in 0 dc 1\nrin in 0 1k\ne1 a a in 0 2",
            "is a shorted VCVS",
        ),
    ] {
        let error = circuit(body).unwrap_err();
        assert!(error.to_string().contains(message), "{error}");
    }
    // POLY/VALUE/TABLE are ported (#79, behavioural_sources.rs); LAPLACE
    // remains an explicit gap.
    let error =
        circuit("vin in 0 dc 1\nrin in 0 1k\ne1 a 0 laplace {v(in)} = {1/(1+s)}\nra a 0 1k")
            .unwrap_err();
    assert!(error.is_not_yet_ported(), "{error}");
}

#[test]
fn ideal_controlled_source_loops_are_singular_not_silently_solved() {
    // Two E sources forcing the same node pair, and a VCVS whose output drives
    // its own control with unit gain (v = v), have no unique operating point.
    for body in [
        "vin in 0 dc 1\nrin in 0 1k\ne1 a 0 in 0 1\ne2 a 0 in 0 2",
        "e1 a 0 a 0 1\nra a 0 1k",
    ] {
        let result = run(
            &mut circuit(body).unwrap(),
            AnalysisKind::OperatingPoint,
            &[],
        );
        assert!(result.is_err(), "{body}");
    }
}

/// Runs the deck's only analysis exactly as the CLI path does (`.ic`, `uic`).
fn run_deck(body: &str) -> SpiceResult<Plot> {
    let netlist = Parser::new().parse_deck(&parse_deck_text(
        Path::new("controlled.cir"),
        &format!("controlled\n{body}\n.end\n"),
    ))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let request = config.plan_for(&netlist.analyses[0])?;
    let mut circuit = config.circuit(&netlist)?;
    request.run(&mut circuit, &config.context())
}

/// An op-amp-like E stage driving a load capacitor (values cross-checked with
/// the C oracle, see the module docs of `initial.rs`).
const E_LOAD: &str = "vin in 0 pulse(0 1 0 1u 1u 10u 20u)\nr1 in a 1k\nc1 a 0 1n\n\
    e1 o 0 a 0 2\nc2 o 0 1n{c2}\nro o 0 1k";

#[test]
fn uic_accepts_a_capacitor_across_a_controlled_voltage_output() {
    // C: v(o) = 4.997501e-07, v(a) = 2.498751e-07 at the first step 5e-10.
    let p = run_deck(&format!(
        "{}\n.tran 0.1u 5u uic",
        E_LOAD.replace("{c2}", "")
    ))
    .unwrap();
    close(re(&p, "time", 0), 5e-10, 1e-12);
    close(re(&p, "v(o)", 0), 4.997_501e-7, 1e-6);
    close(re(&p, "v(a)", 0), 2.498_751e-7, 1e-6);
    // A capacitor ic contradicting the controlled source is an impulse.
    let error = run_deck(&format!(
        "{}\n.tran 0.1u 5u uic",
        E_LOAD.replace("{c2}", " ic=1")
    ))
    .expect_err("impulse")
    .to_string();
    assert!(
        error.contains("impulse") && error.contains("c2") && error.contains("e1"),
        "{error}"
    );
    // The same through H: at t = 0+ i(vin) = 0 forces v(o) = 0 = ic.
    let p = run_deck(
        "vin in 0 pulse(0 1 0 1u 1u 10u 20u)\nr1 in 0 1k\nh1 o 0 vin 1k\n\
         c2 o 0 1n\nro o 0 1k\n.tran 0.1u 5u uic",
    )
    .unwrap();
    assert!(p.point_count() > 1);
}

#[test]
fn ic_on_a_controlled_voltage_output_is_checked_not_imposed() {
    // Consistent with e1 (v(o) = 2 v(a)): C starts at 0.5/0.25 and gives
    // v(o) = 4.997506e-01 at 5e-10.
    let p = run_deck(&format!(
        "{}\n.ic v(o)=0.5 v(a)=0.25\n.tran 0.1u 5u",
        E_LOAD.replace("{c2}", "")
    ))
    .unwrap();
    close(re(&p, "v(o)", 0), 0.5, 1e-12);
    close(re(&p, "v(a)", 0), 0.25, 1e-12);
    close(re(&p, "time", 1), 5e-10, 1e-12);
    close(re(&p, "v(o)", 1), 4.997_506e-1, 1e-6);
    // Contradicting it: C keeps the E relation (v(o) = 0) under a 1e10
    // conductance compromise; the port rejects it like an ideal V source.
    let error = run_deck(&format!(
        "{}\n.ic v(o)=0.5\n.tran 0.1u 5u",
        E_LOAD.replace("{c2}", "")
    ))
    .expect_err("contradiction")
    .to_string();
    assert!(
        error.contains("controlled source") && error.contains("controlled.cir:"),
        "{error}"
    );
}
