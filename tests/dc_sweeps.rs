//! #35: typed scalar DC sweeps over V/I sources, literal and model-backed
//! resistors and temperature, against analytic circuit solutions. Grids, limits,
//! restoration, rejection-before-samples and the factor-reuse boundary.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::sweep::{MAX_SWEEP_POINTS, SweepSpec, SweepTarget, resolve};
use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::{
    AcceptContext, Capacitor, Circuit, Device, IndependentSource, LinearContext, Resistor,
    StampContext, Waveform,
};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::Netlist;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, Complex, NodeId, SpiceError, SpiceResult};
use std::cell::Cell;
use std::path::Path;
use std::rc::Rc;

fn netlist(body: &str) -> Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("sweep.cir"),
            &format!("sweep\n{body}\n.end\n"),
        ))
        .unwrap()
}
fn circuit(body: &str) -> Circuit {
    Circuit::from_netlist(&netlist(body)).unwrap()
}
fn hot() -> AnalysisContext {
    AnalysisContext {
        temperature: 47.,
        nominal_temperature: 27.,
        ..Default::default()
    }
}
fn run_in(c: &mut Circuit, args: &[&str], context: &AnalysisContext) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(AnalysisKind::DcSweep, args.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(c, context))
}
fn run(c: &mut Circuit, args: &[&str]) -> SpiceResult<Plot> {
    run_in(c, args, &AnalysisContext::default())
}
fn op(c: &mut Circuit, context: &AnalysisContext) -> Plot {
    AnalysisInput::new(AnalysisKind::OperatingPoint)
        .resolve()
        .and_then(|plan| plan.run(c, context))
        .unwrap()
}
fn close(got: f64, want: f64, relative: f64, absolute: f64) {
    assert!(
        (got - want).abs() <= relative.mul_add(want.abs(), absolute),
        "{got:e} != {want:e}"
    );
}
fn column(p: &Plot, name: &str) -> Vec<f64> {
    (0..p.point_count())
        .map(|row| p.value(name, row).unwrap().re)
        .collect()
}
fn assert_column(p: &Plot, name: &str, want: &[f64], relative: f64, absolute: f64) {
    let got = column(p, name);
    assert_eq!(got.len(), want.len(), "{name}: {got:?}");
    for (g, w) in got.iter().zip(want) {
        close(*g, *w, relative, absolute);
    }
}
fn unit(p: &Plot, name: &str) -> String {
    p.variables()[p.variable_index(name).unwrap()].unit.clone()
}
/// dctrcurv.c writes only the inner axis' scale: no vector holds the outer
/// value of a nested sweep (the port once appended one as `sweep(<outer>)`).
fn assert_no_outer_column(p: &Plot) {
    let names: Vec<_> = p.variables().iter().map(|v| v.name.as_str()).collect();
    assert!(names.iter().all(|n| !n.starts_with("sweep")), "{names:?}");
}
fn grid(start: f64, stop: f64, increment: f64) -> SpiceResult<Vec<f64>> {
    SweepSpec {
        target: SweepTarget::VoltageSource("v1".into()),
        start,
        stop,
        step: increment,
    }
    .grid()
}

// ---- grids -----------------------------------------------------------------

#[test]
fn reachable_inclusive_endpoints_survive_binary_rounding() {
    // 0.3/0.1 is 2.9999999999999996 steps: the stop is reachable and included.
    let g = grid(0., 0.3, 0.1).unwrap();
    assert_eq!(g.len(), 4);
    assert_eq!(*g.last().unwrap(), 0.3);
    for (i, v) in g.iter().enumerate() {
        close(*v, 0.1 * f64::from(u32::try_from(i).unwrap()), 1e-12, 1e-15);
    }
    let g = grid(0., 1., 0.1).unwrap();
    assert_eq!((g.len(), *g.last().unwrap()), (11, 1.));
    // Reverse: the stop is exactly 0, not 5.5e-17.
    let g = grid(0.3, 0., -0.1).unwrap();
    assert_eq!((g.len(), g[0], *g.last().unwrap()), (4, 0.3, 0.));
    // Large offsets round at the same relative scale.
    let g = grid(1e6, 1e6 + 0.3, 0.1).unwrap();
    assert_eq!((g.len(), *g.last().unwrap()), (4, 1e6 + 0.3));
    // A stop that is not on the grid is not included, and never overshot.
    assert_eq!(grid(0., 1., 0.4).unwrap(), vec![0., 0.4, 0.8]);
    let g = grid(1., 0., -0.4).unwrap();
    assert_eq!(g.len(), 3);
    assert!(g[2] > 0. && g[2] < 0.2 + 1e-9, "{g:?}");
}

#[test]
fn reverse_signed_and_single_point_grids() {
    assert_eq!(grid(1., 0., -0.25).unwrap(), vec![1., 0.75, 0.5, 0.25, 0.]);
    assert_eq!(grid(-1., 1., 0.5).unwrap(), vec![-1., -0.5, 0., 0.5, 1.]);
    assert_eq!(grid(1., -1., -0.5).unwrap(), vec![1., 0.5, 0., -0.5, -1.]);
    assert_eq!(grid(-3., -1., 1.).unwrap(), vec![-3., -2., -1.]);
    // start == stop is one point for either sign of step.
    assert_eq!(grid(0.1, 0.1, 5.).unwrap(), vec![0.1]);
    assert_eq!(grid(0.1, 0.1, -5.).unwrap(), vec![0.1]);
}

#[test]
fn invalid_grids_are_rejected_before_any_value_is_produced() {
    for (start, stop, step) in [
        (0., 1., 0.),       // zero step
        (0., 1., -0.),      // negative zero step
        (0., 1., -0.1),     // wrong direction
        (1., 0., 0.1),      // wrong direction
        (f64::NAN, 1., 1.), // nonfinite
        (0., f64::NAN, 1.),
        (0., 1., f64::NAN),
        (f64::INFINITY, 1., 1.),
        (0., f64::NEG_INFINITY, 1.),
        (0., 1., f64::INFINITY),
        (1e16, 1e16 + 4., 0.5), // step below the spacing: no progress
        (-1e308, 1e308, 1.),    // span overflows
        (0., 1e300, 1.),        // step count overflows the point limit
        (0., 1., 1e-6),         // too many points
        (0., f64::from(u32::try_from(MAX_SWEEP_POINTS).unwrap()), 1.), // one past the limit
    ] {
        assert!(grid(start, stop, step).is_err(), "{start} {stop} {step}");
    }
    // Exactly the limit is allowed.
    let g = grid(
        0.,
        f64::from(u32::try_from(MAX_SWEEP_POINTS - 1).unwrap()),
        1.,
    )
    .unwrap();
    assert_eq!(
        (g.len(), g[MAX_SWEEP_POINTS - 1]),
        (MAX_SWEEP_POINTS, 99_999.)
    );
}

#[test]
fn target_specific_grid_domains() {
    let temp = |start, stop, step| {
        SweepSpec {
            target: SweepTarget::Temperature,
            start,
            stop,
            step,
        }
        .grid()
    };
    assert_eq!(temp(27., 37., 10.).unwrap(), vec![27., 37.]);
    assert!(temp(-273.15, 0., 100.).is_err());
    assert!(temp(-300., 0., 100.).is_err());
    let res = |start, stop, step| {
        SweepSpec {
            target: SweepTarget::Resistor("r1".into()),
            start,
            stop,
            step,
        }
        .grid()
    };
    assert_eq!(res(-2., -1., 1.).unwrap(), vec![-2., -1.]); // negative scalars are legal
    assert!(res(-1., 1., 1.).is_err()); // passes through zero
    assert!(res(0., 1., 1.).is_err());
    assert!(res(1e-320, 1e-320, 1.).is_err()); // infinite conductance
    // dctrcurv.c names the scale res-sweep; guess_type gives it type SV_RES.
    assert_eq!(
        SweepTarget::Resistor("r1".into()).scale(),
        ("res-sweep", "res-sweep")
    );
}

// ---- run: sources, endpoints, nesting ----------------------------------------

#[test]
fn endpoint_rounding_reaches_the_run() {
    let mut c = circuit("v1 a 0 0\nr1 a 0 1k");
    let p = run(&mut c, &["v1", "0", "0.3", "0.1"]).unwrap();
    assert_eq!(p.point_count(), 4);
    // Accumulated sweep endpoint: three binary64 additions, not a literal.
    assert_eq!(
        *column(&p, "v(v-sweep)").last().unwrap(),
        0.300_000_000_000_000_04
    );
    assert_column(&p, "i(v1)", &[0., -1e-4, -2e-4, -3e-4], 1e-12, 1e-18);
    // Reverse sweep starts at the correctly rounded 0.3. Sequential
    // subtraction still accumulates in binary64, not exact decimal.
    let p = run(&mut c, &["v1", "0.3", "0", "-0.1"]).unwrap();
    assert_eq!(
        column(&p, "v(v-sweep)").last(),
        Some(&(-2.775_557_561_562_891_4e-17))
    );
    assert_eq!(p.point_count(), 4);
    assert_eq!(p.variables()[0].name, "v(v-sweep)");
    assert_eq!(unit(&p, "v(v-sweep)"), "voltage");
}

#[test]
fn nested_voltage_grids_are_inner_fast_forward_and_reverse() {
    let mut c = circuit("v1 a 0 0\nv2 b 0 0\nr1 a b 1k");
    // i(v1) = (v2 - v1)/R; the first axis is inner, as C's dctrcurv loops.
    let p = run(&mut c, &["v1", "0", "1", "0.5", "v2", "1", "2", "1"]).unwrap();
    assert_column(&p, "v(v-sweep)", &[0., 0.5, 1., 0., 0.5, 1.], 0., 1e-15);
    // The outer value is observable only through the solution: v(b) = V2.
    assert_no_outer_column(&p);
    assert_column(&p, "v(b)", &[1., 1., 1., 2., 2., 2.], 1e-12, 1e-15);
    assert_column(
        &p,
        "i(v1)",
        &[1e-3, 5e-4, 0., 2e-3, 1.5e-3, 1e-3],
        1e-12,
        1e-15,
    );
    assert_eq!(unit(&p, "v(v-sweep)"), "voltage");
    let p = run(&mut c, &["v1", "1", "0", "-0.5", "v2", "2", "1", "-1"]).unwrap();
    assert_column(&p, "v(v-sweep)", &[1., 0.5, 0., 1., 0.5, 0.], 0., 1e-15);
    assert_column(&p, "v(b)", &[2., 2., 2., 1., 1., 1.], 1e-12, 1e-15);
    assert_column(
        &p,
        "i(v1)",
        &[1e-3, 1.5e-3, 2e-3, 0., 5e-4, 1e-3],
        1e-12,
        1e-15,
    );
}

#[test]
fn nested_current_and_voltage_grids_forward_and_reverse() {
    // KCL at a: I = va/1k + (va - V2)/1k.
    let mut c = circuit("i1 0 a 0\nv2 b 0 0\nr1 a 0 1k\nr2 a b 1k");
    let va = |i: f64, v2: f64| (i * 1e3).midpoint(v2);
    let p = run(&mut c, &["i1", "0", "2m", "1m", "v2", "0", "2", "2"]).unwrap();
    assert_column(
        &p,
        "i(i-sweep)",
        &[0., 1e-3, 2e-3, 0., 1e-3, 2e-3],
        1e-12,
        1e-18,
    );
    // The outer value is observable only through the solution: v(b) = V2.
    assert_no_outer_column(&p);
    assert_column(&p, "v(b)", &[0., 0., 0., 2., 2., 2.], 1e-12, 1e-15);
    let want: Vec<_> = [
        (0., 0.),
        (1e-3, 0.),
        (2e-3, 0.),
        (0., 2.),
        (1e-3, 2.),
        (2e-3, 2.),
    ]
    .iter()
    .map(|(i, v)| va(*i, *v))
    .collect();
    assert_column(&p, "v(a)", &want, 1e-12, 1e-15);
    assert_eq!(unit(&p, "i(i-sweep)"), "current");
    let p = run(&mut c, &["i1", "2m", "0", "-1m", "v2", "2", "0", "-2"]).unwrap();
    assert_column(
        &p,
        "i(i-sweep)",
        &[2e-3, 1e-3, 0., 2e-3, 1e-3, 0.],
        1e-12,
        1e-18,
    );
    assert_column(&p, "v(b)", &[2., 2., 2., 0., 0., 0.], 1e-12, 1e-15);
    let want: Vec<_> = [
        (2e-3, 2.),
        (1e-3, 2.),
        (0., 2.),
        (2e-3, 0.),
        (1e-3, 0.),
        (0., 0.),
    ]
    .iter()
    .map(|(i, v)| va(*i, *v))
    .collect();
    assert_column(&p, "v(a)", &want, 1e-12, 1e-15);
}

// ---- run: resistors ------------------------------------------------------------

#[test]
fn literal_resistor_grids_recompute_the_operator_at_every_point() {
    // A factor reused from the unswept 1k/1k divider would give v(b) = 1 throughout.
    let mut c = circuit("v1 a 0 2\nr1 a b 1k\nr2 b 0 1k");
    let rs = [500., 1000., 1500., 2000.];
    let p = run(&mut c, &["r1", "500", "2k", "500"]).unwrap();
    assert_column(&p, "res-sweep", &rs, 1e-12, 0.);
    let vb: Vec<_> = rs.iter().map(|r| 2. * 1e3 / (r + 1e3)).collect();
    assert_column(&p, "v(b)", &vb, 1e-12, 1e-15);
    let i: Vec<_> = rs.iter().map(|r| -2. / (r + 1e3)).collect();
    assert_column(&p, "i(v1)", &i, 1e-12, 1e-15);
    // dctrcurv.c names the scale res-sweep; guess_type (outitf.c) types it by name.
    assert_eq!(unit(&p, "res-sweep"), "res-sweep");
    // Reverse resistor grid on the other resistor.
    let p = run(&mut c, &["r2", "2k", "1k", "-500"]).unwrap();
    assert_column(
        &p,
        "v(b)",
        &[2. * 2e3 / 3e3, 2. * 1.5e3 / 2.5e3, 1.],
        1e-12,
        1e-15,
    );
    // A literal resistor has no temperature law: the supplied scalar is the effective one.
    let p = run_in(&mut c, &["r1", "500", "2k", "500"], &hot()).unwrap();
    assert_column(&p, "v(b)", &vb, 1e-12, 1e-15);
}

#[test]
fn nested_source_and_resistor_axes_mix_rhs_offsets_with_replaced_operators() {
    // The first axis is inner (fast) and it is a source, while the outer axis
    // replaces a resistor: the point mixes a temporary RHS offset with a
    // rebuilt operator. The plot carries only the inner scale, as C's does.
    let mut c = circuit("v1 in 0 1\nr1 in out 1k\nr2 out 0 1k");
    let p = run(&mut c, &["v1", "0", "1", "0.5", "r1", "1k", "2k", "1k"]).unwrap();
    assert_eq!(p.point_count(), 6);
    assert_column(&p, "v(v-sweep)", &[0., 0.5, 1., 0., 0.5, 1.], 0., 1e-15);
    assert_no_outer_column(&p);
    let vout = [1e3, 2e3]
        .into_iter()
        .flat_map(|r1| [0., 0.5, 1.].map(move |v1| v1 * 1e3 / (r1 + 1e3)));
    assert_column(&p, "v(out)", &vout.collect::<Vec<_>>(), 1e-12, 1e-15);
    assert_eq!(unit(&p, "v(v-sweep)"), "voltage");
    // Reverse on both axes keeps the inner-fast ordering.
    let p = run(&mut c, &["v1", "1", "0", "-0.5", "r1", "2k", "1k", "-1k"]).unwrap();
    assert_column(&p, "v(v-sweep)", &[1., 0.5, 0., 1., 0.5, 0.], 0., 1e-15);
    let vout = [2e3, 1e3]
        .into_iter()
        .flat_map(|r1| [1., 0.5, 0.].map(move |v1| v1 * 1e3 / (r1 + 1e3)));
    assert_column(&p, "v(out)", &vout.collect::<Vec<_>>(), 1e-12, 1e-15);
}

#[test]
fn two_resistor_axes_nest_inner_fast_and_reject_the_same_resistor_twice() {
    let mut c = circuit("v1 a 0 2\nr1 a b 1k\nr2 b 0 1k");
    let p = run(&mut c, &["r1", "1k", "2k", "1k", "r2", "1k", "3k", "2k"]).unwrap();
    assert_column(&p, "res-sweep", &[1e3, 2e3, 1e3, 2e3], 1e-12, 0.);
    assert_no_outer_column(&p);
    let vb = [(1e3, 1e3), (2e3, 1e3), (1e3, 3e3), (2e3, 3e3)].map(|(r1, r2)| 2. * r2 / (r1 + r2));
    assert_column(&p, "v(b)", &vb, 1e-12, 1e-15);
    assert!(run(&mut c, &["r1", "1k", "2k", "1k", "R1", "1k", "2k", "1k"]).is_err());
}

#[test]
fn model_backed_sweeps_sweep_the_supplied_scalar_and_keep_temperature_scale_and_multiplicity() {
    // Reffective = supplied * (1 + 0.01*(T - 27)) * 2 / 4.
    let body = "v1 a 0 1\nr1 a 0 rm scale=2 m=4\n.model rm r(r=1k tc1=0.01)";
    let n = netlist(body);
    let mut c = Circuit::from_netlist_with_context(&n, &hot().model_context()).unwrap();
    let p = run_in(&mut c, &["r1", "1k", "3k", "1k"], &hot()).unwrap();
    let want: Vec<_> = [1e3, 2e3, 3e3].iter().map(|s| -1. / (s * 0.6)).collect();
    assert_column(&p, "i(v1)", &want, 1e-9, 0.);
    // The first point supplies the deck's own model R, so it matches the unswept OP.
    close(
        p.value("i(v1)", 0).unwrap().re,
        op(&mut c, &hot()).value("i(v1)", 0).unwrap().re,
        1e-9,
        0.,
    );
    // The swept scalar replaces the model R: 4k is not the model's 1k.
    let p = run_in(&mut c, &["r1", "4k", "4k", "1"], &hot()).unwrap();
    close(p.value("i(v1)", 0).unwrap().re, -1. / (4e3 * 0.6), 1e-9, 0.);
    // At the default temperature only scale/m remain.
    let mut cold = Circuit::from_netlist(&n).unwrap();
    let p = run(&mut cold, &["r1", "1k", "3k", "1k"]).unwrap();
    let want: Vec<_> = [1e3, 2e3, 3e3].iter().map(|s| -1. / (s * 0.5)).collect();
    assert_column(&p, "i(v1)", &want, 1e-9, 0.);
}

#[test]
fn resistor_and_temperature_axes_in_both_orders_recompute_model_backed_values() {
    let mut c = circuit("v1 a 0 1\nr1 a 0 rm\n.model rm r(r=1k tc1=0.01)");
    let r = |supplied: f64, t: f64| supplied * (0.01_f64.mul_add(t - 27., 1.));
    let p = run(&mut c, &["r1", "1k", "2k", "1k", "temp", "27", "47", "20"]).unwrap();
    // Only the inner scale is written; i(v1) carries the outer value.
    assert_column(&p, "res-sweep", &[1e3, 2e3, 1e3, 2e3], 1e-12, 0.);
    assert_no_outer_column(&p);
    let want = [(1e3, 27.), (2e3, 27.), (1e3, 47.), (2e3, 47.)].map(|(s, t)| -1. / r(s, t));
    assert_column(&p, "i(v1)", &want, 1e-9, 0.);
    // dctrcurv.c's scale names; guess_type (outitf.c) types them by name.
    assert_eq!(unit(&p, "res-sweep"), "res-sweep");
    let p = run(&mut c, &["temp", "27", "47", "20", "r1", "1k", "2k", "1k"]).unwrap();
    assert_column(&p, "temp-sweep", &[27., 47., 27., 47.], 0., 0.);
    assert_no_outer_column(&p);
    let want = [(1e3, 27.), (1e3, 47.), (2e3, 27.), (2e3, 47.)].map(|(s, t)| -1. / r(s, t));
    assert_column(&p, "i(v1)", &want, 1e-9, 0.);
    assert_eq!(unit(&p, "temp-sweep"), "temp-sweep");
}

#[test]
fn temperature_sweeps_recompute_models_and_instance_temp_stays_fixed() {
    // r1's instance TEMP (77 C) overrides the swept circuit temperature; r2 follows it.
    let mut c =
        circuit("v1 a 0 1\nr1 a 0 rm temp=77\nr2 a 0 rm\n.model rm r(r=1k tc1=0.01 tnom=27)");
    let p = run(&mut c, &["temp", "27", "47", "10"]).unwrap();
    assert_column(&p, "temp-sweep", &[27., 37., 47.], 0., 0.);
    let want: Vec<_> = [27., 37., 47.]
        .iter()
        .map(|t| -(1. / 1500. + 1. / (1e3 * (0.01_f64.mul_add(t - 27., 1.)))))
        .collect();
    assert_column(&p, "i(v1)", &want, 1e-9, 0.);
}

#[test]
fn nonlinear_circuits_converge_at_every_resistor_point() {
    let n = netlist("v1 in 0 1\nr1 in d 1k\nd1 d 0 dm\n.model dm d(is=1e-14)");
    let mut c = Circuit::from_netlist(&n).unwrap();
    // The default-tolerance reference sweep could miss physical KCL by
    // 1.3%. Check every accepted point against the actual junction law.
    // The tighter sweep additionally matches independent ngspice-47 roots.
    let vt = (1.380_648_52e-23 / 1.602_176_620_8e-19) * 300.15;
    let reference = [
        0.629_440_710_771_842_3,
        0.612_658_179_730_020_7,
        0.602_819_626_950_642_4,
        0.595_829_970_974_293_2,
    ];
    for (arguments, relative, absolute, tight) in [
        (vec!["r1", "1k", "4k", "1k"], 1e-3_f64, 1e-12, false),
        (
            vec![
                "r1",
                "1k",
                "4k",
                "1k",
                "rtol=1e-12",
                "vntol=1e-15",
                "abstol=1e-15",
            ],
            1e-9,
            1e-15,
            true,
        ),
    ] {
        let p = run(&mut c, &arguments).unwrap();
        assert_eq!(p.point_count(), 4);
        let mut previous = f64::INFINITY;
        for (row, supplied) in [1e3, 2e3, 3e3, 4e3].iter().enumerate() {
            let v = p.value("v(d)", row).unwrap().re;
            let diode = 1e-12_f64.mul_add(v, 1e-14 * (v / vt).exp_m1());
            let resistor = (1. - v) / supplied;
            assert!(
                (resistor - diode).abs()
                    <= relative.mul_add(resistor.abs().max(diode.abs()), absolute),
                "R={supplied}: resistor {resistor:e}, junction {diode:e}"
            );
            close(
                p.value("i(v1)", row).unwrap().re,
                -resistor,
                relative,
                absolute,
            );
            if tight {
                close(p.value("i(v1)", row).unwrap().re, -diode, 1e-9, 1e-15);
                close(v, reference[row], 1e-12, 0.);
            }
            assert!(
                v < previous,
                "a larger series R must lower the diode voltage"
            );
            previous = v;
        }
    }
}

#[test]
fn deck_dc_cards_with_resistor_targets_use_the_existing_ast_grammar() {
    let n = netlist(
        "v1 a 0 2\nr1 a b 1k\nr2 b 0 1k\n.param lo=500 hi=1500\n.dc r1 {lo} {hi} 500\n.dc temp 27 47 20\n.dc r1 500 1000 500 r2 1k 2k 1k",
    );
    let config = RunConfig::from_netlist(&n).unwrap();
    let mut results = vec![];
    for card in &n.analyses {
        let mut c = config.circuit(&n).unwrap();
        let request = config.plan_for(card).unwrap();
        results.push(request.run(&mut c, &config.context()).unwrap());
    }
    assert_column(
        &results[0],
        "v(b)",
        &[2. * 1e3 / 1.5e3, 1., 2. * 1e3 / 2.5e3],
        1e-12,
        1e-15,
    );
    assert_eq!(results[1].point_count(), 2);
    assert_eq!(results[2].point_count(), 4);
}

// ---- targets identified by physics, not names -----------------------------------

fn programmatic() -> Circuit {
    let mut c = Circuit::new();
    let a = c.add_node("a").unwrap();
    let b = c.add_node("b").unwrap();
    // `v9` is a resistor, `r9` a voltage source, `rc` a capacitor.
    c.add_device(Box::new(Resistor::new("v9", [a, b], 1e3).unwrap()))
        .unwrap();
    c.add_device(Box::new(
        IndependentSource::new(
            "r9",
            [a, NodeId::GROUND],
            true,
            1.,
            Complex::ZERO,
            Waveform::Constant(1.),
        )
        .unwrap(),
    ))
    .unwrap();
    c.add_device(Box::new(
        Resistor::new("Load", [b, NodeId::GROUND], 2e3).unwrap(),
    ))
    .unwrap();
    c.add_device(Box::new(
        Capacitor::new("rc", [b, NodeId::GROUND], 1e-6, None).unwrap(),
    ))
    .unwrap();
    c.finalize().unwrap();
    c
}

#[test]
fn programmatic_names_resolve_by_physical_kind_and_keep_their_case() {
    let mut c = programmatic();
    let resolved = |c: &Circuit, name: &str| {
        resolve(
            c,
            &AnalysisInput::with_arguments(AnalysisKind::DcSweep, [name, "1", "2", "1"])
                .resolve()?,
            &AnalysisContext::default(),
        )
    };
    assert_eq!(
        resolved(&c, "v9").unwrap()[0].target,
        SweepTarget::Resistor("v9".into())
    );
    assert_eq!(
        resolved(&c, "r9").unwrap()[0].target,
        SweepTarget::VoltageSource("r9".into())
    );
    assert_eq!(
        resolved(&c, "load").unwrap()[0].target,
        SweepTarget::Resistor("Load".into())
    );
    assert!(resolved(&c, "rc").is_err()); // starts with r, is a capacitor
    let p = run(&mut c, &["v9", "1k", "3k", "1k"]).unwrap();
    let want: Vec<_> = [1e3, 2e3, 3e3].iter().map(|r| 2e3 / (r + 2e3)).collect();
    assert_column(&p, "v(b)", &want, 1e-12, 1e-15);
    assert_column(
        &p,
        "i(r9)",
        &[-1. / 3e3, -1. / 4e3, -1. / 5e3],
        1e-12,
        1e-15,
    );
    let p = run(&mut c, &["r9", "0", "2", "1", "load", "1k", "3k", "2k"]).unwrap();
    // r9 is a voltage source; the outer `Load` axis gets no column.
    assert_eq!(p.variables()[0].name, "v(v-sweep)");
    assert_no_outer_column(&p);
    let want = [
        (0., 1e3),
        (1., 1e3),
        (2., 1e3),
        (0., 3e3),
        (1., 3e3),
        (2., 3e3),
    ]
    .map(|(v, r)| v * r / (1e3 + r));
    assert_column(&p, "v(b)", &want, 1e-12, 1e-15);
}

// ---- helper devices ------------------------------------------------------------

/// A linear 1 mS device to ground that counts operator assemblies and accepted points.
#[derive(Debug)]
struct Probe {
    node: NodeId,
    /// Newton loads (`stamp` calls).
    loads: Rc<Cell<usize>>,
    accepted: Rc<Cell<usize>>,
}
impl Device for Probe {
    fn name(&self) -> &'static str {
        "x2"
    }
    fn designator(&self) -> char {
        'x'
    }
    fn terminals(&self) -> &[NodeId] {
        std::slice::from_ref(&self.node)
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        self.loads.set(self.loads.get() + 1);
        context.stamp(self.node, self.node, 1e-3)
    }
    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        context.nodal([self.node, NodeId::GROUND], 1e-3, false)
    }
    fn accept_notifier(&self) -> Option<&dyn ngspice_rs::devices::DeviceAcceptNotification> {
        Some(self)
    }
}

impl ngspice_rs::devices::DeviceAcceptNotification for Probe {
    fn accept(&self, _: &AcceptContext<'_>) {
        self.accepted.set(self.accepted.get() + 1);
    }
}
fn probe(c: &mut Circuit, node: &str) -> (Rc<Cell<usize>>, Rc<Cell<usize>>) {
    let (loads, accepted) = (Rc::new(Cell::new(0)), Rc::new(Cell::new(0)));
    let node = c.nodes().get(node).unwrap();
    c.add_device(Box::new(Probe {
        node,
        loads: loads.clone(),
        accepted: accepted.clone(),
    }))
    .unwrap();
    c.finalize().unwrap();
    (loads, accepted)
}

/// A DC-capable device deliberately lacking AC assembly. A physical sweep
/// must not require an unrelated analysis implementation at zero bias.
#[derive(Debug)]
struct DcOnlyProbe(NodeId);

impl Device for DcOnlyProbe {
    fn name(&self) -> &'static str {
        "x_dc_only"
    }
    fn designator(&self) -> char {
        'x'
    }
    fn terminals(&self) -> &[NodeId] {
        std::slice::from_ref(&self.0)
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        context.stamp(self.0, self.0, 1e-3)
    }
}

#[test]
fn physical_dc_sweeps_do_not_require_small_signal_assembly() {
    for args in [["temp", "27", "47", "20"], ["@d1[area]", "1", "2", "1"]] {
        let mut c = circuit("v1 a 0 1\nd1 0 a dm\n.model dm d");
        let node = c.nodes().get("a").unwrap();
        c.add_device(Box::new(DcOnlyProbe(node))).unwrap();
        c.finalize().unwrap();
        // Establish that this topology really does support operating point.
        let bias = op(&mut c, &AnalysisContext::default());
        close(bias.value("v(a)", 0).unwrap().re, 1., 1e-12, 1e-15);
        let swept = run(&mut c, &args).unwrap();
        assert_column(&swept, "v(a)", &[1., 1.], 1e-12, 1e-15);
    }
}

/// Input validation is distinct from stamping and solver acceptance. Count
/// validations, forbid AC assembly, and reject the last physical context.
#[derive(Debug)]
struct ContextProbe {
    node: NodeId,
    validations: Rc<Cell<usize>>,
    loads: Rc<Cell<usize>>,
    accepted: Rc<Cell<usize>>,
}
impl Device for ContextProbe {
    fn name(&self) -> &'static str {
        "x_context"
    }
    fn designator(&self) -> char {
        'x'
    }
    fn terminals(&self) -> &[NodeId] {
        std::slice::from_ref(&self.node)
    }
    fn validate_dc_inputs(&self, context: &ngspice_rs::devices::ModelContext) -> SpiceResult<()> {
        self.validations.set(self.validations.get() + 1);
        if context.temperature > 60. {
            return Err(SpiceError::circuit("context probe temperature limit"));
        }
        Ok(())
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        self.loads.set(self.loads.get() + 1);
        context.stamp(self.node, self.node, 1e-3)
    }
    fn accept_notifier(&self) -> Option<&dyn ngspice_rs::devices::DeviceAcceptNotification> {
        Some(self)
    }
}

impl ngspice_rs::devices::DeviceAcceptNotification for ContextProbe {
    fn accept(&self, _: &AcceptContext<'_>) {
        self.accepted.set(self.accepted.get() + 1);
    }
}

#[test]
fn late_physical_input_error_precedes_newton_and_acceptance() {
    for args in [
        ["v1", "0", "2", "1", "temp", "27", "67", "20"],
        ["temp", "27", "67", "20", "v1", "0", "2", "1"],
    ] {
        let mut c = circuit("v1 a 0 1\nr1 a 0 1k");
        let (validations, loads, accepted) = (
            Rc::new(Cell::new(0)),
            Rc::new(Cell::new(0)),
            Rc::new(Cell::new(0)),
        );
        c.add_device(Box::new(ContextProbe {
            node: c.nodes().get("a").unwrap(),
            validations: validations.clone(),
            loads: loads.clone(),
            accepted: accepted.clone(),
        }))
        .unwrap();
        c.finalize().unwrap();
        let error = run(&mut c, &args).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("context probe temperature limit"),
            "{error}"
        );
        assert_eq!(validations.get(), 3);
        assert_eq!(loads.get(), 0);
        assert_eq!(accepted.get(), 0);
    }
}

/// A nonlinear-flagged 1 mS device that fails numerically when |v| exceeds `limit`,
/// as a stand-in for a point the nonlinear solver cannot converge.
#[derive(Debug)]
struct Gate {
    node: NodeId,
    limit: f64,
    accepted: Rc<Cell<usize>>,
}
impl Device for Gate {
    fn name(&self) -> &'static str {
        "x1"
    }
    fn designator(&self) -> char {
        'x'
    }
    fn terminals(&self) -> &[NodeId] {
        std::slice::from_ref(&self.node)
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let v = context.node_voltage(self.node);
        if v.abs() > self.limit {
            return Err(SpiceError::Numerical {
                context: "gate".into(),
                message: format!("{v} V is outside the device's range"),
            });
        }
        context.stamp(self.node, self.node, 1e-3)
    }
    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        context.nodal([self.node, NodeId::GROUND], 1e-3, false)
    }
    fn accept_notifier(&self) -> Option<&dyn ngspice_rs::devices::DeviceAcceptNotification> {
        Some(self)
    }
}

impl ngspice_rs::devices::DeviceAcceptNotification for Gate {
    fn accept(&self, _: &AcceptContext<'_>) {
        self.accepted.set(self.accepted.get() + 1);
    }
}
fn gated(body: &str, limit: f64) -> (Circuit, Rc<Cell<usize>>) {
    let mut c = circuit(body);
    let accepted = Rc::new(Cell::new(0));
    let node = c.nodes().get("a").unwrap();
    c.add_device(Box::new(Gate {
        node,
        limit,
        accepted: accepted.clone(),
    }))
    .unwrap();
    c.finalize().unwrap();
    (c, accepted)
}

// ---- per-point Newton loads -----------------------------------------------------------

#[test]
fn every_linear_sweep_point_runs_newton_whatever_the_axis() {
    // dctrcurv.c runs NIiter at every point, linear circuits included: there
    // is no factor reuse across points. A linear point converges on its
    // second load (the first solve, then the confirming iteration), for a
    // source axis as for a resistor or temperature axis.
    let count = |args: &[&str]| {
        let mut c = circuit("v1 a 0 1\nr1 a b 1k\nr2 b 0 1k");
        let (loads, _) = probe(&mut c, "b");
        run(&mut c, args).unwrap();
        loads.get()
    };
    let three = count(&["v1", "0", "1", "0.5"]);
    assert_eq!(count(&["v1", "0", "2", "0.25"]) - three, 2 * 6);
    assert_eq!(count(&["r1", "1k", "3k", "1k"]), three);
    assert_eq!(count(&["r1", "1k", "6k", "1k"]) - three, 2 * 3);
    assert_eq!(count(&["temp", "0", "10", "5"]), three);
    assert_eq!(count(&["temp", "0", "20", "5"]) - three, 2 * 2);
}

// ---- restoration and failure ---------------------------------------------------------

#[test]
fn successful_sweeps_leave_sources_resistors_models_and_the_ast_unchanged() {
    let body = "v1 a 0 1\nv2 b 0 2\nr1 a b rm scale=2 m=4\nr2 b 0 1k\n.model rm r(r=1k tc1=0.01)";
    let n = netlist(body);
    let before = n.clone();
    let mut c = Circuit::from_netlist_with_context(&n, &hot().model_context()).unwrap();
    let reference = op(&mut c, &hot());
    let supplied = c.resistor("r1").unwrap().1;
    let operator = c
        .linear_system_with_context(&hot().model_context())
        .unwrap();
    let sweeps: [&[&str]; 4] = [
        &["v1", "0", "1", "0.5"],
        &["r1", "1k", "3k", "1k"],
        &["r2", "1k", "2k", "1k", "temp", "0", "50", "25"],
        &["v1", "0", "1", "0.5", "v2", "0", "1", "1"],
    ];
    for args in sweeps {
        run_in(&mut c, args, &hot()).unwrap();
        assert_eq!(op(&mut c, &hot()), reference, "{args:?}");
        assert_eq!(c.resistor("r1").unwrap().1, supplied);
        let again = c
            .linear_system_with_context(&hot().model_context())
            .unwrap();
        for (r, col) in [(0, 0), (0, 1), (1, 1)] {
            assert_eq!(again.a.get(r, col), operator.a.get(r, col));
        }
        assert_eq!(again.sources.len(), operator.sources.len());
        for (a, b) in again.sources.iter().zip(&operator.sources) {
            assert_eq!((a.dc, a.name.as_str()), (b.dc, b.name.as_str()));
        }
    }
    assert_eq!(n, before);
}

#[test]
fn a_mid_run_nonlinear_failure_accepts_no_failed_point_and_restores_everything() {
    // v(a) = v1/2 until the gate's 0.7 V limit: v1 = 0, 0.5, 1.0 pass, 1.5 fails.
    let (mut c, accepted) = gated("v1 in 0 0\nr1 in a 1k", 0.7);
    let reference = op(&mut c, &AnalysisContext::default());
    let error = run(&mut c, &["v1", "0", "2", "0.5"]).unwrap_err();
    assert!(matches!(error, SpiceError::Numerical { .. }), "{error}");
    assert_eq!(
        accepted.get(),
        3 + 1,
        "three swept points plus the reference op"
    );
    assert_eq!(op(&mut c, &AnalysisContext::default()), reference);
    // The same through a resistor target: v(a) = 2*1k/(R + 1k) passes at 3k and 2k only
    // (the deck's own R is 3k, so the reference operating point is within range).
    let (mut c, accepted) = gated("v1 in 0 2\nr1 in a 3k", 0.7);
    let reference = op(&mut c, &AnalysisContext::default());
    let supplied = c.resistor("r1").unwrap().1;
    assert!(run(&mut c, &["r1", "3k", "1k", "-1k"]).is_err());
    assert_eq!(accepted.get(), 2 + 1);
    assert_eq!(c.resistor("r1").unwrap().1, supplied);
    assert_eq!(op(&mut c, &AnalysisContext::default()), reference);
    // A later run on the same circuit is unaffected by the earlier failure.
    let p = run(&mut c, &["r1", "3k", "2k", "-1k"]).unwrap();
    assert_column(&p, "v(a)", &[0.5, 2. * 1e3 / 3e3], 1e-8, 1e-12);
}

#[test]
fn sweep_points_are_seeded_from_the_previous_accepted_solution() {
    // A soft exponential (N*Vt = 0.5 V) in series with 1 ohm: v(a) grows with the
    // source up to several volts, so a *cold* solve of the last point needs far
    // more damped iterations than the budget, while a ramp whose every point
    // starts from the previous accepted point only ever moves it a little.
    let body = "v1 in 0 0\nr1 in a 1\nd1 a 0 dm\n.model dm d(is=1e-3 n=19.34)";
    let ctx = AnalysisContext::default();
    // The request-argument spelling is `maxiter`; deck `.options itl1=N` maps to it
    // (see DC_CONTINUATION.md), and both continuations are explicitly disabled.
    // `limiting=global`: the legacy damped policy this budget was chosen for.
    let tight = ["maxiter=10", "gminsteps=0", "srcsteps=0", "limiting=global"];
    let mut c = circuit(body);
    let mut args = vec!["v1", "0", "10", "0.5"];
    args.extend(tight);
    let p = run_in(&mut c, &args, &ctx).unwrap();
    assert_eq!(p.point_count(), 21);
    // The final point is the same physical solution as an unconstrained cold solve.
    let mut reference = circuit(body);
    let want = run_in(&mut reference, &["v1", "10", "10", "1"], &ctx)
        .unwrap()
        .value("v(a)", 0)
        .unwrap()
        .re;
    assert!(want > 4.0 && want < 4.6, "{want}");
    // Both stop where NIiter's test passes (update within reltol |v| +
    // vntol = 1e-3 |v| + 1e-6 V) and return the last load's iterate
    // (CKTrhsOld), so they agree to that tolerance, not exactly (here
    // 5.6e-5 V, 1.3e-5 relative, apart).
    close(p.value("v(a)", 20).unwrap().re, want, 1e-3, 1e-6);
    // That same point as a sweep's *first* point has no warm seed and needs more
    // iterations than the budget allows, so the ramp is doing the work.
    let mut cold = circuit(body);
    let mut args = vec!["v1", "10", "10", "1"];
    args.extend(tight);
    let error = run_in(&mut cold, &args, &ctx).unwrap_err();
    assert!(
        error.to_string().contains("iteration limit"),
        "the tight budget must not solve this point from a cold start: {error}"
    );
}

// ---- rejection before samples --------------------------------------------------------

fn rejected(body: &str, args: &[&str], context: &AnalysisContext) -> SpiceError {
    let mut c =
        Circuit::from_netlist_with_context(&netlist(body), &context.model_context()).unwrap();
    rejected_circuit(&mut c, args, context)
}

fn rejected_circuit(c: &mut Circuit, args: &[&str], context: &AnalysisContext) -> SpiceError {
    let (_, accepted) = probe(c, "a");
    let error = run_in(c, args, context).unwrap_err();
    assert!(
        !matches!(error, SpiceError::Numerical { .. }),
        "{args:?} was rejected by a mid-run numerical failure, not up front: {error}"
    );
    assert_eq!(
        accepted.get(),
        0,
        "{args:?} accepted a point before being rejected"
    );
    error
}

#[test]
fn unsupported_targets_and_arities_are_rejected_before_any_sample() {
    let ctx = AnalysisContext::default();
    let body = "v1 a 0 1\nr1 a b 1k\nc1 b 0 1u\nl1 b c 1m\nr2 c 0 1k\nd1 a 0 dm\n.model dm d";
    for target in [
        "nope", "c1", "l1", "d1", "dm", "r1.r", "r1.m", "v(a)", "tc1", "i(v1)", "0",
    ] {
        let error = rejected(body, &[target, "1", "2", "1"], &ctx);
        assert!(
            error.to_string().contains("unsupported target"),
            "{target}: {error}"
        );
    }
    for args in [
        vec![],
        vec!["v1"],
        vec!["v1", "0", "1"],
        vec!["v1", "0", "1", "1", "r1"],
        vec!["v1", "0", "1", "1", "r1", "1", "2"],
        vec![
            "v1", "0", "1", "1", "r1", "1", "2", "1", "r2", "1", "2", "1",
        ],
        vec!["v1", "abc", "1", "1"],
        vec!["v1", "0", "1", "1e999"],
        vec!["r1", "1", "2", "1", "R1", "1", "2", "1"],
        vec!["v1", "0", "1", "1", "V1", "0", "1", "1"],
        vec!["temp", "0", "1", "1", "TEMP", "0", "1", "1"],
    ] {
        rejected(body, &args, &ctx);
    }
}

#[test]
fn invalid_resistor_and_temperature_values_are_rejected_before_any_sample() {
    let ctx = AnalysisContext::default();
    let body = "v1 a 0 1\nr1 a 0 1k";
    for args in [
        ["r1", "-1", "1", "1"],     // passes through zero ohms
        ["r1", "0", "1", "1"],      // starts at zero ohms
        ["r1", "2", "1", "1"],      // wrong direction
        ["r1", "1", "2", "0"],      // zero step
        ["r1", "1", "1e6", "1e-3"], // too many points
        ["temp", "-300", "0", "100"],
    ] {
        rejected(body, &args, &ctx);
    }
    // 1e10 * scale 1e300 overflows only at the last resistor point, so the model-backed
    // value is validated across the whole grid up front.
    let error = rejected(
        "v1 a 0 1\nr1 a 0 rm scale=1e300\n.model rm r(r=1)",
        &["r1", "1", "1e10", "9999999999"],
        &ctx,
    );
    assert!(error.to_string().contains("overflow"), "{error}");
    // The temperature factor 1 - 0.03*dT goes nonpositive only at the last temperature.
    rejected(
        "v1 a 0 1\nr1 a 0 rm\n.model rm r(r=1k tc1=-0.03)",
        &["temp", "27", "67", "20"],
        &ctx,
    );
    // ... and a resistor/temperature product catches the invalid corner too.
    rejected(
        "v1 a 0 1\nr1 a 0 rm\n.model rm r(r=1k tc1=-0.03)",
        &["r1", "1k", "2k", "1k", "temp", "27", "67", "20"],
        &ctx,
    );
}

#[test]
fn resistance_only_preflight_validates_the_replacement_clamp() {
    // The first supplied value is below C's model-backed resistor floor. The
    // actual setter clamps it to 1e-12 before scale; validating an
    // unclamped scalar would incorrectly underflow the effective resistance.
    let mut c = circuit("i1 0 a 0\nr1 a 0 rm 1 scale=1e-290\n.model rm r");
    let target = c.resistor_override("r1", 1e-200).unwrap();
    let effective = c
        .effective_resistance(&target, &AnalysisContext::default().model_context())
        .unwrap();
    assert_eq!(effective.to_bits(), (1e-12_f64 * 1e-290).to_bits());
    let result = run(&mut c, &["r1", "1e-200", "1", "1"]).unwrap();
    assert_eq!(result.point_count(), 2);
    assert_column(&result, "v(a)", &[0., 0.], 0., 0.);
    assert_eq!(c.resistor("r1").unwrap().1.supplied, 1.);
}

#[test]
fn late_independent_source_forcing_overflow_is_an_input_error() {
    let context = AnalysisContext::default();
    // The parser does not yet accept the C current-source m card setter;
    // instantiate the same effective source through its public device API.
    let mut fixed = circuit("r1 a 0 1");
    let source = IndependentSource::new(
        "i1",
        [NodeId::GROUND, fixed.nodes().get("a").unwrap()],
        false,
        0.,
        Complex::real(0.),
        Waveform::Constant(0.),
    )
    .unwrap();
    fixed
        .add_device(
            source
                .with_instance_parameter("m", 1e200, &context.model_context())
                .unwrap(),
        )
        .unwrap();
    fixed.finalize().unwrap();
    let error = rejected_circuit(&mut fixed, &["i1", "0", "1e200", "1e200"], &context);
    assert!(
        error
            .to_string()
            .contains("nonfinite independent DC forcing"),
        "{error}"
    );
    for (body, args) in [
        (
            "i1 0 a 0\nr1 a 0 1",
            vec!["i1", "0", "1e200", "1e200", "@i1[m]", "0", "1e200", "1e200"],
        ),
        (
            "i1 0 a 0\nr1 a 0 1",
            vec![
                "@i1[m]", "0", "1e200", "1e200", "i1", "0", "-1e200", "-1e200",
            ],
        ),
    ] {
        let error = rejected(body, &args, &context);
        assert!(
            error
                .to_string()
                .contains("nonfinite independent DC forcing"),
            "{error}"
        );
    }
}

#[test]
fn bias_independent_behavioural_overflow_is_rejected_before_samples() {
    let context = AnalysisContext::default();
    let error = rejected(
        "v1 a 0 0\nb1 a 0 i=1e308*(temper-27)\nr1 a 0 1",
        &["temp", "27", "29", "1"],
        &context,
    );
    assert!(
        error.to_string().contains("behavioural source b1"),
        "{error}"
    );
}

#[test]
fn repeated_scalar_context_still_validates_changed_couplings() {
    let body = "v1 a 0 1\nr1 a b 1\nl1 b 0 1m\nr2 a c 1\nl2 c 0 1m\nr3 a d 1\nl3 d 0 1m\nk1 l1 l2 0.5\nk2 l1 l3 0.5\nk3 l2 l3 0.5";
    let context = AnalysisContext::default();
    for args in [
        vec!["@k3[k]", "0.5", "-0.9", "-0.7"],
        vec![
            "temp",
            "27",
            "29",
            "1",
            "@k3[coefficient]",
            "0.5",
            "-0.9",
            "-0.7",
        ],
        vec!["@k3[k]", "0.5", "-0.9", "-0.7", "temp", "27", "29", "1"],
    ] {
        let error = rejected(body, &args, &context);
        assert!(
            error.to_string().contains("positive semidefinite"),
            "{error}"
        );
    }
}

// ---- product and work limits ------------------------------------------------------------

#[test]
fn point_and_product_limits_are_enforced_at_resolution() {
    let c = circuit("v1 a 0 0\nr1 a 0 1k");
    let axes = |args: &[&str]| {
        resolve(
            &c,
            &AnalysisInput::with_arguments(AnalysisKind::DcSweep, args.iter().copied())
                .resolve()?,
            &AnalysisContext::default(),
        )
    };
    // 1000 x 100 is exactly the budget; one more outer point is not.
    assert_eq!(
        axes(&["v1", "0", "999", "1", "r1", "1", "100", "1"])
            .unwrap()
            .len(),
        2
    );
    assert!(axes(&["v1", "0", "999", "1", "r1", "1", "101", "1"]).is_err());
    assert!(axes(&["v1", "0", "99999", "1"]).is_ok());
    assert!(axes(&["v1", "0", "100000", "1"]).is_err());
    // Through the driver, over-budget products fail before any point is solved.
    let (mut c, accepted) = gated("v1 in 0 0\nr1 in a 1k", 10.);
    assert!(run(&mut c, &["v1", "0", "399", "1", "r1", "1", "400", "1"]).is_err());
    assert!(run(&mut c, &["v1", "0", "100000", "1"]).is_err());
    assert_eq!(accepted.get(), 0);
}

#[test]
fn scaled_mos_geometry_and_temperature_sweep_restores_exact_operating_point_on_failure() {
    let n = netlist(
        ".options scale=1u\nvd d 0 1\nvg g 0 1\nm1 d g 0 0 n w=1 l=1 ad=2 pd=4\n.model n nmos level=1 vto=0.5 kp=1m",
    );
    let before = n.clone();
    let config = RunConfig::from_netlist(&n).unwrap();
    let context = config.context();
    let mut circuit = config.circuit(&n).unwrap();
    circuit
        .set_observations(&[
            "@m1[w]".into(),
            "@m1[l]".into(),
            "@m1[ad]".into(),
            "@m1[pd]".into(),
            "@m1[temp]".into(),
        ])
        .unwrap();
    let baseline = op(&mut circuit, &context);
    for (key, want) in [
        ("@m1[w]", 1e-6),
        ("@m1[l]", 1e-6),
        ("@m1[ad]", 2e-12),
        ("@m1[pd]", 4e-6),
    ] {
        close(baseline.value(key, 0).unwrap().re, want, 1e-12, 1e-24);
    }
    let p = run_in(
        &mut circuit,
        &["@m1[w]", "1", "2", "1", "temp", "27", "47", "20"],
        &context,
    )
    .unwrap();
    assert_column(&p, "@m1[w]", &[1e-6, 2e-6, 1e-6, 2e-6], 1e-12, 1e-24);
    assert_column(&p, "@m1[temp]", &[27., 27., 47., 47.], 1e-12, 1e-24);
    assert!(run_in(&mut circuit, &["@m1[l]", "1", "-1", "-1"], &context).is_err());
    assert_eq!(op(&mut circuit, &context), baseline);
    assert_eq!(n, before);
}

#[test]
fn passive_geometry_scale_does_not_change_electrical_scale_or_default_geometry() {
    let n = netlist(
        ".options scale=1u\nv1 a 0 1\nr1 a 0 rm l=10 w=2 scale=2\n.model rm r(rsh=100 defw=2u l=10u)\nr2 a 0 1k\nr3 b 0 rm\nc1 a 0 cm l=2 w=3\n.model cm c(cj=1meg)",
    );
    let config = RunConfig::from_netlist(&n).unwrap();
    let context = config.context();
    let mut circuit = config.circuit(&n).unwrap();
    circuit
        .set_observations(&["@r1[w]".into(), "@r1[l]".into(), "@c1[w]".into()])
        .unwrap();
    close(
        circuit
            .device("r3")
            .unwrap()
            .observation_parameter("r", &context.model_context())
            .unwrap()
            .unwrap(),
        500.,
        1e-12,
        1e-24,
    );
    let baseline = op(&mut circuit, &context);
    assert_column(&baseline, "i(v1)", &[-0.002], 1e-9, 1e-12);
    let p = run_in(&mut circuit, &["@r1[w]", "2", "4", "2"], &context).unwrap();
    assert_column(&p, "@r1[w]", &[2e-6, 4e-6], 1e-12, 1e-24);
    assert_column(&p, "i(v1)", &[-0.002, -0.003], 1e-9, 1e-12);
    circuit.set_observations(&["@r2[w]".into()]).unwrap();
    let p = run_in(&mut circuit, &["@r2[w]", "2", "4", "2"], &context).unwrap();
    assert_column(&p, "@r2[w]", &[2e-6, 4e-6], 1e-12, 1e-24);
    circuit
        .set_observations(&["@r1[w]".into(), "@r1[l]".into(), "@c1[w]".into()])
        .unwrap();
    let p = run_in(&mut circuit, &["@c1[w]", "3", "6", "3"], &context).unwrap();
    assert_column(&p, "@c1[w]", &[3e-6, 6e-6], 1e-12, 1e-24);
    assert_eq!(op(&mut circuit, &context), baseline);
}

#[test]
fn explicit_continuation_grids_keep_nonuniform_order_and_duplicates() {
    use ngspice_rs::analysis::sweep::{DcAxisTarget, DcSweepAxis};
    let mut c = circuit("v1 a 0 1\nr1 a 0 rm 1k\n.model rm r(tc1=0.01 tnom=27)");
    let mut request = AnalysisInput::new(AnalysisKind::DcSweep);
    request.dc_axes = Some(vec![
        DcSweepAxis {
            target: DcAxisTarget::Source("v1".into()),
            coordinates: [0., 4., -1., 4., 0.].into(),
        },
        DcSweepAxis {
            target: DcAxisTarget::Temperature,
            coordinates: [27., 77., 27.].into(),
        },
    ]);
    let plan = request.resolve().unwrap();
    let axes = resolve(&c, &plan, &AnalysisContext::default()).unwrap();
    assert_eq!(
        axes[0].coordinates().collect::<Vec<_>>(),
        [0., 4., -1., 4., 0.]
    );
    let plot = plan.run(&mut c, &AnalysisContext::default()).unwrap();
    let expected = [0., 4., -1., 4., 0.].repeat(3);
    assert_column(&plot, "v(v-sweep)", &expected, 0., 1e-14);
    assert_column(&plot, "v(a)", &expected, 0., 1e-14);
    let currents = [27., 77., 27.]
        .into_iter()
        .flat_map(|temp| {
            [0., 4., -1., 4., 0.]
                .map(|v| -v / (1000. * (oracle_math::add_product(1., 0.01, temp - 27.))))
        })
        .collect::<Vec<_>>();
    assert_column(&plot, "i(v1)", &currents, 1e-12, 1e-14);
}

#[test]
fn explicit_continuation_targets_and_domains_are_checked() {
    use ngspice_rs::analysis::sweep::{DcAxisTarget, DcSweepAxis};
    let mut c = circuit("v1 a 0 1\nr1 a 0 1k");
    for (target, coordinates) in [
        (DcAxisTarget::Source("r1".into()), vec![1.]),
        (DcAxisTarget::Resistance("v1".into()), vec![1.]),
        (DcAxisTarget::Resistance("r1".into()), vec![0.]),
        (DcAxisTarget::Temperature, vec![-273.15]),
        (DcAxisTarget::Source("v1".into()), vec![f64::NAN]),
        (DcAxisTarget::Source("v1".into()), vec![]),
    ] {
        let mut request = AnalysisInput::new(AnalysisKind::DcSweep);
        request.dc_axes = Some(vec![DcSweepAxis {
            target,
            coordinates: coordinates.into(),
        }]);
        let result = request
            .resolve()
            .and_then(|plan| plan.run(&mut c, &AnalysisContext::default()));
        assert!(result.is_err());
    }
    let mut request = AnalysisInput::with_arguments(AnalysisKind::DcSweep, ["v1", "0", "1", "1"]);
    request.dc_axes = Some(vec![DcSweepAxis {
        target: DcAxisTarget::Source("v1".into()),
        coordinates: [1.].into(),
    }]);
    assert!(request.resolve().is_err());
}

#[test]
fn explicit_continuation_does_not_restart_hysteresis_at_direction_changes() {
    use ngspice_rs::analysis::sweep::{DcAxisTarget, DcSweepAxis};
    let mut c = circuit(
        "vc c 0 0\nvin in 0 1\nr1 in a 1k\ns1 a 0 c 0 sm\n.model sm sw(vt=1 vh=0.5 ron=10 roff=1meg)",
    );
    let mut input = AnalysisInput::new(AnalysisKind::DcSweep);
    input.dc_axes = Some(vec![DcSweepAxis {
        target: DcAxisTarget::Source("vc".into()),
        coordinates: [0., 1., 2., 1., 1., 0., 1., 2.].into(),
    }]);
    let plot = input
        .resolve()
        .unwrap()
        .run(&mut c, &AnalysisContext::default())
        .unwrap();
    let closed = 10. / 1010.;
    let open = 1e6 / 1_001_000.;
    assert_column(
        &plot,
        "v(a)",
        &[open, open, closed, closed, closed, open, open, closed],
        1e-12,
        1e-14,
    );
}
