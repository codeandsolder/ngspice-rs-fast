//! Opt-in live C validation of BSIM3 quasi-static charge models wired through
//! `.dc`, `.ac` and `.tran`: `b3ld.c`'s charge block with `b3acld.c`'s
//! small-signal load.
//!
//! Rust and C run the same deck text. `.dc` and `.ac` compare every node
//! voltage and branch current C writes by name. Transient waveforms have
//! different internal timesteps in the two runs, so they are compared at common
//! physical times (a regular grid plus the source breakpoints) by linear
//! interpolation inside each plot, with the C-default `reltol`-scale bound
//! `1e-3 |C| + 1 uV/1 pA`; `tmax` is small enough that resampling contributes
//! far less than that.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use ngspice_rs::analysis::{Plot, RawFile, RunConfig};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use std::fs;
use std::path::Path;

fn run_c(tag: &str, deck: &str) -> Plot {
    let binary = std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN");
    let scratch = Scratch::new("c-bsim3-small-signal-reference")
        .unwrap_or_else(|error| panic!("{tag}: {error}"));
    let dir = scratch.path();
    fs::write(
        dir.join("c.cir"),
        format!("{deck}\n.control\nset num_threads=1\nset filetype=ascii\nrun\nwrite result.raw\nquit\n.endc\n.end\n"),
    )
    .unwrap();
    let result = run(binary, dir, &["-b", "c.cir"], ProcessLimits::ORACLE).unwrap();
    assert!(
        result.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let raw = RawFile::parse(&fs::read_to_string(dir.join("result.raw")).unwrap()).unwrap();
    raw.plots[0].plot.clone()
}

fn run_rust(deck: &str) -> Plot {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("c.cir"),
            &format!("{deck}\n.end\n"),
        ))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    request.run(&mut circuit, &config.context()).unwrap()
}

/// Compare every node-voltage and branch-current variable at every point.
fn compare_by_name(tag: &str, deck: &str, relative: f64, absolute: f64) {
    let c = run_c(tag, deck);
    let rust = run_rust(deck);
    assert_eq!(rust.point_count(), c.point_count(), "{tag}: point counts");
    let mut compared = 0;
    for variable in c.variables() {
        let name = variable.name.to_ascii_lowercase();
        if !(name.starts_with("v(") || name.starts_with("i(")) {
            continue;
        }
        compared += 1;
        for point in 0..c.point_count() {
            let ours = rust
                .value(&name, point)
                .unwrap_or_else(|| panic!("{tag}: Rust has no {name}"));
            let theirs = c.value(&name, point).unwrap();
            for (a, b) in [(ours.re, theirs.re), (ours.im, theirs.im)] {
                let bound = oracle_math::product_add(relative, b.abs(), absolute);
                assert!(
                    (a - b).abs() <= bound,
                    "{tag}: {name}[{point}] Rust {ours:?}, C {theirs:?}, bound {bound:e}"
                );
            }
        }
    }
    assert!(compared >= 2, "{tag}: nothing compared");
}

/// A plot's `name` column at time `t`, linearly interpolated.
fn at(plot: &Plot, name: &str, t: f64) -> f64 {
    let time = plot.column("time").unwrap();
    let column = plot.column(name).unwrap_or_else(|| panic!("no {name}"));
    let upper = time.partition_point(|v| v.re < t).min(time.len() - 1);
    let lower = upper.saturating_sub(1);
    if upper == lower || oracle_math::equal(time[upper].re, t) {
        return column[upper].re;
    }
    let f = (t - time[lower].re) / (time[upper].re - time[lower].re);
    oracle_math::product_add(1. - f, column[lower].re, f * column[upper].re)
}

#[test]
#[ignore = "requires NGSPICE_BIN; BSIM3 .dc against live C"]
fn dc_sweeps_match_c() {
    // A plain transfer sweep, then a card whose charges and junction diodes are
    // exercised with series resistance and areas.
    compare_by_name(
        "gate",
        "bsim3 dc gate\nvd d 0 1.5\nvg g 0 0\nvs s 0 0\n\
         m1 d g s 0 nn l=0.5u w=5u\n.model nn nmos level=8\n\
         .options reltol=1e-8\n.dc vg 0 3 0.25",
        1e-6,
        1e-12,
    );
    compare_by_name(
        "triode",
        "bsim3 dc triode\nvd d 0 0.1\nvg g 0 0\nvs s 0 0\n\
         m1 d g s 0 nn l=0.4u w=2u\n\
         .model nn nmos level=8 rsh=10 nrd=2 nrs=3 ad=2p as=1p pd=4u ps=3u \
         cgdo=1e-10 cgso=1e-10 cgdl=1e-10 cgsl=1e-10 cj=1e-3 cjsw=1e-10\n\
         .options reltol=1e-8\n.dc vg 0 2 0.1",
        1e-6,
        1e-12,
    );
    compare_by_name(
        "pmos",
        "bsim3 dc pmos\nvd d 0 -1.5\nvg g 0 0\nvs s 0 0\n\
         m1 d g s 0 nn l=0.5u w=5u\n.model nn pmos level=8\n\
         .options reltol=1e-8\n.dc vg 0 -3 -0.25",
        1e-6,
        1e-12,
    );
}

#[test]
#[ignore = "requires NGSPICE_BIN; BSIM3 .ac against live C"]
fn ac_sweeps_match_c() {
    // Common-source stage. The bias resistor network alone would give a flat
    // response; the transistor's own charges and overlaps produce the roll-off
    // this compares.
    compare_by_name(
        "cs",
        "bsim3 ac common source\nvin g 0 dc 1.2 ac 1\nvdd d 0 1.8\nvs s 0 0\n\
         rl d 0 10k\nm1 d g s 0 nn l=0.25u w=2u\n.model nn nmos level=8\n\
         .options reltol=1e-9\n.ac dec 5 1k 100g",
        1e-6,
        1e-15,
    );
    // Overlap and junction capacitances dominate here, and a 0/100 XPART
    // partition changes the drain charge split.
    compare_by_name(
        "caps",
        "bsim3 ac capacitances\nvin g 0 dc 1.0 ac 1\nvdd d 0 1.8\nvs s 0 0\n\
         rl d 0 10k\nrb b 0 0\n\
         m1 d g s b nn l=0.18u w=1u\n\
         .model nn nmos level=8 xpart=1 cgdo=2e-10 cgso=2e-10 cgbo=1e-10 cgdl=1e-10 \
         cgsl=1e-10 ckappa=1 cj=1e-3 cjsw=1e-10 cjswg=2e-10 mj=0.4 mjsw=0.2 \
         pb=0.9 pbsw=0.85 ad=2p as=1p pd=4u ps=3u\n\
         .options reltol=1e-9\n.ac dec 5 100 10g",
        1e-6,
        1e-15,
    );
    // PMOS, inverse-mode bias not used by AC (Vds > 0 after polarity), plus a
    // non-default mobility model whose intermediates feed the C-V.
    compare_by_name(
        "pmos-mobmod2",
        "bsim3 ac pmos\nvin g 0 dc -1.5 ac 1\nvdd d 0 -1.8\nvs s 0 0\n\
         rl d 0 10k\nm1 d g s 0 nn l=0.5u w=5u\n\
         .model nn pmos level=8 mobmod=2 ua=1e-9 ub=1e-18 uc=1e-11\n\
         .options reltol=1e-9\n.ac dec 5 1k 10g",
        1e-6,
        1e-15,
    );
}

/// Run C's transient and return its plot.
fn run_c_tran(tag: &str, deck: &str) -> Plot {
    let binary = std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN");
    let scratch = Scratch::new("c-bsim3-small-signal-reference")
        .unwrap_or_else(|error| panic!("{tag}: {error}"));
    let dir = scratch.path();
    let (cards, tran) = deck.split_once("\n.tran ").expect("deck has a .tran card");
    let (tran, _) = tran.split_once('\n').unwrap_or((tran, ""));
    fs::write(
        dir.join("c.cir"),
        format!(
            "{cards}\n.control\nset num_threads=1\nset filetype=ascii\ntran {tran}\nwrite result.raw\nquit\n.endc\n.end\n"
        ),
    )
    .unwrap();
    let result = run(binary, dir, &["-b", "c.cir"], ProcessLimits::ORACLE).unwrap();
    assert!(
        result.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let raw = RawFile::parse(&fs::read_to_string(dir.join("result.raw")).unwrap()).unwrap();
    raw.plots[0].plot.clone()
}

/// Compare a transient on a common grid of explicit `times`.
///
/// C and the port choose different internal timesteps, so neither the step
/// sequence nor the raw sample count is compared. The times below sit away
/// from the source edges, where linear resampling is essentially exact; the
/// bound is the C-default `reltol`-scale `1e-3 |C| + 1 uV / 1 pA`.
/// `min_current` skips a branch current while it is below C's own
/// charge-derivative residual, which is numerical noise rather than physics.
fn compare_tran(tag: &str, deck: &str, times: &[f64], min_current: f64) {
    let c = run_c_tran(tag, deck);
    let rust = run_rust(deck);
    let mut compared = 0;
    for variable in c.variables() {
        let name = variable.name.to_ascii_lowercase();
        if !(name.starts_with("v(") || name.starts_with("i(")) {
            continue;
        }
        compared += 1;
        for time in times {
            let ours = at(&rust, &name, *time);
            let theirs = at(&c, &name, *time);
            if theirs.abs() < min_current {
                continue;
            }
            let bound = oracle_math::product_add(
                1e-3,
                theirs.abs(),
                if name.starts_with("v(") { 1e-6 } else { 1e-12 },
            );
            assert!(
                (ours - theirs).abs() <= bound,
                "{tag}: {name} at {time:e}: Rust {ours:e}, C {theirs:e}, bound {bound:e}"
            );
        }
    }
    assert!(compared >= 2, "{tag}: nothing compared");
}

#[test]
#[ignore = "requires NGSPICE_BIN; BSIM3 .tran against live C on a common grid"]
fn transient_waveforms_match_c() {
    // A slow gate ramp through a large resistor: the gate charge (intrinsic
    // plus overlap) sets `v(g)`, and the drain follows through `Cgd`, both
    // junction capacitances and the channel. All internal steps are
    // quasi-static, so the two solutions track tightly.
    let gate = concat!(
        "bsim3 tran gate charge\n",
        "vin drv 0 pulse(0 2.5 1n 100n 100n 500n 2000n)\n",
        "rg drv g 1meg\nvdd vdd 0 1.8\nrd vdd d 10k\nvs s 0 0\n",
        "m1 d g s 0 nn l=0.25u w=2u ad=2p as=1p pd=4u ps=3u\n",
        ".model nn nmos level=8 cgdo=1e-10 cgso=1e-10 cgdl=1e-10 cgsl=1e-10 ",
        "cj=1e-3 cjsw=1e-10\n",
        ".options reltol=1e-5\n.tran 1n 400n 0 5n"
    );
    compare_tran(
        "gate",
        gate,
        &[
            5e-9, 35e-9, 65e-9, 130e-9, 160e-9, 190e-9, 220e-9, 250e-9, 280e-9, 310e-9, 340e-9,
        ],
        1e-9,
    );

    // A drain step with the gate held high: the drain current is the channel
    // current plus the displacement through `Cgd` and both junctions, and the
    // source current must stay its negative (no bulk current).
    let drain = concat!(
        "bsim3 tran drain step\n",
        "vg g 0 2.5\nvd d 0 pulse(0.1 1.8 2n 2n 2n 20n 60n)\nvs s 0 0\n",
        "m1 d g s 0 nn l=0.25u w=2u ad=2p as=1p pd=4u ps=3u\n",
        ".model nn nmos level=8 cgdo=1e-10 cgso=1e-10 cgdl=1e-10 cgsl=1e-10 ",
        "cj=1e-3 cjsw=1e-10\n",
        ".options reltol=1e-5\n.tran 0.1n 40n 0 1n"
    );
    compare_tran(
        "drain",
        drain,
        &[0.2e-9, 5e-9, 10e-9, 15e-9, 20e-9, 28e-9, 34e-9, 38e-9],
        1e-9,
    );
}

#[test]
#[ignore = "requires NGSPICE_BIN; earlier BSIM3 charge modes through native AC and transient"]
fn earlier_charge_modes_match_c() {
    for capmod in 0..=2 {
        for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
            for xpart in [0., 0.5, 1.] {
                let tag = format!("{family}-capmod{capmod}-xpart{xpart}");
                // A fixed intrinsic bias and gate excitation isolate the charge
                // law without depending on C's erroneous body derivative.
                let ac = format!(
                    "BSIM3 earlier AC {tag}\nvd d 0 {}\nvg g 0 {} ac 1\nvs s 0 0\nvb b 0 {}\nm1 d g s b nn l=0.25u w=2u ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} cgdo=1e-10 cgso=2e-10 cgdl=1e-10 cgsl=2e-10 cj=1e-3 cjsw=1e-10\n.options reltol=1e-9\n.ac dec 3 1k 10g",
                    polarity * 0.8,
                    polarity * 1.6,
                    polarity * -0.3
                );
                compare_by_name(&tag, &ac, 1e-6, 1e-15);
                // Exercise accepted/trial charge state and physical current in
                // each mode, in inverse operation and with independent body bias.
                let transient = format!(
                    "BSIM3 earlier transient {tag}\nvd d 0 {}\nvg g 0 pwl(0 {} 2n {} 20n {} 22n {} 40n {})\nvs s 0 0\nvb b 0 {}\nm1 d g s b nn l=0.25u w=2u ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} cgdo=1e-10 cgso=2e-10 cgdl=1e-10 cgsl=2e-10 cj=1e-3 cjsw=1e-10\n.options reltol=1e-5\n.tran 0.02n 40n 0 0.02n",
                    polarity * -0.5,
                    polarity * 1.1,
                    polarity * 1.6,
                    polarity * 1.6,
                    polarity * 1.1,
                    polarity * 1.1,
                    polarity * -0.8
                );
                compare_tran(
                    &tag,
                    &transient,
                    &[1e-9, 3e-9, 10e-9, 21e-9, 25e-9, 35e-9],
                    1e-9,
                );
            }
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compare native NQS charge trajectories and currents"]
fn nqs_transient_matches_c() {
    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for direction in [-1_f64, 1.] {
            for acnqs in [0, 1] {
                let start = [0.1 * direction, 0.7, 0., -0.5].map(|v| sign * (v + 0.4));
                let end = [0.8 * direction, 2.5, 0., (0.8 * direction).min(0.) - 0.3]
                    .map(|v| sign * (v + 0.4));
                for (capmod, xpart) in
                    (0..=3).flat_map(|capmod| [0., 0.5, 1.].map(|xpart| (capmod, xpart)))
                {
                    let tag = format!("{family}-{direction}-{acnqs}-{capmod}-{xpart}");
                    let mut deck = format!(
                        "bsim3 nqs {tag}\nm1 d g s b nn l=1u w=10u m=2 ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} nqsmod=1 acnqsmod={acnqs} cgdo=1e-10 cgso=2e-10 cj=1e-3 cjsw=1e-10\n.options reltol=1e-6 abstol=1e-13 vntol=1e-9\n"
                    );
                    for (i, node) in ["d", "g", "s", "b"].into_iter().enumerate() {
                        use std::fmt::Write as _;
                        writeln!(
                            deck,
                            "v{node} {node} 0 pwl(0 {} 1n {} 2n {})",
                            start[i], end[i], end[i]
                        )
                        .unwrap();
                    }
                    deck.push_str(".tran 0.5p 1.1n 0 0.5p");
                    let reference = run_c_tran(&tag, &deck);
                    let actual = run_rust(&deck);
                    for time in [0.1e-9, 0.2e-9, 0.35e-9, 0.5e-9, 0.65e-9, 0.8e-9, 0.9e-9] {
                        for name in ["v(m1#charge)", "i(vd)", "i(vg)", "i(vs)", "i(vb)"] {
                            let a = at(&actual, name, time);
                            let b = at(&reference, name, time);
                            let absolute = if name.starts_with("v(") { 2e-9 } else { 2e-10 };
                            assert!(
                                (a - b).abs() <= oracle_math::product_add(2e-3, b.abs(), absolute),
                                "{tag} {time:e} {name}: {a:e} != {b:e}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compare feedback-coupled NQS transients"]
fn nqs_feedback_and_series_nodes_match_c() {
    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for direction in [-1_f64, 1.] {
            for acnqs in [0, 1] {
                for capmod in 0..=3 {
                    let tag = format!("feedback-{family}-{direction}-{acnqs}-{capmod}");
                    let deck = format!(
                        "bsim3 nqs {tag}\nvdd rail 0 {}\nvs s 0 {}\nvg g 0 pwl(0 {} 0.4n {} 0.8n {} 1.2n {})\nrl rail d 2k\ncl d s 10f\ncfb d g 2f\nm1 d g s s nn l=1u w=10u m=2 nrd=2 nrs=3 ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart=0 nqsmod=1 acnqsmod={acnqs} rsh=10 cgdo=1e-10 cgso=2e-10 cj=1e-3 cjsw=1e-10\n.options reltol=1e-7 abstol=1e-13 vntol=1e-9\n.tran 0.25p 1.1n 0 0.25p",
                        sign * direction.mul_add(0.8, 0.4),
                        sign * 0.4,
                        sign * 1.5,
                        sign * 2.9,
                        sign * 2.0,
                        sign * 2.0,
                    );
                    // Forward body bias is intentionally avoided in the reverse
                    // case by binding the bulk to a separate fixed source below.
                    let deck = if direction < 0. {
                        deck.replace("m1 d g s s", "m1 d g s b").replace(
                            "rl rail d 2k",
                            &format!("vb b 0 {}\nrl rail d 2k", -sign * 0.8),
                        )
                    } else {
                        deck
                    };
                    let reference = run_c_tran(&tag, &deck);
                    let actual = run_rust(&deck);
                    for time in [0.05e-9, 0.15e-9, 0.3e-9, 0.45e-9, 0.6e-9, 0.75e-9, 0.95e-9] {
                        for name in ["v(d)", "v(m1#charge)", "i(vdd)", "i(vg)", "i(vs)"] {
                            let a = at(&actual, name, time);
                            let b = at(&reference, name, time);
                            let absolute = match name {
                                "v(d)" => 2e-6,
                                "v(m1#charge)" => 2e-9,
                                _ => 2e-10,
                            };
                            assert!(
                                (a - b).abs() <= oracle_math::product_add(2e-3, b.abs(), absolute),
                                "{tag} {time:e} {name}: {a:e} != {b:e}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compare native NQS initial conditions"]
fn nqs_uic_initializes_and_advances_charge_deficit() {
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for direction in [-1_f64, 1.] {
            for acnqs in [0, 1] {
                let tag = format!("uic-{family}-{direction}-{acnqs}");
                let drain = 0.8 * direction;
                let bulk = drain.min(0.) - 0.3;
                let deck = format!(
                    "bsim3 nqs {tag}\nvd d 0 {}\nvg g 0 pwl(0 {} 0.5n {})\nvs s 0 0\nvb b 0 {}\nm1 d g s b nn l=1u w=10u m=2 ic={},{},{}\n.model nn {family} level=8 capmod=3 nqsmod=1 acnqsmod={acnqs} cgdo=1e-10 cgso=2e-10\n.options reltol=1e-7 abstol=1e-13 vntol=1e-9\n.tran 0.25p 0.6n 0 0.25p uic",
                    drain * polarity,
                    2.5 * polarity,
                    1.5 * polarity,
                    bulk * polarity,
                    drain * polarity,
                    2.5 * polarity,
                    bulk * polarity,
                );
                let reference = run_c_tran(&tag, &deck);
                let actual = run_rust(&deck);
                for time in [0.01e-9, 0.05e-9, 0.1e-9, 0.25e-9, 0.4e-9, 0.55e-9] {
                    for name in ["v(m1#charge)", "i(vd)", "i(vg)", "i(vs)", "i(vb)"] {
                        let a = at(&actual, name, time);
                        let b = at(&reference, name, time);
                        let absolute = if name.starts_with("v(") { 2e-9 } else { 2e-10 };
                        assert!(
                            (a - b).abs() <= oracle_math::product_add(2e-3, b.abs(), absolute),
                            "{tag} {time:e} {name}: {a:e} != {b:e}"
                        );
                    }
                }
            }
        }
    }
}

macro_rules! nqs_feedback_case {
    ($name:ident, $family:literal, $polarity:expr, $direction:expr, $capmod:expr, $xpart:expr, $acnqs:expr, $temperature:expr) => {
        #[test]
        #[ignore = "requires NGSPICE_BIN; compare coupled physical NQS derivative-array trajectories"]
        fn $name() {
            nqs_feedback($family, $polarity, $direction, $capmod, $xpart, $acnqs, $temperature);
        }
    };
}

nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_reverse_capmod_0,
    "nmos",
    1.,
    -1.,
    0,
    0.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_reverse_capmod_1,
    "nmos",
    1.,
    -1.,
    1,
    0.5,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_reverse_capmod_2,
    "nmos",
    1.,
    -1.,
    2,
    1.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_reverse_capmod_3,
    "nmos",
    1.,
    -1.,
    3,
    0.,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_forward_capmod_0,
    "nmos",
    1.,
    1.,
    0,
    0.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_forward_capmod_1,
    "nmos",
    1.,
    1.,
    1,
    0.5,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_forward_capmod_2,
    "nmos",
    1.,
    1.,
    2,
    1.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_nmos_forward_capmod_3,
    "nmos",
    1.,
    1.,
    3,
    0.,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_reverse_capmod_0,
    "pmos",
    -1.,
    -1.,
    0,
    0.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_reverse_capmod_1,
    "pmos",
    -1.,
    -1.,
    1,
    0.5,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_reverse_capmod_2,
    "pmos",
    -1.,
    -1.,
    2,
    1.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_reverse_capmod_3,
    "pmos",
    -1.,
    -1.,
    3,
    0.,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_forward_capmod_0,
    "pmos",
    -1.,
    1.,
    0,
    0.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_forward_capmod_1,
    "pmos",
    -1.,
    1.,
    1,
    0.5,
    1,
    85.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_forward_capmod_2,
    "pmos",
    -1.,
    1.,
    2,
    1.,
    0,
    27.
);
nqs_feedback_case!(
    nqs_derivative_array_feedback_pmos_forward_capmod_3,
    "pmos",
    -1.,
    1.,
    3,
    0.,
    1,
    85.
);

fn nqs_feedback(
    family: &str,
    polarity: f64,
    direction: f64,
    capmod: i32,
    xpart: f64,
    acnqs: i32,
    temperature: f64,
) {
    let tag = format!("physical-array-{family}-{direction}-{capmod}-{xpart}-{acnqs}-{temperature}");
    // The independent C run has exactly the physical feedback
    // circuit. Only the solver run adds an isolated differentiator,
    // whose derived storage obligates the coupled array path.
    let text = format!(
        "BSIM3 {tag}\nvdd rail 0 {}\nvs s 0 {}\nvb b 0 {}\nvg g 0 pwl(0 {} 0.1n {} 0.2n {} 0.3n {})\nrl rail d 2k\ncl d s 10f\ncfb d g 2f\nm1 d g s b nn l=1u w=10u m=2 nrd=2 nrs=3 ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} nqsmod=1 acnqsmod={acnqs} rsh=10 cgdo=1e-10 cgso=2e-10 cj=1e-3 cjsw=1e-10\n.temp {temperature}\n.options method=gear reltol=1e-7 abstol=1e-13 vntol=1e-9 chgtol=1e-18\n.tran 0.125p 0.25n 0 0.125p",
        polarity * direction.mul_add(0.8, 0.4),
        polarity * 0.4,
        polarity * (-0.9),
        polarity * 1.5,
        polarity * 2.9,
        polarity * 2.,
        polarity * 2.
    );
    let reference = run_c_tran(&tag, &text);
    let driven = text.replace(
        ".tran 0.125p",
        "b1 rate 0 v=1n*ddt(v(g))\nr1 rate 0 1k\n.tran 0.125p",
    );
    let actual = run_rust(&driven);
    for time in [
        0.025e-9, 0.05e-9, 0.075e-9, 0.125e-9, 0.15e-9, 0.175e-9, 0.225e-9,
    ] {
        let slope = if time < 0.1e-9 {
            14.
        } else if time < 0.2e-9 {
            -9.
        } else {
            0.
        };
        assert!(
            (oracle_math::sub_product(at(&actual, "v(rate)", time), polarity, slope)).abs() < 1e-6,
            "{tag}: derivative drive at {time:e}"
        );
        for name in ["v(d)", "v(m1#charge)", "i(vdd)", "i(vg)", "i(vs)", "i(vb)"] {
            let a = at(&actual, name, time);
            let b = at(&reference, name, time);
            let absolute = match name {
                "v(d)" => 2e-6,
                "v(m1#charge)" => 2e-9,
                _ => 2e-10,
            };
            assert!(
                (a - b).abs() <= oracle_math::product_add(2e-3, b.abs(), absolute),
                "{tag} {time:e} {name}: {a:e} != {b:e}"
            );
        }
    }
}
