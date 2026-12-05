//! Opt-in live C comparison of MOS level 6 (#89), beyond the committed
//! `m10_mos6_*` goldens.
//!
//! ```text
//! NGSPICE_BIN=/abs/path/to/ngspice \
//!   cargo test -p ngspice-rs --test c_mos6_reference -- --ignored
//! ```
//!
//! * **Observations.** `.save @m[id/ig/is/ib]` through a drain sweep that
//!   crosses into inverse mode, for an NMOS with `M = 3` (C's `M`-scaled
//!   asks and per-unit `gmin`), RD and RSH with explicit NRS, and the
//!   supply current and intrinsic asks of a PMOS. C's PMOS asks are
//!   polarity-normalized (`mos6ask.c` returns `MOS6cd` without the type sign).
//! * **Instance-parameter sweeps.** `.dc @m1[w]` nested with `@m1[temp]`
//!   (`DCTsetInstParam` followed by `MOS6temp`).
//! * **`uic` transient.** Instance `ic=` with `uic` and Meyer/junction
//!   charge.
//!
//! Ordinary `cargo test` uses captured C operating-point values; live C
//! comparisons are `#[ignore]`d.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use std::fs;
use std::path::Path;

use ngspice_rs::analysis::{Plot, RawFile};
use ngspice_rs::cli::simulate;

/// Runs `deck` (title, cards and analysis, no `.end`) in C and in the port's
/// `simulate` front end; returns (port, C) plots.
fn both(tag: &str, deck: &str) -> (Plot, Plot) {
    let binary = std::env::var_os("NGSPICE_BIN").expect("set absolute NGSPICE_BIN");
    assert!(
        Path::new(&binary).is_absolute(),
        "NGSPICE_BIN must be absolute"
    );
    let scratch = Scratch::new("c-mos6-reference").unwrap_or_else(|error| panic!("{tag}: {error}"));
    let dir = scratch.path();
    fs::write(
        dir.join("c.cir"),
        format!("{deck}.control\nset filetype=ascii\nrun\nwrite c.raw\nquit\n.endc\n.end\n"),
    )
    .unwrap();
    let output = run(&binary, dir, &["-b", "c.cir"], ProcessLimits::ORACLE).unwrap();
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.status.success(), "{text}");
    assert!(!text.contains("failed"), "{text}");
    let c = fs::read_to_string(dir.join("c.raw")).unwrap_or_else(|_| panic!("{text}"));
    let c = RawFile::parse(&c).unwrap().plots[0].plot.clone();
    (rust_deck(dir, deck), c)
}

fn rust_deck(dir: &Path, deck: &str) -> Plot {
    fs::write(dir.join("r.cir"), format!("{deck}.end\n")).unwrap();
    simulate::run(&dir.join("r.cir"), &dir.join("r.raw"), true).unwrap();
    RawFile::load(dir.join("r.raw")).unwrap().plots[0]
        .plot
        .clone()
}

/// Every port column (internal nodes excepted) within `1e-6 |C| + absolute`,
/// matched by name through C's `i(@...)`/`v(@...)`/`#branch` spellings.
fn same(ours: &Plot, c: &Plot, absolute: f64) {
    assert_eq!(ours.point_count(), c.point_count());
    for (i, variable) in ours.variables().iter().enumerate() {
        let name = variable.name.as_str();
        if name.contains('#') || name.starts_with("sweep") {
            continue;
        }
        let candidates = [
            name.to_owned(),
            format!("i({name})"),
            format!("v({name})"),
            name.strip_prefix("i(")
                .and_then(|n| n.strip_suffix(')'))
                .map_or_else(String::new, |n| format!("{n}#branch")),
        ];
        let k = candidates
            .iter()
            .find_map(|n| c.variable_index(n))
            .unwrap_or_else(|| panic!("C has no {name}: {:?}", c.variables()));
        for (point, (a, b)) in ours.rows().zip(c.rows()).enumerate() {
            let (x, y) = (a[i], b[k]);
            let error = oracle_math::root_sum((x.re - y.re).powi(2), (x.im - y.im).powi(2));
            let scale = oracle_math::root_sum(y.re * y.re, y.im * y.im);
            assert!(
                error <= oracle_math::product_add(1e-6, scale, absolute),
                "{name}[{point}]: port {x:?}, C {y:?}"
            );
        }
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs a temporary C deck out of process"]
fn saved_mos6_terminal_currents_match_c() {
    let (ours, c) = both(
        "observations",
        "mos6 observations\n\
         vd d 0 3\nvg g 0 2\nvb b 0 -0.5\nm1 d g 0 b mn w=6u l=1u m=3 nrs=2\n\
         .model mn nmos(level=6 vto=0.7 kc=6e-5 kv=1.4 nv=0.8 nc=1.3 gamma=0.5 phi=0.7 \
         gamma1=0.03 sigma=0.02 lambda0=0.04 lambda1=0.01 rd=40 rsh=25)\n\
         vdp dp 0 -2\nvgp gp 0 -2.2\nvbp bp 0 0.2\nm2 dp gp 0 bp mp w=10u l=1u ad=10p as=10p\n\
         .model mp pmos(level=6 vto=-0.8 tox=20n u0=200 kv=2 nv=0.6 nc=1.2 lambda=0.03 \
         js=1e-5)\n\
         .options reltol=1e-7 vntol=1e-12 abstol=1e-18\n\
         .dc vd -1 4 0.25\n\
         .save v(d) i(vdp) @m1[id] @m1[ig] @m1[is] @m1[ib] @m2[id] @m2[ig] @m2[is] @m2[ib]\n",
    );
    same(&ours, &c, 1e-15);
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs a temporary C deck out of process"]
fn instance_parameter_sweeps_match_c() {
    let (ours, c) = both(
        "sweep",
        "mos6 instance sweep\n\
         vdd vdd 0 3\nvg g 0 1.8\nrl vdd d 2k\nm1 d g 0 0 mn l=1u\n\
         .model mn nmos(level=6 vto=0.6 tox=15n u0=400 kv=1.5 nv=0.7 nc=1.25 gamma=0.4 \
         lambda0=0.03 rs=15)\n\
         .options reltol=1e-7 vntol=1e-12 abstol=1e-15\n\
         .dc @m1[w] 2u 10u 2u @m1[temp] 0 100 50\n",
    );
    same(&ours, &c, 1e-14);
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs a temporary C deck out of process"]
fn uic_transient_matches_c() {
    let (ours, c) = both(
        "uic",
        "mos6 uic\n\
         vdd vdd 0 3\nrl vdd d 5k\nrg in g 20k\nvin in 0 1.5\ncl d 0 50f\n\
         m1 d g 0 0 mn w=4u l=0.5u ad=4p as=4p pd=10u ps=10u ic=3,0\n\
         .model mn nmos(level=6 vto=0.6 tox=10n u0=400 kv=1.2 nv=0.7 nc=1.3 \
         lambda0=0.04 cgso=0.3n cgdo=0.3n cgbo=0.1n cj=0.8m cjsw=0.3n)\n\
         .options reltol=1e-6 vntol=1e-11 abstol=1e-15\n\
         .tran 0.05n 10n 0 0.01n uic\n",
    );
    // Both engines take the same step sequence here (no breakpoints after
    // t = 0); compare point by point under `compare::TRAN`'s bound
    // (1e-3 relative plus vntol/abstol floors).
    assert_eq!(ours.point_count(), c.point_count());
    for (i, variable) in ours.variables().iter().enumerate() {
        let name = variable.name.as_str();
        if name.contains('#') {
            continue;
        }
        let k = [
            name.to_owned(),
            name.strip_prefix("i(")
                .and_then(|n| n.strip_suffix(')'))
                .map_or_else(String::new, |n| format!("{n}#branch")),
        ]
        .iter()
        .find_map(|n| c.variable_index(n))
        .unwrap_or_else(|| panic!("C has no {name}"));
        let floor = if name.starts_with("i(") { 1e-12 } else { 1e-6 };
        for (point, (a, b)) in ours.rows().zip(c.rows()).enumerate() {
            let (x, y) = (a[i].re, b[k].re);
            assert!(
                (x - y).abs() <= oracle_math::product_add(1e-3, y.abs(), floor),
                "{name}[{point}]: port {x}, C {y}"
            );
        }
    }
}

fn classic_model(level: u8, polarity: f64) -> String {
    let (kind, threshold) = if polarity > 0. {
        ("nmos", 0.7)
    } else {
        ("pmos", -0.7)
    };
    let channel = match level {
        1 | 2 => "kp=60u lambda=0.015",
        3 | 9 => "kp=60u",
        6 => "kc=60u kv=1.4 nv=0.8 nc=1.3 lambda0=0.02",
        _ => unreachable!(),
    };
    format!(
        "m1 d g s b mn w=6u l=1u m=3 ad=10p as=12p pd=10u ps=12u\n\
             .model mn {kind}(level={level} vto={threshold} tox=20n gamma=0.4 phi=0.7 {channel} \
             rd=40 rs=20 cgso=0.3n cgdo=0.4n cgbo=0.1n cj=0.8m cjsw=0.3n js=1e-5)\n\
             .options reltol=1e-7 vntol=1e-12 abstol=1e-18\n\
             .save v(d) i(vd) @m1[id] @m1[ig] @m1[ib] @m1[is]\n"
    )
}

fn classic_bias(level: u8, polarity: f64) -> String {
    format!(
        "classic MOS observations\nvd d 0 {}\nvg g 0 {}\nvs s 0 0\nvb b 0 {}\n{}",
        2. * polarity,
        2.2 * polarity,
        -0.7 * polarity,
        classic_model(level, polarity)
    )
}

#[test]
fn classic_mos_intrinsic_op_matches_captured_c() {
    // Native ngspice-47, both polarities of this exact deck. The signed
    // external supply current reverses; the model-frame current does not.
    let scratch = Scratch::new("classic-mos-op").unwrap();
    for (level, id, ib, source, supply) in [
        (
            1,
            1.018_546_224_684_387e-3,
            -3.393_869_691_812_811e-12,
            -1.018_546_221_290_517e-3,
            1.018_546_224_684_419e-3,
        ),
        (
            2,
            8.875_573_698_021_732e-4,
            -3.394_742_950_845_354e-12,
            -8.875_573_664_074_303e-4,
            8.875_573_698_021_999e-4,
        ),
        (
            3,
            9.133_470_726_803_669e-4,
            -3.394_570_995_346_575e-12,
            -9.133_470_692_857_96e-4,
            9.133_470_726_803_705e-4,
        ),
        (
            6,
            1.655_683_538_701_981e-3,
            -1.016_754_632_902_261e-11,
            -1.655_683_528_534_435e-3,
            1.655_683_538_701_935e-3,
        ),
        (
            9,
            9.133_470_726_803_669e-4,
            -3.394_570_995_346_575e-12,
            -9.133_470_692_857_96e-4,
            9.133_470_726_803_705e-4,
        ),
    ] {
        for polarity in [1., -1.] {
            let deck = format!("{}.op\n", classic_bias(level, polarity));
            let plot = rust_deck(scratch.path(), &deck);
            for (name, expected) in [
                ("@m1[id]", id),
                ("@m1[ib]", ib),
                ("@m1[ig]", 0.),
                ("@m1[is]", source),
                ("i(vd)", -polarity * supply),
            ] {
                let got = plot.value(name, 0).unwrap().re;
                assert!(
                    (got - expected).abs() <= oracle_math::product_add(1e-6, expected.abs(), 1e-15),
                    "level {level}, polarity {polarity}, {name}: Rust {got:e}, C {expected:e}"
                );
            }
        }
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs temporary C decks out of process"]
fn classic_mos_intrinsic_dc_matches_c() {
    for level in [1, 2, 3, 6, 9] {
        for polarity in [1., -1.] {
            let (start, stop) = if polarity > 0. {
                (-0.4, 3.2)
            } else {
                (-3.2, 0.4)
            };
            let deck = classic_bias(level, polarity);
            for analysis in [".op\n".to_owned(), format!(".dc vd {start} {stop} 0.2\n")] {
                let (ours, c) = both("classic MOS DC", &format!("{deck}{analysis}"));
                same(&ours, &c, 1e-15);
            }
        }
    }
}

// Compare accepted solutions on common physical times rather than assuming
// identical adaptive step sequences. No extrapolation across either end.
fn sample(plot: &Plot, name: &str, time: f64) -> f64 {
    let times = plot.column("time").unwrap();
    let index = plot
        .variable_index(name)
        .or_else(|| plot.variable_index(&format!("i({name})")))
        .or_else(|| {
            name.strip_prefix("i(")
                .and_then(|n| n.strip_suffix(')'))
                .and_then(|n| plot.variable_index(&format!("{n}#branch")))
        })
        .unwrap();
    let values = plot.column_at(index).unwrap();
    let upper = times.partition_point(|t| t.re < time);
    assert!(upper > 0 && upper < times.len());
    let lo = times[upper - 1].re;
    let hi = times[upper].re;
    let weight = (time - lo) / (hi - lo);
    weight.mul_add(
        values[upper].re - values[upper - 1].re,
        values[upper - 1].re,
    )
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs temporary C decks out of process"]
fn classic_mos_intrinsic_transient_matches_c() {
    for level in [1, 2, 3, 6, 9] {
        for polarity in [1., -1.] {
            let deck = format!(
                "classic MOS transient observations\n\
                vd d 0 PWL(0 {} 2n {polarity})\nvg g 0 PWL(0 {} 2n {})\nvs s 0 0\n\
                vb b 0 PWL(0 {} 2n {})\n{}\n.tran 20p 2n 0 5p\n",
                0.4 * polarity,
                2.2 * polarity,
                2.6 * polarity,
                -0.8 * polarity,
                -0.6 * polarity,
                classic_model(level, polarity)
            );
            let (ours, c) = both("classic MOS transient", &deck);
            for step in 1..20 {
                let time = f64::from(step) * 1e-10;
                for name in ["@m1[id]", "@m1[ig]", "@m1[ib]", "@m1[is]", "i(vd)"] {
                    let x = sample(&ours, name, time);
                    let y = sample(&c, name, time);
                    assert!(
                        (x - y).abs() <= oracle_math::product_add(1e-3, y.abs(), 1e-12),
                        "level {level}, polarity {polarity}, {name} at {time}: Rust {x:e}, C {y:e}"
                    );
                }
            }
        }
    }
}

#[test]
fn physical_mos_intrinsic_asks_use_the_solved_charge_rates() {
    let scratch = Scratch::new("classic-mos-physical").unwrap();
    // In accumulation with gamma=0 the oxide is connected entirely to
    // bulk. Three independent voltage ramps exercise both depletion
    // branches and all three gate overlap currents. The explicit derivative
    // selects the physical solver rather than companion integration.
    let [width, length, multiplicity] = [6e-6, 1e-6, 3.];
    let oxide = 3.9 * 8.854_214_871e-12 / 20e-9 * width * length;
    let cqgs = multiplicity * (0.3e-9 * width) * 2e5;
    let gate_drain_charge = multiplicity * (0.4e-9 * width) * 1e5;
    let gate_bulk_charge = multiplicity * (oracle_math::product_add(0.1e-9, length, oxide)) * 3e5;
    let ig = cqgs + gate_drain_charge + gate_bulk_charge;
    for level in [1, 3, 6, 9] {
        let gain = if level == 6 { "kc=60u" } else { "kp=60u" };
        for (kind, polarity) in [("nmos", 1.), ("pmos", -1.)] {
            let deck = format!(
                "physical MOS current asks\n\
                 vd d 0 PWL(0 {} 1u {})\nvg g 0 PWL(0 {} 1u {})\n\
                 vb b 0 PWL(0 {} 1u {})\n\
                 b1 first 0 v=1u*ddt(v(g))\nr1 first 0 1k\n\
                 m1 d g 0 b mn w=6u l=1u m=3\n\
                 .model mn {kind}(level={level} vto={} phi=0.7 gamma=0 tox=20n {gain} \
                 cbd=12p cbs=8p cgso=0.3n cgdo=0.4n cgbo=0.1n)\n\
                 .options reltol=1e-8 abstol=1e-15 vntol=1e-10 chgtol=1e-18\n\
                 .save v(d) v(g) v(b) v(first) i(vd) i(vg) i(vb) @m1[id] @m1[ig] @m1[ib] @m1[is]\n\
                 .tran 20n 0.99u 0 20n\n",
                0.6 * polarity,
                0.7 * polarity,
                -0.9 * polarity,
                -0.7 * polarity,
                -0.5 * polarity,
                -0.6 * polarity,
                0.7 * polarity
            );
            let plot = rust_deck(scratch.path(), &deck);
            let mut checked = 0;
            for i in 0..plot.point_count() {
                let at = |name| plot.value(name, i).unwrap().re;
                if at("time") <= 0. {
                    continue;
                }
                // Independent voltage-source MNA currents establish the
                // total drain and bulk currents, including the junction
                // displacement. Remove only the drain overlap term to
                // obtain CD; source ask is C's negative-sum convention.
                let id = f64::mul_add(-polarity, at("i(vd)"), gate_drain_charge);
                let ib = -polarity * at("i(vb)");
                for (name, expected) in [
                    ("@m1[id]", id),
                    ("@m1[ib]", ib),
                    ("@m1[ig]", ig),
                    ("@m1[is]", -id - ib - ig),
                    ("i(vg)", -polarity * ig),
                    ("v(first)", 0.2 * polarity),
                ] {
                    let got = at(name);
                    assert!(
                        (got - expected).abs()
                            <= oracle_math::product_add(2e-6, expected.abs(), 1e-12),
                        "level {level}, {kind}, {name} at {}: {got:e} != {expected:e}",
                        at("time")
                    );
                }
                checked += 1;
            }
            assert!(checked > 10);
        }
    }
}
