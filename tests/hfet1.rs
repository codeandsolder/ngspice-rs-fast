//! HFET1 (`Z` level 5, `hfet1/`): the `inpdomod.c` level map and the
//! `nhfet`/`phfet` polarity, the conditional internal nodes, the `hfeta`
//! channel with both gate junctions, `gatemod`, the `a1`/`a2` corrections, the
//! `cds` charge and the explicit boundaries.
//!
//! The reference values below were printed by `ngspice -b` from
//! `ngspice_test/build/src/ngspice` on the same decks; `cargo xtask golden
//! verify` checks five of them (`m10_hfet1_{dc,op,ac,tran,pz}`).

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, NodeKind, SpiceError, SpiceResult};
use std::path::Path;

fn deck(body: &str) -> Result<ngspice_rs::netlist::ast::Netlist, SpiceError> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("hfet1.cir"),
        &format!("HFET1\n{body}\n.end\n"),
    ))
}
fn circuit(body: &str) -> Result<Circuit, SpiceError> {
    Circuit::from_netlist(&deck(body)?)
}
fn attempt(c: &mut Circuit, kind: AnalysisKind, arguments: &[&str]) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, arguments.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(c, &AnalysisContext::default()))
}
fn run(c: &mut Circuit, kind: AnalysisKind, arguments: &[&str]) -> Plot {
    attempt(c, kind, arguments).unwrap()
}
fn value(plot: &Plot, name: &str, point: usize) -> f64 {
    let index = plot
        .variable_index(name)
        .unwrap_or_else(|| panic!("missing {name}: {:?}", plot.variables()));
    plot.row(point).unwrap()[index].re
}
fn close(a: f64, b: f64, relative: f64, absolute: f64) {
    assert!(
        (a - b).abs() <= oracle_math::product_add(relative, b.abs(), absolute),
        "{a:e} != {b:e}"
    );
}

/// The upstream deck `tests/hfet/id_vgs.cir`, less its `.print`.
fn upstream(body: &str) -> String {
    format!(
        "z1 1 2 0 hfet l=1u w=10u\n\
         vgs 2 0 dc 0.3\nvds 1 0 dc 1.0\n\
         .model hfet {body}"
    )
}

/// `inpdomod.c` accepts `nhfet`/`phfet` as the `nmf`/`pmf` spellings and picks
/// the device from `level`: 5 is HFET1 whatever the base is. The base also
/// sets the polarity, and an explicit `nhfet` flag later in the card wins -
/// the reference binary answers -2.10801e-04 A for `nhfet level=5` and
/// -1.14799e-05 A for `phfet level=5`, and -2.10801e-04 A again for
/// `phfet level=5 nhfet`.
#[test]
fn the_level_map_and_the_polarity_flags() {
    let probe = |base: &str| {
        let mut c = circuit(&format!(
            "z1 1 2 0 hfet l=1u w=10u\nvgs 2 0 dc 0.3\nvds 1 0 dc 1.0\n\
             .model hfet {base} rdi=0 rsi=0 m=2.57 lambda=0.17 vs=1.5e5 mu=0.385 \
             vt0=0.13 eta=1.32 sigma0=0.04 vsigma=0.1 vsigmat=0.3 nmax=6e15"
        ))
        .unwrap();
        run(&mut c, AnalysisKind::OperatingPoint, &[])
    };
    close(
        value(&probe("nhfet level=5"), "i(vds)", 0),
        -2.108_007_560_825_823e-4,
        1e-9,
        1e-15,
    );
    // The p-type base: the reference binary's own answer for this card.
    close(
        value(&probe("phfet level=5"), "i(vds)", 0),
        -1.147_99e-5,
        2e-4,
        1e-15,
    );
    // A later flag overrides the base, as C applies the setters in card order.
    close(
        value(&probe("phfet level=5 nhfet"), "i(vds)", 0),
        -2.108_007_560_825_823e-4,
        1e-9,
        1e-15,
    );
    // `nmf` is the same device at level 5: C's `inpdomod.c` only reads `level`.
    close(
        value(&probe("nmf level=5"), "i(vds)", 0),
        -2.108_007_560_825_823e-4,
        1e-9,
        1e-15,
    );
}

/// `hfetsetup.c` creates `#source` for `rs`, `#drain` for `rd`, `#gate` for
/// `rg`, `#gs` for `ri` and `#gd` for `rf`, each only when its resistance is
/// non-zero, and leaves the prime-prime pair on the prime nodes otherwise.
#[test]
fn the_resistance_paths_create_their_nodes() {
    let c = circuit(
        "vd d 0 3\nvg g 0 0\n\
         z1 d g 0 za\nz2 d g 0 zb\n\
         .model za nhfet level=5 rd=1 rs=1\n\
         .model zb nhfet level=5 ri=1 rf=1 rg=1 rd=1 rs=1",
    )
    .unwrap();
    let internal = |name: &str| {
        c.nodes()
            .get(name)
            .map(|id| c.nodes().node(id).unwrap().kind)
    };
    assert_eq!(internal("z1#source"), Some(NodeKind::Internal));
    assert_eq!(internal("z1#drain"), Some(NodeKind::Internal));
    assert_eq!(internal("z1#gate"), None);
    assert_eq!(internal("z1#gs"), None);
    for suffix in ["source", "drain", "gate", "gs", "gd"] {
        assert_eq!(
            internal(&format!("z2#{suffix}")),
            Some(NodeKind::Internal),
            "{suffix}"
        );
    }
}

/// `hfetload.c`'s channel with every series path live (`rd`/`rs`/`rg`/`ri`/
/// `rf`/`rdi`/`rsi`): the reference binary prints `i(vds)` =
/// -1.6929623840912424e-3 A and `i(vgs)` = 1.8525600842256296e-9 A for
/// `l=2u w=20u m=2`, `vgs = 0.6`, `vds = 1.2`.
#[test]
fn every_series_path_matches_the_reference_binary() {
    let mut c = circuit(
        "z1 1 2 0 hfet l=2u w=20u m=2\nvgs 2 0 dc 0.6\nvds 1 0 dc 1.2\n\
         .model hfet nhfet level=5 rd=31 rs=31 rg=10 ri=1e3 rf=2e3 rdi=50 rsi=50 \
         js1s=1e-10 js1d=1e-10",
    )
    .unwrap();
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]);
    close(
        value(&plot, "i(vds)", 0),
        -1.692_962_384_091_242_4e-3,
        1e-9,
        1e-15,
    );
    close(
        value(&plot, "i(vgs)", 0),
        1.852_560_084_225_629_6e-9,
        1e-6,
        1e-15,
    );
}

/// The p-type device: `phfet` with negative supplies, the reference binary's
/// `i(vds)` = 2.328043559982988e-6 A and `i(vgs)` = -3.761164856372234e-10 A.
#[test]
fn the_p_channel_card_matches_the_reference_binary() {
    let mut c = circuit(
        "z1 1 2 0 hfet l=1u w=10u\nvgs 2 0 dc -0.3\nvds 1 0 dc -1.0\n\
         .model hfet phfet level=5 rd=60 rs=60 vt0=-0.3 js1s=1e-12 js1d=1e-12",
    )
    .unwrap();
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]);
    close(
        value(&plot, "i(vds)", 0),
        2.328_043_559_982_988e-6,
        1e-9,
        1e-15,
    );
    close(
        value(&plot, "i(vgs)", 0),
        -3.761_164_856_372_234e-10,
        1e-6,
        1e-15,
    );
}

/// The `id_vgs` drain sweep: 21 points, the last at 1 V with `i(vds)` =
/// -2.108007503825823e-4 A.
#[test]
fn the_upstream_drain_sweep_matches_the_reference_binary() {
    let mut c = circuit(&format!(
        "{}\n.dc vds 0 1 0.05",
        upstream(
            "nhfet level=5 rdi=0 rsi=0 m=2.57 lambda=0.17 vs=1.5e5 mu=0.385 \
             vt0=0.13 eta=1.32 sigma0=0.04 vsigma=0.1 vsigmat=0.3 js1s=0 js1d=0 nmax=6e15"
        )
    ))
    .unwrap();
    let plot = run(&mut c, AnalysisKind::DcSweep, &["vds", "0", "1", "0.05"]);
    assert_eq!(plot.point_count(), 21);
    close(value(&plot, "v(v-sweep)", 20), 1., 1e-12, 1e-15);
    close(
        value(&plot, "i(vds)", 20),
        -2.108_007_503_825_823e-4,
        1e-9,
        1e-15,
    );
}

/// C gates the `a1`/`a2` corrections on `gatemod != 0` as well as on the
/// coefficients: the reference binary answers 5.707950675392426e-4 A for this
/// card without `gatemod` and 5.707819384864532e-4 A with it, so a port that
/// applied the correction unconditionally would be wrong in the first case
/// (that was this port's own bug).
#[test]
fn the_a1_a2_corrections_need_gatemod() {
    let probe = |gatemod: &str| {
        let mut c = circuit(&format!(
            "z1 2 3 0 hfem l=1u w=10u\nvds 1 0 dc 2.0\nvids 1 2 dc 0\nvgs 3 0 dc 0.6\n\
             .model hfem nhfet level=5 {gatemod} a1=0.02 a2=0.5 mv1=3 cm3=0.17 \
             kappa=0.1 fgds=1e6 delf=1e5 rd=60 rs=60 vt0=0.3 js1s=1e-12 js1d=1e-12"
        ))
        .unwrap();
        run(&mut c, AnalysisKind::OperatingPoint, &[])
    };
    close(
        value(&probe(""), "i(vids)", 0),
        5.707_950_675_392_426e-4,
        1e-9,
        1e-15,
    );
    close(
        value(&probe("gatemod=1"), "i(vids)", 0),
        5.707_819_384_864_532e-4,
        1e-9,
        1e-15,
    );
}

/// `hfetask.c`'s bias asks at the same `gatemod=1` bias, `m`-scaled: the
/// reference binary's `show z1` prints `gm` = 0.00217641 and `gds` =
/// 0.000165535 for the AC fixture's `hfem` card.
#[test]
fn the_device_asks_match_the_reference_binary() {
    let mut c = circuit(
        "z1 2 3 0 hfem l=1u w=10u\nvds 1 0 dc 2.0\nvids 1 2 dc 0\nvgs 3 0 dc 0.6\n\
         .model hfem nhfet level=5 gatemod=1 a1=0.02 a2=0.5 mv1=3 cm3=0.17 \
         kappa=0.1 fgds=1e6 delf=1e5 rd=60 rs=60 vt0=0.3 js1s=1e-12 js1d=1e-12",
    )
    .unwrap();
    c.set_observations(&[
        "@z1[gm]".into(),
        "@z1[gds]".into(),
        "@z1[ggs]".into(),
        "@z1[cg]".into(),
        "@z1[cd]".into(),
    ])
    .unwrap();
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]);
    // The printed precision of C's `show` is six digits.
    close(value(&plot, "@z1[gm]", 0), 2.17641e-3, 1e-5, 1e-12);
    close(value(&plot, "@z1[gds]", 0), 1.65535e-4, 1e-5, 1e-12);
    close(value(&plot, "@z1[ggs]", 0), 9.67145e-9, 1e-5, 1e-15);
    close(value(&plot, "@z1[cg]", 0), 1.2604e-8, 1e-5, 1e-15);
    close(value(&plot, "@z1[cd]", 0), 5.70782e-4, 1e-5, 1e-12);
}

/// `hfet1init.c` leaves `DEVnoise`/`DEVdisto` NULL, so both analyses run with
/// the card contributing nothing, and `.sens` is refused (#164).
#[test]
fn a_hfet1_card_is_noiseless_and_linear_in_distortion() {
    // The deck whose C numbers are pinned in the MESA test as well: a 1 kOhm
    // load with the device off, so the spectrum is the resistor's.
    let mut c = circuit(
        "vdd 1 0 dc 3 ac 1\nr1 1 2 1k\nz1 2 3 0 zm l=1u w=20u\nvg 3 0 dc -2.5\n\
         .model zm nhfet level=5 rg=10",
    )
    .unwrap();
    let plot = run(
        &mut c,
        AnalysisKind::Noise,
        &["v(2)", "vdd", "dec", "2", "1k", "10k"],
    );
    close(
        value(&plot, "inoise_spectrum", 0),
        4.071_371_529_487_329e-09,
        1e-9,
        1e-18,
    );
    close(
        value(&plot, "onoise_spectrum", 0),
        4.131_546_184_012_81e-09,
        1e-9,
        1e-18,
    );
    let mut c = circuit(
        "vds 1 0 dc 0.5 ac 1\nvids 1 2 dc 0\nvg 3 0 dc -1 ac 1\nr1 2 0 1k\n\
         z1 2 3 0 zm l=1u w=20u\n.model zm nhfet level=5 rg=10",
    )
    .unwrap();
    let plot = run(&mut c, AnalysisKind::Distortion, &["dec", "2", "1k", "10k"]);
    for name in ["v(2)", "i(vids)"] {
        for point in 0..plot.point_count() {
            close(value(&plot, name, point), 0., 0., 1e-18);
        }
    }
    // `.sens` is not a no-contribution case: C's modern `.sens` enumerates the
    // card's parameter tables through `DEVparam`, so it *does* report `z1:*`
    // (the tables and the walk are `hfet1/hfet.c` under `cktsens.c`; the
    // verified fixture is `sens_hfet1`).
    let netlist = deck(
        "vdd 1 0 dc 3 ac 1\nr1 1 drain 1k\nz1 drain gate 0 zm l=1u w=20u\n\
         vg gate 0 dc -2.5\n.model zm nhfet level=5 rg=10\n.sens v(drain)",
    )
    .unwrap();
    let config = ngspice_rs::analysis::RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut c, &config.context()).unwrap();
    let names: Vec<&str> = plot
        .variables()
        .iter()
        .map(|variable| variable.name.as_str())
        .collect();
    assert!(names.contains(&"v(z1:vt0)"), "{names:?}");
    assert!(names.contains(&"v(z1_temp)"), "{names:?}");
}

/// `HFETAload`'s fixed `cds` drain-source charge is integrated like the gate
/// charges, so its derivative (`HFETAcqds`) has to survive into `CKTstate1`:
/// trapezoidal order 2 reads it back (`NIintegrate`'s `- state1[ccap]*ag1`).
/// Storing zero there instead leaves the companion one term short, which shows
/// up only while `dvds/dt` is large. The reference binary answers
/// -7.699785266e-3 A at the end of the rising edge and -4.934298603e-3 A at the
/// end of the falling edge; the short-companion version lands 1.5% and 2.8%
/// away, and the tolerances below are 30 to 50 times tighter than that.
#[test]
fn the_drain_source_charge_keeps_its_derivative_in_the_state_history() {
    let mut c = circuit(
        "vdd 1 0 dc 3\nvg 3 0 dc 0 pulse(-1.5 0.5 0.5n 0.1n 0.1n 1n 4n)\n\
         rg 3 2 1k\nz1 1 2 0 hfet l=1u w=20u\nr1 1 2 1k\n\
         .model hfet nhfet level=5 rd=31 rs=31 rg=10 m=2.57 vt0=0.3 \
         cds=5e-14 js1s=0 js1d=0 ggr=0\n.tran 0.05n 3n",
    )
    .unwrap();
    let plot = run(&mut c, AnalysisKind::Transient, &["0.05n", "3n"]);
    assert_eq!(plot.point_count(), 81);
    // The rising edge ends at 0.6 ns and the falling edge at 1.7 ns; both are
    // source breakpoints on C's grid and on the port's.
    close(value(&plot, "time", 23), 6.0e-10, 0., 1e-20);
    close(value(&plot, "i(vdd)", 23), -7.699_785_266e-3, 5e-4, 1e-12);
    close(value(&plot, "time", 51), 1.7e-9, 0., 1e-20);
    close(value(&plot, "i(vdd)", 51), -4.934_298_603e-3, 5e-4, 1e-12);
}

/// `.sens` (#164) for HFET1: C's parameter tables under `hfet1/hfet.c`, the
/// p-channel threshold-times-type multiplication of `hfettemp.c`, and the
/// Celsius/kelly asymmetry of `hfetask.c` versus `hfetparam.c` on `temp`.
#[test]
fn sensitivity_follows_hfet1s_table_and_cs_temperature_quirks() {
    let text = "vds 1 0 dc 1.0\nvids 1 2 dc 0\nvgs 4 0 dc 0.5\nrg 4 3 1k\n\
                z1 2 3 0 nch l=1u w=20u\n\
                .model nch nhfet level=5 rd=31 rs=31 vt0=-0.5\n.sens i(vids)";
    let parsed = deck(text).unwrap();
    let config = ngspice_rs::analysis::RunConfig::from_netlist(&parsed).unwrap();
    let request = config.plan_for(&parsed.analyses[0]).unwrap();
    let mut circuit = config.circuit(&parsed).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let names: Vec<&str> = plot
        .variables()
        .iter()
        .map(|variable| variable.name.as_str())
        .filter(|name| name.starts_with("v(z1"))
        .collect();
    // `hfet.c`'s 63 `IOP` model setters (minus the `IOPR` `vto` alias, the
    // integer `gatemod` and the `IF_FLAG` `nhfet`/`phfet`) plus 7 instance
    // ones.
    assert_eq!(names.len(), 70, "{names:?}");
    for absent in ["v(z1:vto)", "v(z1:gatemod)", "v(z1:nhfet)", "v(z1:phfet)"] {
        assert!(!names.contains(&absent), "{absent} in {names:?}");
    }
    // `temp` is enumerated, and `vt2`/`vt1` follow the threshold because the
    // card does not give them.
    for present in ["v(z1_temp)", "v(z1:vt2)", "v(z1:vt1)", "v(z1:js1s)"] {
        assert!(names.contains(&present), "{present} missing from {names:?}");
    }
}

/// A p-channel card re-runs `hfettemp.c`'s `threshold *= type` on every
/// `.sens` step, so the walk alternates its sign. The verified `sens_hfet1`
/// fixture pins the numbers; this checks the port reaches them without error
/// rather than bailing out on the flipped threshold.
#[test]
fn sensitivity_runs_for_a_p_channel_card() {
    let text = "vds 5 0 dc -1.0\nvids 5 6 dc 0\nvgs 8 0 dc -0.5\nrg2 8 7 1k\n\
                z2 6 7 0 pch l=2u w=40u dtemp=10\n\
                .model pch phfet level=5 rd=31 rs=31\n.sens i(vids)";
    let parsed = deck(text).unwrap();
    let config = ngspice_rs::analysis::RunConfig::from_netlist(&parsed).unwrap();
    let request = config.plan_for(&parsed.analyses[0]).unwrap();
    let mut circuit = config.circuit(&parsed).unwrap();
    let plot = request.run(&mut circuit, &config.context()).unwrap();
    let index = plot.variable_index("v(z2:vt0)").expect("vt0 column");
    let value = plot.row(0).unwrap()[index].re;
    // The first step multiplies the stored -0.15 by -1 once, so the column is
    // the finite difference across that product rather than across `vt0`.
    assert!(value.is_finite(), "{value}");
    assert!(
        value.abs() > 1e-6,
        "the p-channel vt0 column collapsed: {value}"
    );
}

/// Live ngspice-47 reference, across the full temperature-adjusted `fgds`
/// transition rather than only the low-frequency tail of the correction.
#[test]
fn frequency_dependent_output_conductance_is_reloaded() {
    let netlist = deck(
        "vds 1 0 dc 2 ac 1\nvids 1 2 dc 0\nvgs 3 0 dc 0.6\n\
         z1 2 3 0 hfem l=1u w=10u\n\
         .model hfem nhfet level=5 gatemod=1 a1=0.02 a2=0.5 mv1=3 cm3=0.17 \
         kappa=2 fgds=1e6 delf=1e5 rd=60 rs=60 vt0=0.3 js1s=1e-12 js1d=1e-12\n\
         .options reltol=1e-9 vntol=1e-12 abstol=1e-15\n.ac dec 2 100k 10meg",
    )
    .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plan = config.plan_for(&netlist.analyses[0]).unwrap();
    let plot = plan.run(&mut c, &config.context()).unwrap();
    let expected = [
        (-1.438_876_612_652_115e-4, -3.450_265_422_416_86e-10),
        (-1.438_876_660_199_359e-4, -1.091_069_726_976_561e-9),
        (-1.438_885_740_754_417e-4, -3.450_265_592_757_499e-9),
        (-4.075_364_330_722_725e-4, -1.111_580_953_519_973e-8),
        (-4.172_539_382_356_83e-4, -3.518_116_831_657_317e-8),
    ];
    assert_eq!(plot.point_count(), expected.len());
    for (row, (re, im)) in expected.into_iter().enumerate() {
        let actual = plot.value("i(vds)", row).unwrap();
        close(actual.re, re, 1e-6, 1e-12);
        close(actual.im, im, 1e-6, 1e-15);
    }
}
