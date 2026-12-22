//! Opt-in BSIM4 end-to-end comparison with C: a matrix of model selectors
//! and analyses, run through `NGSPICE_BIN` and the port, compared vector by
//! vector by name. `NGSPICE_BIN` is usually the reference build, which fuses
//! multiply-adds, so this checks agreement to 1e-6 relative; bit-exactness is
//! judged against the FMA-free oracle with `fidelity-tools` (see
//! `docs/port/BSIM.md`) and pinned offline in `bsim4_device.rs`.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use std::fs;
use std::path::{Path, PathBuf};

use ngspice_rs::analysis::{Plot, RawFile, RunConfig};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;

const NMOS: &str = r".model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
+ toxe=1.25e-9 toxp=1e-9 toxm=1.25e-9 epsrox=3.9 xl=-20e-9 lint=3.75e-9 wint=5e-9
+ vth0=0.46893 k1=0.4 dvt0=1 dvt1=2 dsub=0.1 minv=0.05 dvtp0=1e-9 dvtp1=0.1 xj=1.4e-8
+ ngate=2e23 ndep=3.24e18 nsd=2e20 voff=-0.13 nfactor=1.6 eta0=0.0125 vfb=-0.55 u0=0.049
+ ua=6e-10 ub=1.2e-18 vsat=130000 keta=0.04 pclm=0.02 pdiblc1=0.001 pdiblc2=0.001
+ pdiblcb=-0.005 drout=0.5 pvag=1e-20 delta=0.01 pscbe1=8.14e8 pscbe2=1e-7 fprout=0.2
+ pdits=0.08 pditsd=0.23 pditsl=2.3e6 rsh=5 rdsw=155 rsw=80 rdw=80 alpha0=0.074 alpha1=0.005
+ beta0=30 agidl=0.0002 bgidl=2.1e9 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028
+ cigbacc=0.002 aigbinv=0.014 bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.012
+ bigc=0.0028 cigc=0.002 aigsd=0.012 bigsd=0.0028 cigsd=0.002 nigc=1 poxedge=1 pigcd=1
+ xrcrg1=12 xrcrg2=5 cgso=1.1e-10 cgdo=1.1e-10 cgbo=2.56e-11 cgdl=2.653e-10 cgsl=2.653e-10
+ ckappas=0.03 ckappad=0.03 kt1=-0.11 kt2=0.022 ute=-1.5 ua1=4.31e-9 ub1=7.61e-18
+ uc1=-5.6e-11 at=33000 jss=1e-4 jsws=1e-11 jswgs=1e-10 cjs=5e-4 cjsws=5e-10 cjswgs=3e-10
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15";
const PMOS: &str = r".model pch pmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=0 rbodymod=0 rdsmod=1
+ toxe=1.25e-9 toxp=1e-9 toxm=1.25e-9 epsrox=3.9 xl=-20e-9 lint=3.75e-9 wint=5e-9
+ vth0=-0.49158 k1=0.4 dvt0=1 dvt1=2 dsub=0.1 minv=0.05 dvtp0=1e-9 dvtp1=0.1 xj=1.4e-8
+ ngate=2e23 ndep=3.24e18 nsd=2e20 voff=-0.13 nfactor=1.6 eta0=0.0125 vfb=0.55 u0=0.021
+ ua=6e-10 ub=1.2e-18 vsat=130000 keta=0.04 pclm=0.02 pdiblc1=0.001 pdiblc2=0.001
+ pdiblcb=-0.005 drout=0.5 pvag=1e-20 delta=0.01 pscbe1=8.14e8 pscbe2=1e-7 fprout=0.2
+ pdits=0.08 pditsd=0.23 pditsl=2.3e6 rsh=5 rdsw=155 rsw=80 rdw=80 alpha0=0.074 alpha1=0.005
+ beta0=30 agidl=0.0002 bgidl=2.1e9 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028
+ cigbacc=0.002 aigbinv=0.014 bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.012
+ bigc=0.0028 cigc=0.002 aigsd=0.012 bigsd=0.0028 cigsd=0.002 nigc=1 poxedge=1 pigcd=1
+ xrcrg1=12 xrcrg2=5 cgso=1.1e-10 cgdo=1.1e-10 cgbo=2.56e-11 cgdl=2.653e-10 cgsl=2.653e-10
+ ckappas=0.03 ckappad=0.03 kt1=-0.11 kt2=0.022 ute=-1.5 ua1=4.31e-9 ub1=7.61e-18
+ uc1=-5.6e-11 at=33000 jss=1e-4 jsws=1e-11 jswgs=1e-10 cjs=5e-4 cjsws=5e-10 cjswgs=3e-10
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15";

/// Model selectors appended to both cards, one deck family each.
const VARIANTS: &[(&str, &str)] = &[
    ("base", ""),
    ("rdsmod1", "rdsmod=1"),
    ("rgate2", "rgatemod=2"),
    ("rgate3", "rgatemod=3"),
    ("rbody0", "rbodymod=0"),
    (
        "rbody2",
        "rbodymod=2 rbps0=50 rbpd0=50 rbsbx0=100 rbsby0=100 rbdbx0=100 rbdby0=100",
    ),
    ("capmod0", "capmod=0"),
    ("capmod1", "capmod=1"),
    ("mob2", "mobmod=2"),
    ("mob4", "mobmod=4"),
    ("mob6", "mobmod=6"),
    ("temp1", "tempmod=1"),
    ("temp3", "tempmod=3"),
    ("mtrl1", "mtrlmod=1 eot=1.2e-9"),
    ("gidl1", "gidlmod=1"),
    ("dio2", "diomod=2"),
    ("nqs", "trnqsmod=1 acnqsmod=1"),
    ("noise", "tnoimod=2 fnoimod=0 kf=1e-26"),
];

const ANALYSES: &[(&str, &str)] = &[
    ("op", ".op"),
    // A constitutive-law comparison must use a converged DC solution.
    // The pinned C default RDSMOD=1 sweep can stop 3.09 uV away from its
    // own tight independent OP at VG=.9 V. Use the same tighter Newton
    // criteria in both solvers; leave the vector comparison budget intact.
    (
        "dc",
        ".options reltol=1e-10 abstol=1e-15 vntol=1e-12\n.dc vg 0 1.1 0.1",
    ),
    ("ac", ".ac dec 3 1e3 1e11"),
    ("noise", ".noise v(d) vg dec 3 1e3 1e10"),
    ("pz", ".pz g 0 d 0 vol pz"),
];

fn amplifier(extra: &str, analysis: &str) -> String {
    format!(
        "BSIM4 amplifier\nvdd dd 0 1.0\nrl dd d 1k\nvg g 0 dc 0.7 ac 1\nvb b 0 dc -0.1\n         m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u nf=2\n         cl d 0 2f\n{NMOS}\n+ {extra}\n{analysis}\n.end\n"
    )
}

fn inverter(extra: &str) -> String {
    format!(
        "BSIM4 inverter\nvdd dd 0 1.0\nvin in 0 pulse(0 1 0.1n 20p 20p 0.4n 1n)\n         mp out in dd dd pch l=45n w=1u ad=1e-13 as=1e-13 pd=2.2u ps=2.2u\n         mn out in 0 0 nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u\n         cl out 0 2f\n{NMOS}\n+ {extra}\n{PMOS}\n+ {extra}\n.tran 10p 1.2n\n.end\n"
    )
}

fn c_plots(binary: &Path, deck: &str, label: &str) -> Vec<Plot> {
    let dir = Scratch::new("c-bsim4-device-reference").unwrap();
    // The reference build defaults to KLU; the port is SPARSE.
    fs::write(
        dir.path().join("c.cir"),
        deck.replace("\n.end\n", "\n.options sparse\n.end\n"),
    )
    .unwrap();
    let output = run(
        binary,
        dir.path(),
        &["-b", "-r", "c.raw", "c.cir"],
        ProcessLimits::ORACLE,
    )
    .unwrap();
    let raw = RawFile::load(dir.path().join("c.raw")).unwrap_or_else(|e| {
        panic!(
            "{label}: C wrote no rawfile ({e}): {}",
            String::from_utf8_lossy(&output.stdout)
        )
    });
    raw.plots.into_iter().map(|p| p.plot).collect()
}

fn rust_plots(deck: &str) -> Vec<Plot> {
    let parsed = Parser::new()
        .parse_deck_with_output(&parse_deck_text(Path::new("bsim4.cir"), deck))
        .unwrap();
    let netlist = &parsed.netlist;
    let config = RunConfig::from_netlist(netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(netlist).unwrap();
    let observations = ngspice_rs::analysis::observations::requests(
        request.kind(),
        &parsed.output,
        &parsed.measurements,
        &parsed.fourier,
    );
    circuit.set_observations(&observations).unwrap();
    request.run_plots(&mut circuit, &config.context()).unwrap()
}

/// Every C vector against the port's of the same name; a transient is
/// compared on C's time grid by interpolation.
fn compare(c: &Plot, rust: &Plot, label: &str) {
    let transient = c.variable_index("time").is_some();
    let grid: Vec<f64> = rust
        .column("time")
        .map_or_else(Vec::new, |t| t.iter().map(|v| v.re).collect());
    for (column, variable) in c.variables().iter().enumerate() {
        let name = variable.name.as_str();
        let expected = c.column_at(column).unwrap().into_iter().map(|sample| {
            let [re, im] = ngspice_conformance::ngspice::batch_reference_sample(
                column,
                name,
                [sample.re, sample.im],
            );
            ngspice_rs::primitives::Complex::new(re, im)
        });
        // C rawfiles wrap native current/voltage asks in a unit-bearing
        // vector name. The port retains the actual @device[field] identity.
        let port_name = name
            .strip_prefix("i(")
            .or_else(|| name.strip_prefix("v("))
            .and_then(|inner| inner.strip_suffix(')'))
            .filter(|inner| inner.starts_with('@'))
            .unwrap_or(name);
        let actual = rust
            .column(port_name)
            .unwrap_or_else(|| panic!("{label}: port has no {port_name}"));
        let scale = expected
            .clone()
            .map(|v| v.re.abs().max(v.im.abs()))
            .fold(0.0, f64::max);
        // Picoamp branch currents are gmin-level cancellations, which the
        // FMA build moves by ~1e-18 A.
        let floor = oracle_math::product_add(
            1e-6,
            scale,
            if name.starts_with("i(") { 1e-15 } else { 1e-30 },
        );
        if transient {
            let times = c.column("time").unwrap();
            for (time, value) in times.iter().zip(expected) {
                let k = grid
                    .partition_point(|&t| t < time.re)
                    .clamp(1, grid.len() - 1);
                let (t0, t1) = (grid[k - 1], grid[k]);
                let at = actual[k - 1].re
                    + (actual[k].re - actual[k - 1].re) * (time.re - t0) / (t1 - t0);
                assert!(
                    (at - value.re).abs()
                        <= oracle_math::product_add(1e-3, value.re.abs(), 1e-6 * scale) + 1e-30,
                    "{label} {name} at {:e}: port {at:e}, C {:e}",
                    time.re,
                    value.re
                );
            }
            continue;
        }
        assert_eq!(actual.len(), expected.len(), "{label} {name}: point count");
        for (k, (a, e)) in actual.iter().zip(expected).enumerate() {
            for (x, y, part) in [(a.re, e.re, "re"), (a.im, e.im, "im")] {
                assert!(
                    (x - y).abs() <= oracle_math::product_add(1e-6, y.abs(), floor),
                    "{label} {name}[{k}].{part}: port {x:e}, C {y:e}"
                );
            }
        }
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; BSIM4 mode x analysis matrix"]
fn bsim4_mode_and_analysis_matrix_matches_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for (variant, extra) in VARIANTS {
        for (analysis, card) in ANALYSES {
            let label = format!("{variant}-{analysis}");
            let deck = amplifier(extra, card);
            let c = c_plots(&binary, &deck, &label);
            let rust = rust_plots(&deck);
            assert_eq!(c.len(), rust.len(), "{label}: plot count");
            for (c, rust) in c.iter().zip(&rust) {
                compare(c, rust, &label);
            }
        }
        let label = format!("{variant}-tran");
        let deck = inverter(extra);
        let c = c_plots(&binary, &deck, &label);
        compare(&c[0], &rust_plots(&deck)[0], &label);
    }
}

/// The reference sweep must agree with independent operating points, not
/// merely with another continuation trajectory. Test both sweep directions
/// at the original failing bias, using a convergence budget tighter than
/// the vector comparison and no change to the device equations.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; independent RDSMOD=1 DC convergence"]
fn rdsmod_dc_continuation_matches_independent_operating_point() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    let criteria = ".options reltol=1e-10 abstol=1e-15 vntol=1e-12";
    let at_bias = amplifier("rdsmod=1", &format!("{criteria}\n.op"))
        .replace("vg g 0 dc 0.7 ac 1", "vg g 0 dc 0.9 ac 1");
    let reference = c_plots(&binary, &at_bias, "rdsmod1-independent-op");
    let rust_op = rust_plots(&at_bias);
    compare(&reference[0], &rust_op[0], "rdsmod1-independent-op");
    for (label, card, row) in [
        ("rdsmod1-ascending", ".dc vg 0 1.1 0.1", 9),
        ("rdsmod1-descending", ".dc vg 1.1 0 -0.1", 2),
    ] {
        let deck = amplifier("rdsmod=1", &format!("{criteria}\n{card}"));
        let oracle = c_plots(&binary, &deck, label);
        let port = rust_plots(&deck);
        compare(&oracle[0], &port[0], label);
        for (circuit, plot) in [("C", &oracle[0]), ("Rust", &port[0])] {
            let at = plot.value("v(d)", row).unwrap().re;
            let expected = reference[0].value("v(d)", 0).unwrap().re;
            assert!(
                (at - expected).abs() <= 1e-9,
                "{label} {circuit}: {at:.17e} vs independent C OP {expected:.17e}"
            );
        }
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; nested BSIM4 preparation sweeps"]
fn nested_temperature_and_width_sweeps_match_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    // Both inner axes return to their starting value when the outer one
    // advances. Cached snapshots must restore preparation-owned fields,
    // while load-only fields continue from the preceding operating point.
    for (label, card, points) in [
        (
            "temp-inner",
            ".dc temp 27 47 20 @m1[w] 0.3u 0.6u 0.3u",
            [(27., 0.3e-6), (47., 0.3e-6), (27., 0.6e-6), (47., 0.6e-6)],
        ),
        (
            "width-inner",
            ".dc @m1[w] 0.3u 0.6u 0.3u temp 27 47 20",
            [(27., 0.3e-6), (27., 0.6e-6), (47., 0.3e-6), (47., 0.6e-6)],
        ),
    ] {
        let rust = rust_plots(&amplifier("", card));
        assert_eq!(rust.len(), 1, "{label}: plot count");
        let rust = &rust[0];
        assert_eq!(
            rust.point_count(),
            points.len(),
            "{label}: grid point count"
        );
        // C's DC transfer dispatcher supports source, resistor and
        // temperature sweeps, not arbitrary MOS instance parameters.
        // Independently prepare a C circuit at every point instead.
        for (index, (temperature, width)) in points.into_iter().enumerate() {
            let axis = if label == "temp-inner" {
                temperature
            } else {
                width
            };
            let row = rust.row(index).unwrap();
            assert!(
                (row[0].re - axis).abs() <= axis.abs() * 1e-12,
                "{label}: axis {index}"
            );
            let point_label = format!("{label}-{index}-T{temperature}-W{width:e}");
            let deck = amplifier("", ".op")
                .replace("w=0.5u", &format!("w={width:e}"))
                .replace("\n.op\n", &format!("\n.temp {temperature}\n.op\n"));
            let c = c_plots(&binary, &deck, &point_label);
            assert_eq!(c.len(), 1, "{point_label}: C plot count");
            assert_eq!(c[0].point_count(), 1, "{point_label}: C point count");
            let mut point = Plot::new(
                &rust.name,
                &rust.plotname,
                rust.flags(),
                rust.variables().to_vec(),
            );
            point.push_point(row).unwrap();
            compare(&c[0], &point, &point_label);
        }
    }
}

/// Both source/drain orientations through a real operating point and the
/// independent C complex-frequency response, across all model selectors.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; BSIM4 forward/reverse AC response"]
fn bsim4_forward_reverse_ac_matches_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for (variant, extra) in VARIANTS {
        for reverse in [false, true] {
            let label = format!("{variant}-ac-reverse-{reverse}");
            let deck = amplifier(extra, ".ac dec 3 1e3 1e11");
            let deck = if reverse {
                deck.replace("m1 d g 0 b", "m1 0 g d b")
            } else {
                deck
            };
            let c = c_plots(&binary, &deck, &label);
            let rust = rust_plots(&deck);
            assert_eq!(c.len(), rust.len(), "{label}: plot count");
            for (c, rust) in c.iter().zip(&rust) {
                compare(c, rust, &label);
            }
        }
    }
}

/// Nonzero source/drain trap-assisted tunnelling with asymmetric geometry.
/// Every subset of the three prepared terms is independently compared to C.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; mixed-density BSIM4 junction sweeps"]
fn mixed_trap_assisted_tunneling_matches_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for mask in 0..8 {
            let density = |index, active| if mask & (1 << index) != 0 { active } else { 0. };
            for temperature in [27., 85.] {
                let area_source = density(0, 0.2);
                let side_source = density(1, 2e-7);
                let gate_source = density(2, 3e-7);
                let area_drain = density(0, 0.4);
                let side_drain = density(1, 5e-7);
                let gate_drain = density(2, 7e-7);
                let deck = format!(
                    "BSIM4 mixed junction tunneling
vd d 0 {}
vg g 0 {}
vs s 0 0
vb b 0 0
                     m1 d g s b nch l=1u w=10u nf=2 ad=10p as=12p pd=12u ps=14u
                     .model nch {family} level=54 version=4.8.3 capmod=2 diomod=2
                     + jtss={area_source:e} jtssws={side_source:e} jtsswgs={gate_source:e}
                     + jtsd={area_drain:e} jtsswd={side_drain:e} jtsswgd={gate_drain:e}
                     + njts=7 njtssw=12 njtsswg=15 njtsd=8 njtsswd=13 njtsswgd=16
                     + vtss=4 vtssws=5 vtsswgs=6 vtsd=5 vtsswd=6 vtsswgd=7
                     .temp {temperature}
.dc vb {} {} {}
.end
",
                    polarity * 0.25,
                    polarity * 0.1,
                    polarity * -3.,
                    polarity * 0.1,
                    polarity * 0.1,
                );
                let label = format!("{family}-mask-{mask}-T{temperature}");
                let c = c_plots(&binary, &deck, &label);
                let rust = rust_plots(&deck);
                assert_eq!(c.len(), 1, "{label}: C plot count");
                assert_eq!(rust.len(), 1, "{label}: Rust plot count");
                compare(&c[0], &rust[0], &label);
            }
        }
    }
}

fn edge_deck(
    family: &str,
    polarity: f64,
    mode: i32,
    material: i32,
    reverse: bool,
    analysis: &str,
) -> String {
    let (drain, source) = if reverse { (0., 0.9) } else { (0.9, 0.) };
    format!(
        "Asymmetric BSIM4 edge leakage
vd d 0 {}
vg g 0 {} ac 1
vs s 0 {}
vb b 0 {}
m1 d g s b nch l=1u w=2u nf=2 m=3 ad=2p as=3p pd=7u ps=9u
.model nch {family} level=54 version=4.8.3 capmod=2
+ gidlmod={mode} mtrlmod={material} eot=1.2n toxe=1.2n toxp=1.2n toxm=1.2n
+ igcmod=0 igbmod=0 alpha0=0 beta0=0 ngate=0
+ agidl=2e-6 bgidl=1.7e8 cgidl=.002 egidl=.2 rgidl=.7 fgidl=.1 kgidl=.07
+ agisl=7e-7 bgisl=3.2e8 cgisl=.004 egisl=.35 rgisl=1.2 fgisl=-.05 kgisl=-.04
+ gidlclamp=-.02
.options reltol=1e-8 abstol=1e-15
{analysis}
.end
",
        polarity * drain,
        polarity * -0.8,
        polarity * source,
        polarity * -0.3,
    )
}

fn edge_kcl(plot: &Plot, label: &str) {
    for index in 0..plot.point_count() {
        let currents =
            ["i(vd)", "i(vg)", "i(vs)", "i(vb)"].map(|name| plot.value(name, index).unwrap());
        for components in [currents.map(|c| c.re), currents.map(|c| c.im)] {
            let scale: f64 = components.iter().map(|x| x.abs()).sum();
            let residual: f64 = components.iter().sum();
            assert!(
                residual.abs() <= oracle_math::product_add(1e-10, scale, 1e-15),
                "{label}: KCL {index}: {components:?}"
            );
        }
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; asymmetric BSIM4 edge leakage DC and AC"]
fn asymmetric_gidl_gisl_both_polarities_and_modes_match_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for mode in [0, 1] {
            for material in [0, 1] {
                let mut exercised = [false; 2];
                for reverse in [false, true] {
                    let gate_sweep = format!(
                        ".save all @m1[igidl] @m1[igisl]\n.dc vg {} {} {}",
                        polarity * -2.,
                        polarity * 1.2,
                        polarity * 0.1
                    );
                    // Body sweep traverses both reverse junctions and the
                    // mode-one enhancement clamp independently.
                    let body_sweep = format!(
                        ".save all @m1[igidl] @m1[igisl]\n.dc vb {} {} {}",
                        -polarity,
                        polarity * 0.1,
                        polarity * 0.05
                    );
                    for (name, analysis) in [
                        ("gate", gate_sweep.as_str()),
                        ("body", body_sweep.as_str()),
                        ("ac", ".ac lin 3 1Meg 1G"),
                    ] {
                        let label = format!(
                            "{family}-mode{mode}-material{material}-reverse{reverse}-{name}"
                        );
                        let deck = edge_deck(family, polarity, mode, material, reverse, analysis);
                        let c = c_plots(&binary, &deck, &label);
                        let rust = rust_plots(&deck);
                        assert_eq!(c.len(), 1, "{label}: C plot count");
                        assert_eq!(rust.len(), 1, "{label}: Rust plot count");
                        compare(&c[0], &rust[0], &label);
                        edge_kcl(&rust[0], &label);
                        if name != "ac" {
                            for (active, side) in
                                exercised.iter_mut().zip(["@m1[igidl]", "@m1[igisl]"])
                            {
                                // A particular material and bias can legitimately
                                // turn one edge off. Require both edges to be
                                // active across the full selector sweep set.
                                *active |= rust[0]
                                    .column(side)
                                    .unwrap()
                                    .into_iter()
                                    .any(|value| value.re.abs() > 1e-10);
                            }
                        }
                    }
                }
                assert_eq!(
                    exercised, [true; 2],
                    "{family}-mode{mode}-material{material}"
                );
            }
        }
    }
}

/// The NQS partition affects transient charge-deficit current and the PZ
/// pencil differently. Exercise both physical orientations without replacing
/// either caller by the AC frequency-domain reduction.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; NQS partition PZ and transient"]
fn bsim4_nqs_partition_regions_match_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for xpart in [0., 0.5, 1.] {
        let selectors = format!("trnqsmod=1 acnqsmod=1 xpart={xpart}");
        for reverse in [false, true] {
            for (analysis, card) in [("pz", ".pz g 0 d 0 vol pz"), ("tran", ".tran 1p 50p 0 1p")] {
                let label = format!("nqs-xpart-{xpart}-reverse-{reverse}-{analysis}");
                let mut deck = amplifier(&selectors, card);
                if reverse {
                    deck = deck.replace("m1 d g 0 b", "m1 0 g d b");
                }
                if analysis == "tran" {
                    deck = deck.replace(
                        "vg g 0 dc 0.7 ac 1",
                        "vg g 0 PWL(0 0.65 20p 0.65 30p 0.75 50p 0.75)",
                    );
                }
                let c = c_plots(&binary, &deck, &label);
                let rust = rust_plots(&deck);
                assert_eq!(c.len(), rust.len(), "{label}: plot count");
                for (c, rust) in c.iter().zip(&rust) {
                    compare(c, rust, &label);
                }
            }
        }
    }
}

/// Compare instantaneous physical samples to a substantially finer
/// numerical companion trajectory. Refine the C step once more and
/// independently require the two C estimates to agree at every port time.
/// In particular, do not use C's first backward-difference gate current
/// as an estimate of the exact one-sided derivative at that step's end.
fn compare_refined_transient(coarse: &Plot, fine: &Plot, rust: &Plot, label: &str) {
    let times = |plot: &Plot| {
        plot.column("time")
            .unwrap()
            .iter()
            .map(|t| t.re)
            .collect::<Vec<_>>()
    };
    let coarse_grid = times(coarse);
    let fine_grid = times(fine);
    let rust_grid = times(rust);
    assert!(coarse_grid.len() > rust_grid.len());
    assert!(fine_grid.len() > coarse_grid.len());
    assert_ne!(rust_grid, [] as [f64; 0]);
    assert_eq!(rust_grid[0].to_bits(), fine_grid[0].to_bits());
    assert!((rust_grid[rust_grid.len() - 1] - fine_grid[fine_grid.len() - 1]).abs() <= 1e-24);
    for variable in fine.variables() {
        let name = variable.name.as_str();
        let fine_values: Vec<_> = fine.column(name).unwrap().iter().map(|v| v.re).collect();
        let coarse_values: Vec<_> = coarse.column(name).unwrap().iter().map(|v| v.re).collect();
        let actual = rust
            .column(name)
            .unwrap_or_else(|| panic!("{label}: port has no {name}"));
        let scale = fine_values.iter().map(|v| v.abs()).fold(0., f64::max);
        let sample = |grid: &[f64], values: &[f64], time: f64| {
            let k = grid.partition_point(|&t| t < time).clamp(1, grid.len() - 1);
            let weight = (time - grid[k - 1]) / (grid[k] - grid[k - 1]);
            weight.mul_add(values[k] - values[k - 1], values[k - 1])
        };
        for (&time, value) in rust_grid.iter().zip(actual) {
            let expected = sample(&fine_grid, &fine_values, time);
            let bound = 1e-3_f64.mul_add(expected.abs(), 1e-6_f64.mul_add(scale, 1e-30));
            let coarse_sample = sample(&coarse_grid, &coarse_values, time);
            assert!(
                (coarse_sample - expected).abs() <= bound,
                "{label} {name} at {time:e}: C reference refinement {coarse_sample:e} vs {expected:e}"
            );
            assert!(
                (value.re - expected).abs() <= bound,
                "{label} {name} at {time:e}: port {:e}, C {expected:e}",
                value.re
            );
        }
    }
}

/// Compare the augmented physical transient against the ordinary C NQS
/// companion. The two derivative sources force the physical derivative
/// array without changing the transistor's electrical circuit.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; augmented BSIM4 NQS transient"]
fn bsim4_augmented_physical_transient_matches_c() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for drain in [0.4, -0.4] {
            for (cap, xpart, acnqs) in [(0, 0., 0), (1, 0.5, 1), (2, 1., 0)] {
                let label = format!("{family} d={drain} cap={cap} xpart={xpart}");
                let deck = format!(
                    "Augmented BSIM4 transient\nvd d 0 {}\nvg g 0 SIN({} {} 5G 0 0 90)\nvs s 0 {}\nvb b 0 {}\nm1 d g s b mm l=0.1u w=2u m=2\n.model mm {family} level=54 capmod={cap} trnqsmod=1 acnqsmod={acnqs} xpart={xpart} vth0={} toxe=2n cgdo=1n cgso=2n cgbo=1n\n.options reltol=1e-8 abstol=1e-15 vntol=1e-9\n.save v(d) v(g) v(s) v(b) i(vd) i(vg) i(vs) i(vb) v(m1#charge)\n.tran 0.1p 50p 0 0.1p\n.end\n",
                    polarity * (drain + 0.1),
                    polarity * 1.1,
                    polarity * 0.1,
                    polarity * 0.1,
                    polarity * -0.6,
                    polarity * 0.5,
                );
                // The normalized deficit represents charge on the order of
                // 1e-18 C, well below the default 1e-14 C charge floor.
                // Ask the adaptive physical solver to resolve that state,
                // rather than forcing every timepoint onto the oracle grid.
                let physical = deck
                    .replace("vntol=1e-9", "vntol=1e-9 chgtol=1e-22")
                    .replace(
                        ".tran ",
                        "b1 first 0 v=1p*ddt(v(s))\nb2 out 0 v=1p*ddt(v(first))\nr1 out 0 1k\n.tran ",
                    );
                let coarse = c_plots(
                    &binary,
                    &deck.replace("50p 0 0.1p", "50p 0 0.0005p"),
                    &label,
                );
                let fine = c_plots(
                    &binary,
                    &deck.replace("50p 0 0.1p", "50p 0 0.00025p"),
                    &label,
                );
                let rust = rust_plots(&physical);
                assert_eq!(coarse.len(), 1, "{label}: C plot count");
                assert_eq!(fine.len(), 1, "{label}: refined C plot count");
                assert_eq!(rust.len(), 1, "{label}: Rust plot count");
                compare_refined_transient(&coarse[0], &fine[0], &rust[0], &label);
            }
        }
    }
}
