//! Opt-in live C validation of `.sens` (#102) beyond the committed `sens_*`
//! goldens.
//!
//! Each deck runs through `ngspice -b -r` (C's batch mode, binary rawfile,
//! whose vectors keep `sens_sens()`'s creation order) and through `spice-rs
//! simulate`. Plot count, plot names, flags, the variable names **in order**
//! with their units and every value must agree: linear decks within
//! `1e-8 |C| + 1e-12` (`xtask::compare::SENSITIVITY`), nonlinear decks within
//! `1e-3 |C| + 1e-9` (`SENSITIVITY_NONLINEAR`); frequency coordinates
//! retain the linear comparison budget. C's NaN must be NaN. The pinned
//! ngspice 47 reference has no QPSCALE parameter: the diode decks explicitly
//! require the additional Rust coordinate columns in order and verify zero
//! sensitivity independently.
//!
//! `#[ignore]`d because it needs a built C `ngspice`:
//!
//! ```text
//! NGSPICE_BIN=/abs/path/to/ngspice cargo test -p ngspice-rs --test c_sens_reference -- --ignored
//! ```

use ngspice_conformance::fixtures::DeckInputs;
use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use std::fs;
use std::path::Path;

use ngspice_rs::analysis::{RawFile, RawFormat};

use ngspice_conformance::tolerance::{
    SENSITIVITY as LINEAR, SENSITIVITY_NONLINEAR as NONLINEAR, Tolerance,
};

/// Batch-mode order (unlike control `write`'s sorted vectors), all columns,
/// and the shared-model/per-instance replay of every classic MOS level.
#[test]
#[ignore = "requires NGSPICE_BIN"]
fn classic_mos_dc_sensitivity_tables_and_values() {
    for level in [1, 2, 3, 6, 9] {
        let name = format!("sens_mos{level}");
        compare_with_c(&name, &DeckInputs::fixture(&name).unwrap(), NONLINEAR);
    }
}

/// Exercise the third explicitly selected equivalent-input fixture in batch mode.
#[test]
#[ignore = "requires NGSPICE_BIN"]
fn hfet2_dc_sensitivity_matches_c() {
    compare_with_c(
        "sens_hfet2",
        &DeckInputs::fixture("sens_hfet2").unwrap(),
        NONLINEAR,
    );
}

/// Cancellation-limited classical DC sensitivities must agree at the
/// shared engineering budget without depending on C's exact rounding.
#[test]
#[ignore = "requires NGSPICE_BIN"]
fn jfet2_dc_sensitivity_matches_c() {
    compare_with_c(
        "sens_jfet2",
        &DeckInputs::fixture("sens_jfet2").unwrap(),
        NONLINEAR,
    );
}

/// Final-load junction fields for both polarities and both integrators,
/// using ordinary bias initialization. Only the overlap/CJ/series columns
/// are selected, allowing
/// the tighter linear bound to distinguish final-load from DC capacitances.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn mos_ac_sensitivity_after_transient_matches_c() {
    compare_with_c(
        "sens_mos_tran_batch",
        &DeckInputs::fixture("sens_ac_mos_tran").unwrap(),
        LINEAR,
    );
    for level in [1, 2, 3, 9] {
        for (polarity, sign) in [("nmos", 1.), ("pmos", -1.)] {
            for (method, output) in [
                ("trap", "vs"),
                ("gear", "vs"),
                ("trap", "vd"),
                ("gear", "vd"),
            ] {
                let name = format!("sens_mos{level}_tran_{polarity}_{method}_{output}");
                let (vd, vg, vb, amplitude, vto) =
                    (3. * sign, 2. * sign, -0.3 * sign, 0.2 * sign, 0.7 * sign);
                let deck = format!(
                    "{name}\n\
                     vd d 0 dc {vd}\nvg g 0 dc {vg} ac 1\nvs s 0 0\n\
                     vb b 0 dc {vb} sin({vb} {amplitude} 100k)\n\
                     m1 d g s b nm l=10u w=20u ad=10p as=20p nrd=2 nrs=3\n\
                     .model nm {polarity} level={level} vto={vto} kp=50u tox=20n \
                     nsub=1e16 rsh=100 cj=1e-4 cgso=1e-10 cgdo=2e-10\n\
                     .options method={method} reltol=1e-10 vntol=1e-13 abstol=1e-16\n\
                     .tran 0.2u 1u\n\
                     .sens i({output}) m1:cgso m1:cgdo m1:cj m1:rsh m1_nrs ac dec 1 1k 1meg\n.end\n"
                );
                compare_with_c(&name, &DeckInputs::same(&deck), LINEAR);
            }
        }
    }
}

fn compare_with_c(name: &str, inputs: &DeckInputs<'_>, tolerance: Tolerance) {
    compare_with_c_and_qpscale(name, inputs, tolerance, &[]);
}

fn compare_with_c_and_qpscale(
    name: &str,
    inputs: &DeckInputs<'_>,
    tolerance: Tolerance,
    qpscale_instances: &[&str],
) {
    let binary = std::env::var_os("NGSPICE_BIN").expect("set absolute NGSPICE_BIN");
    assert!(Path::new(&binary).is_absolute());
    let scratch = Scratch::new("c-sens-reference").unwrap();
    let directory = scratch.path();
    let deck = directory.join("deck.cir");
    fs::write(&deck, inputs.reference()).unwrap();

    let c = run(
        &binary,
        directory,
        &["-b", "-r", "c.raw", "deck.cir"],
        ProcessLimits::ORACLE,
    )
    .expect("the C ngspice runs");
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&c.stdout),
        String::from_utf8_lossy(&c.stderr)
    );
    assert!(c.status.success(), "{name}: ngspice failed:\n{log}");
    assert!(
        !log.contains("aborted") && !log.contains("Error"),
        "{name}: ngspice reported a problem:\n{log}"
    );
    let rust_deck = directory.join("rust.cir");
    fs::write(&rust_deck, inputs.rust()).unwrap();
    let rust = run(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
        directory,
        &[
            std::ffi::OsStr::new("simulate"),
            std::ffi::OsStr::new("--output"),
            directory.join("rust.raw").as_os_str(),
            rust_deck.as_os_str(),
        ],
        ProcessLimits::ORACLE,
    )
    .expect("spice-rs runs");
    assert!(
        rust.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&rust.stderr)
    );

    let bytes = fs::read(directory.join("c.raw")).unwrap();
    assert_eq!(RawFormat::detect(&bytes).unwrap(), RawFormat::Binary);
    let want = RawFile::parse_bytes(&bytes).expect("the C batch rawfile parses");
    let got = RawFile::load(directory.join("rust.raw")).unwrap();
    compare_sensitivity_plots(name, &got, &want, tolerance, qpscale_instances);
}

fn compare_sensitivity_plots(
    name: &str,
    got: &RawFile,
    want: &RawFile,
    tolerance: Tolerance,
    qpscale_instances: &[&str],
) {
    assert_eq!(got.len(), want.len(), "{name}: plot count");
    for (index, (got, want)) in got.plots.iter().zip(&want.plots).enumerate() {
        let (got, want) = (&got.plot, &want.plot);
        assert_eq!(got.plotname, want.plotname, "{name}: plot {index}");
        assert_eq!(got.flags(), want.flags(), "{name}: plot {index}");
        if want.plotname != "Sensitivity Analysis" {
            continue;
        }
        let names = |plot: &ngspice_rs::analysis::Plot| -> Vec<(String, String)> {
            plot.variables()
                .iter()
                .map(|variable| (variable.name.clone(), variable.unit.clone()))
                .collect()
        };
        let mut expected = names(want);
        for instance in qpscale_instances {
            let coordinate = format!("v({instance}:qpscale)");
            let vp = format!("v({instance}:vp)");
            assert!(want.variable_index(&coordinate).is_none());
            let after = expected.iter().position(|(name, _)| name == &vp).unwrap() + 1;
            expected.insert(after, (coordinate.clone(), "voltage".into()));
            for (point, value) in got.column(&coordinate).unwrap().iter().enumerate() {
                assert!(
                    value.is_finite() && value.magnitude() <= 1e-12,
                    "{name}: '{coordinate}' point {point}: numerical coordinate sensitivity {value}"
                );
            }
        }
        assert_eq!(names(got), expected, "{name}: plot {index} names in order");
        assert_eq!(got.point_count(), want.point_count(), "{name}");
        let rust_columns: Vec<_> = want
            .variables()
            .iter()
            .map(|variable| got.variable_index(&variable.name).unwrap())
            .collect();
        for (point, (a, b)) in got.rows().zip(want.rows()).enumerate() {
            for (column, ((&rust_column, y), variable)) in
                rust_columns.iter().zip(b).zip(want.variables()).enumerate()
            {
                let x = &a[rust_column];
                let [re, im] = ngspice_conformance::ngspice::batch_reference_sample(
                    column,
                    &variable.name,
                    [y.re, y.im],
                );
                let reference = ngspice_rs::primitives::Complex::new(re, im);
                if reference.re.is_nan() || reference.im.is_nan() {
                    assert!(
                        x.re.is_nan(),
                        "{name}: '{}' point {point}: C NaN, Rust {x}",
                        variable.name
                    );
                    continue;
                }
                let budget = if variable.name == "frequency" {
                    LINEAR
                } else {
                    tolerance
                };
                let difference = (*x - reference).magnitude();
                assert!(
                    x.is_finite()
                        && reference.is_finite()
                        && difference <= budget.bound(reference.magnitude()),
                    "{name}: '{}' point {point}: Rust {x} != C {y}",
                    variable.name
                );
            }
        }
    }
}

/// Literal and model-backed resistors, V/I sources and E/F/G/H, with the
/// sticky `m` of G/F sources and a filtered parameter list.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn linear_dc_decks_match_c() {
    compare_with_c(
        "linear",
        &DeckInputs::same(
            "\
sens linear
v1 in 0 dc 5
i1 0 n2 dc 1m
r1 in a 1k
r2 a 0 rm 2k
.model rm r tc1=1e-3 tc2=1e-6
c1 a 0 1n
l1 a b 1u
rb b 0 3k
l2 n2 0 1u
rl2 n2 0 1k
k1 l1 l2 0.5
e1 e 0 a 0 2
re e 0 1k
g1 0 g a 0 1m m=3
rg g 0 1k
f1 0 f v1 2 m=2
rf f 0 1k
h1 h 0 v1 100
rh h 0 1k
.sens v(a)
.end
",
        ),
        LINEAR,
    );
    compare_with_c(
        "filtered",
        &DeckInputs::same(
            "\
sens filtered
v1 in 0 dc 5
r1 in a 1k
r2 a 0 2k
r3 a 0 3k
.sens v(a) r?_m *:tc1 v1 dc
.end
",
        ),
        LINEAR,
    );
}

/// Away from TNOM: TC1/TC2, a geometry resistor whose resistance follows a
/// sheet resistance, a model `r` perturbed from 0, a PULSE source without a
/// DC value, a B source and S/W switches, read through a current output.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn hot_and_behavioural_decks_match_c() {
    compare_with_c(
        "hot",
        &DeckInputs::same(
            "\
sens hot
.options temp=60
v1 in 0 pulse(2 5 1u 1u 1u 10u 20u)
vm in2 0 dc 1
r0 in2 x 500
r1 in a 1k
r2 a 0 rm 2k m=2 scale=1.5 tc1=2e-3
r3 a c rm l=20u w=2u
r4 c 0 rm2 temp=80
.model rm r tc1=1e-3 tc2=1e-6 rsh=100 tnom=20
.model rm2 r r=3k tc1=-1e-3
e1 x 0 c 0 0.5
b1 bb 0 i=v(a)*1m tc1=1e-3 m=2
rbb bb a 1k
s1 a s a 0 swm
rs s 0 1k
.model swm sw vt=1 vh=0.1 ron=10 roff=1meg
w1 a w vm cswm
rw w 0 1k
.model cswm csw it=1m ih=0.1m ron=10 roff=1meg
.sens i(vm)
.end
",
        ),
        NONLINEAR,
    );
}

/// Diodes: an unset IKF (C's NaN), ISR/JTUN turned on by their own
/// perturbation, sidewall current, a reverse-biased diode in breakdown and
/// `.op` composition.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn diode_decks_match_c() {
    compare_with_c_and_qpscale(
        "diode",
        &DeckInputs::same(
            "\
sens diode
.options reltol=1e-9
v1 in 0 dc 5
r1 in a 1k
d1 a 0 dmod
.model dmod d is=1e-14 rs=10 n=1.5
.op
.sens v(a)
.end
",
        ),
        NONLINEAR,
        &["d1"],
    );
    compare_with_c_and_qpscale(
        "diodes",
        &DeckInputs::same(
            "\
sens diodes
.options reltol=1e-9 temp=50
v1 in 0 dc 5
r1 in a 1k
d1 a 0 dmod area=2
d2 a b dmod2 m=2
rb b 0 500
d3 0 c dmod
i3 0 c dc -1m
rc c 0 10k
.model dmod d is=1e-14 rs=10 n=1.5 ikf=0.1 bv=10 isr=1e-12 jtun=1e-15 tnom=40 trs=1e-3 xti=2
.model dmod2 d is=1e-15 jsw=1e-16 pj=2 ns=1.2 eg=1.2 tlev=1 ikr=1m ikp=1m
.sens v(c)
.end
",
        ),
        NONLINEAR,
        &["d1", "d2", "d3"],
    );
}

/// `DIOsetup`'s conductance and instance knees survive `DIOparam`/`DIOtemp`
/// perturbations, including a zero perimeter and model defaults overridden
/// by instance geometry. Do not reconstruct them by inverting or rescaling.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn diode_setup_quantities_survive_perturbations() {
    for (name, analysis) in [
        ("diode-setup-dc", "dc"),
        ("diode-setup-ac", "ac dec 1 1k 10k"),
    ] {
        for (group, filters) in [
            ("knees", "d1:rs d1:ikf d1:ikr d1:ikp"),
            (
                "geometry",
                "d1_area d1_pj d1_m d1:eg d1:nbv d1_temp d1_dtemp",
            ),
        ] {
            let deck = format!(
                "{name}\n.options reltol=1e-9 temp=79\n\
             v1 in 0 dc 2 ac 1\nr1 in a 500\nr2 a b 1k\n\
             d1 a 0 dm area=3.7 pj=0 m=2.1 dtemp=0.13\nd2 b 0 dm\n\
             .model dm d(is=1e-14 jsw=3e-14 ns=1.25 n=1.3 rs=7.3 trs=0.003 \
             ikf=1.37m ikr=2.19m ikp=123u area=2.3 pj=1.2 tlev=2 tlevc=1 tnom=31)\n\
             .sens v(a) {filters} {analysis}\n.end\n"
            );
            compare_with_c(
                &format!("{name}-{group}"),
                &DeckInputs::same(&deck),
                NONLINEAR,
            );
        }
    }
}

/// AC: literal and model-backed R/C/L, AC phasors, controlled sources, and
/// C's `lin` stepping (which multiplies by the step).
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn ac_decks_match_c() {
    compare_with_c(
        "ac",
        &DeckInputs::same(
            "\
sens ac
.options temp=40
v1 in 0 dc 1 ac 1 30
i1 0 n2 ac 0.5
r1 in a 1k
c1 a 0 1n
r2 a b rm 2k tc1=1e-3
.model rm r tc1=1e-3
l1 b 0 10u
c2 b 0 cm 2n m=2 scale=1.2
.model cm c tc1=1e-3 tnom=30
l2 n2 0 lm 1m
.model lm l tc1=2e-3
rl2 n2 0 1k
e1 e 0 a 0 2
re e 0 1k
g1 0 g a 0 1m m=3
rg g b 1k
f1 0 f v1 2
rf f b 1k
.sens v(a,b) ac oct 2 1k 16k
.end
",
        ),
        LINEAR,
    );
    compare_with_c(
        "ac-lin",
        &DeckInputs::same(
            "\
sens ac lin
v1 in 0 dc 1 ac 1
r1 in out 1k
c1 out 0 1n
.sens i(v1) ac lin 3 10 100
.end
",
        ),
        LINEAR,
    );
}

/// Restoring TNOM at each frequency changes BSIM4's subsequent reset load.
/// Compare the finite columns and the subsequent C NaNs rather than
/// restarting device records independently at each frequency.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn bsim4_ac_temperature_drift_matches_c() {
    compare_with_c(
        "bsim4-ac-drift",
        &DeckInputs::same(
            "\
bsim4 filtered drift
vdd dd 0 1
rl dd d 1k
vg g 0 dc 0.7 ac 1
vs s 0 0
vb b 0 -0.1
m1 d g s b nch l=0.1u w=1u
.model nch nmos level=54 version=4.8.3 tnom=27 cgdo=1e-10 cgso=1e-10
.sens v(d) m1:tnom m1:cgdo m1:cgso m1_w ac dec 3 1e3 1e9
.end
",
        ),
        Tolerance {
            relative: 1e-4,
            ..NONLINEAR
        },
    );
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; diode breakdown sensitivity"]
fn diode_breakdown_replay_uses_circuit_reltol() {
    for reltol in ["1e-3", "1e-9"] {
        for analysis in ["dc", "ac lin 2 1k 2k"] {
            let text = format!(
                "breakdown sensitivity\n.options reltol={reltol} vntol=1e-15 abstol=1e-18\n\
                 v1 a 0 dc -5.1 ac 1\nd1 a 0 dm\n\
                 .model dm d(is=1e-11 bv=5 ibv=2e-9 nbv=1.3 cjo=20p)\n\
                 .sens i(v1) d1:ibv d1:bv d1:nbv {analysis}\n.end\n"
            );
            compare_with_c(
                &format!("breakdown-{reltol}-{analysis}"),
                &DeckInputs::same(&text),
                NONLINEAR,
            );
        }
    }
}

/// The LEVEL=3 diode retains the setup-derived geometry while C perturbs
/// individual model/instance fields during its sensitivity replay.
#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn level3_diode_geometry_sensitivity_matches_c() {
    for analysis in ["dc", "ac dec 1 1k 10k"] {
        let deck = format!(
            "level3 sensitivity\n.options reltol=1e-9 scale=.1\n\
             v1 in 0 dc 2 ac 1\nr1 in a 500\n\
             d1 a 0 dm w=2 l=3 m=2 wm=2 lm=3\n\
             .model dm d(level=3 is=1e-14 n=1.3 rs=7.3 cjo=1p xom=10000 xw=.5 xm=.2)\n\
             .sens v(a) d1_area d1_pj d1_m d1_w d1_l d1_wm d1_lm d1:xw d1:xm d1:xom {analysis}\n.end\n"
        );
        compare_with_c("level3-geometry", &DeckInputs::same(&deck), NONLINEAR);
    }
}
