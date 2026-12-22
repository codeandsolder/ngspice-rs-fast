//! Opt-in #100 cross-check of `.noise` against real C batch mode.
//!
//! `ngspice -b -r <file> <deck>` writes the noise plots exactly as `noisean.c`
//! creates them (binary, in natural vector order), which is the layout
//! `spice-rs simulate` reproduces. The committed goldens were captured with a
//! `.control` `write noise1.all noise2.all`, which lists each plot's vectors in
//! C's sorted order; this test ties the port to the batch layout itself: the
//! plot sequence, plot names, flags, every noise vector name **in order**,
//! units and values must match.
//!
//! It is `#[ignore]`d because it needs a built C `ngspice`. Run it with an
//! absolute `NGSPICE_BIN`:
//!
//! ```text
//! NGSPICE_BIN=/path/to/ngspice/build/src/ngspice \
//!   cargo test -p ngspice-rs --test c_noise_reference -- --ignored
//! ```

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_conformance::fixtures::DeckInputs;
use ngspice_conformance::ngspice::{BATCH_REFERENCE, Ngspice, Scratch};
use ngspice_conformance::process::{ProcessLimits, run};
use std::collections::BTreeMap;
use std::fs;

use ngspice_rs::analysis::{Plot, RawFile};

/// Runs the selected reference and original inputs; returns
/// (Rust, C) rawfiles.
fn run_both(name: &str, inputs: &DeckInputs<'_>) -> (RawFile, RawFile) {
    let binary = Ngspice::pinned_for(BATCH_REFERENCE).expect("qualified C batch reference");
    let scratch = Scratch::new("c-noise-reference").unwrap();
    let directory = scratch.path();
    let deck = directory.join("deck.cir");
    fs::write(&deck, inputs.reference()).unwrap();
    if inputs.reference().contains("set ngbehavior=s3") {
        // newcompat is set before device setup in C, via its initialization file.
        fs::write(directory.join(".spiceinit"), "set ngbehavior=s3\n").unwrap();
    }
    let c = binary
        .run(directory, &["-b", "-r", "c.raw", "deck.cir"])
        .expect("the C ngspice runs");
    assert!(
        c.status.success(),
        "{name}: ngspice failed:\n{}\n{}",
        String::from_utf8_lossy(&c.stdout),
        String::from_utf8_lossy(&c.stderr)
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
    let want = RawFile::parse_bytes(&fs::read(directory.join("c.raw")).unwrap())
        .expect("the C batch rawfile parses");
    let got = RawFile::load(directory.join("rust.raw")).unwrap();
    (got, want)
}

fn is_noise(plot: &Plot) -> bool {
    plot.plotname.contains("Noise")
}

fn compare(name: &str, inputs: &DeckInputs<'_>) {
    let (got, want) = run_both(name, inputs);
    compare_rawfiles(name, &got, &want, None);
}

fn compare_rawfiles(
    name: &str,
    got: &RawFile,
    want: &RawFile,
    integrated_reference: Option<&BTreeMap<String, f64>>,
) {
    let titles = |raw: &RawFile| -> Vec<String> {
        raw.plots.iter().map(|p| p.plot.plotname.clone()).collect()
    };
    assert_eq!(titles(got), titles(want), "{name}: plot sequence");
    for (index, (got, want)) in got.plots.iter().zip(&want.plots).enumerate() {
        let (got, want) = (&got.plot, &want.plot);
        assert_eq!(got.flags(), want.flags(), "{name}: plot {index}");
        assert_eq!(
            got.point_count(),
            want.point_count(),
            "{name}: plot {index}"
        );
        if is_noise(want) {
            // The noise layout is C's own: names, order and units.
            let layout = |plot: &Plot| -> Vec<(String, String)> {
                plot.variables()
                    .iter()
                    .map(|v| (v.name.clone(), v.unit.clone()))
                    .collect()
            };
            assert_eq!(layout(got), layout(want), "{name}: plot {index}");
        }
        // Noise: the nonlinear 1 ppm bias bound with a floor far below any
        // physical density (see xtask compare::NOISE_NONLINEAR); other plots:
        // the nonlinear DC/AC bound. Values are compared by C's names (the
        // port writes simulator-internal nodes that C's batch plots omit).
        let floor = if is_noise(want) { 1e-20 } else { 1e-12 };
        for (column, variable) in want.variables().iter().enumerate() {
            let want_column = want.column(&variable.name).unwrap();
            let got_column = got
                .column(&variable.name)
                .unwrap_or_else(|| panic!("{name}: plot {index} lacks {}", variable.name));
            for (point, (a, b)) in got_column.iter().zip(&want_column).enumerate() {
                let [re, im] = ngspice_conformance::ngspice::batch_reference_sample(
                    column,
                    &variable.name,
                    [b.re, b.im],
                );
                let reference = if want.plotname == "Integrated Noise"
                    && let Some(reference) = integrated_reference
                {
                    ngspice_rs::primitives::Complex::real(reference[&variable.name])
                } else {
                    ngspice_rs::primitives::Complex::new(re, im)
                };
                let difference = (*a - reference).magnitude();
                assert!(
                    difference <= oracle_math::product_add(1e-6, reference.magnitude(), floor),
                    "{name}: plot {index} '{}' point {point}: {a} != {reference}",
                    variable.name
                );
            }
        }
    }
}

/// Independently integrate ordinary full-summary oracle samples. This
/// deliberately uses the elementary antiderivative of a*f^k, rather than
/// the production log-mean/exponent-scaling implementation. On the bounded
/// C fixtures all endpoint products and powers are representable.
fn reference_area(f0: f64, f1: f64, y0: f64, y1: f64, c_floor: bool) -> f64 {
    const FLOOR: f64 = 1e-38;
    let (a, b) = if c_floor || y0 <= 0. || y1 <= 0. {
        (y0.max(FLOOR), y1.max(FLOOR))
    } else {
        (y0, y1)
    };
    let log_width = (f1 / f0).ln();
    let k = (b.ln() - a.ln()) / log_width;
    if a.to_bits() == b.to_bits() || (c_floor && k.abs() < 1e-10) {
        y1 * (f1 - f0)
    } else if (k + 1.).abs() < 1e-10 {
        f1 * b * log_width
    } else {
        (oracle_math::product_sub(f1, b, f0 * a)) / (k + 1.)
    }
}

/// Full-summary noise plots expose every individual generator's output
/// amplitude and the total output/input amplitudes at every frequency.
/// Reconstruct the current input gain from the latter pair and independently
/// integrate each generator. The explicit groups describe the expected
/// device layout (some generators use dots, others underscores); totals
/// must be sums of individual integrals, never fits of the summed spectrum.
fn summary_integrals(
    spectrum: &Plot,
    integrated: &Plot,
    groups: &[(&str, &[&str])],
    c_floor: bool,
) -> BTreeMap<String, f64> {
    let values = |name: &str| -> Vec<f64> {
        spectrum
            .column(name)
            .unwrap()
            .iter()
            .map(|x| x.re)
            .collect()
    };
    let frequency = values("frequency");
    let output = values("onoise_spectrum");
    let input = values("inoise_spectrum");
    let gain: Vec<_> = input
        .iter()
        .zip(&output)
        .map(|(i, o)| (i / o).powi(2))
        .collect();
    let mut reference = BTreeMap::new();
    let mut total = [0.; 2];
    let mut insert = |suffix: &str, [out, input]: [f64; 2]| {
        for (prefix, value) in [("onoise", out), ("inoise", input)] {
            assert!(
                reference
                    .insert(format!("v({prefix}_total{suffix})"), value.sqrt())
                    .is_none()
            );
        }
    };
    for &(instance, sources) in groups {
        let mut instance_total = [0.; 2];
        for &source in sources {
            let suffix = format!("{instance}{source}");
            let density: Vec<_> = values(&format!("onoise{suffix}"))
                .into_iter()
                .map(|amplitude| amplitude * amplitude)
                .collect();
            let mut area = [0.; 2];
            for index in 1..frequency.len() {
                let contribution = reference_area(
                    frequency[index - 1],
                    frequency[index],
                    density[index - 1],
                    density[index],
                    c_floor,
                );
                area[0] += contribution;
                area[1] += oracle_math::product(contribution, gain[index]);
            }
            insert(&suffix, area);
            for k in 0..2 {
                instance_total[k] += area[k];
                total[k] += area[k];
            }
        }
        insert(instance, instance_total);
    }
    insert("", total);
    assert_eq!(reference.len(), integrated.variable_count());
    reference
}

fn compare_full_summary(name: &str, inputs: &DeckInputs<'_>, groups: &[(&str, &[&str])]) {
    let (got, want) = run_both(name, inputs);
    let [spectrum, integrated] = &want.plots[..] else {
        panic!("expected spectrum and integrated plots");
    };
    let spectrum = &spectrum.plot;
    let integrated = &integrated.plot;
    // First confirm C itself follows the independently calculated floor
    // convention. Then compare the port with the actual positive-density
    // integrals of those very same C spectra, at unchanged tolerances.
    let historical = summary_integrals(spectrum, integrated, groups, true);
    for variable in integrated.variables() {
        let expected = integrated.column(&variable.name).unwrap()[0].re;
        let calculated = historical[&variable.name];
        assert!(
            (calculated - expected).abs() <= oracle_math::product_add(1e-6, expected.abs(), 1e-20),
            "{name}: floor-aware reference {}: {calculated:e} != {expected:e}",
            variable.name
        );
    }
    let physical = summary_integrals(spectrum, integrated, groups, false);
    compare_rawfiles(name, &got, &want, Some(&physical));
}

fn fixture(name: &str) {
    compare(name, &DeckInputs::fixture(name).unwrap());
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn the_noise_fixtures_match_c_batch_mode() {
    for name in [
        "noise_rc",
        "noise_diode",
        "noise_bjt",
        "noise_mos1",
        "noise_multi",
    ] {
        fixture(name);
    }
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn bsim3_noise_sources_match_c_batch_mode() {
    // One deck per `noiMod` pair, plus a series-resistance case whose `.rd`
    // and `.rs` thermal sources are nonzero, and a PMOS instance.
    for (tag, extra, instance) in [
        ("noimod1", "", "l=0.25u w=2u"),
        ("noimod2", "noimod=2", "l=0.25u w=2u"),
        ("noimod3", "noimod=3", "l=0.25u w=2u"),
        ("noimod4", "noimod=4", "l=0.25u w=2u"),
        ("noimod5", "noimod=5", "l=0.25u w=2u"),
        ("noimod6", "noimod=6", "l=0.25u w=2u"),
        (
            "rsh",
            "rsh=10 noimod=2",
            "l=0.5u w=5u nrd=2 nrs=3 ad=2p as=1p pd=4u ps=3u",
        ),
    ] {
        compare(
            &format!("bsim3-{tag}"),
            &DeckInputs::same(&format!(
                "bsim3 noise {tag}\n\
                 vin g 0 dc 1.2 ac 1\nvdd d 0 1.8\nvs s 0 0\nrl d 0 10k\n\
                 m1 d g s 0 nn {instance}\n\
                 .model nn nmos level=8 cgdo=1e-10 cgso=1e-10 cj=1e-3 {extra}\n\
                 .options reltol=1e-6\n\
                 .noise v(d) vin dec 2 1k 10meg 1\n.end\n"
            )),
        );
    }
    compare(
        "bsim3-pmos",
        &DeckInputs::same(
            "bsim3 noise pmos\n\
         vin g 0 dc -1.2 ac 1\nvdd d 0 -1.8\nvs s 0 0\nrl d 0 10k\n\
         m1 d g s 0 nn l=0.25u w=2u\n\
         .model nn pmos level=8 cgdo=1e-10 cgso=1e-10\n\
         .options reltol=1e-6\n\
         .noise v(d) vin dec 2 1k 10meg\n.end\n",
        ),
    );
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn mixed_devices_octave_sweeps_and_current_inputs_match_c() {
    compare(
        "mixed",
        &DeckInputs::same(
            "mixed noise
vcc vcc 0 5
v1 in 0 dc 0.7 ac 1
rb in b 10k
q1 c b e qn area=2
re e 0 100
rc vcc c 2k
d1 c x da m=2
d2 x 0 db
m1 out c 0 0 nm w=10u l=2u
rd vcc out 10k
.model qn npn(bf=100 rb=100 rbm=20 irb=1m rc=10 re=1 kf=1e-15 af=1.2 vaf=50 ise=1e-14)
.model da d(is=1e-14 rs=5 kf=1e-14 af=1.1)
.model db d(is=1e-15)
.model nm nmos(vto=1 kp=1e-4 rd=10 rs=5 kf=1e-24 af=1.3 tox=2e-8 lambda=0.02)
.option reltol=1e-6
.noise v(out) v1 oct 2 10 1meg 2
.end
",
        ),
    );
    // RF port sources (#105): C's VSRC has no noise routine, so the z0
    // terminations are noiseless; a port can be the input reference.
    compare(
        "ports",
        &DeckInputs::same(
            "port noise
v1 in 0 dc 0 ac 1 portnum 1 z0 50
r1 in out 100
r2 out 0 200
c1 out 0 1n
v2 out2 0 dc 0 ac 0 portnum 2 z0 75
r3 out out2 1k
.noise v(out) v1 dec 2 1k 10meg 1
.end
",
        ),
    );
    compare(
        "pnp_current",
        &DeckInputs::same(
            "pnp current input
vee vee 0 -5
i1 0 b dc -10u ac 1
rbias b 0 100k
q1 c b e qp
re e 0 1k
rc c vee 2k
.model qp pnp(bf=50 rb=50 re=2 rc=5 kf=1e-16 af=1.1)
.option reltol=1e-6
.noise v(c) i1 dec 3 100 10meg 1
.end
",
        ),
    );
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn equal_braced_noise_bounds_match_c() {
    compare(
        "braced_bounds",
        &DeckInputs::same(
            "noise expressions\n.param f0=1k\nv1 in 0 ac 1\nr1 in out 1k\nr2 out 0 1k\n.noise v(out) v1 dec 2 {f0} {2*f0/2}\n.noise v(out) v1 dec 2 1k 10k\n.end\n",
        ),
    );
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn large_bjt_bypass_matches_c_at_high_frequency() {
    let inputs = DeckInputs::fixture("noise_bjt")
        .unwrap()
        .transformed(|deck| {
            deck.replace("ce e 0 1n", "ce e 0 10u").replace(
                ".noise v(c) i1 dec 4 10 100meg 3",
                ".ac dec 4 10meg 100meg\n.noise v(c) i1 dec 4 10meg 100meg 3",
            )
        });
    compare("large_bypass", &inputs);
}

#[test]
#[ignore = "requires NGSPICE_BIN"]
fn squared_noise_and_retained_bias_match_c() {
    for (name, input) in [
        ("voltage", "v1 in 0 ac 1\nr1 in out 1k\nr2 out 0 1k"),
        ("current", "i1 0 out ac 1\nr1 out 0 1k"),
    ] {
        compare(
            &format!("squared-{name}"),
            &DeckInputs::same(&format!(
                "squared noise\n{input}\n.options keepopinfo\n.noise v(out) {} dec 2 10 1k 1\n.control\nset sqrnoise\n.endc\n.end\n",
                if name == "voltage" { "v1" } else { "i1" }
            )),
        );
    }
}

/// MOS3 (#89): `mos3noi.c` on the shared MOS shell, every NLEV law, a PMOS
/// at its own TEMP, NFS/VMAX/CLM bias and XL/WD/XW geometry (C's flicker and
/// NLEV 3 laws use `W - 2 WD`, `L - 2 LD` and the drawn width), with and
/// without the SPICE3 flicker form.
const MOS3_NOISE: &str = "MOS3 noise
vdd vdd 0 5
v1 in 0 dc 1.6 ac 1
m1 out in 0 0 n0 w=10u l=2u
m2 out in vdd vdd p3 w=20u l=2u temp=50
m3 o2 in 0 0 n1 w=10u l=2u m=2
m4 o2 in 0 0 n3 w=5u l=1u
m5 o2 in 0 0 n2 w=4u l=1u
r1 vdd out 10k
r2 vdd o2 20k
.model n0 nmos(level=3 vto=1 kp=1e-4 kf=1e-24 af=1.3 nlev=0 tox=2e-8)
.model n1 nmos(level=3 vto=0.8 kf=1e-24 af=1.1 nlev=1 tox=1e-8 nsub=1e16 xj=0.2u kappa=0.4 ld=0.1u xl=0.05u)
.model n2 nmos(level=3 vto=0.9 kp=1e-4 kf=1e-25 af=0.9 rd=20 rs=10 tox=2e-8 cgso=1n cgdo=1n vmax=1e5 nfs=1e11 wd=0.2u xw=0.1u)
.model n3 nmos(level=3 vto=0.8 kp=1e-4 kf=1e-24 af=1.1 nlev=3 gdsnoi=2 eta=0.1 theta=0.05 wd=0.1u)
.model p3 pmos(level=3 vto=-1 kp=5e-5 kf=1e-24 nlev=3 rd=20 rs=10 nsub=1e16 xj=0.2u)
.option reltol=1e-7
.noise v(out,o2) v1 lin 6 1k 100k 1
.end
";

#[test]
#[ignore = "requires NGSPICE_BIN"]
fn mos3_noise_matches_c() {
    compare("mos3", &DeckInputs::same(MOS3_NOISE));
    compare(
        "mos3-spice3",
        &DeckInputs::same(
            &MOS3_NOISE.replace(".end\n", ".control\nset ngbehavior=s3\n.endc\n.end\n"),
        ),
    );
}

/// MOS2 (#89): `mos2noi.c` on the shared MOS shell, every NLEV law, a PMOS
/// at its own TEMP, NFS/VMAX/UCRIT/CLM bias and LD geometry (C's flicker and
/// NLEV 3 laws use the drawn width and `L - 2 LD`), with and without the
/// SPICE3 flicker form.
const MOS2_NOISE: &str = "MOS2 noise
vdd vdd 0 5
v1 in 0 dc 1.6 ac 1
m1 out in 0 0 n0 w=10u l=2u
m2 out in vdd vdd p3 w=20u l=2u temp=50
m3 o2 in 0 0 n1 w=10u l=2u m=2
m4 o2 in 0 0 n3 w=5u l=1u
m5 o2 in 0 0 n2 w=4u l=1u
r1 vdd out 10k
r2 vdd o2 20k
.model n0 nmos(level=2 vto=1 kp=1e-4 kf=1e-24 af=1.3 nlev=0 tox=2e-8)
.model n1 nmos(level=2 vto=0.8 kf=1e-24 af=1.1 nlev=1 tox=1e-8 nsub=1e16 xj=0.2u ld=0.1u ucrit=2e4 uexp=0.1)
.model n2 nmos(level=2 vto=0.9 kp=1e-4 kf=1e-25 af=0.9 rd=20 rs=10 tox=2e-8 cgso=1n cgdo=1n vmax=5e4 nfs=1e11 delta=0.4 gamma=0.3)
.model n3 nmos(level=2 vto=0.8 kp=1e-4 kf=1e-24 af=1.1 nlev=3 gdsnoi=2 lambda=0.02 ld=0.1u)
.model p3 pmos(level=2 vto=-1 kp=5e-5 kf=1e-24 nlev=3 rd=20 rs=10 nsub=1e16 xj=0.2u)
.option reltol=1e-7
.noise v(out,o2) v1 lin 6 1k 100k 1
.end
";

#[test]
#[ignore = "requires NGSPICE_BIN"]
fn mos2_noise_matches_c() {
    compare("mos2", &DeckInputs::same(MOS2_NOISE));
    compare(
        "mos2-spice3",
        &DeckInputs::same(
            &MOS2_NOISE.replace(".end\n", ".control\nset ngbehavior=s3\n.endc\n.end\n"),
        ),
    );
}

/// MOS9 (#89): `mos9noi.c` has no NLEV: `2/3 |gm|` channel noise, the
/// SPICE3 flicker law with `Cox^2` in every compatibility mode, and thermal
/// generators at the circuit temperature even for instances with their own
/// TEMP or DTEMP (C `NevalSrc`).
const MOS9_NOISE: &str = "MOS9 noise
vdd vdd 0 5
v1 in 0 dc 1.6 ac 1
m1 out in 0 0 n0 w=10u l=2u dtemp=30
m2 out in vdd vdd p3 w=20u l=2u temp=50
m3 o2 in 0 0 n1 w=10u l=2u m=2
m5 o2 in 0 0 n2 w=4u l=1.5u
r1 vdd out 10k
r2 vdd o2 20k
.model n0 nmos(level=9 vto=1 kp=1e-4 kf=1e-24 af=1.3 tox=2e-8 rd=30 rs=15)
.model n1 nmos(level=9 vto=0.8 kf=1e-24 af=1.1 tox=1e-8 nsub=1e16 xj=0.2u kappa=0.4 ld=0.1u xl=0.05u)
.model n2 nmos(level=9 vto=0.9 kp=1e-4 kf=1e-25 af=0.9 rd=20 rs=10 tox=2e-8 cgso=1n cgdo=1n vmax=1e5 nfs=1e11 wd=0.2u xw=0.1u)
.model p3 pmos(level=9 vto=-1 kp=5e-5 kf=1e-24 rd=20 rs=10 nsub=1e16 xj=0.2u)
.option reltol=1e-7
.noise v(out,o2) v1 lin 6 1k 100k 1
.end
";

#[test]
#[ignore = "requires NGSPICE_BIN"]
fn mos9_noise_matches_c() {
    compare("mos9", &DeckInputs::same(MOS9_NOISE));
    compare(
        "mos9-spice3",
        &DeckInputs::same(
            &MOS9_NOISE.replace(".end\n", ".control\nset ngbehavior=s3\n.endc\n.end\n"),
        ),
    );
}

#[test]
#[ignore = "requires NGSPICE_BIN"]
fn spice3_mos1_flicker_matches_c() {
    let inputs = DeckInputs::fixture("noise_mos1")
        .unwrap()
        .transformed(|deck| deck.replace(".end", ".control\nset ngbehavior=s3\n.endc\n.end"));
    compare("mos1-spice3", &inputs);
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; runs C batch mode out of process"]
fn bsim4_correlated_noise_preserves_ordered_generators_and_integration() {
    let inputs = DeckInputs::fixture("m11_bsim4_noise").unwrap();
    // Compare individual generators (including the frequency-local coherent
    // pair), totals and input referral over a frequency sweep, not just the
    // final output spectrum. Exercise both BSIM4 flicker formulations.
    for (name, flicker) in [
        ("bsim4-correlated-fnoimod0", "fnoimod=0 kf=1e-26"),
        ("bsim4-correlated-fnoimod1", "fnoimod=1"),
    ] {
        let derived = inputs.transformed(|deck| {
            deck.replace(
                ".options reltol",
                &format!("+ tnoimod=2 {flicker}\n.options reltol"),
            )
            .replace(
                ".noise v(d) vg dec 4 1e3 1e10",
                ".noise v(d) vg dec 4 1e3 1e10 1",
            )
        });
        compare_full_summary(
            name,
            &derived,
            &[
                (
                    ".m1",
                    &[
                        ".rd", ".rs", ".rg", ".rbps", ".rbpd", ".rbpb", ".rbsb", ".rbdb", ".id",
                        ".1overf", ".igs", ".igd", ".igb", ".corl",
                    ],
                ),
                ("_rl", &["_thermal", "_1overf"]),
            ],
        );
    }
}
