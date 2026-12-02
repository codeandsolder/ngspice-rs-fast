//! BSIM4 (`bsim4/`, levels 14/54) end to end against values read from C.
//!
//! Every expected value below is C's: printed by a `-ffp-contract=off` build
//! of the reference ngspice (the FMA-free oracle the port is judged against,
//! see `docs/port/VERIFICATION.md`) from the same deck with `.options
//! sparse`. On macOS arm64, where that oracle was built, the port reproduces
//! them bit for bit; other platforms' `exp`/`log`/`pow` round differently in
//! the last place, so there the comparison is relative (and a transient is
//! compared on C's time grid by interpolation, since its step sequence can
//! differ).
use std::path::Path;

include!("support/bsim_physical.rs");

use ngspice_rs::analysis::{Plot, RunConfig};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;

/// Exact on the oracle's platform.
const EXACT: bool = cfg!(all(target_os = "macos", target_arch = "aarch64"));

fn plots(text: &str) -> Vec<Plot> {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("bsim4.cir"), text))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    request.run_plots(&mut circuit, &config.context()).unwrap()
}

fn same(actual: f64, expected: f64, label: &str) {
    if EXACT {
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "{label}: Rust {actual:e}, C {expected:e}"
        );
    } else {
        assert!(
            (actual - expected).abs() <= 1e-9 * expected.abs() + 1e-30,
            "{label}: Rust {actual:e}, C {expected:e}"
        );
    }
}

/// Expected samples: `(vector, [(point, re, im)])`.
type Expected<'a> = &'a [(&'a str, &'a [(usize, f64, f64)])];

/// Compare `expected` with `plot`.
fn check(plot: &Plot, expected: Expected<'_>) {
    for (name, points) in expected {
        for &(index, re, im) in *points {
            let value = plot
                .value(name, index)
                .unwrap_or_else(|| panic!("{name}[{index}] missing"));
            same(value.re, re, &format!("{name}[{index}].re"));
            same(value.im, im, &format!("{name}[{index}].im"));
        }
    }
}

#[test]
fn an_amplifier_operating_point_with_gate_and_body_resistance_matches_c() {
    let plots = plots(
        r"BSIM4 nmos amplifier op
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
.op
.end
",
    );
    check(
        &plots[plots.len() - 1],
        &[
            ("v(d)", &[(0, 0.999978464811956, 0.0)]),
            ("v(m1#gate)", &[(0, 0.699999622060779, 0.0)]),
            ("v(m1#body)", &[(0, -0.09999999999773429, 0.0)]),
            ("v(m1#dbody)", &[(0, -0.09999999999061684, 0.0)]),
            ("i(vdd)", &[(0, -2.1535188044060835e-08, 0.0)]),
            ("i(vg)", &[(0, -1.446195998511257e-07, 0.0)]),
            ("i(vb)", &[(0, 1.2042380981291956e-12, 0.0)]),
        ],
    );
}

#[test]
fn a_pmos_sweep_with_rdsmod_matches_c() {
    let plots = plots(
        r"BSIM4 pmos dc sweep
vd d 0 -1.0
vg g 0 -0.8
vb b 0 0
vs s 0 0
m1 d g s b pch l=45n w=1u ad=1e-13 as=1e-13 pd=2.2u ps=2.2u
.model pch pmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=0 rbodymod=0 rdsmod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
.dc vd 0 -1.1 -0.1 vg -0.2 -1.0 -0.4
.options reltol=1e-12 abstol=1e-18 vntol=1e-15
.end
",
    );
    // The native SPARSE drain-branch observation subtracts large affine
    // products at nonzero common-mode voltage. Its low-current samples can
    // violate four-terminal KCL by several attoamperes even at tight
    // tolerances. Measure all terminals using independent ideal sources;
    // form the C drain reference from its independently observed source,
    // gate and bulk currents, with a correctly rounded sum. The usual
    // reference comparison is unchanged, and the source is checked too.
    // C: ngspice 47, sparse, reltol=1e-12 abstol=1e-18 vntol=1e-15.
    let plot = &plots[plots.len() - 1];
    check(
        plot,
        &[
            (
                "i(vd)",
                &[
                    (0, -1.729138553784728e-11, 0.0),
                    (1, -4.144328910914945e-12, 0.0),
                    (2, 2.0011125271861426e-13, 0.0),
                    (3, 8.379978052419516e-13, 0.0),
                    (4, 6.552170545495685e-13, 0.0),
                    (5, 3.442311823716816e-12, 0.0),
                    (6, 1.1296196314387188e-11, 0.0),
                    (7, 2.9784669710404953e-11, 0.0),
                    (8, 6.94132879466997e-11, 0.0),
                    (9, 1.4945243789144806e-10, 0.0),
                    (10, 3.045421074208558e-10, 0.0),
                    (11, 5.959515967649588e-10, 0.0),
                    (12, -5.579145161538575e-10, 0.0),
                    (13, -2.786304514810051e-10, 0.0),
                    (14, -1.3587706276407224e-10, 0.0),
                    (15, -6.603967024402042e-11, 0.0),
                    (16, -3.402953212462444e-11, 0.0),
                    (17, -2.081051485040385e-11, 0.0),
                    (18, -1.629505925430257e-11, 0.0),
                    (19, -1.5241649271436193e-11, 0.0),
                    (20, -1.4408030023936727e-11, 0.0),
                    (21, -9.125276523372761e-12, 0.0),
                    (22, 4.882288253061725e-12, 0.0),
                    (23, 3.862488841095434e-11, 0.0),
                    (24, -7.125027399479554e-09, 0.0),
                    (25, -3.60213522045995e-09, 0.0),
                    (26, -1.2663828615825512e-09, 0.0),
                    (27, 1.0787903154311892e-09, 0.0),
                    (28, 4.86596570748722e-09, 0.0),
                    (29, 1.2792133200621819e-08, 0.0),
                    (30, 3.0570969526539115e-08, 0.0),
                    (31, 7.043913697819167e-08, 0.0),
                    (32, 1.5802476307402856e-07, 0.0),
                    (33, 3.454980497385697e-07, 0.0),
                    (34, 7.36430547763287e-07, 0.0),
                    (35, 1.531467848634532e-06, 0.0),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, 6.760152965962237e-11, 0.0),
                    (1, 5.455459150196398e-11, 0.0),
                    (2, 5.03101538443401e-11, 0.0),
                    (3, 4.977226743242644e-11, 0.0),
                    (4, 5.00550484083058e-11, 0.0),
                    (5, 4.736795418996878e-11, 0.0),
                    (6, 3.961407104813539e-11, 0.0),
                    (7, 2.122560095466787e-11, 0.0),
                    (8, -1.830300918467102e-11, 0.0),
                    (9, -9.82421392230373e-11, 0.0),
                    (10, -2.532317596010416e-10, 0.0),
                    (11, -5.445411268722057e-10, 0.0),
                    (12, 1.115829526692105e-09, 0.0),
                    (13, 8.36439056856516e-10, 0.0),
                    (14, 6.937661999008063e-10, 0.0),
                    (15, 6.240340903628157e-10, 0.0),
                    (16, 5.921495762213897e-10, 0.0),
                    (17, 5.79098445014251e-10, 0.0),
                    (18, 5.748516732650395e-10, 0.0),
                    (19, 5.743124984472963e-10, 0.0),
                    (20, 5.745946494913676e-10, 0.0),
                    (21, 5.719073774857346e-10, 0.0),
                    (22, 5.641536502223877e-10, 0.0),
                    (23, 5.45765599142984e-10, 0.0),
                    (24, 1.425005900118618e-08, 0.0),
                    (25, 1.111678743116858e-08, 0.0),
                    (26, 9.358287323147123e-09, 0.0),
                    (27, 8.385754489172323e-09, 0.0),
                    (28, 7.858456798548533e-09, 0.0),
                    (29, 7.57972112228195e-09, 0.0),
                    (30, 7.437257175986428e-09, 0.0),
                    (31, 7.367871555952855e-09, 0.0),
                    (32, 7.33667731648383e-09, 0.0),
                    (33, 7.324943198345838e-09, 0.0),
                    (34, 7.323041807370865e-09, 0.0),
                    (35, 7.32634257111134e-09, 0.0),
                ],
            ),
            (
                "i(vb)",
                &[
                    (0, -3.301875858392781e-11, 0.0),
                    (1, -3.311887714798285e-11, 0.0),
                    (2, -3.321887962981783e-11, 0.0),
                    (3, -3.331887968173078e-11, 0.0),
                    (4, -3.341887968282854e-11, 0.0),
                    (5, -3.351887968262554e-11, 0.0),
                    (6, -3.361887968198996e-11, 0.0),
                    (7, -3.371887968049259e-11, 0.0),
                    (8, -3.381887967728263e-11, 0.0),
                    (9, -3.391887967079998e-11, 0.0),
                    (10, -3.40188796582436e-11, 0.0),
                    (11, -3.41188796350168e-11, 0.0),
                    (12, -4.943843892726576e-16, 0.0),
                    (13, -1.006129370386047e-13, 0.0),
                    (14, -2.006154126476997e-13, 0.0),
                    (15, -3.006154612683409e-13, 0.0),
                    (16, -4.006154608214966e-13, 0.0),
                    (17, -5.006154604310514e-13, 0.0),
                    (18, -6.006154610153434e-13, 0.0),
                    (19, -7.006154632540089e-13, 0.0),
                    (20, -8.006154694230045e-13, 0.0),
                    (21, -9.006154858205215e-13, 0.0),
                    (22, -1.00061636461326e-12, 0.0),
                    (23, -1.100663850233475e-12, 0.0),
                    (24, -4.202227077768134e-15, 0.0),
                    (25, -1.043210277368787e-13, 0.0),
                    (26, -2.043247787886637e-13, 0.0),
                    (27, -3.043289540114704e-13, 0.0),
                    (28, -4.043410915120413e-13, 0.0),
                    (29, -5.043749452485619e-13, 0.0),
                    (30, -6.044653936557579e-13, 0.0),
                    (31, -7.046973299879858e-13, 0.0),
                    (32, -8.052678236944765e-13, 0.0),
                    (33, -9.06613075075679e-13, 0.0),
                    (34, -1.059090236175722e-12, 0.0),
                    (35, -3.361330744389495e-12, 0.0),
                ],
            ),
            (
                "i(vs)",
                &[
                    (0, -1.729138553784728e-11, 0.0),
                    (1, -1.729138544306618e-11, 0.0),
                    (2, -1.729138546724089e-11, 0.0),
                    (3, -1.729138555593761e-11, 0.0),
                    (4, -1.729138578002683e-11, 0.0),
                    (5, -1.729138633106006e-11, 0.0),
                    (6, -1.729138768053262e-11, 0.0),
                    (7, -1.729139098458023e-11, 0.0),
                    (8, -1.729139908474605e-11, 0.0),
                    (9, -1.729141899761079e-11, 0.0),
                    (10, -1.729146816157063e-11, 0.0),
                    (11, -1.729159025773628e-11, 0.0),
                    (12, -5.579145161538582e-10, 0.0),
                    (13, -5.577079924384723e-10, 0.0),
                    (14, -5.576885217240863e-10, 0.0),
                    (15, -5.576938046575269e-10, 0.0),
                    (16, -5.577194286359438e-10, 0.0),
                    (17, -5.577873147034161e-10, 0.0),
                    (18, -5.579559985497216e-10, 0.0),
                    (19, -5.583702337126061e-10, 0.0),
                    (20, -5.593860039980079e-10, 0.0),
                    (21, -5.618814854765414e-10, 0.0),
                    (22, -5.680353221108362e-10, 0.0),
                    (23, -5.832898237037049e-10, 0.0),
                    (24, -7.125027399479548e-09, 0.0),
                    (25, -7.514547889680893e-09, 0.0),
                    (26, -8.091700136785783e-09, 0.0),
                    (27, -9.4642404756495e-09, 0.0),
                    (28, -1.272401816494424e-08, 0.0),
                    (29, -2.037134994795852e-08, 0.0),
                    (30, -3.800762223713189e-08, 0.0),
                    (31, -7.780630383681454e-08, 0.0),
                    (32, -1.653606351226887e-07, 0.0),
                    (33, -3.528220863238405e-07, 0.0),
                    (34, -7.437525304804217e-07, 0.0),
                    (35, -1.538790829874899e-06, 0.0),
                ],
            ),
        ],
    );
    for index in 0..36 {
        let currents =
            ["i(vd)", "i(vg)", "i(vb)", "i(vs)"].map(|name| plot.value(name, index).unwrap().re);
        let scale = currents.iter().map(|value| value.abs()).sum::<f64>();
        let residual = currents.iter().sum::<f64>();
        assert!(
            residual.abs() <= 8. * f64::EPSILON * scale,
            "four-terminal current balance at {index}: {residual:e} A"
        );
    }
}

#[test]
fn an_amplifier_ac_sweep_matches_c() {
    let plots = plots(
        r"BSIM4 nmos amplifier ac
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
.ac dec 2 1e3 1e11
.end
",
    );
    check(
        &plots[plots.len() - 1],
        &[
            (
                "v(d)",
                &[
                    (0, -0.0008740762081596259, 9.666430974013617e-10),
                    (1, -0.0008740762081594857, 3.0567938722682862e-09),
                    (2, -0.0008740762081580856, 9.666430974013372e-09),
                    (3, -0.000874076208144084, 3.056793872267503e-08),
                    (4, -0.0008740762080040663, 9.66643097398859e-08),
                    (5, -0.0008740762066038884, 3.0567938721891256e-07),
                    (6, -0.0008740761926021094, 9.666430971510043e-07),
                    (7, -0.0008740760525843205, 3.056793864351272e-06),
                    (8, -0.0008740746524064674, 9.66643072365535e-06),
                    (9, -0.0008740606506315242, 3.0567930805661e-05),
                    (10, -0.0008739206332410655, 9.666405938250336e-05),
                    (11, -0.0008725204952326874, 0.00030567147040784954),
                    (12, -0.0008585227038413624, 0.0009663928039376061),
                    (13, -0.0007189027331518071, 0.0030488972977153264),
                    (14, 0.000642405300245558, 0.009422392461270496),
                    (15, 0.011483313202430536, 0.024279425926699034),
                    (16, 0.042465806662443796, 0.026920027669426153),
                ],
            ),
            (
                "v(m1#gate)",
                &[
                    (0, 0.999997909788349, -7.410286765916135e-12),
                    (1, 0.999997909788349, -2.3433384295297984e-11),
                    (2, 0.999997909788349, -7.410286765916132e-11),
                    (3, 0.999997909788349, -2.3433384295297864e-10),
                    (4, 0.9999979097883489, -7.41028676591575e-10),
                    (5, 0.9999979097883487, -2.343338429528574e-09),
                    (6, 0.9999979097883466, -7.410286765877412e-09),
                    (7, 0.9999979097883244, -2.3433384294073377e-08),
                    (8, 0.9999979097881029, -7.410286762043559e-08),
                    (9, 0.9999979097858878, -2.3433384172836346e-07),
                    (10, 0.9999979097637353, -7.41028637865929e-07),
                    (11, 0.9999979095422157, -2.343337204944658e-06),
                    (12, 0.999997907327576, -7.410248050156898e-06),
                    (13, 0.9999978852365452, -2.3432162841557948e-05),
                    (14, 0.9999976697232708, -7.406511941378693e-05),
                    (15, 0.9999959433892962, -0.00023336112370305742),
                    (16, 0.9999906563699871, -0.000730240208358531),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, -7.99825886854677e-07, -2.8355689155291346e-12),
                    (1, -7.99825886854677e-07, -8.96685623544566e-12),
                    (2, -7.99825886854677e-07, -2.8355689155291333e-11),
                    (3, -7.99825886854677e-07, -8.966856235445614e-11),
                    (4, -7.998258869101882e-07, -2.835568915528987e-10),
                    (5, -7.998258869656993e-07, -8.966856235440976e-10),
                    (6, -7.998258877983666e-07, -2.835568915514317e-09),
                    (7, -7.998258962915727e-07, -8.966856234977062e-09),
                    (8, -7.998259810571007e-07, -2.835568914047281e-08),
                    (9, -7.998268286568688e-07, -8.96685618858534e-08),
                    (10, -7.998353053761953e-07, -2.835568767344117e-07),
                    (11, -7.999200705155474e-07, -8.966851549533134e-07),
                    (12, -8.007675091903366e-07, -2.8355541008253446e-06),
                    (13, -8.092207097187831e-07, -8.966388842432892e-06),
                    (14, -8.916875239295408e-07, -2.8341244673642968e-05),
                    (15, -1.5522745039908692e-06, -8.92963483557618e-05),
                    (16, -3.575368627384279e-06, -0.0002794286511576013),
                ],
            ),
        ],
    );
}

#[test]
fn an_amplifier_noise_spectrum_matches_c() {
    let plots = plots(
        r"BSIM4 nmos amplifier noise
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
+ fnoimod=1 tnoimod=0
.noise v(d) vg dec 2 1e3 1e10
.end
",
    );
    check(
        &plots[0],
        &[
            (
                "onoise_spectrum",
                &[
                    (0, 4.200435751019782e-09, 0.0),
                    (1, 4.112908610305432e-09, 0.0),
                    (2, 4.084839805134725e-09, 0.0),
                    (3, 4.075923442293437e-09, 0.0),
                    (4, 4.0730997786805354e-09, 0.0),
                    (5, 4.0722064503268774e-09, 0.0),
                    (6, 4.071923913850702e-09, 0.0),
                    (7, 4.071834559298044e-09, 0.0),
                    (8, 4.071806256559703e-09, 0.0),
                    (9, 4.071796847010667e-09, 0.0),
                    (10, 4.071789277492136e-09, 0.0),
                    (11, 4.071740945178458e-09, 0.0),
                    (12, 4.071266365882909e-09, 0.0),
                    (13, 4.066532409921632e-09, 0.0),
                    (14, 4.020084603914306e-09, 0.0),
                ],
            ),
            (
                "inoise_spectrum",
                &[
                    (0, 4.805571541480647e-06, 0.0),
                    (1, 4.705434802922621e-06, 0.0),
                    (2, 4.6733222649919655e-06, 0.0),
                    (3, 4.663121363817155e-06, 0.0),
                    (4, 4.659890884198699e-06, 0.0),
                    (5, 4.658868609556773e-06, 0.0),
                    (6, 4.658542880235422e-06, 0.0),
                    (7, 4.6584157611854325e-06, 0.0),
                    (8, 4.658134487944534e-06, 0.0),
                    (9, 4.655636989427205e-06, 0.0),
                    (10, 4.6309781778595175e-06, 0.0),
                    (11, 4.404193705020654e-06, 0.0),
                    (12, 3.149520027188701e-06, 0.0),
                    (13, 1.298172130853297e-06, 0.0),
                    (14, 4.25664049922432e-07, 0.0),
                ],
            ),
        ],
    );
}

#[test]
fn correlated_induced_gate_noise_and_fnoimod0_match_c() {
    let plots = plots(
        r"BSIM4 nmos amplifier noise tnoimod=2 fnoimod=0
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
+ fnoimod=0 tnoimod=2 kf=1e-26 af=1.2
.noise v(d) vg dec 2 1e3 1e10
.end
",
    );
    check(
        &plots[0],
        &[
            (
                "onoise_spectrum",
                &[
                    (0, 3.663857290598721e-08, 0.0),
                    (1, 2.08766245058084e-08, 0.0),
                    (2, 1.2212971455994993e-08, 0.0),
                    (3, 7.648628269294776e-09, 0.0),
                    (4, 5.46203593036848e-09, 0.0),
                    (5, 4.557227311191266e-09, 0.0),
                    (6, 4.231022686308204e-09, 0.0),
                    (7, 4.122499406774636e-09, 0.0),
                    (8, 4.087581704540642e-09, 0.0),
                    (9, 4.076477053052454e-09, 0.0),
                    (10, 4.072954558859861e-09, 0.0),
                    (11, 4.071794078405971e-09, 0.0),
                    (12, 4.0709677827538394e-09, 0.0),
                    (13, 4.066123076595089e-09, 0.0),
                    (14, 4.019645216165719e-09, 0.0),
                ],
            ),
            (
                "inoise_spectrum",
                &[
                    (0, 4.19169090337187e-05, 0.0),
                    (1, 2.3884215484642896e-05, 0.0),
                    (2, 1.397243322865884e-05, 0.0),
                    (3, 8.750527921195575e-06, 0.0),
                    (4, 6.248924117772306e-06, 0.0),
                    (5, 5.213763969412587e-06, 0.0),
                    (6, 4.840562109810169e-06, 0.0),
                    (7, 4.716379295947439e-06, 0.0),
                    (8, 4.676181554448351e-06, 0.0),
                    (9, 4.66098827319331e-06, 0.0),
                    (10, 4.6323034902018906e-06, 0.0),
                    (11, 4.404251176512405e-06, 0.0),
                    (12, 3.1492890441332405e-06, 0.0),
                    (13, 1.2980414580679404e-06, 0.0),
                    (14, 4.2561752563576206e-07, 0.0),
                ],
            ),
        ],
    );
}

#[test]
fn an_instance_width_sweep_matches_c() {
    let deck = r"BSIM4 nmos width sweep
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
.dc @m1[w] 0.3u 1.2u 0.3u
.end
";
    let physical = plots(deck);
    let scaled_deck = deck
        .replace(
            "l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u",
            "l=90n w=1u ad=2e-13 as=2e-13 pd=2.4u ps=2.4u",
        )
        .replace(
            ".dc @m1[w] 0.3u 1.2u 0.3u",
            ".options scale=0.5\n.dc @m1[w] 0.6u 2.4u 0.6u",
        );
    let scaled = plots(&scaled_deck);
    let physical = &physical[physical.len() - 1];
    let scaled = &scaled[scaled.len() - 1];
    assert_eq!(physical.point_count(), scaled.point_count());
    for point in 0..physical.point_count() {
        for name in ["v(d)", "i(vdd)"] {
            let expected = physical.value(name, point).unwrap().re;
            let actual = scaled.value(name, point).unwrap().re;
            same(actual, expected, name);
        }
    }
    check(
        physical,
        &[
            (
                "v(d)",
                &[
                    (0, 0.9999885056493419, 0.0),
                    (1, 0.9999728684408109, 0.0),
                    (2, 0.9999540288732832, 0.0),
                    (3, 0.9999324977061741, 0.0),
                ],
            ),
            (
                "i(vdd)",
                &[
                    (0, -1.1494350658130051e-08, 0.0),
                    (1, -2.7131559188989934e-08, 0.0),
                    (2, -4.597112671675223e-08, 0.0),
                    (3, -6.75022938259693e-08, 0.0),
                ],
            ),
            (
                "i(vb)",
                &[
                    (0, 1.2023958217977082e-12, 0.0),
                    (1, 1.2052199516165985e-12, 0.0),
                    (2, 1.2083424538733567e-12, 0.0),
                    (3, 1.2117425118862712e-12, 0.0),
                ],
            ),
        ],
    );
}

#[test]
fn a_temperature_sweep_checks_the_model_once_as_c_does() {
    let plots = plots(
        r"BSIM4 nmos temperature sweep
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u 
cl d 0 2f
.model nch nmos level=54 version=4.8.3 binunit=1 paramchk=1 mobmod=0 capmod=2 igcmod=1 igbmod=1 geomod=1 diomod=1 rdsmod=0 rbodymod=1 rgatemod=1 permod=1 acnqsmod=0 trnqsmod=0 tnom=27 toxe=1.25e-9 toxp=1e-9 toxm=1.25e-9 dtox=0.25e-9 epsrox=3.9 wint=5e-9 lint=3.75e-9 ll=0 wl=0 lln=1 wln=1 lw=0 ww=0 lwn=1 wwn=1 lwl=0 wwl=0 xpart=0 toxref=1.25e-9 xl=-20e-9 vth0=0.46893 k1=0.4 k2=0 k3=0 k3b=0 w0=2.5e-6 dvt0=1 dvt1=2 dvt2=0 dvt0w=0 dvt1w=0 dvt2w=0 dsub=0.1 minv=0.05 voffl=0 dvtp0=1.0e-9 dvtp1=0.1 lpe0=0 lpeb=0 xj=1.4e-8 ngate=2e23 ndep=3.24e18 nsd=2e20 phin=0 cdsc=0 cdscb=0 cdscd=0 cit=0 voff=-0.13 nfactor=1.6 eta0=0.0125 etab=0 vfb=-0.55 u0=0.049 ua=6e-10 ub=1.2e-18 uc=0 vsat=130000 a0=1.0 ags=0 a1=0 a2=1.0 b0=0 b1=0 keta=0.04 dwg=0 dwb=0 pclm=0.02 pdiblc1=0.001 pdiblc2=0.001 pdiblcb=-0.005 drout=0.5 pvag=1e-20 delta=0.01 pscbe1=8.14e8 pscbe2=1e-7 fprout=0.2 pdits=0.08 pditsd=0.23 pditsl=2.3e6 rsh=5 rdsw=155 rsw=80 rdw=80 rdswmin=0 rdwmin=0 rswmin=0 prwg=0 prwb=0 wr=1 alpha0=0.074 alpha1=0.005 beta0=30 agidl=0.0002 bgidl=2.1e9 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028 cigbacc=0.002 nigbacc=1 aigbinv=0.014 bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.012 bigc=0.0028 cigc=0.002 aigsd=0.012 bigsd=0.0028 cigsd=0.002 nigc=1 poxedge=1 pigcd=1 ntox=1 xrcrg1=12 xrcrg2=5 cgso=1.1e-10 cgdo=1.1e-10 cgbo=2.56e-11 cgdl=2.653e-10 cgsl=2.653e-10 ckappas=0.03 ckappad=0.03 acde=1 moin=15 noff=0.9 voffcv=0.02 kt1=-0.11 kt1l=0 kt2=0.022 ute=-1.5 ua1=4.31e-9 ub1=7.61e-18 uc1=-5.6e-11 prt=0 at=33000 fnoimod=1 tnoimod=0 jss=0.0001 jsws=1e-11 jswgs=1e-10 njs=1 ijthsfwd=0.01 ijthsrev=0.001 bvs=10 xjbvs=1 jsd=0.0001 jswd=1e-11 jswgd=1e-10 njd=1 ijthdfwd=0.01 ijthdrev=0.001 bvd=10 xjbvd=1 pbs=1 cjs=0.0005 mjs=0.5 pbsws=1 cjsws=5e-10 mjsws=0.33 pbswgs=1 cjswgs=3e-10 mjswgs=0.33 pbd=1 cjd=0.0005 mjd=0.5 pbswd=1 cjswd=5e-10 mjswd=0.33 pbswgd=1 cjswgd=5e-10 mjswgd=0.33 tpb=0.005 tcj=0.001 tpbsw=0.005 tcjsw=0.001 tpbswg=0.005 tcjswg=0.001 xtis=3 xtid=3 dmcg=0 dmci=0 dmdg=0 dmcgt=0 dwj=0 xgw=0 xgl=0 rshg=0.4 gbmin=1e-10 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15 ngcon=1
+ tempmod=2
.dc temp -40 125 15
.options reltol=1e-12 abstol=1e-18 vntol=1e-15
.end
",
    );
    check(
        &plots[plots.len() - 1],
        &[
            (
                "v(d)",
                &[
                    (0, 0.4380952711145908, 0.0),
                    (1, 0.4414728201465052, 0.0),
                    (2, 0.4446658314446822, 0.0),
                    (3, 0.4476927663871644, 0.0),
                    (4, 0.4505730749135533, 0.0),
                    (5, 0.4252892783562565, 0.0),
                    (6, 0.4292344003926848, 0.0),
                    (7, 0.4330011483696925, 0.0),
                    (8, 0.4366137222036106, 0.0),
                    (9, 0.4400921807784706, 0.0),
                    (10, 0.4434533868238726, 0.0),
                    (11, 0.4467114667687917, 0.0),
                ],
            ),
            (
                "i(vdd)",
                &[
                    (0, -0.0005619047288854093, 0.0),
                    (1, -0.0005585271798534948, 0.0),
                    (2, -0.0005553341685553178, 0.0),
                    (3, -0.0005523072336128356, 0.0),
                    (4, -0.0005494269250864468, 0.0),
                    (5, -0.0005747107216437434, 0.0),
                    (6, -0.0005707655996073152, 0.0),
                    (7, -0.0005669988516303075, 0.0),
                    (8, -0.0005633862777963893, 0.0),
                    (9, -0.0005599078192215294, 0.0),
                    (10, -0.0005565466131761275, 0.0),
                    (11, -0.0005532885332312083, 0.0),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, -8.409016333255082e-08, 0.0),
                    (1, -8.427241837694055e-08, 0.0),
                    (2, -8.445941895862674e-08, 0.0),
                    (3, -8.465018486170095e-08, 0.0),
                    (4, -8.484372993056155e-08, 0.0),
                    (5, -8.395422051998835e-08, 0.0),
                    (6, -8.415065311240255e-08, 0.0),
                    (7, -8.435081316759963e-08, 0.0),
                    (8, -8.455296302001258e-08, 0.0),
                    (9, -8.475555873799223e-08, 0.0),
                    (10, -8.495722392254379e-08, 0.0),
                    (11, -8.5156736162606e-08, 0.0),
                ],
            ),
        ],
    );
}

#[test]
fn pole_zero_with_cs_rerun_node_aliasing_matches_c() {
    let plots = plots(
        r"BSIM4 nmos amplifier pole-zero
vdd dd 0 1.0
rl dd d 1k
vg g 0 dc 0.7 ac 1
vb b 0 dc -0.1
m1 d g 0 b nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl d 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
+ rdsmod=1
.pz g 0 d 0 vol pz
.end
",
    );
    check(
        &plots[plots.len() - 1],
        &[
            ("v(pole(1))", &[(0, -6053252430954828.0, 0.0)]),
            ("v(pole(2))", &[(0, -355301868561303.2, 0.0)]),
            ("v(pole(3))", &[(0, -225166097544243.75, 0.0)]),
            ("v(pole(4))", &[(0, -390446593718.6479, 0.0)]),
            ("v(zero(1))", &[(0, -6470157081859989.0, 0.0)]),
            ("v(zero(2))", &[(0, -898737738135737.0, 0.0)]),
            ("v(zero(3))", &[(0, -224801883793448.03, 0.0)]),
            ("v(zero(4))", &[(0, -14569335743777.86, 0.0)]),
            ("v(zero(5))", &[(0, 5741117721.969103, 0.0)]),
        ],
    );
}

#[test]
fn a_cmos_inverter_with_nqs_transient_matches_c() {
    let plots = plots(
        r"BSIM4 cmos inverter transient
vdd dd 0 1.0
vin in 0 pulse(0 1 0.1n 20p 20p 0.4n 1n)
mp out in dd dd pch l=45n w=1u ad=1e-13 as=1e-13 pd=2.2u ps=2.2u
mn out in 0 0 nch l=45n w=0.5u ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
cl out 0 2f
.model nch nmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=1 rbodymod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
+ trnqsmod=1
.model pch pmos level=54 version=4.8.3 capmod=2 igcmod=1 igbmod=1 rgatemod=0 rbodymod=0 rdsmod=1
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
+ rshg=0.4 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15
.tran 10p 1.5n
.end
",
    );
    let plot = &plots[plots.len() - 1];
    let expected: Expected<'_> = &[
        (
            "v(out)",
            &[
                (0, 0.5345552189351839, 0.0),
                (14, 0.5345552189352244, 0.0),
                (28, 0.6881989829820164, 0.0),
                (42, 0.6848541975292551, 0.0),
                (56, 0.6816645059686987, 0.0),
                (70, 0.5256532405825242, 0.0),
                (84, 0.5254800293524405, 0.0),
                (98, 0.5255318455853101, 0.0),
                (112, 0.525583106337206, 0.0),
                (126, 0.5256338702543647, 0.0),
                (140, 0.6792442954649991, 0.0),
                (154, 0.6763060748253992, 0.0),
                (168, 0.6734968653963557, 0.0),
            ],
        ),
        (
            "i(vdd)",
            &[
                (0, -1.697706920225377e-08, 0.0),
                (14, -1.6977069205336608e-08, 0.0),
                (28, -1.616629551341362e-07, 0.0),
                (42, -8.429209560841021e-08, 0.0),
                (56, -4.40328057894451e-08, 0.0),
                (70, -3.525680549199971e-05, 0.0),
                (84, 1.278386328665683e-08, 0.0),
                (98, -7.758964010686127e-09, 0.0),
                (112, -2.0260616057776867e-08, 0.0),
                (126, -2.73869921454061e-08, 0.0),
                (140, -1.6024645828527004e-07, 0.0),
                (154, -8.258990564371876e-08, 0.0),
                (168, -4.219509411775154e-08, 0.0),
            ],
        ),
    ];
    // C's accepted time points at those indices.
    let indices = [0, 14, 28, 42, 56, 70, 84, 98, 112, 126, 140, 154, 168];
    let times = [
        0.0,
        7.28e-11,
        1.5499999999999998e-10,
        2.95e-10,
        4.3500000000000026e-10,
        5.4e-10,
        6.549999999999996e-10,
        7.949999999999991e-10,
        9.349999999999987e-10,
        1.0749999999999983e-09,
        1.155e-09,
        1.2949999999999996e-09,
        1.434999999999999e-09,
    ];
    if EXACT {
        for (&index, &time) in indices.iter().zip(&times) {
            same(plot.value("time", index).unwrap().re, time, "time");
        }
        check(plot, expected);
        return;
    }
    // Elsewhere: compare on C's grid by interpolating the port's waveform.
    let grid: Vec<f64> = (0..)
        .map_while(|i| plot.value("time", i).map(|v| v.re))
        .collect();
    for (name, points) in expected {
        for (&(_, value, _), &time) in points.iter().zip(&times) {
            let k = grid.partition_point(|&t| t < time).clamp(1, grid.len() - 1);
            let (t0, t1) = (grid[k - 1], grid[k]);
            let (v0, v1) = (
                plot.value(name, k - 1).unwrap().re,
                plot.value(name, k).unwrap().re,
            );
            let at = v0 + (v1 - v0) * (time - t0) / (t1 - t0);
            assert!(
                (at - value).abs() <= 1e-3 * value.abs() + 1e-6,
                "{name} at {time:e}: {at:e} vs {value:e}"
            );
        }
    }
}

#[test]
fn physical_taylor_preserves_terminal_incidence_and_split_charge_histories()
-> Result<(), ngspice_rs::primitives::SpiceError> {
    use ngspice_rs::devices::{Circuit, ModelContext};
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for (cap, rgate, rbody, rds, gidl) in [
            (0, 0, 0, 0, 0),
            (1, 1, 1, 0, 1),
            (2, 2, 0, 1, 0),
            (2, 3, 2, 1, 1),
        ] {
            for (trnqs, xpart, acnqs, mult_i, mult_q) in [
                (0, 0.0, 0, 1, 1), // Original unscaled QS witness.
                (0, 0.0, 0, 2, 4),
                (1, 0.0, 0, 2, 4),
                (1, 0.5, 1, 2, 4),
                (1, 1.0, 0, 2, 4),
            ] {
                let text = format!(
                    "BSIM4 physical terminal incidence\nm1 d g s b nch l=1u w=10u nf=2 m=3 mult_i={mult_i} mult_q={mult_q} nrd=2 nrs=3 ad=10p as=12p pd=12u ps=14u\n.model nch {family} level=54 capmod={cap} trnqsmod={trnqs} acnqsmod={acnqs} xpart={xpart} rgatemod={rgate} rbodymod={rbody} rdsmod={rds} gidlmod={gidl} igcmod=1 igbmod=1 rsh=10 rshg=2 rsw=100 rdw=100 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15 cjs=1m cjd=2m cjsws=1n cjswd=1n cgdo=1n cgso=2n cgbo=1n agidl=2e-4 bgidl=2e8 cgidl=2e-4 egidl=0.1 agisl=2e-4 bgisl=2e8 cgisl=2e-4 egisl=0.1 alpha0=1e-8 beta0=0.1\n.end"
                );
                let deck = Parser::new()
                    .parse_deck(&parse_deck_text(Path::new("bsim4-physical.cir"), &text))?;
                let mut c = Circuit::from_netlist(&deck)?;
                c.finalize()?;
                verify_bsim_germ(&c, &ModelContext::default(), polarity)?;
                if trnqs != 0 {
                    verify_bsim_germ(
                        &c,
                        &ModelContext {
                            temperature: 75.,
                            ..ModelContext::default()
                        },
                        polarity,
                    )?;
                }
            }
        }
    }
    Ok(())
}

/// The augmented charge-deficit state is independent of the AC selector.
/// Each admitted time law must also assemble the instantaneous equations.
#[test]
fn physical_dae_admission_distinguishes_ac_and_transient_nqs()
-> Result<(), ngspice_rs::primitives::SpiceError> {
    use ngspice_rs::devices::Limit;
    use ngspice_rs::devices::{Circuit, ModelContext, TransientTiming};
    use ngspice_rs::maths::Vector;

    for transient_nqs in [0, 1] {
        for ac_nqs in [0, 1] {
            let text = format!(
                "BSIM4 physical capability\nvd d 0 0.5\nvg g 0 1.2\nm1 d g 0 0 mm l=1u w=10u\n.model mm nmos level=54 capmod=2 trnqsmod={transient_nqs} acnqsmod={ac_nqs}\n.end"
            );
            let deck = Parser::new()
                .parse_deck(&parse_deck_text(Path::new("bsim4-capability.cir"), &text))?;
            let mut circuit = Circuit::from_netlist(&deck)?;
            circuit.finalize()?;
            let run = circuit.prepare_run();
            let mut physical = run.prepare_physical_dae(
                &ModelContext::default(),
                TransientTiming::new(1e-6, 1e-3, 1e-6)?,
            )?;
            let mut state = Vector::zeros(circuit.unknown_count());
            for (name, value) in [("d", 0.5), ("g", 1.2)] {
                state.set(
                    circuit
                        .unknowns()
                        .node_row(circuit.nodes().get(name).unwrap())
                        .unwrap(),
                    value,
                )?;
            }
            let point = physical.evaluate(&state, 0., Limit::Right)?;
            if transient_nqs == 1 {
                let row = circuit
                    .unknowns()
                    .node_row(circuit.nodes().get("m1#charge").unwrap())
                    .unwrap();
                assert!(point.conductance.get(row, row) > 0.);
                assert!((point.capacitance.get(row, row) - 1e-9).abs() < 1e-23);
            } else {
                assert!(circuit.nodes().get("m1#charge").is_none());
            }
        }
    }
    Ok(())
}
