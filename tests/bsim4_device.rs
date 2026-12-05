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

use ngspice_conformance::arithmetic as oracle_math;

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
            (actual - expected).abs() <= oracle_math::product_add(1e-9, expected.abs(), 1e-30),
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
            ("v(d)", &[(0, 0.999_978_464_811_956, 0.0)]),
            ("v(m1#gate)", &[(0, 0.699_999_622_060_779, 0.0)]),
            ("v(m1#body)", &[(0, -0.099_999_999_997_734_29, 0.0)]),
            ("v(m1#dbody)", &[(0, -0.099_999_999_990_616_84, 0.0)]),
            ("i(vdd)", &[(0, -2.153_518_804_406_083_5e-08, 0.0)]),
            ("i(vg)", &[(0, -1.446_195_998_511_257e-07, 0.0)]),
            ("i(vb)", &[(0, 1.204_238_098_129_195_6e-12, 0.0)]),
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
                    (0, -1.729_138_553_784_728e-11, 0.0),
                    (1, -4.144_328_910_914_945e-12, 0.0),
                    (2, 2.001_112_527_186_142_6e-13, 0.0),
                    (3, 8.379_978_052_419_516e-13, 0.0),
                    (4, 6.552_170_545_495_685e-13, 0.0),
                    (5, 3.442_311_823_716_816e-12, 0.0),
                    (6, 1.129_619_631_438_718_8e-11, 0.0),
                    (7, 2.978_466_971_040_495_3e-11, 0.0),
                    (8, 6.941_328_794_669_97e-11, 0.0),
                    (9, 1.494_524_378_914_480_6e-10, 0.0),
                    (10, 3.045_421_074_208_558e-10, 0.0),
                    (11, 5.959_515_967_649_588e-10, 0.0),
                    (12, -5.579_145_161_538_575e-10, 0.0),
                    (13, -2.786_304_514_810_051e-10, 0.0),
                    (14, -1.358_770_627_640_722_4e-10, 0.0),
                    (15, -6.603_967_024_402_042e-11, 0.0),
                    (16, -3.402_953_212_462_444e-11, 0.0),
                    (17, -2.081_051_485_040_385e-11, 0.0),
                    (18, -1.629_505_925_430_257e-11, 0.0),
                    (19, -1.524_164_927_143_619_3e-11, 0.0),
                    (20, -1.440_803_002_393_672_7e-11, 0.0),
                    (21, -9.125_276_523_372_761e-12, 0.0),
                    (22, 4.882_288_253_061_725e-12, 0.0),
                    (23, 3.862_488_841_095_434e-11, 0.0),
                    (24, -7.125_027_399_479_554e-09, 0.0),
                    (25, -3.602_135_220_459_95e-09, 0.0),
                    (26, -1.266_382_861_582_551_2e-09, 0.0),
                    (27, 1.078_790_315_431_189_2e-09, 0.0),
                    (28, 4.865_965_707_487_22e-09, 0.0),
                    (29, 1.279_213_320_062_181_9e-08, 0.0),
                    (30, 3.057_096_952_653_911_5e-08, 0.0),
                    (31, 7.043_913_697_819_167e-08, 0.0),
                    (32, 1.580_247_630_740_285_6e-07, 0.0),
                    (33, 3.454_980_497_385_697e-07, 0.0),
                    (34, 7.364_305_477_632_87e-07, 0.0),
                    (35, 1.531_467_848_634_532e-06, 0.0),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, 6.760_152_965_962_237e-11, 0.0),
                    (1, 5.455_459_150_196_398e-11, 0.0),
                    (2, 5.031_015_384_434_01e-11, 0.0),
                    (3, 4.977_226_743_242_644e-11, 0.0),
                    (4, 5.005_504_840_830_58e-11, 0.0),
                    (5, 4.736_795_418_996_878e-11, 0.0),
                    (6, 3.961_407_104_813_539e-11, 0.0),
                    (7, 2.122_560_095_466_787e-11, 0.0),
                    (8, -1.830_300_918_467_102e-11, 0.0),
                    (9, -9.824_213_922_303_73e-11, 0.0),
                    (10, -2.532_317_596_010_416e-10, 0.0),
                    (11, -5.445_411_268_722_057e-10, 0.0),
                    (12, 1.115_829_526_692_105e-09, 0.0),
                    (13, 8.364_390_568_565_16e-10, 0.0),
                    (14, 6.937_661_999_008_063e-10, 0.0),
                    (15, 6.240_340_903_628_157e-10, 0.0),
                    (16, 5.921_495_762_213_897e-10, 0.0),
                    (17, 5.790_984_450_142_51e-10, 0.0),
                    (18, 5.748_516_732_650_395e-10, 0.0),
                    (19, 5.743_124_984_472_963e-10, 0.0),
                    (20, 5.745_946_494_913_676e-10, 0.0),
                    (21, 5.719_073_774_857_346e-10, 0.0),
                    (22, 5.641_536_502_223_877e-10, 0.0),
                    (23, 5.457_655_991_429_84e-10, 0.0),
                    (24, 1.425_005_900_118_618e-08, 0.0),
                    (25, 1.111_678_743_116_858e-08, 0.0),
                    (26, 9.358_287_323_147_123e-09, 0.0),
                    (27, 8.385_754_489_172_323e-09, 0.0),
                    (28, 7.858_456_798_548_533e-09, 0.0),
                    (29, 7.579_721_122_281_95e-09, 0.0),
                    (30, 7.437_257_175_986_428e-09, 0.0),
                    (31, 7.367_871_555_952_855e-09, 0.0),
                    (32, 7.336_677_316_483_83e-09, 0.0),
                    (33, 7.324_943_198_345_838e-09, 0.0),
                    (34, 7.323_041_807_370_865e-09, 0.0),
                    (35, 7.326_342_571_111_34e-09, 0.0),
                ],
            ),
            (
                "i(vb)",
                &[
                    (0, -3.301_875_858_392_781e-11, 0.0),
                    (1, -3.311_887_714_798_285e-11, 0.0),
                    (2, -3.321_887_962_981_783e-11, 0.0),
                    (3, -3.331_887_968_173_078e-11, 0.0),
                    (4, -3.341_887_968_282_854e-11, 0.0),
                    (5, -3.351_887_968_262_554e-11, 0.0),
                    (6, -3.361_887_968_198_996e-11, 0.0),
                    (7, -3.371_887_968_049_259e-11, 0.0),
                    (8, -3.381_887_967_728_263e-11, 0.0),
                    (9, -3.391_887_967_079_998e-11, 0.0),
                    (10, -3.401_887_965_824_36e-11, 0.0),
                    (11, -3.411_887_963_501_68e-11, 0.0),
                    (12, -4.943_843_892_726_576e-16, 0.0),
                    (13, -1.006_129_370_386_047e-13, 0.0),
                    (14, -2.006_154_126_476_997e-13, 0.0),
                    (15, -3.006_154_612_683_409e-13, 0.0),
                    (16, -4.006_154_608_214_966e-13, 0.0),
                    (17, -5.006_154_604_310_514e-13, 0.0),
                    (18, -6.006_154_610_153_434e-13, 0.0),
                    (19, -7.006_154_632_540_089e-13, 0.0),
                    (20, -8.006_154_694_230_045e-13, 0.0),
                    (21, -9.006_154_858_205_215e-13, 0.0),
                    (22, -1.000_616_364_613_26e-12, 0.0),
                    (23, -1.100_663_850_233_475e-12, 0.0),
                    (24, -4.202_227_077_768_134e-15, 0.0),
                    (25, -1.043_210_277_368_787e-13, 0.0),
                    (26, -2.043_247_787_886_637e-13, 0.0),
                    (27, -3.043_289_540_114_704e-13, 0.0),
                    (28, -4.043_410_915_120_413e-13, 0.0),
                    (29, -5.043_749_452_485_619e-13, 0.0),
                    (30, -6.044_653_936_557_579e-13, 0.0),
                    (31, -7.046_973_299_879_858e-13, 0.0),
                    (32, -8.052_678_236_944_765e-13, 0.0),
                    (33, -9.066_130_750_756_79e-13, 0.0),
                    (34, -1.059_090_236_175_722e-12, 0.0),
                    (35, -3.361_330_744_389_495e-12, 0.0),
                ],
            ),
            (
                "i(vs)",
                &[
                    (0, -1.729_138_553_784_728e-11, 0.0),
                    (1, -1.729_138_544_306_618e-11, 0.0),
                    (2, -1.729_138_546_724_089e-11, 0.0),
                    (3, -1.729_138_555_593_761e-11, 0.0),
                    (4, -1.729_138_578_002_683e-11, 0.0),
                    (5, -1.729_138_633_106_006e-11, 0.0),
                    (6, -1.729_138_768_053_262e-11, 0.0),
                    (7, -1.729_139_098_458_023e-11, 0.0),
                    (8, -1.729_139_908_474_605e-11, 0.0),
                    (9, -1.729_141_899_761_079e-11, 0.0),
                    (10, -1.729_146_816_157_063e-11, 0.0),
                    (11, -1.729_159_025_773_628e-11, 0.0),
                    (12, -5.579_145_161_538_582e-10, 0.0),
                    (13, -5.577_079_924_384_723e-10, 0.0),
                    (14, -5.576_885_217_240_863e-10, 0.0),
                    (15, -5.576_938_046_575_269e-10, 0.0),
                    (16, -5.577_194_286_359_438e-10, 0.0),
                    (17, -5.577_873_147_034_161e-10, 0.0),
                    (18, -5.579_559_985_497_216e-10, 0.0),
                    (19, -5.583_702_337_126_061e-10, 0.0),
                    (20, -5.593_860_039_980_079e-10, 0.0),
                    (21, -5.618_814_854_765_414e-10, 0.0),
                    (22, -5.680_353_221_108_362e-10, 0.0),
                    (23, -5.832_898_237_037_049e-10, 0.0),
                    (24, -7.125_027_399_479_548e-09, 0.0),
                    (25, -7.514_547_889_680_893e-09, 0.0),
                    (26, -8.091_700_136_785_783e-09, 0.0),
                    (27, -9.464_240_475_649_5e-09, 0.0),
                    (28, -1.272_401_816_494_424e-08, 0.0),
                    (29, -2.037_134_994_795_852e-08, 0.0),
                    (30, -3.800_762_223_713_189e-08, 0.0),
                    (31, -7.780_630_383_681_454e-08, 0.0),
                    (32, -1.653_606_351_226_887e-07, 0.0),
                    (33, -3.528_220_863_238_405e-07, 0.0),
                    (34, -7.437_525_304_804_217e-07, 0.0),
                    (35, -1.538_790_829_874_899e-06, 0.0),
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
                    (0, -0.000_874_076_208_159_625_9, 9.666_430_974_013_617e-10),
                    (1, -0.000_874_076_208_159_485_7, 3.056_793_872_268_286_2e-09),
                    (2, -0.000_874_076_208_158_085_6, 9.666_430_974_013_372e-09),
                    (3, -0.000_874_076_208_144_084, 3.056_793_872_267_503e-08),
                    (4, -0.000_874_076_208_004_066_3, 9.666_430_973_988_59e-08),
                    (5, -0.000_874_076_206_603_888_4, 3.056_793_872_189_125_6e-07),
                    (6, -0.000_874_076_192_602_109_4, 9.666_430_971_510_043e-07),
                    (7, -0.000_874_076_052_584_320_5, 3.056_793_864_351_272e-06),
                    (8, -0.000_874_074_652_406_467_4, 9.666_430_723_655_35e-06),
                    (9, -0.000_874_060_650_631_524_2, 3.056_793_080_566_1e-05),
                    (10, -0.000_873_920_633_241_065_5, 9.666_405_938_250_336e-05),
                    (
                        11,
                        -0.000_872_520_495_232_687_4,
                        0.000_305_671_470_407_849_54,
                    ),
                    (
                        12,
                        -0.000_858_522_703_841_362_4,
                        0.000_966_392_803_937_606_1,
                    ),
                    (
                        13,
                        -0.000_718_902_733_151_807_1,
                        0.003_048_897_297_715_326_4,
                    ),
                    (14, 0.000_642_405_300_245_558, 0.009_422_392_461_270_496),
                    (15, 0.011_483_313_202_430_536, 0.024_279_425_926_699_034),
                    (16, 0.042_465_806_662_443_796, 0.026_920_027_669_426_153),
                ],
            ),
            (
                "v(m1#gate)",
                &[
                    (0, 0.999_997_909_788_349, -7.410_286_765_916_135e-12),
                    (1, 0.999_997_909_788_349, -2.343_338_429_529_798_4e-11),
                    (2, 0.999_997_909_788_349, -7.410_286_765_916_132e-11),
                    (3, 0.999_997_909_788_349, -2.343_338_429_529_786_4e-10),
                    (4, 0.999_997_909_788_348_9, -7.410_286_765_915_75e-10),
                    (5, 0.999_997_909_788_348_7, -2.343_338_429_528_574e-09),
                    (6, 0.999_997_909_788_346_6, -7.410_286_765_877_412e-09),
                    (7, 0.999_997_909_788_324_4, -2.343_338_429_407_337_7e-08),
                    (8, 0.999_997_909_788_102_9, -7.410_286_762_043_559e-08),
                    (9, 0.999_997_909_785_887_8, -2.343_338_417_283_634_6e-07),
                    (10, 0.999_997_909_763_735_3, -7.410_286_378_659_29e-07),
                    (11, 0.999_997_909_542_215_7, -2.343_337_204_944_658e-06),
                    (12, 0.999_997_907_327_576, -7.410_248_050_156_898e-06),
                    (13, 0.999_997_885_236_545_2, -2.343_216_284_155_794_8e-05),
                    (14, 0.999_997_669_723_270_8, -7.406_511_941_378_693e-05),
                    (15, 0.999_995_943_389_296_2, -0.000_233_361_123_703_057_42),
                    (16, 0.999_990_656_369_987_1, -0.000_730_240_208_358_531),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, -7.998_258_868_546_77e-07, -2.835_568_915_529_134_6e-12),
                    (1, -7.998_258_868_546_77e-07, -8.966_856_235_445_66e-12),
                    (2, -7.998_258_868_546_77e-07, -2.835_568_915_529_133_3e-11),
                    (3, -7.998_258_868_546_77e-07, -8.966_856_235_445_614e-11),
                    (4, -7.998_258_869_101_882e-07, -2.835_568_915_528_987e-10),
                    (5, -7.998_258_869_656_993e-07, -8.966_856_235_440_976e-10),
                    (6, -7.998_258_877_983_666e-07, -2.835_568_915_514_317e-09),
                    (7, -7.998_258_962_915_727e-07, -8.966_856_234_977_062e-09),
                    (8, -7.998_259_810_571_007e-07, -2.835_568_914_047_281e-08),
                    (9, -7.998_268_286_568_688e-07, -8.966_856_188_585_34e-08),
                    (10, -7.998_353_053_761_953e-07, -2.835_568_767_344_117e-07),
                    (11, -7.999_200_705_155_474e-07, -8.966_851_549_533_134e-07),
                    (12, -8.007_675_091_903_366e-07, -2.835_554_100_825_344_6e-06),
                    (13, -8.092_207_097_187_831e-07, -8.966_388_842_432_892e-06),
                    (14, -8.916_875_239_295_408e-07, -2.834_124_467_364_296_8e-05),
                    (15, -1.552_274_503_990_869_2e-06, -8.929_634_835_576_18e-05),
                    (16, -3.575_368_627_384_279e-06, -0.000_279_428_651_157_601_3),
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
                    (0, 4.200_435_751_019_782e-09, 0.0),
                    (1, 4.112_908_610_305_432e-09, 0.0),
                    (2, 4.084_839_805_134_725e-09, 0.0),
                    (3, 4.075_923_442_293_437e-09, 0.0),
                    (4, 4.073_099_778_680_535_4e-09, 0.0),
                    (5, 4.072_206_450_326_877_4e-09, 0.0),
                    (6, 4.071_923_913_850_702e-09, 0.0),
                    (7, 4.071_834_559_298_044e-09, 0.0),
                    (8, 4.071_806_256_559_703e-09, 0.0),
                    (9, 4.071_796_847_010_667e-09, 0.0),
                    (10, 4.071_789_277_492_136e-09, 0.0),
                    (11, 4.071_740_945_178_458e-09, 0.0),
                    (12, 4.071_266_365_882_909e-09, 0.0),
                    (13, 4.066_532_409_921_632e-09, 0.0),
                    (14, 4.020_084_603_914_306e-09, 0.0),
                ],
            ),
            (
                "inoise_spectrum",
                &[
                    (0, 4.805_571_541_480_647e-06, 0.0),
                    (1, 4.705_434_802_922_621e-06, 0.0),
                    (2, 4.673_322_264_991_965_5e-06, 0.0),
                    (3, 4.663_121_363_817_155e-06, 0.0),
                    (4, 4.659_890_884_198_699e-06, 0.0),
                    (5, 4.658_868_609_556_773e-06, 0.0),
                    (6, 4.658_542_880_235_422e-06, 0.0),
                    (7, 4.658_415_761_185_432_5e-06, 0.0),
                    (8, 4.658_134_487_944_534e-06, 0.0),
                    (9, 4.655_636_989_427_205e-06, 0.0),
                    (10, 4.630_978_177_859_517_5e-06, 0.0),
                    (11, 4.404_193_705_020_654e-06, 0.0),
                    (12, 3.149_520_027_188_701e-06, 0.0),
                    (13, 1.298_172_130_853_297e-06, 0.0),
                    (14, 4.256_640_499_224_32e-07, 0.0),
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
                    (0, 3.663_857_290_598_721e-08, 0.0),
                    (1, 2.087_662_450_580_84e-08, 0.0),
                    (2, 1.221_297_145_599_499_3e-08, 0.0),
                    (3, 7.648_628_269_294_776e-09, 0.0),
                    (4, 5.462_035_930_368_48e-09, 0.0),
                    (5, 4.557_227_311_191_266e-09, 0.0),
                    (6, 4.231_022_686_308_204e-09, 0.0),
                    (7, 4.122_499_406_774_636e-09, 0.0),
                    (8, 4.087_581_704_540_642e-09, 0.0),
                    (9, 4.076_477_053_052_454e-09, 0.0),
                    (10, 4.072_954_558_859_861e-09, 0.0),
                    (11, 4.071_794_078_405_971e-09, 0.0),
                    (12, 4.070_967_782_753_839_4e-09, 0.0),
                    (13, 4.066_123_076_595_089e-09, 0.0),
                    (14, 4.019_645_216_165_719e-09, 0.0),
                ],
            ),
            (
                "inoise_spectrum",
                &[
                    (0, 4.191_690_903_371_87e-05, 0.0),
                    (1, 2.388_421_548_464_289_6e-05, 0.0),
                    (2, 1.397_243_322_865_884e-05, 0.0),
                    (3, 8.750_527_921_195_575e-06, 0.0),
                    (4, 6.248_924_117_772_306e-06, 0.0),
                    (5, 5.213_763_969_412_587e-06, 0.0),
                    (6, 4.840_562_109_810_169e-06, 0.0),
                    (7, 4.716_379_295_947_439e-06, 0.0),
                    (8, 4.676_181_554_448_351e-06, 0.0),
                    (9, 4.660_988_273_193_31e-06, 0.0),
                    (10, 4.632_303_490_201_890_6e-06, 0.0),
                    (11, 4.404_251_176_512_405e-06, 0.0),
                    (12, 3.149_289_044_133_240_5e-06, 0.0),
                    (13, 1.298_041_458_067_940_4e-06, 0.0),
                    (14, 4.256_175_256_357_620_6e-07, 0.0),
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
                    (0, 0.999_988_505_649_341_9, 0.0),
                    (1, 0.999_972_868_440_810_9, 0.0),
                    (2, 0.999_954_028_873_283_2, 0.0),
                    (3, 0.999_932_497_706_174_1, 0.0),
                ],
            ),
            (
                "i(vdd)",
                &[
                    (0, -1.149_435_065_813_005_1e-08, 0.0),
                    (1, -2.713_155_918_898_993_4e-08, 0.0),
                    (2, -4.597_112_671_675_223e-08, 0.0),
                    (3, -6.750_229_382_596_93e-08, 0.0),
                ],
            ),
            (
                "i(vb)",
                &[
                    (0, 1.202_395_821_797_708_2e-12, 0.0),
                    (1, 1.205_219_951_616_598_5e-12, 0.0),
                    (2, 1.208_342_453_873_356_7e-12, 0.0),
                    (3, 1.211_742_511_886_271_2e-12, 0.0),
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
                    (0, 0.438_095_271_114_590_8, 0.0),
                    (1, 0.441_472_820_146_505_2, 0.0),
                    (2, 0.444_665_831_444_682_2, 0.0),
                    (3, 0.447_692_766_387_164_4, 0.0),
                    (4, 0.450_573_074_913_553_3, 0.0),
                    (5, 0.425_289_278_356_256_5, 0.0),
                    (6, 0.429_234_400_392_684_8, 0.0),
                    (7, 0.433_001_148_369_692_5, 0.0),
                    (8, 0.436_613_722_203_610_6, 0.0),
                    (9, 0.440_092_180_778_470_6, 0.0),
                    (10, 0.443_453_386_823_872_6, 0.0),
                    (11, 0.446_711_466_768_791_7, 0.0),
                ],
            ),
            (
                "i(vdd)",
                &[
                    (0, -0.000_561_904_728_885_409_3, 0.0),
                    (1, -0.000_558_527_179_853_494_8, 0.0),
                    (2, -0.000_555_334_168_555_317_8, 0.0),
                    (3, -0.000_552_307_233_612_835_6, 0.0),
                    (4, -0.000_549_426_925_086_446_8, 0.0),
                    (5, -0.000_574_710_721_643_743_4, 0.0),
                    (6, -0.000_570_765_599_607_315_2, 0.0),
                    (7, -0.000_566_998_851_630_307_5, 0.0),
                    (8, -0.000_563_386_277_796_389_3, 0.0),
                    (9, -0.000_559_907_819_221_529_4, 0.0),
                    (10, -0.000_556_546_613_176_127_5, 0.0),
                    (11, -0.000_553_288_533_231_208_3, 0.0),
                ],
            ),
            (
                "i(vg)",
                &[
                    (0, -8.409_016_333_255_082e-08, 0.0),
                    (1, -8.427_241_837_694_055e-08, 0.0),
                    (2, -8.445_941_895_862_674e-08, 0.0),
                    (3, -8.465_018_486_170_095e-08, 0.0),
                    (4, -8.484_372_993_056_155e-08, 0.0),
                    (5, -8.395_422_051_998_835e-08, 0.0),
                    (6, -8.415_065_311_240_255e-08, 0.0),
                    (7, -8.435_081_316_759_963e-08, 0.0),
                    (8, -8.455_296_302_001_258e-08, 0.0),
                    (9, -8.475_555_873_799_223e-08, 0.0),
                    (10, -8.495_722_392_254_379e-08, 0.0),
                    (11, -8.515_673_616_260_6e-08, 0.0),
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
            ("v(pole(1))", &[(0, -6_053_252_430_954_828.0, 0.0)]),
            ("v(pole(2))", &[(0, -355_301_868_561_303.2, 0.0)]),
            ("v(pole(3))", &[(0, -225_166_097_544_243.75, 0.0)]),
            ("v(pole(4))", &[(0, -390_446_593_718.647_9, 0.0)]),
            ("v(zero(1))", &[(0, -6_470_157_081_859_989.0, 0.0)]),
            ("v(zero(2))", &[(0, -898_737_738_135_737.0, 0.0)]),
            ("v(zero(3))", &[(0, -224_801_883_793_448.03, 0.0)]),
            ("v(zero(4))", &[(0, -14_569_335_743_777.86, 0.0)]),
            ("v(zero(5))", &[(0, 5_741_117_721.969_103, 0.0)]),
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
                (0, 0.534_555_218_935_183_9, 0.0),
                (14, 0.534_555_218_935_224_4, 0.0),
                (28, 0.688_198_982_982_016_4, 0.0),
                (42, 0.684_854_197_529_255_1, 0.0),
                (56, 0.681_664_505_968_698_7, 0.0),
                (70, 0.525_653_240_582_524_2, 0.0),
                (84, 0.525_480_029_352_440_5, 0.0),
                (98, 0.525_531_845_585_310_1, 0.0),
                (112, 0.525_583_106_337_206, 0.0),
                (126, 0.525_633_870_254_364_7, 0.0),
                (140, 0.679_244_295_464_999_1, 0.0),
                (154, 0.676_306_074_825_399_2, 0.0),
                (168, 0.673_496_865_396_355_7, 0.0),
            ],
        ),
        (
            "i(vdd)",
            &[
                (0, -1.697_706_920_225_377e-08, 0.0),
                (14, -1.697_706_920_533_660_8e-08, 0.0),
                (28, -1.616_629_551_341_362e-07, 0.0),
                (42, -8.429_209_560_841_021e-08, 0.0),
                (56, -4.403_280_578_944_51e-08, 0.0),
                (70, -3.525_680_549_199_971e-05, 0.0),
                (84, 1.278_386_328_665_683e-08, 0.0),
                (98, -7.758_964_010_686_127e-09, 0.0),
                (112, -2.026_061_605_777_686_7e-08, 0.0),
                (126, -2.738_699_214_540_61e-08, 0.0),
                (140, -1.602_464_582_852_700_4e-07, 0.0),
                (154, -8.258_990_564_371_876e-08, 0.0),
                (168, -4.219_509_411_775_154e-08, 0.0),
            ],
        ),
    ];
    // C's accepted time points at those indices.
    let indices = [0, 14, 28, 42, 56, 70, 84, 98, 112, 126, 140, 154, 168];
    let times = [
        0.0,
        7.28e-11,
        1.549_999_999_999_999_8e-10,
        2.95e-10,
        4.350_000_000_000_002_6e-10,
        5.4e-10,
        6.549_999_999_999_996e-10,
        7.949_999_999_999_991e-10,
        9.349_999_999_999_987e-10,
        1.074_999_999_999_998_3e-09,
        1.155e-09,
        1.294_999_999_999_999_6e-09,
        1.434_999_999_999_999e-09,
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
                (at - value).abs() <= oracle_math::product_add(1e-3, value.abs(), 1e-6),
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
