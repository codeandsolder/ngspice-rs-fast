//! Opt-in differential test of the BSIM3 DC core against C's `b3ask.c`
//! operating-point values. C supplies the converged internal bias, so this
//! isolates the load physics from solver wiring that does not exist yet.

use ngspice_conformance::arithmetic as oracle_math;

#[path = "support/bsim3_reference.rs"]
mod reference;

use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use std::fs;
use std::path::{Path, PathBuf};

use model_compact_intrinsic::bsim3v33::Bias;
use ngspice_rs::devices::bsim3;
use ngspice_rs::devices::{ModelContext, ModelResolver};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;

// `cbs`/`cbd` in the instance table are capacitances (`BSIM3_CBSB/CBDB`);
// the junction currents are `ibs`/`ibd` (`BSIM3_CBS/CBD`).
const ASKS: [&str; 13] = [
    "vth", "id", "gm", "gds", "gmbs", "vdsat", "vbs", "vgs", "vds", "ibs", "ibd", "gbs", "gbd",
];

fn parse_asks(log: &str) -> std::collections::BTreeMap<String, f64> {
    log.lines()
        .filter_map(|line| {
            let (name, value) = line.split_once(" = ")?;
            let name = name.trim().strip_prefix("@m1[")?.strip_suffix(']')?;
            Some((name.to_owned(), value.trim().parse().ok()?))
        })
        .collect()
}

struct Case {
    card: &'static str,
    instance: &'static str,
    temp: f64,
    /// Absolute gate and drain bias; the harness applies the model polarity.
    vgs: f64,
    vds: f64,
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; differential BSIM3 DC core comparison"]
fn dc_core_matches_c_at_c_converged_bias() {
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute());
    let cases = [
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 1.0,
            vds: 1.0,
        },
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 0.5,
            vds: 0.05,
        },
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 0.0,
            vds: 0.5,
        },
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 1.5,
            vds: 2.0,
        },
        Case {
            card: "",
            instance: "l=0.15u w=1u",
            temp: 27.,
            vgs: 1.2,
            vds: 0.8,
        },
        Case {
            card: "vth0=0.4 dvt0=1.5 dvt1=0.4 dvt2=0.05 dvt0w=0.1 dvt1w=2e6 dvt2w=-0.03 nlx=1e-8",
            instance: "l=0.18u w=0.4u",
            temp: 27.,
            vgs: 1.0,
            vds: 1.0,
        },
        Case {
            card: "mobmod=2 ua=1e-9 ub=1e-18 uc=1e-11",
            instance: "l=0.5u w=5u",
            temp: 27.,
            vgs: 1.0,
            vds: 1.0,
        },
        Case {
            card: "mobmod=3 ua=4.9e-10 ub=1e-18 uc=-3e-11",
            instance: "l=0.5u w=5u",
            temp: 27.,
            vgs: 1.0,
            vds: 0.5,
        },
        Case {
            card: "rsh=10 prwg=0.1 prwb=-0.05",
            instance: "l=1u w=10u nrd=2 nrs=3",
            temp: 27.,
            vgs: 1.2,
            vds: 0.4,
        },
        Case {
            card: "k1=0.6 k2=0.05 vbx=-1",
            instance: "l=0.35u w=2u",
            temp: 27.,
            vgs: 1.2,
            vds: 0.6,
        },
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 100.,
            vgs: 1.0,
            vds: 1.0,
        },
        Case {
            card: "tnom=50",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 1.0,
            vds: 1.0,
        },
        Case {
            card: "js=1e-5 jsw=1e-10 ijth=0.1",
            instance: "l=1u w=10u ad=2p as=1p pd=4u ps=3u",
            temp: 27.,
            vgs: 0.8,
            vds: 0.6,
        },
        Case {
            card: "ijth=0 js=1e-5",
            instance: "l=1u w=10u ad=2p as=1p pd=4u ps=3u",
            temp: 27.,
            vgs: 0.8,
            vds: 0.3,
        },
        Case {
            card: "pclm=0.2 pscbe1=4.24e8 pscbe2=1e-5 pdiblc1=0.39 pdiblc2=0.0086 pdiblcb=-0.5 pvag=0",
            instance: "l=0.25u w=1u",
            temp: 27.,
            vgs: 1.4,
            vds: 1.5,
        },
        Case {
            card: "",
            instance: "l=1u w=10u",
            temp: 27.,
            vgs: 0.9,
            vds: -0.5,
        },
    ];
    for (index, case) in cases.iter().enumerate() {
        let polarity = 1.0;
        let vgs = case.vgs * polarity;
        let vds = case.vds * polarity;
        run_case(&binary, index, case, vgs, vds, "nmos");
        run_case(&binary, index, case, -vgs, -vds, "pmos");
    }
}

fn run_case(binary: &Path, index: usize, case: &Case, vgs: f64, vds: f64, family: &str) {
    let model_card = format!(".model nn {family} level=8 {}", case.card);
    let deck = format!(
        "dcprobe\nvd d 0 {vds:e}\nvg g 0 {vgs:e}\nvs s 0 0\n\
         m1 d g s 0 nn {}\n{model_card}\n.options temp={} tnom=27\n\
         .control\nset numdgt=17\nop\nprint {}\nquit\n.endc\n.end\n",
        case.instance,
        case.temp,
        ASKS.map(|ask| format!("@m1[{ask}]")).join(" "),
    );
    let directory = Scratch::new("c-bsim3-dc-reference").unwrap();
    fs::write(directory.path().join("probe.cir"), &deck).unwrap();
    let output = run(
        binary,
        directory.path(),
        &["-b", "probe.cir"],
        ProcessLimits::ORACLE,
    )
    .unwrap();
    let log = String::from_utf8_lossy(&output.stdout).into_owned()
        + &String::from_utf8_lossy(&output.stderr);
    assert!(
        !log.contains("aborted") && !log.contains("Fatal error"),
        "case {index} {family}: {log}"
    );
    let asks = parse_asks(&log);
    assert_eq!(asks.len(), ASKS.len(), "case {index} {family}: {log}");

    let text = format!(
        "dcprobe\nm1 d g s 0 nn {}\n{model_card}\n.end\n",
        case.instance
    );
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("probe.cir"), &text))
        .unwrap();
    let resolver = ModelResolver::new(&netlist.models).unwrap();
    let resolved = resolver.resolve(&netlist.devices[0]).unwrap().unwrap();
    let params = bsim3::model_parameters(&resolved).unwrap();
    let context = ModelContext::new(case.temp, 27.);
    let prepared = params
        .physical_model(&context)
        .unwrap()
        .prepare_occurrence(&netlist.devices[0])
        .unwrap();
    let bias = Bias {
        vbs: asks["vbs"],
        vgs: asks["vgs"],
        vds: asks["vds"],
    };
    let result = prepared.evaluate(bias, context.gmin).unwrap().dc;

    let compare = |name: &str, rust: f64| {
        let c = asks[name];
        let tolerance = oracle_math::product_add(1e-9, c.abs().max(rust.abs()), 1e-16);
        assert!(
            (rust - c).abs() <= tolerance,
            "case {index} {family} {name}: Rust {rust:.12e} C {c:.12e} (diff {:.3e})",
            (rust - c).abs()
        );
    };
    compare("vth", result.von);
    compare("id", result.ids);
    compare("gm", result.gm);
    compare("gds", result.gds);
    // The native body clamp retains the derivative of a discarded smoothing
    // branch. Independently differentiate the current at its intrinsic bias.
    let [body] = reference::BodyProbe {
        binary,
        model: &model_card,
        instance: case.instance,
        temperature: case.temp,
        polarity: prepared.setup().polarity,
        bias,
    }
    .derivatives(["id"], 1e-17);
    let bound = oracle_math::product_add(2e-6, body.abs().max(result.gmbs.abs()), 1e-15);
    assert!(
        (result.gmbs - body).abs() <= bound,
        "case {index} {family}: gmbs physical {:.12e}, independent C current derivative {body:.12e}, raw C ask {:.12e}",
        result.gmbs,
        asks["gmbs"]
    );
    compare("vdsat", result.vdsat);
    compare("ibs", result.cbs);
    compare("ibd", result.cbd);
    compare("gbs", result.gbs);
    compare("gbd", result.gbd);
}
