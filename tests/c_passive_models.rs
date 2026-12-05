//! Opt-in C effective-value queries plus production DC/AC conformance.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_conformance::ngspice::Scratch;
use ngspice_conformance::process::{ProcessLimits, run};
use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RawFile};
use ngspice_rs::devices::{Circuit, ModelResolver};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::AnalysisKind;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

const PROBE: &str = include_str!("../conformance/parser/passive_elaboration.cir");
fn run_probe(scratch: &Scratch, text: &str) -> String {
    fs::write(scratch.path().join("probe.cir"), text).unwrap();
    let binary = PathBuf::from(std::env::var_os("NGSPICE_BIN").expect("set NGSPICE_BIN"));
    assert!(binary.is_absolute(), "NGSPICE_BIN must be absolute");
    let result = run(
        binary,
        scratch.path(),
        &["-b", "probe.cir"],
        ProcessLimits::ORACLE,
    )
    .unwrap();
    let stdout = String::from_utf8(result.stdout).unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stdout}\n{stderr}");
    assert!(
        !stderr.to_lowercase().contains("error"),
        "{stdout}\n{stderr}"
    );
    stdout
}
fn close(got: f64, want: f64, relative: f64, absolute: f64) {
    assert!(
        got.is_finite()
            && want.is_finite()
            && (got - want).abs() <= oracle_math::product_add(relative, want.abs(), absolute),
        "Rust {got} != C {want}"
    );
}
fn compare(got: &Plot, want: &Plot, ac: bool) {
    assert_eq!(got.point_count(), want.point_count());
    assert_eq!(got.variable_count(), want.variable_count());
    for var in want.variables() {
        for point in 0..want.point_count() {
            let a = got.value(&var.name, point).unwrap();
            let b = want.value(&var.name, point).unwrap();
            let (rtol, atol) = if ac { (1e-10, 1e-12) } else { (1e-12, 1e-15) };
            close(a.re, b.re, rtol, atol);
            close(a.im, b.im, rtol, atol);
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; validates bounded passive effective values against C setup"]
fn passive_effective_geometry_temperature_and_precedence_match_c() {
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("passive_elaboration.cir"),
            PROBE,
        ))
        .unwrap();
    let resolver = ModelResolver::new(&n.models).unwrap();
    for context in [
        AnalysisContext::default(),
        AnalysisContext {
            temperature: 77.0,
            nominal_temperature: 22.0,
            ..Default::default()
        },
    ] {
        let mut expected = BTreeMap::new();
        let mut lets = String::new();
        for instance in &n.devices {
            if instance.model.is_none() {
                continue;
            }
            let model = resolver.resolve(instance).unwrap().unwrap();
            let value = model
                .passive_parameters(instance, 1.)
                .unwrap()
                .effective_value(&context.model_context())
                .unwrap();
            let name = format!("got_{}", instance.name);
            let expression = match instance.designator {
                'r' => format!("1/@{}[i]", instance.name), // V=1; resistance query is unadjusted.
                'c' => format!("@{}[capacitance]", instance.name), // CAPask includes M.
                _ => format!("@{}[inductance]/@{}[m]", instance.name, instance.name), // INDask excludes M.
            };
            std::fmt::Write::write_fmt(&mut lets, format_args!("let {name} = {expression}\n"))
                .expect("writing to a String succeeds");
            expected.insert(name, value);
        }
        // Independent physical checks avoid hiding a mirrored formula bug.
        close(expected["got_rgeom"], 156.0, 1e-12, 1e-24);
        close(expected["got_cmodel"], 6.144e-6, 1e-12, 1e-24);
        close(expected["got_lmodel"], 9.216e-3, 1e-12, 1e-24);
        let queries = expected.keys().cloned().collect::<Vec<_>>().join(" ");
        let script = format!(
            ".options temp={} tnom={}\n.control\nset numdgt=17\nop\n{lets}print {queries}\nquit\n.endc\n.end\n",
            context.temperature, context.nominal_temperature
        );
        let scratch = Scratch::new("c-passive-models").unwrap();
        let output = run_probe(&scratch, &PROBE.replace(".end\n", &script));
        let mut actual = BTreeMap::new();
        for line in output.lines() {
            if let Some((name, value)) = line.split_once(" = ")
                && name.starts_with("got_")
            {
                actual.insert(name.to_owned(), value.trim().parse::<f64>().unwrap());
            }
        }
        assert_eq!(actual.len(), expected.len(), "{output}");
        for (name, value) in expected {
            close(value, actual[&name], 1e-12, 1e-24);
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compares production passive-model DC and complex AC with live C"]
fn passive_model_production_dc_ac_matches_c() {
    let body = "v1 in 0 1 ac 1\nr1 in out rm m=2 scale=3\nc1 out 0 cm l=4u w=2u m=2\nl1 out mid lm m=2\nr2 mid 0 1k\n.model rm r(rsh=100 l=6u defw=2u tc1=0.001)\n.model cm c(cj=1meg cjsw=1m tc1=0.002)\n.model lm l(ind=1 tc1=0.003)";
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("passive-response.cir"),
            &format!("responses\n{body}\n.end\n"),
        ))
        .unwrap();
    for context in [
        AnalysisContext::default(),
        AnalysisContext {
            temperature: 77.0,
            nominal_temperature: 22.0,
            ..Default::default()
        },
    ] {
        for (kind, args, command) in [
            (AnalysisKind::OperatingPoint, vec![], "op"),
            (
                AnalysisKind::Ac,
                vec!["dec", "3", "1", "1000"],
                "ac dec 3 1 1000",
            ),
        ] {
            let mut circuit =
                Circuit::from_netlist_with_context(&n, &context.model_context()).unwrap();
            let got = AnalysisInput::with_arguments(kind, args)
                .resolve()
                .and_then(|plan| plan.run(&mut circuit, &context))
                .unwrap();
            let text = format!(
                "responses\n{body}\n.options temp={} tnom={}\n.control\nset filetype=ascii\nset numdgt=17\n{command}\nwrite response.raw\nquit\n.endc\n.end\n",
                context.temperature, context.nominal_temperature
            );
            let scratch = Scratch::new("c-passive-models").unwrap();
            run_probe(&scratch, &text);
            let raw = fs::read_to_string(scratch.path().join("response.raw")).unwrap();
            let raw = RawFile::parse(&raw).unwrap();
            assert_eq!(raw.plots.len(), 1);
            compare(&got, &raw.plots[0].plot, kind == AnalysisKind::Ac);
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compares exponential TC, DTEMP, AC resistance, dielectric and coil geometry with C"]
fn expanded_model_passive_inputs_match_c() {
    let body = "v1 in 0 1 ac 1\nr1 in out rm m=1.7 scale=1.13 dtemp=12 ac=330\nc1 out 0 cm l=30u w=12u m=2.3 scale=0.77 dtemp=4\nl1 out mid lm nt=31 m=2.1 temp=55 dtemp=100\nr2 mid 0 1k\n.model rm r(r=271 tce=0.3 tc1=0.9 tnom=19)\n.model cm c(di=4.7 thick=20n del=0.1u cjsw=1n tc1=0.001 tc2=0.000013)\n.model lm l(dia=7.3m length=11.9m nt=19 mu=2.1 tc1=0.001 tc2=0.00002)";
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("expanded-passives.cir"),
            &format!("responses\n{body}\n.end\n"),
        ))
        .unwrap();
    for context in [
        AnalysisContext::default(),
        AnalysisContext {
            temperature: 77.0,
            nominal_temperature: 22.0,
            ..Default::default()
        },
    ] {
        for (kind, args, command) in [
            (AnalysisKind::OperatingPoint, vec![], "op"),
            (
                AnalysisKind::Ac,
                vec!["dec", "3", "10", "1meg"],
                "ac dec 3 10 1meg",
            ),
        ] {
            let mut circuit =
                Circuit::from_netlist_with_context(&n, &context.model_context()).unwrap();
            let got = AnalysisInput::with_arguments(kind, args)
                .resolve()
                .unwrap()
                .run(&mut circuit, &context)
                .unwrap();
            let text = format!(
                "responses\n{body}\n.options temp={} tnom={}\n.control\nset filetype=ascii\nset numdgt=17\n{command}\nwrite response.raw\nquit\n.endc\n.end\n",
                context.temperature, context.nominal_temperature
            );
            let scratch = Scratch::new("c-passive-models").unwrap();
            run_probe(&scratch, &text);
            let raw =
                RawFile::parse(&fs::read_to_string(scratch.path().join("response.raw")).unwrap())
                    .unwrap();
            assert_eq!(raw.plots.len(), 1);
            compare(&got, &raw.plots[0].plot, kind == AnalysisKind::Ac);
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compares model-less instance setters and signed storage with C"]
fn model_less_contextual_passives_match_c() {
    let body = "v1 in 0 1 ac 1\nr1 in out 271 m=1.7 scale=1.13 dtemp=12 ac=330 tc1=0.003 tc2=0.00001\nc1 out 0 -2u m=2.3 scale=0.77 dtemp=4 tc1=0.002\nl1 out mid -3m m=2.1 temp=55 dtemp=100 tc1=0.001 tc2=0.00002\nr2 mid 0 1k";
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("literal-passives.cir"),
            &format!("responses\n{body}\n.end\n"),
        ))
        .unwrap();
    for context in [
        AnalysisContext::default(),
        AnalysisContext {
            temperature: 77.0,
            nominal_temperature: 22.0,
            ..Default::default()
        },
    ] {
        for (kind, args, command) in [
            (AnalysisKind::OperatingPoint, vec![], "op"),
            (
                AnalysisKind::DcSweep,
                vec!["v1", "-1", "1", "0.5"],
                "dc v1 -1 1 0.5",
            ),
            (
                AnalysisKind::Ac,
                vec!["dec", "3", "10", "1meg"],
                "ac dec 3 10 1meg",
            ),
        ] {
            let mut circuit =
                Circuit::from_netlist_with_context(&n, &context.model_context()).unwrap();
            let got = AnalysisInput::with_arguments(kind, args)
                .resolve()
                .unwrap()
                .run(&mut circuit, &context)
                .unwrap();
            let text = format!(
                "responses\n{body}\n.options temp={} tnom={}\n.control\nset filetype=ascii\nset numdgt=17\n{command}\nwrite response.raw\nquit\n.endc\n.end\n",
                context.temperature, context.nominal_temperature
            );
            let scratch = Scratch::new("c-literal-passives").unwrap();
            run_probe(&scratch, &text);
            let raw =
                RawFile::parse(&fs::read_to_string(scratch.path().join("response.raw")).unwrap())
                    .unwrap();
            assert_eq!(raw.plots.len(), 1);
            compare(&got, &raw.plots[0].plot, kind == AnalysisKind::Ac);
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compares temperature, scale, multiplicity and noisy=0 with C"]
fn model_less_noise_matches_c() {
    let body = "v1 in 0 1 ac 1\nr1 in out 1k m=2 scale=3 dtemp=12 tc1=0.003\nr2 out 0 3k temp=45 tc2=0.00001 noisy=0\nc1 out 0 1u m=2 tc1=0.002";
    let context = AnalysisContext {
        temperature: 77.0,
        nominal_temperature: 22.0,
        ..Default::default()
    };
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("literal-noise.cir"),
            &format!("noise\n{body}\n.end\n"),
        ))
        .unwrap();
    let mut circuit = Circuit::from_netlist_with_context(&n, &context.model_context()).unwrap();
    let got = AnalysisInput::with_arguments(
        AnalysisKind::Noise,
        ["v(out)", "v1", "lin", "5", "100", "10000"],
    )
    .resolve()
    .unwrap()
    .run(&mut circuit, &context)
    .unwrap();
    let scratch = Scratch::new("c-literal-noise").unwrap();
    run_probe(
        &scratch,
        &format!(
            "noise\n{body}\n.options temp=77 tnom=22\n.control\nset filetype=ascii\nset numdgt=17\nnoise v(out) v1 lin 5 100 10000\nsetplot noise1\nwrite response.raw\nquit\n.endc\n.end\n"
        ),
    );
    let raw =
        RawFile::parse(&fs::read_to_string(scratch.path().join("response.raw")).unwrap()).unwrap();
    let want = &raw.plots[0].plot;
    assert_eq!(got.point_count(), want.point_count());
    for name in ["frequency", "onoise_spectrum", "inoise_spectrum"] {
        for point in 0..want.point_count() {
            close(
                got.value(name, point).unwrap().re,
                want.value(name, point).unwrap().re,
                1e-6,
                1e-20,
            );
        }
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; compares model-less contextual initial-condition transient with C"]
fn model_less_initial_condition_transient_matches_c() {
    let body = "r1 out 0 1k tc1=0.01 m=2 scale=3\nc1 out 0 1u tc1=0.002 m=2 ic=1";
    let context = AnalysisContext {
        temperature: 77.0,
        nominal_temperature: 27.0,
        ..Default::default()
    };
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("literal-uic.cir"),
            &format!("uic\n{body}\n.end\n"),
        ))
        .unwrap();
    let mut circuit = Circuit::from_netlist_with_context(&n, &context.model_context()).unwrap();
    let mut input =
        AnalysisInput::with_arguments(AnalysisKind::Transient, ["1u", "100u", "0", "1u"]);
    input.uic = true;
    let got = input
        .resolve()
        .unwrap()
        .run(&mut circuit, &context)
        .unwrap();
    let scratch = Scratch::new("c-literal-uic").unwrap();
    run_probe(
        &scratch,
        &format!(
            "uic\n{body}\n.options temp=77 tnom=27\n.control\nset filetype=ascii\nset numdgt=17\ntran 1u 100u 0 1u uic\nwrite response.raw\nquit\n.endc\n.end\n"
        ),
    );
    let raw =
        RawFile::parse(&fs::read_to_string(scratch.path().join("response.raw")).unwrap()).unwrap();
    let want = &raw.plots[0].plot;
    let end = |plot: &Plot, name: &str| plot.value(name, plot.point_count() - 1).unwrap().re;
    close(end(&got, "time"), end(want, "time"), 1e-12, 1e-15);
    let expected = (-100e-6_f64 / (2250.0 * 2.2e-6)).exp();
    close(end(&got, "v(out)"), expected, 2e-5, 1e-12);
    close(end(want, "v(out)"), expected, 2e-5, 1e-12);
    close(end(&got, "v(out)"), end(want, "v(out)"), 2e-5, 1e-12);
}
