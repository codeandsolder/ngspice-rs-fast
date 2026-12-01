//! Circuit-level qualification against the independently executed EKV
//! revision-15 Verilog-A/OSDI reference. Source syntax goes through the
//! producer, and all numerical loads go through the real solver adapter.

use std::{fmt::Write as _, path::Path};

use anyhow::{Context, Result, ensure};
use ngspice_rs::{
    analysis::{
        AnalysisInput, Plot, RunConfig,
        prepared_plan::{NativeTarget, PreparedAnalysisPlan},
    },
    devices::{Circuit, ModelBackend, ModelFamily, ModelResolver, subckt::PreparedDeclarations},
    netlist::{Parser, ast::Netlist, source::parse_deck_text, write_netlist},
    primitives::{AnalysisKind, SpiceError},
};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Request, SourceInput, prepare,
};

const TERMINALS: [&str; 4] = ["d", "g", "s", "b"];
const CURRENTS: [&str; 4] = ["i(vd)", "i(vg)", "i(vs)", "i(vb)"];
const OMEGA: f64 = std::f64::consts::TAU * 1e6;
const TOLERANCES: &str = ".options abstol=1e-22 reltol=1e-9 vntol=1e-12 gmin=1e-30";
const REFERENCE: &str = "cox=2m xj=300n tcv=1m gamma=.7 phi=.5 kp=150u ucrit=2Meg lambda=.8 dl=-10n dw=-10n weta=.2 leta=.3 q0=230u lk=.4u iba=5e8 ibb=4e8";
const PARASITICS: &str = "js=.1 n=1.5 cbd=3e-14 cbs=4e-14 cjsw=1n pbsw=.7 tt=3n cgdo=1e-10 cgso=2e-10 cgbo=3e-10 rd=17 rg=29 rs=13 rb=43 rds=500k";

fn project(body: &str) -> Result<Netlist> {
    Ok(produce(body)?.2)
}

fn produce(body: &str) -> Result<(tempfile::TempDir, PreparedBundle, Netlist)> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.cir");
    std::fs::write(&source, format!("EKV circuit witness\n{body}\n.end\n"))?;
    let bundle = prepare(
        &Request {
            format: InputFormat::PspiceDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        std::fs::write(dir.path().join(&artifact.filename), &artifact.bytes)?;
    }
    let netlist = Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?;
    Ok((dir, bundle, netlist))
}

fn number(row: &[&str], column: usize) -> Result<f64> {
    Ok(row
        .get(column)
        .context("missing reference column")?
        .parse()?)
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{label}: {actual:.12e} != {expected:.12e}"
    );
}

fn run(
    config: &RunConfig,
    circuit: &mut Circuit,
    kind: AnalysisKind,
    args: &[&str],
) -> Result<Vec<Plot>> {
    Ok(config
        .plan(AnalysisInput::with_arguments(kind, args.iter().copied()))?
        .run_plots(circuit, &config.context())?)
}

fn scalar(plot: &Plot, name: &str, index: usize) -> Result<f64> {
    Ok(plot.value(name, index).context("missing plot vector")?.re)
}

fn model(family: &str, threshold: f64, extra: &str) -> String {
    format!(".model em {family}(level=5 vto={threshold:e} {REFERENCE} {extra})")
}

#[test]
fn independent_four_port_dc_and_ac() -> Result<()> {
    for line in include_str!("fixtures/ekv/ports.tsv").lines().skip(1) {
        let row: Vec<&str> = line.split_whitespace().collect();
        ensure!(row.len() == 26, "invalid reference row");
        let p = number(&row, 0)?;
        let temp = number(&row, 1)?;
        let full = row[2] == "full";
        let family = if p > 0. { "nmos" } else { "pmos" };
        let col: usize = row[13].parse()?;
        let mut body = String::new();
        for (i, pin) in TERMINALS.into_iter().enumerate() {
            writeln!(
                body,
                "v{pin} {pin} 0 {:e} AC {}",
                number(&row, 9 + i)?,
                u8::from(col == i)
            )?;
        }
        let params = if full { PARASITICS } else { "is=0" };
        writeln!(
            body,
            "m1 d g s b em l={} w={} m={} n={} temp={temp:e} {}",
            row[3],
            row[4],
            row[5],
            row[6],
            if full {
                "ad=2e-12 as=3e-12 pd=5u ps=10u"
            } else {
                ""
            },
        )?;
        writeln!(
            body,
            "{}\n{TOLERANCES}",
            model(
                family,
                0.5 * p,
                &format!(
                    "tnom={} e0={} theta={} {params}",
                    if full { 27 } else { 25 },
                    row[7],
                    row[8]
                ),
            )
        )?;
        let netlist = project(&body)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let device = circuit.device("m1").context("missing EKV")?;
        assert_eq!(device.external_terminals().len(), 4);
        assert_eq!(device.terminals().len(), if full { 8 } else { 4 });
        assert!(device.prepared_batch_key().is_some());
        let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
        let ac = run(
            &config,
            &mut circuit,
            AnalysisKind::Ac,
            &["lin", "1", "1Meg", "1Meg"],
        )?;
        let mut sum = [0.; 3];
        for (i, current) in CURRENTS.into_iter().enumerate() {
            let dc = -scalar(&op[0], current, 0)?;
            let y = ac[0].value(current, 0).context("missing port current")?;
            let g = -y.re;
            let c = -y.im / OMEGA;
            let label = format!("{line} {current}");
            // Full network witness includes the floating internal-node solve.
            // Compare the external complex port admittance, not the intrinsic
            // matrix with its hidden voltages artificially clamped.
            // Full-network source currents subtract nearly equal voltages
            // across resistances as small as 6.5 ohm. Allow the corresponding
            // binary64 voltage roundoff, rather than a relative pA error.
            close(
                dc,
                number(&row, 14 + i)?,
                4e-6,
                if full { 2e-16 } else { 2e-19 },
                &label,
            );
            close(g, number(&row, 18 + 2 * i)?, 5e-6, 2e-15, &label);
            close(c, number(&row, 19 + 2 * i)?, 5e-6, 1e-24, &label);
            sum[0] += dc;
            sum[1] += g;
            sum[2] += c;
        }
        assert!(sum[0].abs() < 1e-15 && sum[1].abs() < 1e-14 && sum[2].abs() < 1e-24);
    }
    Ok(())
}

#[test]
fn independent_channel_and_flicker_noise() -> Result<()> {
    for (extra, reference) in [
        ("", include_str!("fixtures/ekv/reference-noise.tsv")),
        (
            "kf=1e-25 af=1.2",
            include_str!("fixtures/ekv/reference-flicker.tsv"),
        ),
    ] {
        let netlist = project(&format!(
            "vd d 0 1\nvg g 0 0.75 AC 1\nvs s 0 0\nvb b 0 0\nm1 d g s b em l=1u w=10u\n{}\nfout out 0 vd 1\nrout out 0 1 noisy=0\n{TOLERANCES}",
            model("nmos", 0.5, &format!("tnom=25 is=0 e0=1e8 {extra}")),
        ))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let plots = run(
            &config,
            &mut circuit,
            AnalysisKind::Noise,
            &["v(out)", "vg", "dec", "1", "1", "1Meg"],
        )?;
        let spectral = &plots[0];
        let reference = reference
            .lines()
            .skip(1)
            .map(|line| line.split_whitespace().collect::<Vec<_>>())
            .collect::<Vec<_>>();
        assert_eq!(spectral.point_count(), reference.len());
        for (i, row) in reference.iter().enumerate() {
            close(
                scalar(spectral, "frequency", i)?,
                number(row, 0)?,
                1e-12,
                0.,
                "noise frequency",
            );
            close(
                scalar(spectral, "onoise_spectrum", i)?,
                number(row, 1)?,
                2e-6,
                1e-20,
                "noise amplitude",
            );
        }
    }
    Ok(())
}

fn interpolate(plot: &Plot, times: &[f64], name: &str, time: f64) -> Result<f64> {
    let upper = times.partition_point(|value| *value < time);
    ensure!(
        upper > 0 && upper < times.len(),
        "reference sample outside trace"
    );
    let lower = upper - 1;
    let a = scalar(plot, name, lower)?;
    let b = scalar(plot, name, upper)?;
    Ok(((time - times[lower]) / (times[upper] - times[lower])).mul_add(b - a, a))
}

#[test]
fn independent_ramp_currents_and_charge_conservation() -> Result<()> {
    for method in ["gear", "trap"] {
        let netlist = project(&format!(
            "vd d 0 1\nvg g 0 PWL(0 0 1u 1.5 2u 1.5)\nvs s 0 0\nvb b 0 0\nm1 d g s b em l=1u w=10u\n{}\n.options abstol=1e-18 reltol=1e-6 vntol=1e-9 gmin=1e-30 method={method}",
            model("nmos", 0.5, "tnom=25 is=0 e0=1e8"),
        ))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let plots = run(
            &config,
            &mut circuit,
            AnalysisKind::Transient,
            &["5n", "1u", "0", "1n"],
        )?;
        let plot = &plots[0];
        let times = (0..plot.point_count())
            .map(|i| scalar(plot, "time", i))
            .collect::<Result<Vec<_>>>()?;
        let mut checked = 0;
        for line in include_str!("fixtures/ekv/reference-transient.tsv")
            .lines()
            .skip(1)
        {
            let row = line.split_whitespace().collect::<Vec<_>>();
            let time = number(&row, 0)?;
            if !(20e-9..980e-9).contains(&time) {
                continue;
            }
            let mut kcl = 0.;
            for (i, name) in CURRENTS.into_iter().enumerate() {
                let actual = interpolate(plot, &times, name, time)?;
                let expected = number(&row, i + 2)?;
                close(
                    actual,
                    expected,
                    3e-3,
                    5e-10,
                    &format!("{method}: {time:e} {name}"),
                );
                kcl += actual;
            }
            assert!(kcl.abs() < 1e-12, "{method}: KCL {kcl:e}");
            checked += 1;
        }
        assert!(checked > 100);
    }
    Ok(())
}

#[test]
fn explicit_family_isolated_from_native_selectors_and_invalid_inputs() -> Result<()> {
    let native = Parser::new().parse_deck(&parse_deck_text(
        Path::new("native.cir"),
        "native level 5\nm1 d g 0 0 em\n.model em nmos(level=5)\n.end\n",
    ))?;
    assert_eq!(
        ModelFamily::from_base(&native.models[0].base),
        Some(ModelFamily::Nmos)
    );
    // Native LEVEL=5 selects Berkeley BSIM2, not the source-selected EKV.
    let resolver = ModelResolver::new(&native.models)?;
    let native_model = resolver
        .resolve(&native.devices[0])?
        .context("missing native model")?;
    assert_eq!(native_model.levels().backend, ModelBackend::Bsim2);
    let source = project("m1 d g s b em l=1u w=2u np=2 ns=3 nrg=1 nrb=2\n.model em nmos(level=5)")?;
    let resolved = ModelResolver::new(&source.models)?;
    let selected = resolved
        .resolve(&source.devices[0])?
        .context("missing selected model")?;
    assert_eq!(selected.levels().backend, ModelBackend::Ekv26);
    assert_eq!(selected.family(), ModelFamily::EkvNmos);
    let text = write_netlist(&source)?;
    assert!(text.contains("pspice_ekv26_nmos"));
    let roundtrip =
        Parser::new().parse_deck(&parse_deck_text(Path::new("roundtrip.cir"), &text))?;
    assert_eq!(
        ngspice_rs::netlist::semantic_diff(&source, &roundtrip),
        None
    );
    let config = RunConfig::from_netlist(&source)?;
    let circuit = config.circuit(&source)?;
    let device = circuit.device("m1").context("missing alias-bound EKV")?;
    assert_eq!(device.external_terminals().len(), 4);
    for field in ["l", "w", "m", "n", "np", "ns"] {
        assert!(circuit.bind_instance_target("m1", field).is_err());
    }
    for (card, instance) in [
        ("level=1", ""),
        ("level=5.1", ""),
        ("level=5 nqs=1", ""),
        ("level=5 unknown=1", ""),
        ("level=5", "l=0"),
        ("level=5", "m=-1"),
    ] {
        let text = format!(
            "invalid\nm1 d g s b em {instance}\n.model em pspice_ekv26_nmos({card})\n.end\n"
        );
        assert!(
            Parser::new()
                .parse_deck(&parse_deck_text(Path::new("invalid.cir"), &text))
                .and_then(|netlist| Circuit::from_netlist(&netlist))
                .is_err(),
            "{text}"
        );
    }
    Ok(())
}

#[test]
fn ambient_and_instance_temperatures_rebind_without_double_application() -> Result<()> {
    let netlist = project(&format!(
        "va da 0 1.8\nvr dr 0 1.8\nvh dh 0 1.8\nvg g 0 1.2\nvb b 0 -.3\nma da g 0 b em l=.18u w=2u\nmr dr g 0 b em l=.18u w=2u dtemp=98\nmh dh g 0 b em l=.18u w=2u temp=125\n{}\n{TOLERANCES}",
        model("nmos", 0.5, "tnom=25 is=0 e0=1e8"),
    ))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.set_observations(&["@ma[temp]".into(), "@mr[temp]".into(), "@mh[temp]".into()])?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::OperatingPoint,
        [] as [&str; 0],
    ))?;
    let mut context = config.context();
    let cold = plan.run(&mut circuit, &context)?;
    let reference = include_str!("fixtures/ekv/ports.tsv")
        .lines()
        .skip(1)
        .find(|line| line.starts_with("1\t125\tbare\t"))
        .context("missing hot reference")?;
    let values: Vec<_> = reference.split_whitespace().collect();
    let expected = number(&values, 14)?;
    close(
        -scalar(&cold, "i(vr)", 0)?,
        expected,
        4e-6,
        1e-19,
        "relative",
    );
    close(
        -scalar(&cold, "i(vh)", 0)?,
        expected,
        4e-6,
        1e-19,
        "absolute",
    );
    for (name, temperature) in [("@ma[temp]", 27.), ("@mr[temp]", 125.), ("@mh[temp]", 125.)] {
        close(scalar(&cold, name, 0)?, temperature, 0., 1e-10, name);
    }
    context.temperature = 125.;
    let hot = plan.run(&mut circuit, &context)?;
    close(-scalar(&hot, "i(va)", 0)?, expected, 4e-6, 1e-19, "ambient");
    close(
        -scalar(&hot, "i(vh)", 0)?,
        expected,
        4e-6,
        1e-19,
        "absolute unchanged",
    );
    close(
        scalar(&hot, "@mr[temp]", 0)?,
        223.,
        0.,
        1e-10,
        "relative follows ambient",
    );
    Ok(())
}

#[test]
fn default_nominal_temperature_requires_reelaboration() -> Result<()> {
    let netlist = project(
        "vd d 0 1\nvg g 0 .75\nm1 d g 0 0 em l=1u w=10u\n.model em nmos(level=5 kp=150u vto=.5 is=0)",
    )?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::OperatingPoint,
        [] as [&str; 0],
    ))?;
    let mut context = config.context();
    plan.run(&mut circuit, &context)?;
    context.nominal_temperature += 10.;
    let err = plan
        .run(&mut circuit, &context)
        .expect_err("stale nominal preparation");
    assert!(
        err.to_string().contains("nominal temperature changed"),
        "{err}"
    );
    Ok(())
}

#[test]
fn scoped_models_and_structural_sweeps_use_source_analysis_plan() -> Result<()> {
    let (_dir, bundle, netlist) = produce(&format!(
        ".param copies=1\nva a 0 1\nvb b 0 1\nvref r 0 1\nvg g 0 .75\n.subckt cell d g params: gain=1\n.model base nmos(level=5 {REFERENCE} kp={{gain*150u}} vto=.5 tnom=25 is=0 e0=0 theta=0)\n.model em AKO:base nmos(vto=.5)\nm1 d g 0 0 em l=1u w=10u np={{copies}}\n.ends cell\nxa a g cell gain=1\nxb b g cell gain=2\nmref r g 0 0 em l=1u w=10u\n{}\n.step param copies 1,3,1\n.dc vg LIST .75,.9\n{TOLERANCES}",
        model("nmos", 0.5, "tnom=25 is=0 e0=0 theta=0"),
    ))?;
    let source = bundle
        .analysis_plan
        .as_ref()
        .context("missing source analysis plan")?;
    let work = model_preprocess_command::WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        source,
        PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
            bsim3: Some(&bundle.bsim3),
            bsim4: Some(&bundle.bsim4),
        },
        |_, target| match target {
            model_analysis_plan::sweep::SweepTarget::Parameter { name } => {
                Ok(NativeTarget::Parameter(name.clone()))
            }
            model_analysis_plan::sweep::SweepTarget::Source { name } => {
                Ok(NativeTarget::Source(name.clone()))
            }
            _ => Err(SpiceError::circuit("unmapped test sweep target")),
        },
        None,
        &work,
    )?;
    let mut runs = 0;
    plan.run(&work, |result| {
        let copies = result.coordinates[0].value;
        let plot = &result.plots[0];
        assert_eq!(plot.point_count(), 2);
        for i in 0..2 {
            let current = |name| plot.value(name, i).unwrap().re;
            let reference = current("i(vref)");
            assert!(reference < -1e-9);
            close(
                current("i(va)"),
                copies * reference,
                1e-8,
                1e-19,
                "scoped geometry",
            );
            close(
                current("i(vb)"),
                2. * copies * reference,
                1e-8,
                1e-19,
                "scoped model",
            );
        }
        runs += 1;
        Ok(())
    })?;
    assert_eq!(runs, 3);
    Ok(())
}
