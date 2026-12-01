//! Independent 504.12.1 circuit qualification through the `PSpice` producer.
use std::{fmt::Write as _, path::Path};

use anyhow::{Context, Result, ensure};
use ngspice_rs::{
    analysis::{AnalysisInput, Plot, RunConfig},
    devices::{Circuit, ModelBackend, ModelFamily, ModelResolver},
    netlist::{Parser, ast::Netlist, source::parse_deck_text, write_netlist},
    primitives::{AnalysisKind, NodeId},
};
use ngspice_rs_preprocess::{Cancellation, InputFormat, Options, Request, SourceInput, prepare};

const PINS: [&str; 4] = ["c", "b", "e", "s"];
const CURRENTS: [&str; 4] = ["i(vc)", "i(vb)", "i(ve)", "i(vs)"];
const OPTIONS: &str = ".options abstol=1e-14 reltol=1e-8 vntol=1e-10 gmin=1e-13 method=gear";

fn native(body: &str) -> Result<Netlist> {
    Ok(Parser::new().parse_deck(&parse_deck_text(
        Path::new("mextram.cir"),
        &format!("MEXTRAM witness\n{body}\n.end\n"),
    ))?)
}

fn project(body: &str) -> Result<Netlist> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.cir");
    std::fs::write(&source, format!("MEXTRAM witness\n{body}\n.end\n"))?;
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
    Ok(Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?)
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

fn rows(contents: &str) -> Result<Vec<Vec<f64>>> {
    contents
        .lines()
        .skip(1)
        .map(|row| {
            row.split_whitespace()
                .map(|value| Ok(value.parse()?))
                .collect()
        })
        .collect()
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{label}: {actual:.12e} != {expected:.12e}"
    );
}

fn scalar(plot: &Plot, name: &str, i: usize) -> Result<f64> {
    Ok(plot.value(name, i).context("missing plot column")?.re)
}

fn card(case: &[f64]) -> String {
    let family = if case[0] > 0. { "npn" } else { "pnp" };
    format!(
        "q1 c b e s mx area={} m={}\n.model mx {family}(level=2 mult={} rcblx={} rcbli={} cbeo=25f cbco=31f dta=7 is=30a bf=200 kc=1 xibi=.25 ke=.7 ftaun=.4)\n.temp {}\n{OPTIONS}",
        case[3], case[4], case[2], case[5], case[6], case[1]
    )
}

fn clamps(case: &[f64], excitation: usize, ramp: bool) -> Result<String> {
    let mut body = card(case);
    for (i, pin) in PINS.into_iter().enumerate() {
        let a = case[7 + i];
        if ramp {
            let b = match i {
                0 => a * 0.85,
                1 => case[0].mul_add(0.035, a),
                _ => a,
            };
            writeln!(body, "\nv{pin} {pin} 0 pwl(0 {a:e} 1n {b:e} 2n {b:e})")?;
        } else {
            writeln!(
                body,
                "\nv{pin} {pin} 0 {a:e} ac {}",
                u8::from(i == excitation)
            )?;
        }
    }
    Ok(body)
}

#[test]
fn independent_four_port_dc_and_ac() -> Result<()> {
    let data = rows(include_str!("fixtures/mextram/ports.tsv"))?;
    ensure!(data.len() == 4 * 4 * 7, "unexpected reference size");
    for (block_index, block) in data.as_chunks::<7>().0.iter().enumerate() {
        let case = &block[0];
        let excitation = block_index % 4;
        let netlist = project(&clamps(case, excitation, false)?)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let device = circuit.device("q1").context("missing MEXTRAM device")?;
        assert_eq!(device.external_terminals().len(), 4);
        assert_eq!(
            device.terminals().len(),
            9 + usize::from(case[5] > 0.) + usize::from(case[6] > 0.)
        );
        assert!(device.prepared_batch_key().is_some());
        let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
        let ac = run(
            &config,
            &mut circuit,
            AnalysisKind::Ac,
            &["dec", "1", "1k", "1g"],
        )?;
        assert_eq!(ac[0].point_count(), block.len());
        for (row, witness) in block.iter().enumerate() {
            close(
                scalar(&ac[0], "frequency", row)?,
                witness[12],
                1e-12,
                0.,
                "frequency",
            );
            let mut kcl = [0.; 3];
            for (i, name) in CURRENTS.into_iter().enumerate() {
                let dc = -scalar(&op[0], name, 0)?;
                let y = ac[0]
                    .value(name, row)
                    .context("missing AC source current")?;
                let label = format!(
                    "case {:?}, excitation {excitation}, f={} {name}",
                    &case[..11],
                    witness[12]
                );
                close(dc, witness[13 + i], 2e-6, 1e-11, &label);
                close(-y.re, witness[17 + 2 * i], 3e-6, 1e-10, &label);
                close(-y.im, witness[18 + 2 * i], 3e-6, 1e-11, &label);
                kcl[0] += dc;
                kcl[1] += y.re;
                kcl[2] += y.im;
            }
            for value in kcl {
                close(value, 0., 0., 1e-11, "KCL");
            }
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
fn independent_transient_and_noise() -> Result<()> {
    let data = rows(include_str!("fixtures/mextram/ports.tsv"))?;
    let transient = rows(include_str!("fixtures/mextram/transient.tsv"))?;
    let noise = rows(include_str!("fixtures/mextram/noise.tsv"))?;
    for (index, block) in data.as_chunks::<28>().0.iter().enumerate() {
        let case = &block[0];
        let netlist = project(&clamps(case, 1, true)?)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let plots = run(
            &config,
            &mut circuit,
            AnalysisKind::Transient,
            &["20p", "1.1n", "0", "0.5p"],
        )?;
        let plot = &plots[0];
        let times = (0..plot.point_count())
            .map(|i| scalar(plot, "time", i))
            .collect::<Result<Vec<_>>>()?;
        let witnesses = transient
            .iter()
            .filter(|row| {
                ngspice_rs::primitives::exact_nonnegative_integer::<usize>(row[0]) == Some(index)
            })
            .collect::<Vec<_>>();
        assert!(witnesses.len() >= 48);
        for witness in witnesses {
            let mut kcl = 0.;
            for (i, name) in CURRENTS.into_iter().enumerate() {
                let value = -interpolate(plot, &times, name, witness[1])?;
                close(
                    value,
                    witness[2 + i],
                    2e-4,
                    2e-10,
                    &format!("case {index} t={} {name}", witness[1]),
                );
                kcl += value;
            }
            close(kcl, 0., 0., 1e-10, "transient KCL");
        }
        let netlist = project(&format!("{}\nHout out 0 vc 1", clamps(case, 1, false)?))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let plots = run(
            &config,
            &mut circuit,
            AnalysisKind::Noise,
            &["v(out)", "vb", "dec", "1", "1k", "1g"],
        )?;
        let plot = &plots[0];
        let witnesses = noise
            .iter()
            .filter(|row| {
                ngspice_rs::primitives::exact_nonnegative_integer::<usize>(row[0]) == Some(index)
            })
            .collect::<Vec<_>>();
        assert_eq!(plot.point_count(), witnesses.len());
        for (i, witness) in witnesses.into_iter().enumerate() {
            close(
                scalar(plot, "frequency", i)?,
                witness[1],
                1e-12,
                0.,
                "noise frequency",
            );
            close(
                scalar(plot, "onoise_spectrum", i)?,
                witness[2],
                2e-5,
                1e-18,
                &format!("noise case {index}"),
            );
        }
    }
    Ok(())
}

#[test]
fn source_dispatch_substrate_and_temperature_policy() -> Result<()> {
    let native_deck = native("q1 c b 0 mx\n.model mx npn(level=2)")?;
    let model_catalog = ModelResolver::new(&native_deck.models)?;
    let resolved = model_catalog
        .resolve(&native_deck.devices[0])?
        .context("native model")?;
    assert_eq!(resolved.levels().backend, ModelBackend::Bjt);
    for (base, family) in [
        ("npn", ModelFamily::MextramNpn),
        ("pnp", ModelFamily::MextramPnp),
    ] {
        let deck = project(&format!(
            "q1 c b e mx area=2 m=3 temp=85\nq2 c b e s mx area=1 m=2\nq3 c b e s mx area=4 m=5\n.model mx {base}(level=2 mult=2 dtemp=10)"
        ))?;
        let model_catalog = ModelResolver::new(&deck.models)?;
        let resolved = model_catalog
            .resolve(&deck.devices[0])?
            .context("MEXTRAM model")?;
        assert_eq!(resolved.family(), family);
        assert_eq!(resolved.levels().backend, ModelBackend::Mextram50412p1);
        let config = RunConfig::from_netlist(&deck)?;
        let circuit = config.circuit(&deck)?;
        let a = circuit.device("q1").context("missing q1")?;
        let b = circuit.device("q2").context("missing q2")?;
        let c = circuit.device("q3").context("missing q3")?;
        assert_eq!(b.prepared_batch_key(), c.prepared_batch_key());
        assert_ne!(a.prepared_batch_key(), b.prepared_batch_key());
        assert_eq!(a.external_terminals()[3], NodeId::GROUND);
        assert_ne!(b.external_terminals()[3], NodeId::GROUND);
        assert!(
            a.terminals()[4..]
                .iter()
                .all(|node| !b.terminals()[4..].contains(node))
        );
        close(
            a.observation_parameter("temp", &config.context().model_context())?
                .context("missing temp")?,
            85.,
            0.,
            1e-10,
            "absolute temperature",
        );
        close(
            b.observation_parameter("temp", &config.context().model_context())?
                .context("missing temp")?,
            config.context().temperature + 10.,
            0.,
            1e-10,
            "relative temperature",
        );
        let text = write_netlist(&deck)?;
        let roundtrip =
            Parser::new().parse_deck(&parse_deck_text(Path::new("roundtrip.cir"), &text))?;
        assert_eq!(roundtrip.models[0].base, deck.models[0].base);
    }
    for (model, occurrence) in [
        ("level=1", ""),
        ("level=2 unknown=1", ""),
        ("level=2", "area=0"),
        ("level=2", "off"),
    ] {
        let text =
            format!("q1 c b e mx {occurrence}\n.model mx pspice_mextram50412p1_npn({model})");
        assert!(
            native(&text)
                .and_then(|deck| Ok(Circuit::from_netlist(&deck)?))
                .is_err(),
            "{text}"
        );
    }
    Ok(())
}

fn thermal_circuit(
    case: &[f64],
    body: &str,
    thermal: model_kernel_mextram::ThermalMode,
) -> Result<(RunConfig, Circuit)> {
    use model_kernel_mextram::{Polarity, artifact};
    use model_normalize_ngspice::mextram_card::MextramModel;
    use ngspice_rs::devices::prepared_model::{InstanceTemperature, PreparedDevice};
    let polarity = if case[0] > 0. {
        Polarity::Npn
    } else {
        Polarity::Pnp
    };
    let model = MextramModel::compile(
        polarity,
        [
            ("mult", case[2]),
            ("rcblx", case[5]),
            ("rcbli", case[6]),
            ("cbeo", 25e-15),
            ("cbco", 31e-15),
            ("dta", 7.),
            ("is", 30e-18),
            ("bf", 200.),
            ("kc", 1.),
            ("xibi", 0.25),
            ("ke", 0.7),
            ("ftaun", 0.4),
        ],
        1e-13,
    )?;
    let mut bound = model.bind([("area", case[3]), ("m", case[4])])?;
    bound.occurrence.thermal = thermal;
    let artifact = artifact(&bound.model, bound.occurrence, [3; 16])?;
    let deck = native(&format!("{body}\n.temp {}\n{OPTIONS}", case[1]))?;
    let config = RunConfig::from_netlist(&deck)?;
    let mut circuit = config.circuit(&deck)?;
    let mut terminals = PINS
        .iter()
        .map(|name| circuit.add_node(name))
        .collect::<Result<Vec<_>, _>>()?;
    if thermal == model_kernel_mextram::ThermalMode::External {
        terminals.push(circuit.add_node("dt")?);
    }
    PreparedDevice::bind(
        &mut circuit,
        &artifact,
        "q1",
        &terminals,
        &[bound.occurrence.multiplicity, bound.occurrence.gmin],
        InstanceTemperature::circuit(case[1]),
    )?;
    circuit.finalize()?;
    Ok((config, circuit))
}

#[test]
fn independent_electrothermal_and_feedback_circuits() -> Result<()> {
    use model_kernel_mextram::ThermalMode;
    let cases = rows(include_str!("fixtures/mextram/ports.tsv"))?;
    let thermal = rows(include_str!("fixtures/mextram/thermal.tsv"))?;
    let feedback = rows(include_str!("fixtures/mextram/feedback.tsv"))?;
    for (index, block) in cases.as_chunks::<28>().0.iter().enumerate() {
        let case = &block[0];
        for (col, witness) in thermal[index * 5..index * 5 + 5].iter().enumerate() {
            let mut body = String::new();
            let pins = ["c", "b", "e", "s", "dt"];
            for (i, pin) in pins.into_iter().enumerate() {
                // The native coordinate is a rise above the circuit ambient,
                // whereas the reference rise excludes the 7 K model DTA.
                let value = if i == 4 { 27. } else { case[7 + i] };
                writeln!(body, "v{pin} {pin} 0 {value:e} ac {}", u8::from(col == i))?;
            }
            let (config, mut circuit) = thermal_circuit(case, &body, ThermalMode::External)?;
            let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
            let ac = run(
                &config,
                &mut circuit,
                AnalysisKind::Ac,
                &["lin", "1", "1meg", "1meg"],
            )?;
            for (i, name) in ["i(vc)", "i(vb)", "i(ve)", "i(vs)", "i(vdt)"]
                .into_iter()
                .enumerate()
            {
                let label = format!("thermal case {index} col {col} {name}");
                let dc = -scalar(&op[0], name, 0)?;
                let y = ac[0]
                    .value(name, 0)
                    .context("missing electrothermal admittance")?;
                close(dc, witness[3 + i], 3e-6, 1e-10, &label);
                close(-y.re, witness[8 + 2 * i], 3e-6, 1e-10, &label);
                close(-y.im, witness[9 + 2 * i], 3e-6, 1e-10, &label);
            }
        }
        let body = format!(
            "vc rail 0 {:e}\nvb b 0 {:e} ac 1\nve e 0 {:e}\nvs s 0 {:e}\nrl rail c 500\ncl c e 10p",
            case[7], case[8], case[9], case[10]
        );
        let (config, mut circuit) = thermal_circuit(case, &body, ThermalMode::Internal)?;
        let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
        let ac = run(
            &config,
            &mut circuit,
            AnalysisKind::Ac,
            &["lin", "1", "1meg", "1meg"],
        )?;
        let witness = &feedback[index];
        close(
            scalar(&op[0], "v(c)", 0)?,
            witness[2],
            3e-6,
            1e-9,
            "feedback collector voltage",
        );
        close(
            scalar(&op[0], "v(q1#prepared_thermal)", 0)?,
            witness[3] + 7.,
            3e-6,
            1e-8,
            "self-heated temperature",
        );
        for (i, name) in CURRENTS.into_iter().enumerate() {
            close(
                -scalar(&op[0], name, 0)?,
                witness[4 + i],
                3e-6,
                1e-10,
                "feedback port current",
            );
        }
        for (i, name) in ["v(c)", "v(q1#prepared_thermal)"].into_iter().enumerate() {
            let y = ac[0].value(name, 0).context("missing feedback response")?;
            close(y.re, witness[8 + 2 * i], 3e-6, 1e-9, "feedback AC real");
            close(
                y.im,
                witness[9 + 2 * i],
                3e-6,
                1e-9,
                "feedback AC imaginary",
            );
        }
    }
    Ok(())
}

#[test]
fn shared_artifact_candidates_and_source_multiplicity() -> Result<()> {
    for (family, sign) in [("npn", 1.), ("pnp", -1.)] {
        let mut body =
            format!(".model mx {family}(level=2 is=30a bf=200 mult=1.5 dtemp=10)\n{OPTIONS}");
        for (index, area, mult, temperature) in
            [(1, 2., 3., ""), (2, 5., 2., ""), (3, 2., 3., "temp=65")]
        {
            writeln!(
                body,
                "\nq{index} c{index} b{index} e{index} mx area={area} m={mult} {temperature}\nvc{index} c{index} 0 {}\nvb{index} b{index} 0 {}\nve{index} e{index} 0 0",
                1.5 * sign,
                0.76 * sign
            )?;
        }
        let netlist = project(&body)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        assert_eq!(
            circuit
                .device("q1")
                .context("missing q1")?
                .prepared_batch_key(),
            circuit
                .device("q2")
                .context("missing q2")?
                .prepared_batch_key()
        );
        let plan = config.plan(AnalysisInput::with_arguments(
            AnalysisKind::OperatingPoint,
            std::iter::empty::<&str>(),
        ))?;
        let solve = |circuit: &mut Circuit, temp| -> Result<[f64; 3]> {
            let mut context = config.context();
            context.temperature = temp;
            let plots = plan.run_plots(circuit, &context)?;
            Ok([
                scalar(&plots[0], "i(vc1)", 0)?,
                scalar(&plots[0], "i(vc2)", 0)?,
                scalar(&plots[0], "i(vc3)", 0)?,
            ])
        };
        let a = solve(&mut circuit, 27.)?;
        let b = solve(&mut circuit, 85.)?;
        let again = solve(&mut circuit, 27.)?;
        for i in 0..3 {
            close(again[i], a[i], 1e-10, 1e-13, "candidate A/B/A");
        }
        close(
            a[1],
            a[0] * (10. / 6.),
            1e-8,
            1e-13,
            "model MULT × AREA × M",
        );
        close(
            b[1],
            b[0] * (10. / 6.),
            1e-8,
            1e-13,
            "hot candidate multiplicity",
        );
        assert!((a[0] - b[0]).abs() > 0.1 * a[0].abs());
        close(a[2], b[2], 1e-10, 1e-13, "fixed occurrence temperature");
    }
    Ok(())
}
