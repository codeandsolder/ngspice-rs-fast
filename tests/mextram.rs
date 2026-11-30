//! Full-circuit MEXTRAM 504.12.1 witnesses from an independent OSDI solver.

use std::{fmt::Write as _, path::Path};

use anyhow::{Context, Result, ensure};
use ngspice_rs::{
    analysis::{AnalysisInput, Plot, RunConfig},
    devices::{Circuit, ModelBackend, ModelResolver},
    netlist::{Parser, ast::Netlist, source::parse_deck_text},
    primitives::{AnalysisKind, NodeId},
};
use ngspice_rs_preprocess::{Cancellation, InputFormat, Options, Request, SourceInput, prepare};

const PINS: [&str; 4] = ["c", "b", "e", "s"];
const CURRENTS: [&str; 4] = ["i(vc)", "i(vb)", "i(ve)", "i(vs)"];
const PORTS: &str = include_str!("fixtures/mextram/ports.tsv");
const NOISE: &str = include_str!("fixtures/mextram/noise.tsv");

fn project(body: &str) -> Result<Netlist> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.cir");
    std::fs::write(&source, format!("MEXTRAM circuit witness\n{body}\n.end\n"))?;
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

fn number(row: &[&str], index: usize) -> Result<f64> {
    Ok(row
        .get(index)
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

fn port_deck(row: &[&str]) -> Result<Netlist> {
    ensure!(row.len() == 26, "invalid reference row");
    let column: usize = row[12].parse()?;
    let family = if number(row, 1)? > 0. { "npn" } else { "pnp" };
    let mut body = format!(".temp {}\n", row[2]);
    for (index, pin) in PINS.into_iter().enumerate() {
        writeln!(
            body,
            "v{pin} {pin} 0 {} AC {}",
            row[8 + index],
            u8::from(index == column)
        )?;
    }
    writeln!(
        body,
        "q1 c b e s mx area={} m={}\n.model mx {family}(level=2 mult={} rcblx={} rcbli={} tref=27 cbeo=25f cbco=31f)\nHout out 0 vc 1\n.options abstol=1e-18 reltol=1e-9 vntol=1e-10 gmin=1e-13",
        row[4], row[5], row[3], row[6], row[7],
    )?;
    project(&body)
}

#[test]
fn independent_dc_and_complex_port_admittance() -> Result<()> {
    for line in PORTS.lines().skip(1) {
        let row: Vec<_> = line.split_whitespace().collect();
        let netlist = port_deck(&row)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let device = circuit.device("q1").context("missing MEXTRAM")?;
        assert_eq!(device.external_terminals().len(), 4);
        assert!(device.terminals().len() > 4);
        assert!(device.prepared_batch_key().is_some());
        let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
        let ac = run(
            &config,
            &mut circuit,
            AnalysisKind::Ac,
            &["lin", "1", row[13], row[13]],
        )?;
        let mut sum = [0.; 3];
        for (index, current) in CURRENTS.into_iter().enumerate() {
            let dc = -op[0].value(current, 0).context("missing DC current")?.re;
            let y = ac[0].value(current, 0).context("missing AC current")?;
            let label = format!("{line} {current}");
            close(dc, number(&row, 14 + index)?, 5e-6, 2e-15, &label);
            close(-y.re, number(&row, 18 + 2 * index)?, 5e-6, 2e-12, &label);
            close(-y.im, number(&row, 19 + 2 * index)?, 5e-6, 2e-12, &label);
            sum[0] += dc;
            sum[1] -= y.re;
            sum[2] -= y.im;
        }
        assert!(
            sum[0].abs() < 1e-14 && sum[1].abs() < 1e-11 && sum[2].abs() < 1e-11,
            "{line}: {sum:?}"
        );
    }
    Ok(())
}

#[test]
fn independent_terminal_noise() -> Result<()> {
    for line in NOISE.lines().skip(1) {
        let row: Vec<_> = line.split_whitespace().collect();
        let witness = PORTS
            .lines()
            .skip(1)
            .map(|line| line.split_whitespace().collect::<Vec<_>>())
            .find(|port| port[0] == row[0] && port[12] == "1" && port[13] == row[1])
            .context("missing matching port witness")?;
        let netlist = port_deck(&witness)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.circuit(&netlist)?;
        let plots = run(
            &config,
            &mut circuit,
            AnalysisKind::Noise,
            &["v(out)", "vb", "lin", "1", row[1], row[1]],
        )?;
        close(
            plots[0]
                .value("onoise_spectrum", 0)
                .context("missing output noise")?
                .re,
            number(&row, 2)?,
            2e-5,
            1e-18,
            line,
        );
    }
    Ok(())
}

#[test]
fn implicit_substrate_and_native_level_are_distinct() -> Result<()> {
    let netlist = project("vc c 0 1\nvb b 0 .7\nq1 c b 0 mx\n.model mx npn(level=2)")?;
    let config = RunConfig::from_netlist(&netlist)?;
    let circuit = config.circuit(&netlist)?;
    let device = circuit.device("q1").context("missing device")?;
    assert_eq!(device.external_terminals()[3], NodeId::GROUND);
    assert!(device.prepared_batch_key().is_some());
    let raw = Parser::new().parse_deck(&source_deck())?;
    let resolver = ModelResolver::new(&raw.models)?;
    let model = resolver
        .resolve(&raw.devices[0])?
        .context("missing native model")?;
    assert_eq!(model.levels().backend, ModelBackend::Bjt);
    Ok(())
}

fn source_deck() -> ngspice_rs::netlist::source::Deck {
    parse_deck_text(
        Path::new("native.cir"),
        "Native bipolar\nq1 c b 0 mx\n.model mx npn(level=2)\n.end\n",
    )
}

#[test]
fn ambient_and_occurrence_temperature_rebind() -> Result<()> {
    let netlist = project(
        ".temp 27\nva ca 0 -.9\nvr cr 0 -.9\nvh ch 0 -.9\nvb b 0 -.69\nvs s 0 .1\nqa ca b 0 s mx area=1.5 m=.75\nqr cr b 0 s mx area=1.5 m=.75 dtemp=98\nqh ch b 0 s mx area=1.5 m=.75 temp=125\n.model mx pnp(level=2 mult=2 rcblx=2 rcbli=3 tref=27 cbeo=25f cbco=31f)\n.options abstol=1e-18 reltol=1e-9 vntol=1e-10 gmin=1e-13",
    )?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.set_observations(&["@qa[temp]".into(), "@qr[temp]".into(), "@qh[temp]".into()])?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::OperatingPoint,
        [] as [&str; 0],
    ))?;
    let mut context = config.context();
    let cold = plan.run(&mut circuit, &context)?;
    let witness = PORTS
        .lines()
        .skip(1)
        .find(|line| line.starts_with("forward_p\t"))
        .context("missing hot witness")?;
    let row: Vec<_> = witness.split_whitespace().collect();
    let expected = number(&row, 14)?;
    for pin in ["i(vr)", "i(vh)"] {
        close(
            -cold.value(pin, 0).context("missing current")?.re,
            expected,
            5e-6,
            2e-15,
            pin,
        );
    }
    for (name, temperature) in [("@qa[temp]", 27.), ("@qr[temp]", 125.), ("@qh[temp]", 125.)] {
        close(
            cold.value(name, 0).context("missing temperature")?.re,
            temperature,
            0.,
            1e-10,
            name,
        );
    }
    context.temperature = 125.;
    let hot = plan.run(&mut circuit, &context)?;
    for pin in ["i(va)", "i(vh)"] {
        close(
            -hot.value(pin, 0).context("missing current")?.re,
            expected,
            5e-6,
            2e-15,
            pin,
        );
    }
    close(
        hot.value("@qr[temp]", 0)
            .context("missing relative temperature")?
            .re,
        223.,
        0.,
        1e-10,
        "relative temperature",
    );
    Ok(())
}

#[test]
fn invalid_source_binding_rejected() {
    for (card, instance) in [
        ("level=1", ""),
        ("level=2.1", ""),
        ("level=2 unknown=1", ""),
        ("level=2 rth=1", ""),
        ("level=2", "area=0"),
        ("level=2", "m=-1"),
    ] {
        let text = format!(
            "Invalid model\nq1 c b 0 mx {instance}\n.model mx pspice_mextram50412p1_npn({card})\n.end\n"
        );
        assert!(
            Parser::new()
                .parse_deck(&parse_deck_text(Path::new("invalid.cir"), &text))
                .and_then(|netlist| Circuit::from_netlist(&netlist))
                .is_err(),
            "{text}"
        );
    }
}

fn interpolate_current(plot: &Plot, times: &[f64], name: &str, time: f64) -> Result<f64> {
    let upper = times.partition_point(|value| *value < time);
    ensure!(
        upper > 0 && upper < times.len(),
        "reference sample outside trace"
    );
    let lower = upper - 1;
    let a = plot.value(name, lower).context("missing lower current")?.re;
    let b = plot.value(name, upper).context("missing upper current")?.re;
    Ok(-((time - times[lower]) / (times[upper] - times[lower])).mul_add(b - a, a))
}

#[test]
fn independent_full_device_transient_and_charge_conservation() -> Result<()> {
    let reference = include_str!("fixtures/mextram/transient.tsv");
    let rows = reference
        .lines()
        .skip(1)
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for (polarity, family, p) in [("1", "npn", 1.), ("-1", "pnp", -1.)] {
        let fine = rows
            .iter()
            .filter(|row| row[0] == polarity && row[1] == "0.01n")
            .collect::<Vec<_>>();
        let coarse = rows
            .iter()
            .filter(|row| row[0] == polarity && row[1] == "0.02n")
            .collect::<Vec<_>>();
        assert_eq!(fine.len(), 151);
        assert_eq!(fine.len(), coarse.len());
        for method in ["gear", "trap"] {
            let netlist = project(&format!(
                ".temp 27\nvc c 0 {}\nvb b 0 PWL(0 {} 10n {} 20n {} 30n {})\nve e 0 0\nvs s 0 {}\nq1 c b e s mx area=1.5\n.model mx {family}(level=2 rcblx=2 rcbli=3 tref=27 cbeo=25f cbco=31f)\n.options abstol=1e-18 reltol=1e-8 vntol=1e-10 gmin=1e-13 method={method}",
                1.5 * p,
                0.65 * p,
                0.75 * p,
                0.75 * p,
                0.65 * p,
                -0.2 * p
            ))?;
            let config = RunConfig::from_netlist(&netlist)?;
            let mut circuit = config.circuit(&netlist)?;
            let plots = run(
                &config,
                &mut circuit,
                AnalysisKind::Transient,
                &["0.2n", "30n", "0", "0.005n"],
            )?;
            let plot = &plots[0];
            let times = (0..plot.point_count())
                .map(|index| Ok(plot.value("time", index).context("missing time")?.re))
                .collect::<Result<Vec<_>>>()?;
            let mut checked = 0;
            for (row, coarse_row) in fine.iter().zip(&coarse) {
                let time = number(row, 2)?;
                close(
                    time,
                    number(coarse_row, 2)?,
                    1e-12,
                    1e-20,
                    "reference sample time",
                );
                // Source derivatives jump at the PWL corners; neither
                // integrator's interpolated sample there is a pointwise
                // witness for the derivative.
                if [0., 10e-9, 20e-9, 30e-9]
                    .iter()
                    .any(|corner| (time - corner).abs() <= 0.21e-9)
                {
                    continue;
                }
                let mut kcl = 0.;
                for (index, current) in CURRENTS.into_iter().enumerate() {
                    let actual = interpolate_current(plot, &times, current, time)?;
                    let expected = number(row, 3 + index)?;
                    let refinement = (expected - number(coarse_row, 3 + index)?).abs();
                    let label = format!("{family} {method} {time:e} {current}");
                    assert!(
                        refinement <= 5e-4_f64.mul_add(expected.abs(), 1e-10),
                        "unconverged reference {label}: {refinement}"
                    );
                    close(actual, expected, 5e-4, refinement + 1e-10, &label);
                    kcl += actual;
                }
                assert!(kcl.abs() < 1e-11, "{family} {method} {time:e}: KCL {kcl:e}");
                checked += 1;
            }
            assert!(checked > 130);
        }
    }
    Ok(())
}
