//! Independent source-family, topology and electrical witnesses for #258.
use std::sync::Arc;

use anyhow::{Context, Result, ensure};
use model_preprocess_command::WorkBudget;
use ngspice_rs::{
    analysis::{
        AnalysisInput, OutputSampling, Plot, RunConfig, TimingSegment, TransientSchedule,
        prepared_plan::PreparedAnalysisPlan,
    },
    devices::{Circuit, subckt::PreparedDeclarations},
    netlist::{Parser, ast::Netlist, source::parse_deck_text},
    primitives::{AnalysisKind, SpiceError},
};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Request, SourceInput, prepare,
};

fn prepare_deck(source: &str) -> Result<(tempfile::TempDir, PreparedBundle, Netlist)> {
    let dir = tempfile::tempdir()?;
    let bundle = prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::Bytes {
                origin: dir.path().join("source.cir"),
                bytes: Arc::from(source.as_bytes()),
            },
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        std::fs::write(dir.path().join(&artifact.filename), &artifact.bytes)?;
    }
    let deck = Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?;
    Ok((dir, bundle, deck))
}

fn plots(source: &str) -> Result<Vec<Plot>> {
    let (_dir, bundle, deck) = prepare_deck(source)?;
    let source_plan = bundle
        .analysis_plan
        .as_ref()
        .context("missing typed source analysis plan")?;
    let budget = WorkBudget::default();
    let plan = PreparedAnalysisPlan::bind(
        deck,
        source_plan,
        PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
        },
        |_, target| {
            Err(SpiceError::circuit(format!(
                "unexpected sweep target: {target:?}"
            )))
        },
        &budget,
    )?;
    let mut plots = Vec::new();
    plan.run(&budget, |result| {
        plots.extend(result.plots);
        Ok(())
    })?;
    Ok(plots)
}

fn close(name: &str, actual: f64, expected: f64, relative: f64, absolute: f64) -> Result<()> {
    ensure!(
        (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{name}: {actual:.17e} != {expected:.17e}"
    );
    Ok(())
}

const OPTIONS: &str = ".options gmin=1e-12 reltol=1e-10 abstol=1e-14 vntol=1e-12";

#[test]
fn fn_source_geometry_overrides_signed_values_and_invalid_domains() -> Result<()> {
    for row in include_str!("fixtures/ltspice_diode/fn-geometry-ac.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('|').collect();
        let [name, bias, model, instance, real, imaginary] = fields.as_slice() else {
            anyhow::bail!("invalid Fowler–Nordheim AC witness");
        };
        let re: f64 = real.parse()?;
        let im: f64 = imaginary.parse()?;
        let source = format!(
            "FN geometry {name}\nVx x 0 DC {bias} AC 1\nD1 x 0 dm {instance}\n.model dm D(Level=2 {model})\n{OPTIONS}\n.ac lin 1 1k 1k\n.end\n"
        );
        let actual = plots(&source);
        if !re.is_finite() || !im.is_finite() {
            ensure!(actual.is_err(), "{name}: expected invalid physical domain");
        } else {
            let actual = actual.with_context(|| (*name).to_owned())?;
            let current = actual[0]
                .value("i(vx)", 0)
                .context("missing F-N terminal current")?;
            close(name, current.re, re, 3e-8, 1e-18)?;
            close(name, current.im, im, 3e-8, 1e-18)?;
        }
    }
    Ok(())
}

#[test]
fn ordered_level_dispatch_is_lexically_resolved_and_not_native_d() -> Result<()> {
    for (level, is_fn) in [
        ("-2", false),
        ("-.5", false),
        ("0", false),
        ("1", false),
        ("1.499999999", false),
        ("1.5", true),
        ("2", true),
        ("2.499999999", true),
        ("2.5", false),
        ("3", false),
        ("100", false),
        ("1 level=2", true),
        ("2 level=1", false),
    ] {
        let deck = format!(
            "ordered selector\nVx x 0 DC 2 AC 1\nD1 x 0 dm\n.model dm D(Ron=2 Roff=100 Vfwd=1 Level={level})\n{OPTIONS}\n.ac lin 1 1k 1k\n.end\n"
        );
        let result = plots(&deck)?;
        let current = result[0].value("i(vx)", 0).context("current")?;
        let (g, b) = if is_fn {
            (2.0058998418824741e-14, 21.696674529336967)
        } else {
            (0.500000000000001, 0.)
        };
        close(level, -current.re, g, 1e-8, 1e-20)?;
        close(level, -current.im, b, 1e-8, 1e-20)?;
    }
    let deck = format!(
        "scoped level\nV1 a 0 DC 2 AC 1\nV2 b 0 DC 2 AC 1\n.subckt cell p n params: selector=1\nD1 p n dm\n.model dm D(Ron=2 Roff=100 Vfwd=1 Level={{selector}})\n.ends cell\nx1 a 0 cell selector=2\nx2 b 0 cell selector=1\n{OPTIONS}\n.ac lin 1 1k 1k\n.end\n"
    );
    let result = plots(&deck)?;
    close(
        "scoped FN",
        -result[0].value("i(v1)", 0).context("i(v1)")?.im,
        21.696674529336967,
        1e-8,
        1e-20,
    )?;
    close(
        "scoped ideal",
        -result[0].value("i(v2)", 0).context("i(v2)")?.re,
        0.500000000000001,
        1e-8,
        1e-20,
    )?;
    Ok(())
}

#[test]
fn fn_external_dc_and_ac_match_vendor() -> Result<()> {
    for row in include_str!("fixtures/ltspice_diode/fn-ac.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('\t').collect();
        let [name, voltage, tox, ml, mw, il, iw, m, n, current, g, b] = fields.as_slice() else {
            anyhow::bail!("invalid F-N point fixture");
        };
        let mut instance = format!("m={m} n={n}");
        for (key, value) in [("l", il), ("w", iw)] {
            if *value != "-" {
                use std::fmt::Write as _;
                write!(instance, " {key}={value}")?;
            }
        }
        let source = format!(
            "FN {name}\nVx x 0 DC {voltage} AC 1\nD1 x 0 dm {instance}\n.model dm D(level=2 tox={tox} l={ml} w={mw})\n{OPTIONS}\n.op\n.ac lin 1 1k 1k\n.end\n"
        );
        let g: f64 = g.parse()?;
        let b: f64 = b.parse()?;
        let actual = plots(&source);
        if !g.is_finite() || !b.is_finite() {
            ensure!(actual.is_err(), "{name}: invalid physical domain");
            continue;
        }
        let actual = actual.with_context(|| (*name).to_owned())?;
        if *current != "-" {
            let expected: f64 = current.parse()?;
            if expected.is_finite() {
                close(
                    name,
                    -actual[0].value("i(vx)", 0).context("OP current")?.re,
                    expected,
                    3e-8,
                    1e-18,
                )?;
            }
        }
        let ac = actual[1].value("i(vx)", 0).context("AC current")?;
        close(name, -ac.re, g, 3e-8, 1e-18)?;
        close(name, -ac.im, b, 3e-8, 1e-18)?;
    }
    Ok(())
}

#[test]
fn semiconductor_intrinsic_dc_matches_vendor_sweep() -> Result<()> {
    let source = include_str!("fixtures/ltspice_diode/junction-intrinsic.cir");
    let (_dir, config, mut circuit) = native_witness(source, "")?;
    let result = config
        .plan(AnalysisInput::with_arguments(
            AnalysisKind::DcSweep,
            ["vx", "-3.2", "1.5", ".02"],
        ))?
        .run_plots(&mut circuit, &config.context())?;
    let table = include_str!("fixtures/ltspice_diode/junction-intrinsic-dc.tsv");
    let rows = table.lines().skip(1);
    ensure!(result[0].point_count() == rows.clone().count());
    for (index, row) in rows.enumerate() {
        let fields = row
            .split('\t')
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        for (probe, &expected) in fields[1..].iter().enumerate() {
            let name = format!("i(v{probe})");
            let current = result[0]
                .value(&name, index)
                .with_context(|| name.clone())?
                .re;
            close(
                &format!("{name} at {}", fields[0]),
                current,
                expected,
                5e-7,
                1e-15,
            )?;
        }
    }
    Ok(())
}

#[test]
fn semiconductor_sidewall_shapes_match_complex_admittance() -> Result<()> {
    let cases: Vec<_> = include_str!("fixtures/ltspice_diode/junction-side-cases.tsv")
        .lines()
        .collect();
    for row in include_str!("fixtures/ltspice_diode/junction-side-ac-compact.tsv").lines() {
        let values: Vec<_> = row.split('\t').collect();
        ensure!(values.len() == cases.len() + 1);
        for (case, expected) in cases.iter().zip(&values[1..]) {
            let fields: Vec<_> = case.split('|').collect();
            let [name, model, instance] = fields.as_slice() else {
                anyhow::bail!("invalid sidewall case");
            };
            let (g, b) = expected.split_once(',').context("complex witness")?;
            let source = format!(
                "junction {name}\nVx x 0 DC {} AC 1\nD1 x 0 dm {instance}\n.model dm D({model})\n{OPTIONS}\n.ac lin 1 1k 1k\n.end\n",
                values[0]
            );
            let actual = plots(&source).with_context(|| format!("{name} at {}", values[0]))?;
            let current = actual[0].value("i(vx)", 0).context("AC current")?;
            close(name, -current.re, g.parse()?, 5e-7, 1e-15)?;
            close(name, -current.im, b.parse()?, 5e-7, 1e-15)?;
        }
    }
    Ok(())
}

// The vendor deck is the unchanged source of the circuit and its model
// parameters. For physical-law witnesses using vendor-only save, noise or
// integration policies, choose the independently specified native analysis
// explicitly. This exercises the same prepared electrical circuit; it does
// not claim implementation of the vendor output/analysis control language.
fn native_witness(
    source: &str,
    native_options: &str,
) -> Result<(tempfile::TempDir, RunConfig, Circuit)> {
    let (dir, bundle, mut deck) = prepare_deck(source)?;
    if !native_options.is_empty() {
        let options = Parser::new().parse_deck(&parse_deck_text(
            std::path::Path::new("witness-options.cir"),
            &format!("native witness options\n.options {native_options}\n.end\n"),
        ))?;
        deck.options.extend(options.options);
    }
    let config = RunConfig::from_netlist(&deck)?;
    let circuit = config.prepared_circuit(
        &deck,
        PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
        },
    )?;
    Ok((dir, config, circuit))
}

#[test]
fn fn_current_bias_and_shot_noise_match_vendor() -> Result<()> {
    for row in include_str!("fixtures/ltspice_diode/fn-noise.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('\t').collect();
        let [
            name,
            voltage,
            current,
            tox,
            ml,
            mw,
            il,
            iw,
            m,
            n,
            frequency,
            gain,
            noise,
        ] = fields.as_slice()
        else {
            anyhow::bail!("invalid F-N noise witness");
        };
        let mut instance = format!("m={m} n={n}");
        for (key, value) in [("l", il), ("w", iw)] {
            if *value != "-" {
                use std::fmt::Write as _;
                write!(instance, " {key}={value}")?;
            }
        }
        let source = format!(
            "FN {name}\nI1 0 out DC {current} AC 1\nD1 out 0 dm {instance}\n.model dm D(level=2 tox={tox} l={ml} w={mw})\n{OPTIONS}\n.op\n.ac lin 1 {frequency} {frequency}\n.noise V(out) I1 lin 1 {frequency} {frequency}\n.end\n"
        );
        let (_dir, config, mut circuit) =
            native_witness(&source, "").with_context(|| (*name).to_owned())?;
        let context = config.context();
        let op = config
            .plan(AnalysisInput::new(AnalysisKind::OperatingPoint))?
            .run(&mut circuit, &context)?;
        close(
            name,
            op.value("v(out)", 0).context("bias")?.re,
            voltage.parse()?,
            3e-8,
            1e-10,
        )?;
        let ac = config
            .plan(AnalysisInput::with_arguments(
                AnalysisKind::Ac,
                ["lin", "1", frequency, frequency],
            ))?
            .run(&mut circuit, &context)?;
        let response = ac.value("v(out)", 0).context("gain")?;
        let gain: f64 = gain.parse()?;
        close(name, response.re.hypot(response.im), gain, 3e-8, 1e-18)?;
        let spectrum = config
            .plan(AnalysisInput::with_arguments(
                AnalysisKind::Noise,
                ["v(out)", "i1", "lin", "1", frequency, frequency],
            ))?
            .run_plots(&mut circuit, &context);
        let expected: f64 = noise.parse()?;
        if expected.is_nan() {
            ensure!(
                spectrum.is_err(),
                "{name}: vendor's nonrepresentable shot noise must be rejected"
            );
        } else {
            let spectrum = spectrum.with_context(|| (*name).to_owned())?;
            close(
                name,
                spectrum[0]
                    .value("inoise_spectrum", 0)
                    .context("input noise")?
                    .re,
                expected,
                3e-7,
                1e-22,
            )?;
            close(
                name,
                spectrum[0]
                    .value("onoise_spectrum", 0)
                    .context("output noise")?
                    .re,
                expected * gain,
                3e-7,
                1e-22,
            )?;
        }
    }
    Ok(())
}

#[test]
fn fn_transient_charge_matches_vendor() -> Result<()> {
    let (_dir, config, mut circuit) = native_witness(
        include_str!("fixtures/ltspice_diode/fn-transient.cir"),
        "method=gear",
    )?;
    let mut request = AnalysisInput::new(AnalysisKind::Transient);
    // The source asks for accepted points and a maximum integration step
    // of 2 ms. Neither a fixed output grid nor interpolation is required.
    let timing = [TimingSegment {
        until: 3.,
        step: 0.002,
    }];
    request.transient_schedule = Some(TransientSchedule::new(
        0.,
        timing.to_vec(),
        timing.to_vec(),
        0.002,
        OutputSampling::Accepted,
    )?);
    let plot = config.plan(request)?.run(&mut circuit, &config.context())?;
    let capacitance = 12. * 0.345_313_3 / (2. * 50.);
    let current = |voltage: f64, slope: f64| {
        let local = voltage / 2.;
        12. * local.signum() * 1e10 * (local / 50.).powi(2) * (-50. / local.abs()).exp()
            + capacitance * slope
    };
    let slope = |time: f64| {
        if time < 1. {
            1.
        } else if time < 2. {
            0.
        } else {
            -1.
        }
    };
    for row in include_str!("fixtures/ltspice_diode/fn-transient-witness.tsv")
        .lines()
        .skip(1)
    {
        let data = row
            .split_ascii_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let [time, voltage, expected, _] = data.as_slice() else {
            anyhow::bail!("invalid transient reference");
        };
        close(
            "independent ramp",
            current(*voltage, slope(*time)),
            *expected,
            1e-9,
            1e-13,
        )?;
    }
    let mut count = 0;
    for row in 0..plot.point_count() {
        let time = plot.value("time", row).context("time")?.re;
        if [0., 1., 2., 3.]
            .iter()
            .any(|knot| (time - knot).abs() < 0.01)
        {
            continue;
        }
        let voltage = plot.value("v(x)", row).context("voltage")?.re;
        close(
            "terminal ramp current",
            -plot.value("i(vx)", row).context("terminal current")?.re,
            current(voltage, slope(time)),
            1e-7,
            2e-8,
        )?;
        count += 1;
    }
    ensure!(count > 100);
    Ok(())
}

#[test]
fn independent_sidewall_noise_sources_reach_the_terminal() -> Result<()> {
    fn measured_value(row: &str, name: &str) -> Result<f64> {
        let (_, value) = row
            .split('\t')
            .filter_map(|field| field.split_once('='))
            .find(|(key, _)| *key == name)
            .with_context(|| format!("missing measured {name}"))?;
        Ok(value.parse()?)
    }
    let measured = include_str!("fixtures/ltspice_diode/noise-side-extra.tsv");
    for line in include_str!("fixtures/ltspice_diode/noise-side-extra-cases.tsv").lines() {
        let fields: Vec<_> = line.split('|').collect();
        let [name, model, instance] = fields.as_slice() else {
            anyhow::bail!("invalid semiconductor noise case");
        };
        let source = format!(
            "semiconductor noise {name}\nI1 0 out DC 5u AC 1\nD1 out 0 dm {instance}\n.model dm D({model})\n{OPTIONS}\n.op\n.ac lin 1 1k 1k\n.noise V(out) I1 lin 1 1k 1k\n.end\n"
        );
        let prepared = native_witness(&source, "");
        if *name == "vp" {
            // Dynamic VP is a separate state law owned by the producer.
            let Err(error) = prepared else {
                anyhow::bail!("unqualified dynamic recovery was admitted");
            };
            ensure!(
                format!("{error:#}").contains("LTspice dynamic VP recovery"),
                "unexpected diagnostic: {error:#}"
            );
            continue;
        }
        let (_dir, config, mut circuit) = prepared.with_context(|| (*name).to_owned())?;
        let context = config.context();
        let prefix = format!("noise-side-extra-{name}\t");
        let mut rows = measured.lines().filter_map(|row| row.strip_prefix(&prefix));
        let bias = rows.next().context("missing bias")?;
        let noise = rows.next().context("missing noise measurement")?;
        let op = config
            .plan(AnalysisInput::new(AnalysisKind::OperatingPoint))?
            .run(&mut circuit, &context)?;
        close(
            name,
            op.value("v(out)", 0).context("bias")?.re,
            measured_value(bias, "V(out)")?,
            3e-7,
            1e-10,
        )?;
        let ac = config
            .plan(AnalysisInput::with_arguments(
                AnalysisKind::Ac,
                ["lin", "1", "1k", "1k"],
            ))?
            .run(&mut circuit, &context)?;
        let response = ac.value("v(out)", 0).context("gain")?;
        close(
            name,
            response.re.hypot(response.im),
            measured_value(noise, "gain")?,
            3e-7,
            1e-18,
        )?;
        let spectrum = config
            .plan(AnalysisInput::with_arguments(
                AnalysisKind::Noise,
                ["v(out)", "i1", "lin", "1", "1k", "1k"],
            ))?
            .run_plots(&mut circuit, &context)?;
        for (column, field) in [
            ("onoise_spectrum", "V(onoise)"),
            ("inoise_spectrum", "inoise"),
        ] {
            close(
                name,
                spectrum[0]
                    .value(column, 0)
                    .with_context(|| column.to_owned())?
                    .re,
                measured_value(noise, field)?,
                3e-7,
                1e-22,
            )?;
        }
        ensure!(rows.next().is_none(), "unexpected extra noise samples");
    }
    Ok(())
}
