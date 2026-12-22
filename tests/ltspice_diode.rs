//! Independent source-family, topology and electrical witnesses for #258.

use ngspice_conformance::arithmetic as oracle_math;

use std::sync::Arc;

use anyhow::{Context, Result, ensure};
use model_preprocess_command::WorkBudget;
use ngspice_rs::{
    analysis::{
        AnalysisInput, OutputSampling, Plot, RunConfig, TimingSegment, TransientSchedule,
        prepared_plan::PreparedAnalysisPlan,
    },
    devices::{Circuit, subckt::PreparedDeclarations},
    netlist::{
        Parser,
        ast::{Netlist, ScopedCardKind},
        source::parse_deck_text,
    },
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
        ngspice_rs::netlist::ParsedDeck::electrical_only(deck),
        source_plan,
        PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
            bsim3: Some(&bundle.bsim3),
        },
        |_, target| {
            Err(SpiceError::circuit(format!(
                "unexpected sweep target: {target:?}"
            )))
        },
        None,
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
            (2.005_899_841_882_474e-14, 21.696_674_529_336_967)
        } else {
            (0.500_000_000_000_001, 0.)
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
        21.696_674_529_336_967,
        1e-8,
        1e-20,
    )?;
    close(
        "scoped ideal",
        -result[0].value("i(v2)", 0).context("i(v2)")?.re,
        0.500_000_000_000_001,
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

fn intrinsic_cases() -> Result<Vec<model_kernel_diode::ltspice_semiconductor::PreparedInstance>> {
    use model_kernel_diode::{compile_ltspice, ltspice_semiconductor::Instance};
    fn assignments(text: &str) -> Result<Vec<(&str, f64)>> {
        text.split_whitespace()
            .map(|field| {
                let (name, value) = field.split_once('=').context("missing assignment")?;
                Ok((name, value.parse()?))
            })
            .collect()
    }
    include_str!("fixtures/ltspice_diode/junction-intrinsic-cases.tsv")
        .lines()
        .map(|row| {
            let fields: Vec<_> = row.split('|').collect();
            let [_, model, instance] = fields.as_slice() else {
                anyhow::bail!("invalid junction case")
            };
            let model = compile_ltspice(assignments(model)?)?;
            let mut input = Instance::default();
            for (key, value) in assignments(instance)? {
                match key {
                    "area" => input.area = value,
                    "m" => input.multiplier = value,
                    "n" => input.series = value,
                    "temp" => input.temperature = value + 273.15,
                    _ => anyhow::bail!("unknown fixture input {key}"),
                }
            }
            Ok(model.bind(input)?)
        })
        .collect()
}

fn intrinsic_current(
    device: &model_kernel_diode::ltspice_semiconductor::PreparedInstance,
    voltage: f64,
) -> Result<(f64, f64)> {
    let mut current = 0.;
    let mut conductance = 0.;
    for branch in [device.bulk, device.sidewall].into_iter().flatten() {
        ensure!(branch.resistance().to_bits() == 0_f64.to_bits());
        let value = branch.evaluate(voltage)?.total;
        current += value.current;
        conductance += value.conductance;
    }
    Ok((current, conductance))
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
    let cases = intrinsic_cases()?;
    let table = include_str!("fixtures/ltspice_diode/junction-intrinsic-dc.tsv");
    let rows = table.lines().skip(1);
    ensure!(result[0].point_count() == rows.clone().count());
    let abstol = config
        .transient()
        .abstol
        .context("missing explicit current tolerance")?;
    let reltol = config.context().reltol;
    for (index, row) in rows.enumerate() {
        let fields = row
            .split('\t')
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        ensure!(fields.len() == cases.len() + 1);
        let bias = result[0]
            .value("v(x)", index)
            .context("missing source voltage")?
            .re;
        close("sweep bias", bias, fields[0], 0., 2e-12)?;
        for (probe, (device, &expected)) in cases.iter().zip(&fields[1..]).enumerate() {
            let name = format!("i(v{probe}) at {}", fields[0]);
            let current = result[0]
                .value(&format!("i(v{probe})"), index)
                .with_context(|| name.clone())?
                .re;
            // Compare the exact constitutive law to the independent witness,
            // then qualify the converged circuit residual at its actual bias.
            let (reference, conductance) = intrinsic_current(device, fields[0])?;
            let bias_uncertainty = if fields[0].abs() < f64::EPSILON {
                2. * f64::EPSILON * conductance.abs()
            } else {
                0.
            };
            close(
                &format!("{name} law"),
                reference,
                expected,
                3e-8,
                2e-18 + bias_uncertainty,
            )?;
            let (actual_law, _) = intrinsic_current(device, bias)?;
            close(&format!("{name} KCL"), current, actual_law, reltol, abstol)?;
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
        let offset = deck.options.len();
        let end = deck
            .cards
            .iter()
            .position(|card| card.kind == ScopedCardKind::End)
            .unwrap_or(deck.cards.len());
        let extra = options.cards.into_iter().filter_map(|mut card| {
            if let ScopedCardKind::Options(index) = card.kind {
                card.kind = ScopedCardKind::Options(offset + index);
                Some(card)
            } else {
                None
            }
        });
        deck.cards.splice(end..end, extra);
        deck.options.extend(options.options);
    }
    let config = RunConfig::from_netlist(&deck)?;
    let circuit = config.prepared_circuit(
        &deck,
        PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
            bsim3: Some(&bundle.bsim3),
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
            .run(&mut circuit, &context)
            .with_context(|| format!("{name}: current-biased operating point"))?;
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
    ensure!(config.method() == Some(ngspice_rs::analysis::IntegrationFamily::Gear));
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
        oracle_math::product_add(
            12. * local.signum() * 1e10 * (local / 50.).powi(2),
            (-50. / local.abs()).exp(),
            capacitance * slope,
        )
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

#[test]
fn raw_output_options_preserve_scoped_validation_and_electrical_options() -> Result<()> {
    let source = "Raw-file controls\n.param pw=0 nd=15\nV1 x 0 1\nR1 x 0 1k\n.options reltol=1m,PlotWinSize pw\n+ numdgt={nd} plotreltol=1m plotvntol=-1 plotabstol=1n\n.options plotwinsize={2**3}\n.options reltol=1e-4\n.op\n.end\n";
    let (_, config, _) = native_witness(source, "")?;
    plots(source)?;
    let names = config
        .ignored()
        .iter()
        .map(|option| option.name.as_str())
        .collect::<Vec<_>>();
    ensure!(
        names
            == [
                "ltspice_output_plotwinsize",
                "ltspice_output_numdgt",
                "ltspice_output_plotreltol",
                "ltspice_output_plotvntol",
                "ltspice_output_plotabstol",
                "ltspice_output_plotwinsize",
            ]
    );
    ensure!(
        config
            .ignored()
            .iter()
            .all(|option| option.reason.contains("no electrical effect"))
    );
    close(
        "electrical tolerance",
        config.context().reltol,
        1e-4,
        0.,
        0.,
    )?;
    for option in [
        "plotwinsize={missing}",
        "numdgt=garbage",
        "plotwinsize",
        "numdgt={1/0}",
        "unknown=1",
    ] {
        let invalid =
            format!("Invalid output control\nV1 x 0 1\nR1 x 0 1k\n.options {option}\n.op\n.end\n");
        ensure!(plots(&invalid).is_err(), "{option} unexpectedly accepted");
    }
    Ok(())
}

#[test]
fn semiconductor_perimeter_spelling_is_dialect_specific() -> Result<()> {
    for row in include_str!("fixtures/ltspice_diode/junction-perimeter-ac.tsv").lines() {
        let fields: Vec<_> = row.split('\t').collect();
        let [voltage, pj, perim] = fields.as_slice() else {
            anyhow::bail!("invalid perimeter witness")
        };
        let source = format!(
            "Perimeter spelling\nV1 x 0 DC {voltage} AC 1\nV2 y 0 DC {voltage} AC 1\nD1 x 0 dm PJ=2\nD2 y 0 dm PERIM=2\n.model dm D(is=1e-12 n=1.5 isw=1e-10 ns=2 cjsw=2e-9)\n{OPTIONS}\n.ac lin 1 1k 1k\n.end\n"
        );
        let result = plots(&source)?;
        for (name, expected) in [("i(v1)", pj), ("i(v2)", perim)] {
            let (g, b) = expected.split_once(',').context("invalid complex value")?;
            let current = result[0]
                .value(name, 0)
                .context("missing terminal current")?;
            close(name, -current.re, g.parse()?, 5e-7, 1e-15)?;
            close(name, -current.im, b.parse()?, 5e-7, 1e-15)?;
        }
    }
    Ok(())
}

#[test]
fn vp_recovery_transient_storage_reaches_terminal() -> Result<()> {
    for (uic, area, side) in [
        (false, 0.5, false),
        (false, 0.5, true),
        (false, 2., false),
        (false, 2., true),
        (true, 0.5, false),
        (true, 0.5, true),
        (true, 2., false),
        (true, 2., true),
    ] {
        let perim = if side { 2. } else { 0. };
        let source = format!(
            "VP recovery\nVx x 0 PWL(0 .3 20n .3 60n .9 100n .9 120n -.2 180n -.2 220n .6 300n .6)\nD1 x 0 dm {area}\n.model dm D(Is=1e-12 N=1.5 Tt=5n Vp=.5 Rs=.1 Cjo=1n Vj=.8 M=.4 Isw=1e-10 Ns=2 Perim={perim} Cjsw=.4n Vjsw=.7 Mjsw=.4)\n.options gmin=1e-12 reltol=1e-8 abstol=1e-14 vntol=1e-11\n.tran 0 300n 0 .001n\n.end\n"
        );
        let (_dir, config, mut circuit) = native_witness(&source, "method=gear")?;
        let mut req = AnalysisInput::new(AnalysisKind::Transient);
        req.uic = uic;
        let timing = [TimingSegment {
            until: 300e-9,
            step: 1e-12,
        }];
        req.transient_schedule = Some(TransientSchedule::new(
            0.,
            timing.to_vec(),
            timing.to_vec(),
            1e-12,
            OutputSampling::Accepted,
        )?);
        let plot = config.plan(req)?.run(&mut circuit, &config.context())?;
        let mut row = 0;
        let mut n = 0;
        let mut max_error = 0_f64;
        for line in include_str!("fixtures/ltspice_diode/vp-transient.tsv")
            .lines()
            .skip(1)
        {
            let data = line
                .split('\t')
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let [mode, a, s, t, _, current] = data.as_slice() else {
                anyhow::bail!("fixture shape")
            };
            if (*mode != 0.) != uic
                || !oracle_math::equal(*a, area)
                || (*s != 0.) != side
                || (uic && *t == 0.)
            {
                continue;
            }
            while row + 1 < plot.point_count()
                && plot.value("time", row + 1).context("time")?.re < *t
            {
                row += 1;
            }
            let t0 = plot.value("time", row).context("lower time")?.re;
            let y0 = -plot.value("i(vx)", row).context("lower current")?.re;
            let actual = if (t0 - t).abs() <= 4. * f64::EPSILON * t0.abs().max(t.abs()) {
                y0
            } else {
                let t1 = plot
                    .value("time", row + 1)
                    .with_context(|| {
                        format!("upper time missing at reference {t:e}, last time {t0:e}")
                    })?
                    .re;
                let y1 = -plot.value("i(vx)", row + 1).context("upper current")?.re;
                ensure!(
                    t0 <= *t && *t <= t1 && t1 > t0,
                    "reference {t:e} not covered by [{t0:e}, {t1:e}]"
                );
                ((t - t0) / (t1 - t0)).mul_add(y1 - y0, y0)
            };
            max_error = max_error.max((actual - current).abs());
            close(
                &format!("VP uic={uic} area={area} side={side} t={t:e}"),
                actual,
                *current,
                1e-5,
                1e-7,
            )?;
            n += 1;
        }
        eprintln!("VP uic={uic} area={area} side={side}: {n} samples, maximum error {max_error:e}");
        ensure!(n > 140);
    }
    Ok(())
}

#[test]
fn vp_recovery_instances_share_only_identical_artifact_shapes() -> Result<()> {
    let source = format!(
        "VP recovery shapes\nV1 a 0 .6 AC 1\nV2 b 0 .6 AC 1\nV3 c 0 .6 AC 1\nV4 d 0 .6 AC 1\nV5 e 0 .6 AC 1\nV6 f 0 .6 AC 1\nD1 a 0 dm .5\nD2 b 0 dm 2\nD3 c 0 dm area=0\nD4 d 0 dm perim=2\nD5 e 0 dm temp=40\nD6 f 0 dm 2 temp=70\n.model dm D(Is=1e-12 N=1.5 Tt=5n Vp=.5 Rs=.1 Cjo=1n Isw=1e-10 Ns=2 Cjsw=.4n Rsw=4)\n{OPTIONS}\n.ac lin 1 1Meg 1Meg\n.end\n"
    );
    let (_dir, config, mut circuit) = native_witness(&source, "")?;
    let key = |name| {
        circuit
            .devices()
            .iter()
            .find(|device| device.name() == name)
            .and_then(|device| device.prepared_batch_key())
            .with_context(|| format!("missing artifact for {name}"))
    };
    let ambient = key("d1")?;
    let disabled = key("d3")?;
    let sidewall = key("d4")?;
    let absolute = key("d5")?;
    ensure!(ambient == key("d2")? && absolute == key("d6")?);
    ensure!(
        [ambient, disabled, sidewall, absolute]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            == 4
    );
    let names = circuit.unknown_names();
    for name in ["d1", "d2", "d4", "d5", "d6"] {
        for role in ["recovery_core_current", "recovery_filtered_current"] {
            let expected = format!("{name}#prepared_{role}");
            ensure!(names.iter().any(|label| label == &expected), "{expected}");
        }
    }
    ensure!(!names.iter().any(|label| label.starts_with("d3#prepared_")));
    ensure!(
        names
            .iter()
            .any(|label| label == "d4#prepared_sidewall_anode")
    );
    let ac = config
        .plan(AnalysisInput::with_arguments(
            AnalysisKind::Ac,
            ["lin", "1", "1Meg", "1Meg"],
        ))?
        .run(&mut circuit, &config.context())?;
    let disabled_current = ac.value("i(v3)", 0).context("disabled current")?;
    close("disabled real current", disabled_current.re, 0., 0., 1e-18)?;
    close(
        "disabled imaginary current",
        disabled_current.im,
        0.,
        0.,
        1e-18,
    )?;
    Ok(())
}

#[test]
fn vp_recovery_shunts_only_electrical_voltage_coordinates() -> Result<()> {
    let source = format!(
        "VP recovery shunts\nV1 a 0 .6 AC 1\nD1 a 0 dm perim=2\n.model dm D(Is=1e-12 N=1.5 Tt=5n Vp=.5 Rs=.1 Cjo=1n Isw=1e-10 Ns=2 Cjsw=.4n Rsw=4)\n{OPTIONS}\n.ac lin 1 1Meg 1Meg\n.end\n"
    );
    let (_dir, _config, circuit) = native_witness(&source, "rshunt=1k cshunt=1p")?;
    let diode = circuit.device("d1").context("prepared diode")?;
    ensure!(diode.non_voltage_nodes().len() == 2);
    for node in diode.terminals() {
        if *node == ngspice_rs::primitives::NodeId::GROUND {
            continue;
        }
        let shunt = circuit.device(&format!("r__rshunt_{}", node.index()));
        ensure!(shunt.is_none() == diode.non_voltage_nodes().contains(node));
    }
    Ok(())
}
