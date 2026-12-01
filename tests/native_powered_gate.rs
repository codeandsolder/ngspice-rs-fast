//! Replay independent terminal observations through native circuit execution.
use ngspice_rs::analysis::{AnalysisInput, AnalysisPlan, RunConfig, companion_transient};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};
use std::fmt::Write as _;
use std::path::Path;

fn deck(text: &str) -> SpiceResult<(Circuit, RunConfig)> {
    let source = Parser::new().parse_deck(&parse_deck_text(Path::new("gate.cir"), text))?;
    let config = RunConfig::from_netlist(&source)?;
    let circuit = config.circuit(&source)?;
    Ok((circuit, config))
}

fn plan(config: &RunConfig, kind: AnalysisKind, args: &[&str]) -> SpiceResult<AnalysisPlan> {
    config.plan(AnalysisInput::with_arguments(kind, args.iter().copied()))
}

fn close(row: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        actual.is_finite()
            && (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{row}: {actual:.17e} != {expected:.17e}"
    );
}

fn number(text: &str) -> f64 {
    text.parse().unwrap()
}

const CURRENTS: [&str; 4] = ["i(vdd)", "i(vss)", "i(vq)", "i(vbar)"];

#[test]
fn independent_bias_terminal_currents() -> SpiceResult<()> {
    for row in include_str!("fixtures/native-powered-gate/gate_dc.psv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('|').collect();
        let [kind, dd, ss, inputs, params, gmin, q, bar, expected @ ..] = fields.as_slice() else {
            panic!("bad DC fixture");
        };
        let operation = match *kind {
            "AND" => 0,
            "OR" => 1,
            "XOR" => 3,
            _ => panic!("bad selector"),
        };
        let mut sources = String::new();
        let mut nodes = Vec::new();
        for (index, input) in inputs.split(',').enumerate() {
            if input == "_" {
                nodes.push("null".to_owned());
            } else {
                let node = format!("in{index}");
                writeln!(sources, "vi{index} {node} 0 {input}").unwrap();
                nodes.push(node);
            }
        }
        let text = format!(
            "rail gate bias\nvdd dd 0 {dd}\nvss ss 0 {ss}\nvq q 0 {q}\nvbar bar 0 {bar}\n{sources}a1 %vd(dd ss) %v[q bar] %v[{}] model\n.model model rail_powered_gate(operation={operation} {params})\n.options gmin={gmin}\n.end\n",
            nodes.join(" ")
        );
        let (mut circuit, config) = deck(&text)?;
        let plot = plan(&config, AnalysisKind::OperatingPoint, &[])?
            .run(&mut circuit, &config.context())?;
        for (name, expected) in CURRENTS.into_iter().zip(expected) {
            close(
                row,
                plot.value(name, 0).unwrap().re,
                number(expected),
                2e-10,
                1e-15,
            );
        }
    }
    Ok(())
}

#[test]
fn independent_ac_terminal_basis() -> SpiceResult<()> {
    for row in include_str!("fixtures/native-powered-gate/gate_ac.psv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('|').collect();
        let [_, params, dd, ss, gmin, column, frequency, expected @ ..] = fields.as_slice() else {
            panic!("bad AC fixture");
        };
        let mut sources = String::new();
        for (name, node, voltage) in [
            ("vdd", "dd", *dd),
            ("vss", "ss", *ss),
            ("vq", "out", "1.85"),
            ("vbar", "bar", "2.1"),
        ] {
            writeln!(
                sources,
                "{name} {node} 0 dc {voltage} ac {}",
                u8::from(node == *column)
            )
            .unwrap();
        }
        let text = format!(
            "rail gate AC\n{sources}vin in 0 {dd}\na1 %vd(dd ss) %v[out bar] %v[in null] model\n.model model rail_powered_gate({params})\n.options gmin={gmin}\n.end\n"
        );
        let (mut circuit, config) = deck(&text)?;
        let plot = plan(
            &config,
            AnalysisKind::Ac,
            &["lin", "1", frequency, frequency],
        )?
        .run(&mut circuit, &config.context())?;
        for (name, pair) in CURRENTS.into_iter().zip(expected.chunks_exact(2)) {
            let actual = plot.value(name, 0).unwrap();
            close(row, actual.re, number(pair[0]), 2e-10, 1e-18);
            close(row, actual.im, number(pair[1]), 2e-10, 1e-18);
        }
    }
    Ok(())
}

#[test]
fn independent_output_and_input_noise() -> SpiceResult<()> {
    const REFERENCE_K: f64 = 1.380_649e-23;
    let ratio = ngspice_rs::devices::noise::BOLTZMANN / REFERENCE_K;
    for row in include_str!("fixtures/native-powered-gate/gate_noise.psv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('|').collect();
        let [
            case,
            params,
            dd,
            ss,
            input,
            load,
            temp,
            gmin,
            frequency,
            output_psd,
            input_psd,
        ] = fields.as_slice()
        else {
            panic!("bad noise fixture");
        };
        let text = format!(
            "rail gate noise\nvdd dd 0 dc {dd} ac 1\nvss ss 0 {ss}\nvin in 0 {input}\nrload q ss {load}\na1 %vd(dd ss) %v[q null] %v[in] model\n.model model rail_powered_gate({params})\n.options gmin={gmin}\n.temp {temp}\n.end\n"
        );
        let (mut circuit, config) = deck(&text)?;
        let plots = plan(
            &config,
            AnalysisKind::Noise,
            &["v(q)", "vdd", "lin", "1", frequency, frequency],
        )?
        .run_plots(&mut circuit, &config.context())?;
        close(
            row,
            plots[0].value("onoise_spectrum", 0).unwrap().re.powi(2),
            number(output_psd) * ratio,
            2e-8,
            1e-30,
        );
        // The zero-transfer rows have a source-specific finite sentinel.
        if *case != "1" {
            close(
                row,
                plots[0].value("inoise_spectrum", 0).unwrap().re.powi(2),
                number(input_psd) * ratio,
                2e-8,
                1e-30,
            );
        }
    }
    Ok(())
}

#[test]
fn interrupted_complementary_motion_through_native_transient() -> SpiceResult<()> {
    let text = "rail gate interrupted\nvdd dd 0 5\nvss ss 0 0\nvin in 0 PWL(0 0 1u 0 1.01u 5 1.4u 5 1.41u 0 1.7u 0 1.71u 5 4u 5 4.01u 0 7u 0)\nvq q 0 0.4\na1 %vd(dd ss) %v[q null] %v[in] model\n.model model rail_powered_gate(source_resistance=11 sink_resistance=37 impedance_multiplier=2.3 rise_time=1u fall_time=2u)\n.options reltol=1e-9 abstol=1e-14\n.end\n";
    let (mut circuit, config) = deck(text)?;
    let p = plan(&config, AnalysisKind::Transient, &["1n", "7u", "0", "0.1n"])?;
    let (plot, stats) = companion_transient(&mut circuit, &p, &config.context())?;
    let times: Vec<_> = (0..plot.point_count())
        .map(|i| plot.value("time", i).unwrap().re)
        .collect();
    let phase = |i| {
        let upper = -plot.value("i(vdd)", i).unwrap().re / 4.6;
        let lower = plot.value("i(vss)", i).unwrap().re / 0.4;
        upper / (upper + lower)
    };
    for row in include_str!("fixtures/native-phase-motion/gate-samples.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        if fields[0] != "interrupt-q" {
            continue;
        }
        let time = number(fields[1]);
        let right = times.partition_point(|&t| t < time);
        let actual = if right == 0 {
            phase(0)
        } else if right == times.len() {
            phase(right - 1)
        } else {
            let fraction = (time - times[right - 1]) / (times[right] - times[right - 1]);
            fraction.mul_add(phase(right) - phase(right - 1), phase(right - 1))
        };
        close(row, actual, number(fields[2]), 0., 1e-6);
    }
    assert!(stats.device_event_landings > 0);
    Ok(())
}
