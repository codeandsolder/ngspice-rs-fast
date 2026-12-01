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

fn transition_deck(case: &str, port: &str) -> String {
    let (supply, input, timing, power) = match case {
        "interrupt" => (
            "5",
            "PWL(0 0 1u 0 1.01u 5 1.4u 5 1.41u 0 1.7u 0 1.71u 5 4u 5 4.01u 0 7u 0)",
            "",
            "",
        ),
        "delay" => (
            "5",
            "PWL(0 0 1u 0 1.01u 5 1.2u 5 1.21u 0 3u 0 3.01u 5 5u 5 5.01u 0 8u 0)",
            "rise_delay=.5u fall_delay=.8u",
            "",
        ),
        "asymmetric" => (
            "5",
            "PWL(0 0 1u 0 1.01u 5 3u 5 3.01u 0 8u 0)",
            "rise_delay=.5u fall_delay=.8u",
            "",
        ),
        "power" => (
            "PWL(0 5 1u 5 2u 1 4u 1 5u 5 8u 5)",
            "5",
            "",
            "minimum_supply=3 off_upper_scale=.1 off_lower_scale=5",
        ),
        _ => panic!("bad motion reference case"),
    };
    let outputs = if port == "q" { "q null" } else { "null q" };
    format!(
        "rail gate motion\nvdd dd 0 {supply}\nvss ss 0 0\nvin in 0 {input}\nvq q 0 0.4\na1 %vd(dd ss) %v[{outputs}] %v[in] model\n.model model rail_powered_gate(source_resistance=11 sink_resistance=37 impedance_multiplier=2.3 rise_time=1u fall_time=2u {timing} {power})\n.options reltol=1e-9 abstol=1e-14\n.end\n"
    )
}

fn compare_motion(case: &str, port: &str) -> SpiceResult<()> {
    let (mut circuit, config) = deck(&transition_deck(case, port))?;
    let p = plan(&config, AnalysisKind::Transient, &["1n", "8u", "0", "1n"])?;
    let (plot, stats) = companion_transient(&mut circuit, &p, &config.context())?;
    let times: Vec<_> = (0..plot.point_count())
        .map(|i| plot.value("time", i).unwrap().re)
        .collect();
    let phase = |i| {
        let supply = plot.value("v(dd)", i).unwrap().re;
        let upper = -plot.value("i(vdd)", i).unwrap().re / (supply - 0.4);
        let lower = plot.value("i(vss)", i).unwrap().re / 0.4;
        upper / (upper + lower)
    };
    let name = format!("{case}-{port}");
    for row in include_str!("fixtures/native-phase-motion/gate-samples.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        if fields[0] != name {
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
    assert!(stats.device_event_trial_probes > 0);
    if case == "power" {
        let index = times.partition_point(|&t| t < 3e-6);
        close(
            "finite upper off branch",
            plot.value("i(vdd)", index).unwrap().re,
            -0.6e-13,
            1e-10,
            1e-20,
        );
        close(
            "finite lower off branch",
            plot.value("i(vss)", index).unwrap().re,
            2e-12,
            1e-10,
            1e-20,
        );
    }
    Ok(())
}

#[test]
fn interrupted_complementary_motion_through_native_transient() -> SpiceResult<()> {
    for case in ["interrupt", "delay", "asymmetric", "power"] {
        for port in ["q", "bar"] {
            compare_motion(case, port)?;
        }
    }
    Ok(())
}

#[test]
fn aliased_rails_and_absent_hierarchical_ports() -> SpiceResult<()> {
    let text = "alias and omitted ports\nvdd dd 0 5\nvss ss 0 1\nvin in 0 0\nx1 dd ss in unit\n.subckt unit positive negative input\na1 %vd(positive negative) %v[positive negative] %v[input null] model\n.model model rail_powered_gate(source_resistance=10 sink_resistance=20 cap_upper=1n cap_lower=2n)\n.ends\n.end\n";
    let (mut circuit, config) = deck(text)?;
    let op =
        plan(&config, AnalysisKind::OperatingPoint, &[])?.run(&mut circuit, &config.context())?;
    close(
        "shared supply current",
        op.value("i(vdd)", 0).unwrap().re,
        -0.6,
        1e-12,
        1e-14,
    );
    close(
        "shared return current",
        op.value("i(vss)", 0).unwrap().re,
        0.6,
        1e-12,
        1e-14,
    );
    assert!(circuit.nodes().get("x1.null").is_none());
    assert!(circuit.nodes().get("null").is_none());
    Ok(())
}

#[test]
fn capacitive_gate_matches_explicit_passive_network_during_power_loss() -> SpiceResult<()> {
    let prefix = "rail capacitive transient\nvdd dd 0 PWL(0 5 1u 5 2u 1 4u 1 5u 5 7u 5)\nvss ss 0 0\nvin in 0 PWL(0 0 0.1u 0 0.11u 5 6u 5 6.01u 0)\nrq q ss 400\nrbar bar ss 700\na1 %vd(dd ss) %v[q bar] %v[in] model\n";
    let settings = "minimum_supply=3 off_upper_scale=.1 off_lower_scale=5 source_resistance=11 sink_resistance=37 impedance_multiplier=2.3 rise_time=1u fall_time=2u";
    let options = ".options gmin=1e-5 reltol=1e-7 abstol=1e-13\n.end\n";
    let internal = format!(
        "{prefix}.model model rail_powered_gate({settings} cap_upper=2n cap_lower=3n damping_scale=1)\n{options}"
    );
    let external = format!(
        "{prefix}.model model rail_powered_gate({settings})\nc1 dd q 2n\nc2 q ss 3n\nc3 dd bar 2n\nc4 bar ss 3n\nr1 dd q 5e13\nr2 q ss 3.333333333333333e13\nr3 dd bar 5e13\nr4 bar ss 3.333333333333333e13\n{options}"
    );
    let run = |text| -> SpiceResult<_> {
        let (mut circuit, config) = deck(text)?;
        let p = plan(&config, AnalysisKind::Transient, &["2n", "7u", "0", "1n"])?;
        companion_transient(&mut circuit, &p, &config.context()).map(|(plot, _)| plot)
    };
    let actual = run(&internal)?;
    let expected = run(&external)?;
    let time = |plot: &ngspice_rs::analysis::Plot| {
        (0..plot.point_count())
            .map(|i| plot.value("time", i).unwrap().re)
            .collect::<Vec<_>>()
    };
    let times = time(&expected);
    for column in ["v(q)", "v(bar)"] {
        for (index, instant) in time(&actual).into_iter().enumerate() {
            let right = times.partition_point(|&t| t < instant);
            let value = |i| expected.value(column, i).unwrap().re;
            let target = if right == 0 {
                value(0)
            } else if right == times.len() {
                value(right - 1)
            } else {
                let fraction = (instant - times[right - 1]) / (times[right] - times[right - 1]);
                fraction.mul_add(value(right) - value(right - 1), value(right - 1))
            };
            close(
                column,
                actual.value(column, index).unwrap().re,
                target,
                1e-5,
                1e-5,
            );
        }
    }
    Ok(())
}
