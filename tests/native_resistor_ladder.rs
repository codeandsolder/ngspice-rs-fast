//! Exercise the physical ladder through the parser, binder and solver.
use std::{fmt::Write as _, path::Path};

use ngspice_rs::analysis::{AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{AnalysisKind, Real, SpiceResult};

fn run(body: &str, kind: AnalysisKind, arguments: &[&str]) -> SpiceResult<Plot> {
    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("ladder.cir"),
        &format!("physical ladder\n{body}\n.end\n"),
    ))?;
    let config = RunConfig::from_netlist(&source)?;
    let mut circuit: Circuit = config.circuit(&source)?;
    config
        .plan(AnalysisInput::with_arguments(
            kind,
            arguments.iter().copied(),
        ))?
        .run(&mut circuit, &config.context())
}

fn close(actual: Real, expected: Real) {
    assert!(
        (actual - expected).abs() <= expected.abs().mul_add(1e-8, 2e-14),
        "{actual:.17e} != {expected:.17e}"
    );
}

fn bits(code: u64, width: u32) -> String {
    let mut result = String::new();
    for bit in 0..width {
        let node = if code & (1 << bit) != 0 { "high" } else { "0" };
        write!(result, "({node} threshold) ").unwrap();
    }
    result
}

#[test]
fn independent_driven_reference() -> SpiceResult<()> {
    for line in include_str!("fixtures/resistor-ladder/driven.tsv")
        .lines()
        .skip(1)
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let [
            resistance,
            termination,
            twos,
            code,
            reference,
            ret,
            output,
            iref,
            return_current,
            iout,
        ] = fields.as_slice()
        else {
            panic!("invalid driven reference record");
        };
        let code = code.parse::<u64>().unwrap() ^ if *twos == "1" { 2048 } else { 0 };
        let inputs = bits(code, 12);
        let body = format!(
            "Vref ref 0 {reference}\nVret ret 0 {ret}\nVout out 0 {output}\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[{inputs}] %vd(high threshold) ref ret out dac\n.model dac resistor_ladder_dac(resistance={resistance} high_termination={termination})"
        );
        let plot = run(&body, AnalysisKind::OperatingPoint, &[])?;
        for (name, expected) in [
            ("i(vref)", iref),
            ("i(vret)", return_current),
            ("i(vout)", iout),
        ] {
            close(-plot.value(name, 0).unwrap().re, expected.parse().unwrap());
        }
        close(plot.value("i(a1)", 0).unwrap().re, iout.parse().unwrap());
    }
    Ok(())
}

#[test]
fn independent_disconnected_reference() -> SpiceResult<()> {
    for line in include_str!("fixtures/resistor-ladder/off.tsv")
        .lines()
        .skip(1)
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let [
            resistance,
            off,
            termination,
            reference,
            ret,
            output,
            iref,
            iout,
        ] = fields.as_slice()
        else {
            panic!("invalid disconnected reference record");
        };
        let isolation = off.parse::<Real>().unwrap() / 10.;
        let inputs = bits(4095, 12);
        let body = format!(
            "Vref ref 0 {reference}\nVret ret 0 {ret}\nVout out 0 {output}\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[{inputs}] %vd(0 threshold) ref ret out dac\n.model dac resistor_ladder_dac(resistance={resistance} high_termination={termination} off_conductance={off} isolation_conductance={isolation})"
        );
        let plot = run(&body, AnalysisKind::OperatingPoint, &[])?;
        close(-plot.value("i(vref)", 0).unwrap().re, iref.parse().unwrap());
        close(-plot.value("i(vout)", 0).unwrap().re, iout.parse().unwrap());
    }
    Ok(())
}

#[test]
fn loaded_ladder_ac_and_controlled_output_current() -> SpiceResult<()> {
    let body = "Vref ref 0 dc 4 ac 1\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[(high threshold)] %vd(high threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000)\nRload out 0 1000\nFobserve 0 measure A1 1\nRmeasure measure 0 1000";
    let op = run(body, AnalysisKind::OperatingPoint, &[])?;
    close(op.value("v(out)", 0).unwrap().re, 1.);
    close(op.value("v(measure)", 0).unwrap().re, -0.001 * 1000.);
    let ac = run(body, AnalysisKind::Ac, &["lin", "1", "1k", "1k"])?;
    close(ac.value("v(out)", 0).unwrap().re, 0.25);
    close(ac.value("v(measure)", 0).unwrap().re, -0.25);
    Ok(())
}

#[test]
fn wide_word_preserves_most_significant_bit() -> SpiceResult<()> {
    let input = bits(1_u64 << 63, 64);
    let body = format!(
        "Vref ref 0 4\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[{input}] %vd(high threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000)\nRload out 0 1000"
    );
    let plot = run(&body, AnalysisKind::OperatingPoint, &[])?;
    close(plot.value("v(out)", 0).unwrap().re, 1.);
    Ok(())
}

fn buffer_deck(
    supplies: [&str; 4],
    ac_column: Option<usize>,
    code: u64,
    high_termination: &str,
    resistance: &str,
) -> String {
    let mut body = String::new();
    for (index, (name, value)) in ["dd", "ss", "ref", "out"]
        .into_iter()
        .zip(supplies)
        .enumerate()
    {
        let ac = u8::from(ac_column == Some(index));
        writeln!(body, "V{name} {name} 0 dc {value} ac {ac}").unwrap();
    }
    let inputs = bits(code, 12);
    writeln!(body, "Vhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[{inputs}] %vd(high threshold) ref ss target dac\n.model dac resistor_ladder_dac(resistance=1000 high_termination={high_termination})\nA2 %vd(high threshold) target dd ss out buf\n.model buf complementary_driver(resistance={resistance} crossover=0.001 compliance=0.5 leakage=1e-15 ac_clamp=1 ac_compliance_scale=2)").unwrap();
    body
}

#[test]
fn independent_buffered_dc_matrix() -> SpiceResult<()> {
    for line in include_str!("fixtures/resistor-ladder/driver_dc.tsv")
        .lines()
        .skip(1)
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let [
            dd,
            ss,
            reference,
            word,
            buffer,
            output,
            idd,
            iss,
            iref,
            iout,
        ] = fields.as_slice()
        else {
            panic!("invalid buffered DC reference record");
        };
        let body = buffer_deck(
            [dd, ss, reference, output],
            None,
            word.parse().unwrap(),
            "0",
            buffer,
        );
        let plot = run(&body, AnalysisKind::OperatingPoint, &[])?;
        for (name, expected) in ["i(vdd)", "i(vss)", "i(vref)", "i(vout)"]
            .into_iter()
            .zip([idd, iss, iref, iout])
        {
            close(plot.value(name, 0).unwrap().re, expected.parse().unwrap());
        }
    }
    Ok(())
}

#[test]
fn independent_buffered_ac_matrix_with_internal_capacitance() -> SpiceResult<()> {
    for line in include_str!("fixtures/resistor-ladder/driver_ac.tsv")
        .lines()
        .skip(1)
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let [
            dd,
            ss,
            reference,
            output,
            word,
            buffer,
            termination,
            twos,
            cp,
            cn,
            column,
            frequency,
            idd_re,
            idd_im,
            iss_re,
            iss_im,
            iref_re,
            iref_im,
            iout_re,
            iout_im,
        ] = fields.as_slice()
        else {
            panic!("invalid buffered AC reference record");
        };
        let code = word.parse::<u64>().unwrap() ^ if *twos == "1" { 2048 } else { 0 };
        let mut body = buffer_deck(
            [dd, ss, reference, output],
            Some(column.parse().unwrap()),
            code,
            termination,
            buffer,
        );
        for (rail, cap) in [("dd", cp), ("ss", cn)] {
            let damping = cap.parse::<Real>().unwrap() * 1e-12;
            writeln!(
                body,
                "C{rail} {rail} target {cap}\nG{rail} {rail} target {rail} target {damping:.17e}"
            )
            .unwrap();
        }
        let plot = run(&body, AnalysisKind::Ac, &["lin", "1", frequency, frequency])?;
        for (name, re, im) in [
            ("i(vdd)", idd_re, idd_im),
            ("i(vss)", iss_re, iss_im),
            ("i(vref)", iref_re, iref_im),
            ("i(vout)", iout_re, iout_im),
        ] {
            let actual = plot.value(name, 0).unwrap();
            close(actual.re, re.parse().unwrap());
            close(actual.im, im.parse().unwrap());
        }
    }
    Ok(())
}

#[test]
fn dc_sweep_strict_receiver_boundary() -> SpiceResult<()> {
    let body = "Vref ref 0 4\nVdata data 0 0\nVenable enable 0 1\nVthreshold threshold 0 .5\nA1 %vd[(data threshold)] %vd(enable threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000)\nRload out 0 1000";
    let plot = run(body, AnalysisKind::DcSweep, &["vdata", "0", "1", ".25"])?;
    for (index, expected) in [0., 0., 0., 1., 1.].into_iter().enumerate() {
        close(plot.value("v(out)", index).unwrap().re, expected);
    }
    Ok(())
}

#[test]
fn ladder_event_does_not_inject_charge_into_previous_interval() -> SpiceResult<()> {
    let body = "Vref ref 0 4\nVdata data 0 PWL(0 0 1u 0 2u 1 4u 1 5u 0 6u 0)\nVenable enable 0 1\nVthreshold threshold 0 .5\nA1 %vd[(data threshold)] %vd(enable threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000 timetol=1p)\nRload out 0 1000\nCload out 0 1n";
    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("ladder-event.cir"),
        &format!("ladder event\n{body}\n.end\n"),
    ))?;
    let config = RunConfig::from_netlist(&source)?;
    let mut circuit = config.circuit(&source)?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::Transient,
        ["10n", "6u", "0", "100n"],
    ))?;
    let (plot, stats) =
        ngspice_rs::analysis::companion_transient(&mut circuit, &plan, &config.context())?;
    let time = (0..plot.point_count())
        .map(|index| plot.value("time", index).unwrap().re)
        .collect::<Vec<_>>();
    let at = |sample: Real| {
        let index = time
            .partition_point(|&value| value < sample)
            .clamp(1, time.len() - 1);
        let before = plot.value("v(out)", index - 1).unwrap().re;
        let after = plot.value("v(out)", index).unwrap().re;
        ((sample - time[index - 1]) / (time[index] - time[index - 1]))
            .mul_add(after - before, before)
    };
    for (time, expected) in [
        (1.45e-6, 0.),
        (2.5e-6, 1. - (-2_f64).exp()),
        (4.45e-6, 1. - (-5.9_f64).exp()),
        (5.5e-6, (1. - (-6_f64).exp()) * (-2_f64).exp()),
    ] {
        let actual = at(time);
        assert!(
            (actual - expected).abs() <= 0.003,
            "time {time:e}: {actual:e} != {expected:e}"
        );
    }
    assert!(stats.device_event_trial_probes > 0);
    assert!(stats.device_event_retries > 0, "{stats:?}");
    assert!(stats.restart_error_probes > 0, "{stats:?}");
    assert!(at(1.5e-6).abs() <= 1e-5);
    assert!((at(4.5e-6) - (1. - (-6_f64).exp())).abs() <= 0.003);
    Ok(())
}

#[test]
fn ladder_and_buffer_independent_noise_generators() -> SpiceResult<()> {
    let body = "Vref ref 0 dc 4 ac 1\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[(high threshold)] %vd(high threshold) ref 0 target dac\n.model dac resistor_ladder_dac(resistance=1000 thermal=0)\nVdd dd 0 5\nA2 %vd(high threshold) target dd 0 out buf\n.model buf complementary_driver(resistance=10 crossover=.001 compliance=.5 leakage=0 voltage_noise=1n current_noise=2p)\nGload out 0 out 0 0.001";
    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("ladder-noise.cir"),
        &format!("ladder noise\n{body}\n.end\n"),
    ))?;
    let config = RunConfig::from_netlist(&source)?;
    let mut circuit = config.circuit(&source)?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::Noise,
        ["v(out)", "vref", "lin", "2", "1k", "2k"],
    ))?;
    let plots = plan.run_plots(&mut circuit, &config.context())?;
    // The target impedance is 1 kΩ. The independent current generators
    // enter the input and output, while command noise sees the driver gain.
    let gain: Real = 0.1 / 0.101;
    let expected = (gain * 1e-9).hypot(gain * 1e3 * 2e-12).hypot(2e-12 / 0.101);
    for index in 0..plots[0].point_count() {
        let actual = plots[0].value("onoise_spectrum", index).unwrap().re;
        assert!(
            (actual / expected - 1.).abs() < 1e-8,
            "{actual:e} != {expected:e}"
        );
    }
    Ok(())
}

#[test]
fn hierarchical_material_and_initial_state_are_occurrence_local() -> SpiceResult<()> {
    let body = r"Vref ref 0 4
Vdata data 0 0
Venable enable 0 1
Vthreshold threshold 0 .5
X1 ref data enable threshold out1 DAC R=1k INIT=1 POWER=1
X2 ref data enable threshold out2 DAC R=2k INIT=1 POWER=1
X3 ref data enable threshold out3 DAC R=1k INIT=1 POWER=0
X4 ref data enable threshold out4 DAC R=1k INIT=0 POWER=1
R1 out1 0 1k
R2 out2 0 1k
R3 out3 0 1k
R4 out4 0 1k
.subckt DAC ref data enable threshold out params: R=1k INIT=0 POWER=1
A1 %vd[(data threshold)] %vd(enable threshold) ref 0 out M
.model M resistor_ladder_dac(resistance={R} initial_bits=[{INIT}] initial_power={POWER})
.ends DAC";
    let plot = run(body, AnalysisKind::OperatingPoint, &[])?;
    for (node, expected) in [("out1", 1.), ("out2", 2. / 3.), ("out3", 0.), ("out4", 0.)] {
        close(plot.value(&format!("v({node})"), 0).unwrap().re, expected);
    }
    Ok(())
}

#[test]
fn physical_ladder_thermal_noise_matches_norton_equivalent() -> SpiceResult<()> {
    use ngspice_rs::devices::noise::BOLTZMANN;
    let body = "Vref ref 0 dc 4 ac 1\nVhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[(high threshold)] %vd(high threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000)\nGload out 0 out 0 0.001\n.temp 27";
    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("ladder-thermal.cir"),
        &format!("ladder thermal noise\n{body}\n.end\n"),
    ))?;
    let config = RunConfig::from_netlist(&source)?;
    let mut circuit = config.circuit(&source)?;
    let plan = config.plan(AnalysisInput::with_arguments(
        AnalysisKind::Noise,
        ["v(out)", "vref", "lin", "2", "1k", "2k"],
    ))?;
    let plots = plan.run_plots(&mut circuit, &config.context())?;
    let expected = (4. * BOLTZMANN * 300.15 * 250.).sqrt();
    for index in 0..plots[0].point_count() {
        let actual = plots[0].value("onoise_spectrum", index).unwrap().re;
        assert!(
            (actual / expected - 1.).abs() < 1e-8,
            "{actual:e} != {expected:e}"
        );
    }
    Ok(())
}

#[test]
fn power_transitions_change_the_physical_rc_time_constant() -> SpiceResult<()> {
    let body = "Vref ref 0 4\nVhigh high 0 1\nVenable enable 0 PWL(0 1 1u 1 2u 0 4u 0 5u 1 6u 1)\nVthreshold threshold 0 .5\nA1 %vd[(high threshold)] %vd(enable threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000 timetol=1p)\nRload out 0 1000\nCload out 0 1n";
    let plot = run(body, AnalysisKind::Transient, &["10n", "6u", "0", "10n"])?;
    let times = (0..plot.point_count())
        .map(|index| plot.value("time", index).unwrap().re)
        .collect::<Vec<_>>();
    let at = |sample: Real| {
        let index = times
            .partition_point(|&value| value < sample)
            .clamp(1, times.len() - 1);
        let before = plot.value("v(out)", index - 1).unwrap().re;
        let after = plot.value("v(out)", index).unwrap().re;
        ((sample - times[index - 1]) / (times[index] - times[index - 1]))
            .mul_add(after - before, before)
    };
    for (time, expected) in [
        (1.45e-6, 1.),
        (2.5e-6, (-1_f64).exp()),
        (4.45e-6, (-2.95_f64).exp()),
        (5.5e-6, (1. - (-3_f64).exp()).mul_add(-(-2_f64).exp(), 1.)),
    ] {
        let actual = at(time);
        assert!(
            (actual - expected).abs() <= 0.003,
            "time {time:e}: {actual:e} != {expected:e}"
        );
    }
    Ok(())
}

#[test]
fn ladder_reference_output_noise_correlation_matches_physical_resistors() -> SpiceResult<()> {
    // A one-bit high ladder with low termination is exactly two 2 kΩ
    // resistors. A finite reference impedance exposes their off-diagonal
    // thermal covariance; a stiff reference would hide the correlation.
    let external =
        "Vexc src 0 dc 4 ac 1\nGref ref src ref src 0.001\nGload out 0 out 0 0.001\n.temp 27";
    let ladder = "Vhigh high 0 1\nVthreshold threshold 0 .5\nA1 %vd[(high threshold)] %vd(high threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000)";
    let resistors = "R1 ref out 2k\nR2 out 0 2k";
    let mut spectra = Vec::new();
    for device in [ladder, resistors] {
        let source = Parser::new().parse_deck(&parse_deck_text(
            Path::new("ladder-noise-correlation.cir"),
            &format!("ladder noise correlation\n{external}\n{device}\n.end\n"),
        ))?;
        let config = RunConfig::from_netlist(&source)?;
        let mut circuit = config.circuit(&source)?;
        let plan = config.plan(AnalysisInput::with_arguments(
            AnalysisKind::Noise,
            ["v(out)", "vexc", "lin", "2", "1k", "2k"],
        ))?;
        let plots = plan.run_plots(&mut circuit, &config.context())?;
        spectra.push(
            (0..plots[0].point_count())
                .map(|index| plots[0].value("onoise_spectrum", index).unwrap().re)
                .collect::<Vec<_>>(),
        );
    }
    for (&actual, &expected) in spectra[0].iter().zip(&spectra[1]) {
        assert!(
            (actual / expected - 1.).abs() < 1e-8,
            "{actual:e} != {expected:e}"
        );
    }
    Ok(())
}

#[test]
fn initial_word_releases_at_start_without_retroactive_charge() -> SpiceResult<()> {
    let body = "Vref ref 0 4\nVenable enable 0 1\nVthreshold threshold 0 .5\nA1 %vd[(0 threshold)] %vd(enable threshold) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000 initial_bits=[1] timetol=1p)\nRload out 0 1000\nCload out 0 1n";
    let plot = run(body, AnalysisKind::Transient, &["10n", "1u", "0", "10n"])?;
    close(plot.value("v(out)", 0).unwrap().re, 1.);
    let last = plot.point_count() - 1;
    let time = plot.value("time", last).unwrap().re;
    close(time, 1e-6);
    let expected = (-time / 0.5e-6).exp();
    let actual = plot.value("v(out)", last).unwrap().re;
    assert!(
        (actual - expected).abs() <= 0.001,
        "{actual:e} != {expected:e}"
    );
    Ok(())
}

#[test]
fn disconnected_ladder_noise_and_loading_match_explicit_network() -> SpiceResult<()> {
    // All off-state shunts are noiseless, while the termination, two
    // series resistors and isolation resistor remain physical noise sources.
    // Finite reference impedance exercises both covariance coordinates.
    let external = "Vexc src 0 dc 4 ac 1\nGref ref src ref src .001\nGload out 0 out 0 .001\nCload out 0 1n\n.temp 27";
    let ladder = "Venable en 0 0\nA1 %vd[(0 0) (0 0) (0 0)] %vd(en 0) ref 0 out dac\n.model dac resistor_ladder_dac(resistance=1000 high_termination=1 off_conductance=.0002 isolation_conductance=.0001)";
    let network = "Rt ref x0 1k\nR1 x0 x1 1k\nR2 x1 x2 1k\nRi x2 out 10k\nG1 x1 0 x1 0 .0002\nG2 x2 0 x2 0 .0002\nGo out 0 out 0 .0002";
    let body = |device| format!("{external}\n{device}");
    let implicit = body(ladder);
    let explicit = body(network);
    for (kind, args) in [
        (AnalysisKind::OperatingPoint, &[][..]),
        (AnalysisKind::Ac, &["dec", "4", "1k", "1Meg"][..]),
    ] {
        let actual = run(&implicit, kind, args)?;
        let expected = run(&explicit, kind, args)?;
        assert_eq!(actual.point_count(), expected.point_count());
        for index in 0..actual.point_count() {
            for name in ["v(ref)", "v(out)", "i(vexc)"] {
                let left = actual.value(name, index).unwrap();
                let right = expected.value(name, index).unwrap();
                close(left.re, right.re);
                close(left.im, right.im);
            }
        }
    }
    for observation in ["v(out)", "v(ref)"] {
        let spectrum = |device: &str| -> SpiceResult<Vec<Real>> {
            let source = Parser::new().parse_deck(&parse_deck_text(
                Path::new("disconnected-noise.cir"),
                &format!("disconnected ladder noise\n{device}\n.end\n"),
            ))?;
            let config = RunConfig::from_netlist(&source)?;
            let mut circuit = config.circuit(&source)?;
            let plan = config.plan(AnalysisInput::with_arguments(
                AnalysisKind::Noise,
                [observation, "vexc", "dec", "4", "1k", "1Meg"],
            ))?;
            let plots = plan.run_plots(&mut circuit, &config.context())?;
            Ok((0..plots[0].point_count())
                .map(|index| plots[0].value("onoise_spectrum", index).unwrap().re)
                .collect())
        };
        let actual = spectrum(&implicit)?;
        let expected = spectrum(&explicit)?;
        assert_eq!(actual.len(), expected.len());
        assert!(actual.len() > 2);
        for (&actual, &expected) in actual.iter().zip(&expected) {
            assert!(expected > 0.);
            assert!(
                (actual / expected - 1.).abs() < 1e-8,
                "{observation}: {actual:e} != {expected:e}"
            );
        }
    }
    Ok(())
}
