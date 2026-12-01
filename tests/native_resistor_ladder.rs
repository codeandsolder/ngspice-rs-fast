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
            iret,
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
        for (name, expected) in [("i(vref)", iref), ("i(vret)", iret), ("i(vout)", iout)] {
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
