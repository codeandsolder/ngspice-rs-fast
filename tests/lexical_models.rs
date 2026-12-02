//! Independent ngspice 47 witnesses for lexical declaration and occurrence identity.
use std::{collections::BTreeMap, path::Path};

use ngspice_rs::{
    analysis::RunConfig,
    devices::subckt::{SubcircuitLimits, expand_subcircuits},
    netlist::{Parser, elaborate, source::parse_deck_text},
};
use serde::Deserialize;

#[derive(Deserialize)]
struct Witness {
    case: String,
    deck: String,
    accepted: bool,
    values: BTreeMap<String, f64>,
    #[serde(default)]
    models: Vec<String>,
    #[serde(default)]
    devices: Vec<String>,
    #[serde(default)]
    selected: BTreeMap<String, String>,
}

fn qualify(w: &Witness) -> anyhow::Result<()> {
    let source = parse_deck_text(Path::new("lexical.cir"), &w.deck);
    let netlist = Parser::new().parse_deck(&source)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    if !w.models.is_empty() || !w.devices.is_empty() {
        let literal = elaborate::literalize(&netlist)?;
        let expanded = expand_subcircuits(
            &literal.netlist,
            &literal.scope,
            SubcircuitLimits::default(),
        )?;
        for model in &w.models {
            anyhow::ensure!(
                expanded.models.iter().any(|m| &m.name == model),
                "missing model {model}"
            );
        }
        for device in &w.devices {
            anyhow::ensure!(
                expanded.devices.iter().any(|d| &d.name == device),
                "missing device {device}"
            );
        }
    }
    for (device, model) in &w.selected {
        let actual = circuit.device(device).and_then(|d| d.model_name());
        anyhow::ensure!(
            actual == Some(model.as_str()),
            "{device}: expected {model}, found {actual:?}"
        );
    }
    let plot = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())?;
    for (name, expected) in &w.values {
        let actual = plot
            .value(name, 0)
            .ok_or_else(|| anyhow::anyhow!("missing {name}"))?
            .re;
        // MOS witnesses use the physical-model conformance scale; resistor
        // and controlled-source hierarchy witnesses are linear identities.
        let tolerance = if w.case.starts_with("mos/")
            || w.case.contains("retained-suffix-nmos")
            || w.case.contains("retained-suffix-d-")
        {
            expected.abs().mul_add(2e-6, 1e-12)
        } else {
            expected.abs().mul_add(1e-12, 1e-13)
        };
        anyhow::ensure!(
            (actual - expected).abs() <= tolerance,
            "{name}: expected {expected:e}, found {actual:e}"
        );
    }
    Ok(())
}

#[test]
fn lexical_declarations_match_independent_expansion_and_operating_points() {
    let witnesses: Vec<Witness> =
        serde_json::from_str(include_str!("fixtures/lexical_models/ngspice47.json")).unwrap();
    let mut failures = Vec::new();
    for w in &witnesses {
        match (w.accepted, qualify(w)) {
            (true, Err(error)) => failures.push(format!("{}: {error:#}", w.case)),
            (false, Ok(())) => failures.push(format!("{}: unexpectedly accepted", w.case)),
            _ => {}
        }
    }
    assert_eq!(witnesses.len(), 249);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
