//! Opt-in checks against independently compiled OSDI reference artifacts.
//!
//! `OSDI_REFERENCE_DIR` points to a directory containing a `sha256sums` manifest
//! and the referenced files (paths relative to that directory). The reference
//! manifest must originate from the trusted artifact preparation step, not
//! be regenerated from the files being admitted.

use std::{fs, path::PathBuf, sync::Arc};

use model_prepare_osdi::{
    binding::Scope,
    schema::{Device, NodeBinding, NodeKind as OsdiNodeKind},
};
use ngspice_rs::{
    devices::osdi::{AdmittedModule, BoundInstance, Coordinate},
    primitives::{NodeId, NodeKind, NodeTable},
};
use sha2::{Digest, Sha256};

#[test]
fn rejects_non_elf_even_with_matching_digest() {
    let bytes: Arc<[u8]> = Arc::from(&b"not an OSDI module"[..]);
    let digest = Sha256::digest(&bytes).into();
    assert!(AdmittedModule::admit(bytes, digest).is_err());
}

fn decode_digest(hex: &str) -> anyhow::Result<[u8; 32]> {
    anyhow::ensure!(hex.len() == 64 && hex.is_ascii(), "invalid SHA-256");
    let mut digest = [0; 32];
    for (index, byte) in digest.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&hex[2 * index..2 * index + 2], 16)?;
    }
    Ok(digest)
}

#[test]
#[ignore = "requires independently compiled OSDI files and their SHA-256 manifest"]
fn prepared_artifact_identity_and_bindings() -> anyhow::Result<()> {
    use anyhow::Context as _;
    let directory =
        PathBuf::from(std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?);
    let manifest = fs::read_to_string(directory.join("sha256sums"))?;
    let mut modules = Vec::new();
    for line in manifest.lines().filter(|line| !line.trim().is_empty()) {
        let (digest, file) = line.split_once(' ').context("invalid digest manifest")?;
        let expected = decode_digest(digest)?;
        let bytes: Arc<[u8]> =
            fs::read(directory.join(file.trim_start().trim_start_matches('*')))?.into();
        let mut incorrect = expected;
        incorrect[0] ^= 1;
        assert!(AdmittedModule::admit(Arc::clone(&bytes), incorrect).is_err());
        let module = Arc::new(AdmittedModule::admit(Arc::clone(&bytes), expected)?);
        assert_eq!(module.bytes(), bytes.as_ref());
        for (ordinal, descriptor) in module.schema().devices().iter().enumerate() {
            let ordinal = u32::try_from(ordinal)?;
            let model_params = module.schema().bind(ordinal, Scope::Model, vec![])?;
            let inst_params = module.schema().bind(ordinal, Scope::Instance, vec![])?;
            assert!(module.bind_model(inst_params.clone()).is_err());
            let model = Arc::new(module.bind_model(model_params.clone())?);
            let terminals = descriptor
                .nodes
                .iter()
                .filter(|node| node.binding == NodeBinding::Terminal)
                .count();
            assert!(model.bind_instance(model_params, terminals).is_err());
            assert!(
                model
                    .bind_instance(inst_params.clone(), terminals + 1)
                    .is_err()
            );
            let instance = model.bind_instance(inst_params, terminals)?;
            let topology = instance.topology(&vec![false; descriptor.collapsible_nodes.len()])?;
            assert_eq!(topology.mapping().len(), descriptor.nodes.len());
            assert_eq!(
                topology.internal_nodes().len(),
                descriptor.nodes.len() - terminals
            );
            for (index, &coordinate) in topology.mapping().iter().enumerate() {
                let expected = if index < terminals {
                    Coordinate::Terminal(index)
                } else {
                    Coordinate::Internal(index - terminals)
                };
                assert_eq!(coordinate, expected);
            }
            for other in 0..module.schema().envelope().descriptor_count {
                if other != ordinal {
                    let foreign = module.schema().bind(other, Scope::Instance, vec![])?;
                    assert!(model.bind_instance(foreign, terminals).is_err());
                }
            }
            verify_circuit_binding(&instance, descriptor, terminals)?;
            eprintln!(
                "{file}: {} ({terminals} terminals, {} unknowns, {} collapse hints)",
                descriptor.name,
                descriptor.nodes.len(),
                descriptor.collapsible_nodes.len()
            );
        }
        modules.push(module);
    }
    anyhow::ensure!(!modules.is_empty(), "empty artifact manifest");
    for pair in modules.windows(2) {
        let parameters = pair[0].schema().bind(0, Scope::Model, vec![])?;
        if pair[0].schema().envelope().sha256 != pair[1].schema().envelope().sha256 {
            assert!(pair[1].bind_model(parameters).is_err());
        }
    }
    Ok(())
}

fn verify_circuit_binding(
    instance: &BoundInstance,
    descriptor: &Device,
    terminal_count: usize,
) -> anyhow::Result<()> {
    // Repeated actual circuit terminals and an explicit ground are legal.
    let mut table = NodeTable::new();
    let shared = table.intern("shared")?;
    let terminals: Vec<_> = (0..terminal_count)
        .map(|index| {
            if index % 2 == 0 {
                shared
            } else {
                NodeId::GROUND
            }
        })
        .collect();
    let collapsed = vec![true; descriptor.collapsible_nodes.len()];
    let topology = instance.topology(&collapsed)?;
    let before = table.len();
    let bound =
        table.transaction(|nodes| instance.bind_nodes(nodes, "device", &terminals, &collapsed))?;
    assert_eq!(table.len() - before, topology.internal_nodes().len());
    for (index, coordinate) in topology.mapping().iter().enumerate() {
        let expected = match *coordinate {
            Coordinate::Ground => NodeId::GROUND,
            Coordinate::Terminal(index) => terminals[index],
            Coordinate::Internal(index) => NodeId::from_index(before + index)?,
        };
        assert_eq!(bound.rows()[index], expected);
    }
    for (index, &ordinal) in topology.internal_nodes().iter().enumerate() {
        let id = NodeId::from_index(before + index)?;
        let kind = match descriptor.nodes[ordinal].kind {
            OsdiNodeKind::Flow => NodeKind::BranchCurrent,
            OsdiNodeKind::Potential => NodeKind::Internal,
        };
        assert_eq!(table.node(id).map(|node| node.kind), Some(kind));
    }
    for (entry, &(row, column)) in descriptor.jacobian.iter().zip(bound.jacobian()) {
        assert_eq!(row, bound.rows()[entry.row as usize]);
        assert_eq!(column, bound.rows()[entry.column as usize]);
    }
    assert_eq!(bound.callback_rows()[0], NodeId::GROUND);
    assert_eq!(bound.callback_indices().len(), bound.rows().len());
    for (&row, &index) in bound.rows().iter().zip(bound.callback_indices()) {
        assert_eq!(bound.callback_rows()[index as usize], row);
    }
    assert_eq!(
        bound
            .callback_rows()
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        bound.callback_rows().len()
    );
    let layout = bound.state();
    assert_eq!(layout.callback_count(), descriptor.instance.states as usize);
    let mut next = layout.callback_count();
    for (node, slots) in descriptor.nodes.iter().zip(layout.charge_slots()) {
        if node.reactive_offset.is_some() {
            assert_eq!(*slots, Some([next, next + 1]));
            next += 2;
        } else {
            assert_eq!(*slots, None);
        }
    }
    if descriptor.instance.bound_step.is_some() {
        assert_eq!(layout.bound_step_slot(), Some(next));
        next += 1;
    } else {
        assert_eq!(layout.bound_step_slot(), None);
    }
    assert_eq!(next, layout.total());
    // A collision on the last hidden coordinate must roll back earlier
    // allocations, not leave a partially elaborated device in the circuit.
    if let Some(&ordinal) = topology.internal_nodes().last() {
        let mut table = NodeTable::new();
        let shared = table.intern("shared")?;
        assert_eq!(shared, NodeId::new(1));
        table.intern(&format!(
            "device#osdi_{ordinal}_{}",
            descriptor.nodes[ordinal].name
        ))?;
        let before = table.len();
        assert!(
            table
                .transaction(|nodes| {
                    instance.bind_nodes(nodes, "device", &terminals, &collapsed)
                })
                .is_err()
        );
        assert_eq!(table.len(), before);
    }
    Ok(())
}

#[test]
#[ignore = "requires cross-compiled OSDI files and their SHA-256 manifest"]
fn rejects_valid_foreign_target_artifacts() -> anyhow::Result<()> {
    use anyhow::Context as _;
    let directory =
        PathBuf::from(std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?);
    let manifest = fs::read_to_string(directory.join("foreign-sha256sums"))?;
    let mut count = 0;
    for line in manifest.lines().filter(|line| !line.trim().is_empty()) {
        let (digest, file) = line.split_once(' ').context("invalid digest manifest")?;
        let expected = decode_digest(digest)?;
        let bytes: Arc<[u8]> =
            fs::read(directory.join(file.trim_start().trim_start_matches('*')))?.into();
        let schema = model_prepare_osdi::schema::inspect_schema(&bytes)?;
        assert_eq!(schema.envelope().sha256, expected);
        let error = AdmittedModule::admit(bytes, expected)
            .err()
            .context("foreign target was admitted")?;
        assert!(error.to_string().contains("target does not match host"));
        count += 1;
    }
    anyhow::ensure!(count > 0, "empty foreign artifact manifest");
    Ok(())
}
