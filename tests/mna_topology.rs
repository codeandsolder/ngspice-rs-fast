//! Production assembled matrix-coupling partition regressions.
//!
//! Vertices are MNA rows, not circuit node IDs: ground has been eliminated,
//! and row 0 is an ordinary unknown. Connectivity only describes structural
//! blocks; it proves neither a DC ground path nor numerical nonsingularity.

use ngspice_rs::maths::SparseMatrix;
use ngspice_rs::primitives::SpiceError;

fn stamp_conductance(stamps: &mut SparseMatrix, a: usize, b: usize, g: f64) {
    stamps.add(a, a, g).unwrap();
    stamps.add(a, b, -g).unwrap();
    stamps.add(b, a, -g).unwrap();
    stamps.add(b, b, g).unwrap();
}

#[test]
fn separates_independent_matrix_blocks() {
    let mut matrix = SparseMatrix::new(5, 5);
    stamp_conductance(&mut matrix, 1, 2, 1e-3);
    stamp_conductance(&mut matrix, 2, 0, 5e-4);
    stamp_conductance(&mut matrix, 3, 4, 1e-3);
    assert_eq!(matrix.coupled_components().unwrap(), [0, 0, 0, 1, 1]);
}

#[test]
fn diagonal_only_and_unstamped_rows_are_kept() {
    let mut matrix = SparseMatrix::new(3, 3);
    matrix.add(0, 0, 2.0).unwrap();
    matrix.add(1, 1, 3.0).unwrap();
    assert_eq!(matrix.coupled_components().unwrap(), [0, 1, 2]);
}

#[test]
fn row_zero_is_the_only_unknown_not_an_implicit_ground() {
    let mut matrix = SparseMatrix::new(1, 1);
    matrix.add(0, 0, 2.0).unwrap();
    // A = [2] is nonsingular despite there being no off-diagonal/ground path.
    assert_eq!(matrix.coupled_components().unwrap(), [0]);
}

#[test]
fn empty_matrix_has_no_invented_ground_vertex() {
    assert!(
        SparseMatrix::new(0, 0)
            .coupled_components()
            .unwrap()
            .is_empty()
    );
}

#[test]
fn cancellations_are_folded_without_mutating_the_input() {
    let mut matrix = SparseMatrix::new(3, 3);
    for (row, col, value) in [
        (0, 1, 1.0),
        (0, 1, -1.0),
        (1, 0, 2.0),
        (1, 0, -2.0),
        (1, 2, 3.0),
        (1, 2, -1.0),
    ] {
        matrix.add(row, col, value).unwrap();
    }
    let original = matrix.clone();
    let partition = matrix.coupled_components().unwrap();
    assert_eq!(partition, [0, 1, 1]);
    assert_eq!(matrix, original);
    matrix.fold_duplicates();
    assert_eq!(matrix.coupled_components().unwrap(), partition);
}

#[test]
fn asymmetric_entries_and_opposite_signs_still_couple_rows() {
    let mut matrix = SparseMatrix::new(3, 3);
    matrix.add(0, 1, 1.0).unwrap();
    matrix.add(1, 0, -1.0).unwrap();
    assert_eq!(matrix.coupled_components().unwrap(), [0, 0, 1]);
    matrix.add(2, 1, 5.0).unwrap();
    assert_eq!(matrix.coupled_components().unwrap(), [0, 0, 0]);
}

#[test]
fn owned_partitions_follow_new_stamps_and_clear() {
    let mut matrix = SparseMatrix::new(2, 2);
    let before = matrix.coupled_components().unwrap();
    matrix.add(0, 1, 1.0).unwrap();
    let stamped = matrix.coupled_components().unwrap();
    matrix.clear();
    let cleared = matrix.coupled_components().unwrap();
    assert_eq!(before, [0, 1]);
    assert_eq!(stamped, [0, 0]);
    assert_eq!(cleared, before);
}

#[test]
fn rectangular_matrices_have_no_shared_row_column_unknown_set() {
    let mut matrix = SparseMatrix::new(2, 3);
    matrix.add(0, 2, 1.0).unwrap();
    let original = matrix.clone();
    let error = matrix.coupled_components().unwrap_err();
    assert!(matches!(error, SpiceError::Numerical { .. }));
    assert!(error.to_string().contains("square"));
    assert_eq!(matrix, original);
}

fn dense_components(values: &[Vec<f64>]) -> Vec<usize> {
    let mut labels = vec![usize::MAX; values.len()];
    let mut label = 0;
    for root in 0..values.len() {
        if labels[root] != usize::MAX {
            continue;
        }
        labels[root] = label;
        let mut pending = vec![root];
        while let Some(row) = pending.pop() {
            for other in 0..values.len() {
                if labels[other] == usize::MAX
                    && (values[row][other] != 0. || values[other][row] != 0.)
                {
                    labels[other] = label;
                    pending.push(other);
                }
            }
        }
        label += 1;
    }
    labels
}

#[test]
fn mixed_bound_and_overflow_couplings_match_independent_dense_traversal() {
    use ngspice_rs::maths::Pattern;
    use std::sync::Arc;
    let mut seed = 0xa184_4c27_u64;
    for n in 1..=35 {
        let positions = (0..n).flat_map(|r| {
            (0..n)
                .filter(move |&c| (r + c) % 3 == 0)
                .map(move |c| (r, c))
        });
        let mut bound = SparseMatrix::bound(Arc::new(Pattern::new(n, positions).unwrap())).unwrap();
        let mut plain = SparseMatrix::new(n, n);
        let mut dense = vec![vec![0.; n]; n];
        for step in 0..(2 * n) {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let r = ((seed >> 32) as usize) % n;
            let c = ((seed >> 48) as usize) % n;
            let value = f64::from(((seed >> 16) % 15) as u8) - 7.;
            let stamps = [value, if step % 3 == 0 { -value } else { 0.5 }];
            for stamp in stamps {
                dense[r][c] += stamp;
                plain.add(r, c, stamp).unwrap();
                bound.add(r, c, stamp).unwrap();
            }
            let expected = dense_components(&dense);
            assert_eq!(plain.coupled_components().unwrap(), expected);
            assert_eq!(bound.coupled_components().unwrap(), expected);
        }
        plain.fold_duplicates();
        bound.fold_duplicates();
        assert_eq!(
            plain.coupled_components().unwrap(),
            dense_components(&dense)
        );
        assert_eq!(
            bound.coupled_components().unwrap(),
            dense_components(&dense)
        );
    }
}

#[test]
fn manual_edits_enforce_elaboration_limits_without_revoking_existing_topology() {
    use ngspice_rs::devices::{Capacitor, Circuit, ElaborationLimits, Resistor};
    use ngspice_rs::primitives::NodeId;
    let mut circuit = Circuit::with_elaboration_limits(ElaborationLimits {
        devices: 1,
        nodes: 1,
        state_slots: 0,
    });
    let node = circuit.add_node("out").unwrap();
    let terminals = [node, NodeId::GROUND];
    circuit
        .add_device(Box::new(Resistor::new("r1", terminals, 100.).unwrap()))
        .unwrap();
    circuit.finalize().unwrap();
    let pattern = circuit.matrix_pattern().unwrap();
    let before_nodes = circuit.nodes().nodes().to_vec();
    assert_eq!(circuit.add_node("OUT").unwrap(), node);
    assert!(
        circuit
            .add_node("extra")
            .unwrap_err()
            .to_string()
            .contains("nodes")
    );
    assert!(
        circuit
            .add_device(Box::new(Resistor::new("r2", terminals, 100.).unwrap()))
            .unwrap_err()
            .to_string()
            .contains("devices")
    );
    assert!(
        circuit
            .replace_device(
                0,
                Box::new(Capacitor::new("c1", terminals, 1e-9, None).unwrap())
            )
            .unwrap_err()
            .to_string()
            .contains("state slots")
    );
    assert_eq!(circuit.nodes().nodes(), before_nodes);
    assert_eq!(circuit.device_count(), 1);
    assert!(circuit.device("r1").is_some());
    assert!(std::sync::Arc::ptr_eq(
        &pattern,
        &circuit.matrix_pattern().unwrap()
    ));
}
