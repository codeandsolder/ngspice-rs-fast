//! Detached qualification of packed artifact assembly in the actual circuit loader.
use std::{collections::BTreeSet, hint::black_box, sync::Arc, time::Instant};

use model_kernel_api::{Artifact, Binding, EquationKind, Kernel, PointBuffer};
use ngspice_rs::{
    devices::{
        AnalysisMode, Circuit, LoadRequest, ModelContext, Resistor,
        prepared_model::{InstanceTemperature, PreparedDevice},
    },
    maths::Vector,
    primitives::NodeId,
};

#[path = "packed_bipolar_circuit/hicum.rs"]
mod hicum;
#[path = "packed_bipolar_circuit/vbic.rs"]
mod vbic;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12 * expected.abs().max(1e-10),
        "{actual:.17e} != {expected:.17e}"
    );
}

fn evaluate<K: Kernel>(
    family: &str,
    artifact: &Arc<Artifact<K>>,
    values: &[f64],
    bias: &[f64],
) -> TestResult {
    const LANES: usize = 16;
    const SHUNT: f64 = 1e-3;
    let descriptor = artifact.descriptor();
    let width = descriptor.equations.len();
    let mut circuit = Circuit::new();
    let mut mappings = Vec::new();
    for lane in 0..LANES {
        let mut terminals = Vec::new();
        for (i, eq) in descriptor.equations.iter().enumerate() {
            if eq.binding == Binding::Terminal {
                let node = if eq.kind == EquationKind::Electrical && bias[i] == 0. {
                    NodeId::GROUND
                } else {
                    circuit.add_node(&format!("n{lane}_{i}"))?
                };
                terminals.push(node);
            }
        }
        let name = format!("x{lane}");
        PreparedDevice::bind(
            &mut circuit,
            artifact,
            &name,
            &terminals,
            values,
            InstanceTemperature::circuit(27.),
        )?;
        let nodes = circuit.device(&name).unwrap().terminals().to_vec();
        // Explicit shunts make the benchmark a nonsingular imposed-bias
        // linearized circuit, including internal and thermal coordinates.
        for (i, &node) in nodes.iter().enumerate() {
            if node != NodeId::GROUND && !nodes[..i].contains(&node) {
                circuit.add_device(Box::new(Resistor::new(
                    &format!("r{lane}_{i}"),
                    [node, NodeId::GROUND],
                    SHUNT.recip(),
                )?))?;
            }
        }
        mappings.push(nodes);
    }
    circuit.finalize()?;
    let n = circuit.unknown_count();
    let mut solution = Vector::zeros(n);
    let mut coordinates = bias.to_vec();
    for (i, eq) in descriptor.equations.iter().enumerate() {
        if eq.kind == EquationKind::Thermal {
            coordinates[i] -= 300.15;
        }
    }
    let prepared = artifact.prepare(values, 300.15)?;
    let mut out = PointBuffer::new(artifact.layout().shape())?;
    artifact.evaluate(&prepared, bias, &mut out.point())?;
    let point = out.point();
    let mut expected = vec![vec![0.; n]; n];
    let mut expected_c = vec![vec![0.; n]; n];
    let mut expected_rhs = vec![0.; n];
    let mut structural = BTreeSet::new();
    let mut dense_structural = BTreeSet::new();
    for nodes in &mappings {
        let rows: Vec<_> = nodes
            .iter()
            .map(|&node| circuit.unknowns().node_row(node))
            .collect();
        for (i, row) in rows.iter().enumerate() {
            if let Some(row) = *row {
                solution.set(row, coordinates[i])?;
                expected_rhs[row] -= point.current[i];
                for &col in rows.iter().flatten() {
                    dense_structural.insert((row, col));
                }
            }
        }
        for ([i, j], &v) in artifact
            .layout()
            .conductance()
            .entries()
            .zip(point.conductance.iter())
        {
            if let Some(row) = rows[i] {
                expected_rhs[row] = v.mul_add(coordinates[j], expected_rhs[row]);
                if let Some(col) = rows[j] {
                    expected[row][col] += v;
                    structural.insert((row, col));
                }
            }
        }
        for ([i, j], &v) in artifact
            .layout()
            .capacitance()
            .entries()
            .zip(point.capacitance.iter())
        {
            if let (Some(row), Some(col)) = (rows[i], rows[j]) {
                expected_c[row][col] += v;
                structural.insert((row, col));
            }
        }
    }
    for i in 0..n {
        expected[i][i] += SHUNT;
        structural.insert((i, i));
        dense_structural.insert((i, i));
    }
    let history = circuit.state_history()?;
    let mut trial = history.trial();
    let context = ModelContext::default();
    let request = LoadRequest {
        mode: AnalysisMode::OperatingPoint,
        solution: &solution,
        model_context: &context,
        integration: None,
        history: &history,
        forcing: None,
    };
    let run = circuit.prepare_run();
    let mut matrix = circuit.new_matrix()?;
    let mut rhs = Vector::zeros(n);
    run.load(&request, &mut matrix, &mut rhs, &mut trial)?;
    let ac = run.small_signal_system_at(&context, &solution, None)?;
    for i in 0..n {
        close(rhs.get(i).unwrap(), expected_rhs[i]);
        for j in 0..n {
            close(matrix.get(i, j), expected[i][j]);
            close(ac.a.get(i, j), expected[i][j]);
            close(ac.e.get(i, j), expected_c[i][j]);
        }
    }
    assert!(matrix.nnz() <= structural.len());
    let first = matrix.factorize()?;
    let stats = first.factor_storage();
    let start = Instant::now();
    for _ in 0..100 {
        matrix.clear();
        rhs.clear();
        run.load(black_box(&request), &mut matrix, &mut rhs, &mut trial)?;
        black_box(&matrix);
    }
    let load_ns = start.elapsed().as_nanos() / 100;
    let start = Instant::now();
    for _ in 0..20 {
        matrix.clear();
        rhs.clear();
        run.load(black_box(&request), &mut matrix, &mut rhs, &mut trial)?;
        black_box(matrix.factorize()?);
    }
    let load_factor_ns = start.elapsed().as_nanos() / 20;
    println!(
        "{family} width={width} lanes={LANES} rows={n} dense_union={} packed_union={} original={} factor={} fill={} bytes={} load_ns={load_ns} load_factor_ns={load_factor_ns}",
        dense_structural.len(),
        structural.len(),
        stats.original_entries,
        stats.factor_entries,
        stats.fill_entries(),
        stats.numeric_bytes
    );
    Ok(())
}

#[test]
fn bipolar_circuit_assembly() -> TestResult {
    vbic::bench()?;
    hicum::bench()?;
    Ok(())
}
