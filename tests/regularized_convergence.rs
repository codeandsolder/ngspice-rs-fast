//! Constitutive convergence must test the actual equations factored by SPARSE.

use std::path::Path;

use ngspice_rs::analysis::AnalysisInput;
use ngspice_rs::analysis::bias::{DcOutcome, DcStrategy, solve_dc_with};
use ngspice_rs::devices::{AnalysisMode, Circuit, ConvergenceRequest, LoadRequest, ModelContext};
use ngspice_rs::maths::linear::{NiStep, NiWorkspace, solve_ni};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::AnalysisKind;

fn circuit() -> Circuit {
    let deck = parse_deck_text(
        Path::new("regularized.cir"),
        "regularized\nv1 ctrl 0 1\nb1 out 0 v={1+0.2*v(ctrl)}\nr1 out 0 1k\n.end\n",
    );
    Circuit::from_netlist(&Parser::new().parse_deck(&deck).unwrap()).unwrap()
}

fn row(circuit: &Circuit, node: &str) -> usize {
    circuit
        .unknowns()
        .node_row(circuit.nodes().get(node).unwrap())
        .unwrap()
}

#[test]
fn behavioural_voltage_source_converges_through_diagonal_gmin() {
    let circuit = circuit();
    let plan = AnalysisInput::with_arguments(
        AnalysisKind::OperatingPoint,
        ["noopiter=1", "gminsteps=1", "gminfactor=2", "srcsteps=0"],
    )
    .resolve()
    .unwrap();
    let result = solve_dc_with(
        &circuit,
        &ModelContext::default(),
        plan.dc_settings(),
        &[],
        None,
        None,
    )
    .unwrap();
    assert_eq!(
        result.report.outcome,
        DcOutcome::Converged(DcStrategy::GminStepping)
    );
    assert_eq!(result.report.stages[0].gmin.to_bits(), 0.005_f64.to_bits());
    assert!(
        result
            .report
            .stages
            .iter()
            .all(ngspice_rs::analysis::bias::DcStage::converged)
    );
    assert!(result.report.stages.last().unwrap().is_unregularized());
    assert!((result.solution.values.as_slice()[row(&circuit, "out")] - 1.2).abs() < 1e-12);
}

#[test]
fn stationary_regularized_solution_passes_only_the_loaded_equations() {
    let circuit = circuit();
    let size = circuit.unknown_count();
    let history = circuit.state_history().unwrap();
    let model = ModelContext::default();
    let mut trial = history.trial();
    let mut matrix = SparseMatrix::bound(circuit.matrix_pattern().unwrap()).unwrap();
    let mut rhs = Vector::zeros(size);
    let mut solution = Vector::zeros(size);
    let mut workspace = NiWorkspace::default();
    for _ in 0..3 {
        matrix.clear();
        rhs.clear();
        circuit
            .load(
                &LoadRequest {
                    mode: AnalysisMode::OperatingPoint,
                    solution: &solution,
                    model_context: &model,
                    integration: None,
                    history: &history,
                    forcing: None,
                },
                &mut matrix,
                &mut rhs,
                &mut trial,
            )
            .unwrap();
        let mut next = Vector::default();
        assert!(matches!(
            solve_ni(&matrix, &rhs, &mut workspace, &mut next, false, 0.005).unwrap(),
            NiStep::Solved
        ));
        solution = next;
    }
    let request = ConvergenceRequest {
        regularization: workspace.regularization(),
        solution: &solution,
        previous: &solution,
        history: &history,
        trial: &trial,
        model_context: &model,
        time: 0.,
        integration: None,
        reltol: 1e-9,
        abstol: 1e-12,
        vntol: 1e-12,
    };
    assert!(!circuit.convergence_test(&request).unwrap());
    assert!(
        circuit
            .convergence_test(&ConvergenceRequest {
                regularization: None,
                ..request
            })
            .unwrap()
    );
    let mut wrong = solution.clone();
    wrong.as_mut_slice()[row(&circuit, "out")] += 0.01;
    assert!(
        circuit
            .convergence_test(&ConvergenceRequest {
                solution: &wrong,
                ..request
            })
            .unwrap()
    );
}
