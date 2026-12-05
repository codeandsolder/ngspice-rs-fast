//! Simulator-aware device integration-test helpers.
//!
//! The model laws and fixture-specific tolerances remain in each test target.
//! Compile the shared circuit, comparison and sparse stamp traversal once,
//! independently of the C-reference tooling.

use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::{AnalysisMode, Circuit, LoadRequest, ModelContext, TrialState};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::Netlist;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, SpiceError, SpiceResult};
use std::path::Path;

/// Identity and title of a device test deck.
pub struct Fixture {
    /// Source path for parser diagnostics.
    pub path: &'static str,
    /// SPICE title line.
    pub title: &'static str,
}

impl Fixture {
    /// Parse a fixture body with the declared title and end card.
    ///
    /// # Errors
    /// The deck does not parse.
    pub fn deck(&self, body: &str) -> SpiceResult<Netlist> {
        Parser::new().parse_deck(&parse_deck_text(
            Path::new(self.path),
            &format!("{}\n{body}\n.end\n", self.title),
        ))
    }

    /// Build a circuit from the fixture body.
    ///
    /// # Errors
    /// Parsing or circuit elaboration fails.
    pub fn circuit(&self, body: &str) -> SpiceResult<Circuit> {
        Circuit::from_netlist(&self.deck(body)?)
    }

    /// Execute the first analysis plan through the CLI configuration path.
    ///
    /// # Errors
    /// Parsing, configuration, elaboration or execution fails, or the deck
    /// does not contain an analysis.
    pub fn run_first_analysis(&self, body: &str) -> SpiceResult<Vec<Plot>> {
        let netlist = self.deck(body)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let analysis = netlist
            .analyses
            .first()
            .ok_or_else(|| SpiceError::circuit("fixture has no analysis"))?;
        let request = config.plan_for(analysis)?;
        let mut circuit = config.circuit(&netlist)?;
        request.run_plots(&mut circuit, &config.context())
    }
}

/// Execute a typed analysis request with the default context.
///
/// # Errors
/// Request resolution or circuit execution fails.
pub fn run_request(
    circuit: &mut Circuit,
    kind: AnalysisKind,
    arguments: &[&str],
) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, arguments.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(circuit, &AnalysisContext::default()))
}

/// Obtain a circuit's operating-point plot.
///
/// # Errors
/// The operating-point analysis fails.
pub fn op(circuit: &mut Circuit) -> SpiceResult<Plot> {
    run_request(circuit, AnalysisKind::OperatingPoint, &[])
}

/// Retrieve the real component of a named sample.
///
/// # Errors
/// The variable or point is absent.
pub fn value(plot: &Plot, name: &str, point: usize) -> SpiceResult<f64> {
    plot.value(name, point)
        .map(|sample| sample.re)
        .ok_or_else(|| {
            SpiceError::circuit(format!(
                "missing {name} at point {point}: {:?}",
                plot.variables()
            ))
        })
}

const fn within_bound(actual: f64, expected: f64, relative: f64, absolute: f64) -> bool {
    // Preserve the established separately rounded relative and absolute budget.
    let relative_bound = relative * expected.abs();
    (actual - expected).abs() <= relative_bound + absolute
}

/// Check the fixture-specific error budget without changing its rounding.
///
/// # Errors
/// The sample lies outside the specified budget, including unordered values.
pub fn close(actual: f64, expected: f64, relative: f64, absolute: f64) -> SpiceResult<()> {
    if within_bound(actual, expected, relative, absolute) {
        Ok(())
    } else {
        Err(SpiceError::Numerical {
            context: "fixture sample".into(),
            message: format!("{actual:e} != {expected:e}"),
        })
    }
}

/// Solve the DC bias with the default device model context.
///
/// # Errors
/// The bias solve fails.
pub fn bias(
    circuit: &Circuit,
) -> SpiceResult<ngspice_rs::analysis::newton::NewtonSolution<TrialState>> {
    ngspice_rs::analysis::bias::solve_dc(
        circuit,
        &ModelContext::default(),
        &ngspice_rs::analysis::newton::NewtonOptions::default(),
        &[],
        None,
        None,
    )
}

/// Resolve a named node to its matrix row.
///
/// # Errors
/// The node is absent or has no independent unknown.
pub fn row(circuit: &Circuit, node: &str) -> SpiceResult<usize> {
    circuit
        .nodes()
        .get(node)
        .and_then(|id| circuit.unknowns().node_row(id))
        .ok_or_else(|| SpiceError::circuit(format!("no matrix row for node {node}")))
}

/// Sum all triplets at a matrix coordinate in stored order.
#[must_use = "the returned coefficient includes every repeated triplet"]
pub fn entry(matrix: &SparseMatrix, row: usize, col: usize) -> f64 {
    matrix
        .triplets()
        .iter()
        .filter(|t| t.row == row && t.col == col)
        .map(|t| t.value)
        .sum()
}

/// The native Newton residual: initial -b followed by each sparse A*x
/// contribution in stored triplet order, including repeated coordinates.
///
/// # Errors
/// The matrix and vector dimensions do not agree.
pub fn residual(a: &SparseMatrix, b: &Vector, x: &Vector) -> SpiceResult<Vec<f64>> {
    if a.rows() != b.as_slice().len() || a.cols() != x.as_slice().len() {
        return Err(SpiceError::circuit("fixture residual dimension mismatch"));
    }
    let mut result: Vec<f64> = b.as_slice().iter().map(|v| -v).collect();
    for triplet in a.triplets() {
        let contribution = triplet.value * x.as_slice()[triplet.col];
        result[triplet.row] += contribution;
    }
    Ok(result)
}

/// Select which analytic Jacobians are checked against the numerical witness.
#[derive(Clone, Copy)]
pub enum JacobianMatrices {
    /// Check the small-signal matrix.
    SmallSignal,
    /// Also check the Newton operating-point matrix.
    SmallSignalAndNewton,
}

/// Check every node voltage column against a central difference of A(x)*x-b(x).
///
/// Explicit skip policies retain known C-model approximations without hiding
/// the other rows/columns or weakening their model-specific tolerances.
///
/// # Errors
/// Circuit evaluation fails or an analytic coefficient is nonfinite or lies
/// outside the fixture's original error budget.
pub fn check_dc_jacobian(
    circuit: &Circuit,
    body: &str,
    relative: f64,
    absolute: f64,
    matrices: JacobianMatrices,
    skip_node: impl Fn(&str) -> bool,
) -> SpiceResult<()> {
    let context = ModelContext::default();
    let history = circuit.state_history()?;
    let solved = bias(circuit)?;
    let system = circuit.small_signal_system(&context, &solved.values)?;
    let n = circuit.unknown_count();
    let load = |x: &Vector| -> SpiceResult<_> {
        let mut a = SparseMatrix::new(n, n);
        let mut b = Vector::zeros(n);
        let mut trial = history.trial();
        circuit.load(
            &LoadRequest {
                mode: AnalysisMode::OperatingPoint,
                solution: x,
                model_context: &context,
                integration: None,
                history: &history,
                forcing: None,
            },
            &mut a,
            &mut b,
            &mut trial,
        )?;
        let r = residual(&a, &b, x)?;
        Ok((a, r))
    };
    let newton = match matrices {
        JacobianMatrices::SmallSignal => None,
        JacobianMatrices::SmallSignalAndNewton => Some(load(&solved.values)?.0),
    };
    for node in circuit.nodes().nodes() {
        let Some(col) = circuit.unknowns().node_row(node.id) else {
            continue;
        };
        if skip_node(&node.name) {
            continue;
        }
        let h = 1e-6;
        let mut low = solved.values.clone();
        let mut high = solved.values.clone();
        low.as_mut_slice()[col] -= h;
        high.as_mut_slice()[col] += h;
        let (_, rl) = load(&low)?;
        let (_, rh) = load(&high)?;
        for r in 0..n {
            let numerical = (rh[r] - rl[r]) / (2. * h);
            for analytic in std::iter::once(entry(&system.a, r, col))
                .chain(newton.iter().map(|a| entry(a, r, col)))
            {
                if !analytic.is_finite() || !within_bound(numerical, analytic, relative, absolute) {
                    return Err(SpiceError::Numerical {
                        context: format!("{body}: row={r}, column={col}"),
                        message: format!("{numerical:e} != {analytic:e}"),
                    });
                }
            }
        }
    }
    Ok(())
}

/// Preserve each bias grid's ordered primary/mirrored fixtures; model cards,
/// polarity and geometry are supplied by the individual test.
#[must_use = "the returned decks preserve the ordered primary and mirrored fixtures"]
pub fn mirrored_bias_decks(
    biases: &[(f64, f64)],
    primary: impl Fn(f64, f64) -> String,
    mirrored: impl Fn(f64, f64) -> String,
) -> Vec<String> {
    let mut decks = Vec::with_capacity(biases.len() * 2);
    for &(vd, vg) in biases {
        decks.push(primary(vd, vg));
        decks.push(mirrored(vd, vg));
    }
    decks
}

#[cfg(test)]
mod tests {
    use super::{close, entry, residual};
    use ngspice_rs::maths::{SparseMatrix, Vector};

    #[test]
    fn repeated_sparse_triplets_preserve_signed_residual_and_index_order() {
        let mut a = SparseMatrix::new(3, 3);
        a.add(0, 2, 2.).unwrap();
        a.add(2, 0, -3.).unwrap();
        a.add(0, 2, 0.5).unwrap();
        a.add(1, 1, 4.).unwrap();
        let b = Vector::from_slice(&[1., -2., 3.]);
        let x = Vector::from_slice(&[4., 5., 6.]);
        assert_eq!(entry(&a, 0, 2), 2.5);
        assert_eq!(entry(&a, 2, 0), -3.);
        assert_eq!(residual(&a, &b, &x).unwrap(), [14., 22., -15.]);
        assert!(residual(&a, &Vector::zeros(2), &x).is_err());
        assert!(residual(&a, &b, &Vector::zeros(2)).is_err());
    }

    #[test]
    fn sample_comparison_rejects_unordered_values_and_keeps_inclusive_bound() {
        assert!(close(1.25, 1., 0.125, 0.125).is_ok());
        assert!(close(f64::from_bits(1.25_f64.to_bits() + 1), 1., 0.125, 0.125).is_err());
        assert!(close(f64::NAN, 1., 0.125, 0.125).is_err());
    }
}
