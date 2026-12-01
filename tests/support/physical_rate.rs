//! Independent scalar witness for physical constitutive residuals.
use ngspice_rs::devices::{AnalysisMode, Circuit, LoadRequest, ModelContext, StateHistory};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::primitives::SpiceResult;

/// Compute the unintegrated scalar constitutive residual A(x)x minus the stamped right-hand side.
///
/// # Errors
/// Propagates circuit load and sparse matrix-vector multiplication errors.
pub fn static_residual(
    circuit: &Circuit,
    context: &ModelContext,
    history: &StateHistory,
    x: &Vector,
) -> SpiceResult<Vector> {
    let n = circuit.unknown_count();
    let mut a = SparseMatrix::new(n, n);
    let mut rhs = Vector::zeros(n);
    let mut trial = history.trial();
    circuit.load(
        &LoadRequest {
            mode: AnalysisMode::OperatingPoint,
            solution: x,
            model_context: context,
            integration: None,
            history,
            forcing: None,
        },
        &mut a,
        &mut rhs,
        &mut trial,
    )?;
    let mut result = a.mul_vector(x)?;
    for (value, b) in result.as_mut_slice().iter_mut().zip(rhs.as_slice()) {
        *value -= b;
    }
    Ok(result)
}
