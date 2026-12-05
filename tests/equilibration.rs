//! Opt-in equilibration: physical units, certified rank and failure policies.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::maths::equilibration::{MAX_SCALING_EXPONENT, RefinementPolicy, RefinementStatus};
use ngspice_rs::maths::{
    EquilibratedComplexLu, EquilibratedDenseLu, EquilibratedSparseLu, Matrix, SparseMatrix, Vector,
};
use ngspice_rs::primitives::Complex;

fn matrices(values: &[&[f64]]) -> (SparseMatrix, Matrix) {
    let mut sparse = SparseMatrix::new(values.len(), values[0].len());
    let mut dense = Matrix::zeros(sparse.rows(), sparse.cols()).unwrap();
    for (r, row) in values.iter().enumerate() {
        for (c, &v) in row.iter().enumerate() {
            sparse.add(r, c, v).unwrap();
            dense.set(r, c, v).unwrap();
        }
    }
    (sparse, dense)
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= oracle_math::product_add(1e-13, expected.abs(), 1e-28),
        "{got} != {expected}"
    );
}

#[test]
fn mixed_voltage_current_column_scales_pivot_repeated_rhs_and_owned_snapshots() {
    // x = [node voltage, branch current]; both rows mix very different units.
    let (mut sparse, mut dense) = matrices(&[&[0.0, 1e20], &[1.0, 2e20]]);
    let sf = EquilibratedSparseLu::new(&sparse, None).unwrap();
    let df = EquilibratedDenseLu::new(&dense).unwrap();
    assert_eq!(sf.scaling(), df.scaling());
    assert_eq!(
        sf.scaling(),
        EquilibratedSparseLu::new(&sparse, None).unwrap().scaling()
    );
    assert!(sf.scaling().column_factors()[0] > 1.0);
    for &v in sf
        .scaling()
        .row_factors()
        .iter()
        .chain(sf.scaling().column_factors())
    {
        assert!(
            v.is_finite()
                && v >= 2.0_f64.powi(-MAX_SCALING_EXPONENT)
                && v <= 2.0_f64.powi(MAX_SCALING_EXPONENT)
        );
    }
    sparse.clear();
    dense.clear();
    for (b, expected) in [([1.0, 4.0], [2.0, 1e-20]), ([-3.0, -5.5], [0.5, -3e-20])] {
        let rhs = Vector::from_slice(&b);
        for x in [sf.solve(&rhs).unwrap(), df.solve(&rhs).unwrap()] {
            close(x.as_slice()[0], expected[0]);
            close(x.as_slice()[1], expected[1]);
            close(1e20 * x.as_slice()[1], b[0]);
            close(
                oracle_math::add_product(x.as_slice()[0], 2e20, x.as_slice()[1]),
                b[1],
            );
            let error = sf.check_residual(&rhs, &x).unwrap();
            // Metadata is in original equation units, not R*M*C coordinates.
            let tol = 128.0 * f64::EPSILON * 2.0;
            close(
                error.row_bounds[0],
                tol * (oracle_math::product_add(1e20, x.max_abs(), b[0].abs())),
            );
            close(
                error.row_bounds[1],
                tol * (oracle_math::product_add(1.0 + 2e20, x.max_abs(), b[1].abs())),
            );
            assert!(
                error
                    .row_residuals
                    .iter()
                    .zip(error.row_bounds)
                    .all(|(&e, bound)| e <= bound)
            );
            df.check_residual(&rhs, &x).unwrap();
        }
    }
    assert!(
        sf.check_residual(&Vector::zeros(2), &Vector::from_slice(&[0.0, 1e-20]))
            .is_err()
    );
    assert!(
        df.check_residual(&Vector::zeros(2), &Vector::zeros(1))
            .is_err()
    );
}

#[test]
fn mixed_row_scales_and_tiny_diagonals_solve_with_equilibration() {
    for values in [
        &[&[0.0, 2e-20][..], &[3e20, 4e20][..]][..],
        &[&[1.0, 0.0][..], &[0.0, 1e-30][..]][..],
    ] {
        let (s, d) = matrices(values);
        let expected = Vector::from_slice(&[1.0, 2.0]);
        let rhs = s.mul_vector(&expected).unwrap();
        for x in [
            EquilibratedSparseLu::new(&s, None)
                .unwrap()
                .solve(&rhs)
                .unwrap(),
            EquilibratedDenseLu::new(&d).unwrap().solve(&rhs).unwrap(),
        ] {
            for (&got, &expected) in x.as_slice().iter().zip(expected.as_slice()) {
                close(got, expected);
            }
        }
    }
}

#[test]
fn complex_frequency_assembly_pivot_scales_phases_and_snapshot() {
    let (mut a, _) = matrices(&[&[0.0, 1e20], &[1.0, 0.0]]);
    let (mut e, _) = matrices(&[&[0.0, 0.0], &[0.0, 1e20]]);
    let factor = EquilibratedComplexLu::from_operators(&a, &e, 2.0).unwrap();
    a.clear();
    e.clear();
    for x in [
        [Complex::new(1.0, -2.0), Complex::new(2e-20, 1e-20)],
        [Complex::ZERO, Complex::new(-1e-20, 3e-20)],
    ] {
        let rhs = [
            Complex::real(1e20) * x[1],
            x[0] + Complex::imaginary(2e20) * x[1],
        ];
        let got = factor.solve(&rhs).unwrap();
        for (v, expected) in got.iter().zip(x) {
            close(v.re, expected.re);
            close(v.im, expected.im);
        }
        let error = factor.check_residual(&rhs, &got).unwrap();
        let max_x = got.iter().fold(0.0_f64, |m, v| m.max(v.magnitude()));
        let tol = 128.0 * f64::EPSILON * 2.0;
        close(
            error.row_bounds[0],
            tol * (oracle_math::product_add(1e20, max_x, rhs[0].magnitude())),
        );
        close(
            error.row_bounds[1],
            tol * (oracle_math::product_add(1.0 + 2e20, max_x, rhs[1].magnitude())),
        );
        assert!(
            error
                .row_residuals
                .iter()
                .zip(error.row_bounds)
                .all(|(&e, b)| e <= b)
        );
    }
    assert!(
        factor
            .check_residual(&[Complex::ZERO; 2], &[Complex::real(1.0); 2])
            .is_err()
    );
    assert!(factor.solve(&[Complex::ZERO]).is_err());
    assert!(factor.solve(&[Complex::real(f64::NAN); 2]).is_err());
}

#[test]
fn duplicate_cancellation_and_exact_pattern_symbolic_reuse() {
    let (mut scaled_matrix, _) = matrices(&[&[2e-20, 1e-20], &[0.0, 3e20]]);
    scaled_matrix.add(1, 0, 1e300).unwrap();
    scaled_matrix.add(1, 0, -1e300).unwrap();
    let saved = scaled_matrix.clone();
    let factorization = EquilibratedSparseLu::new(&scaled_matrix, None).unwrap();
    assert_eq!(scaled_matrix, saved);
    scaled_matrix.add(0, 0, 2e-20).unwrap();
    let reused = EquilibratedSparseLu::new(&scaled_matrix, Some(factorization.symbolic())).unwrap();
    let rhs = Vector::from_slice(&[6e-20, 6e20]);
    let solution = reused.solve(&rhs).unwrap();
    close(solution.as_slice()[0], 1.0);
    close(solution.as_slice()[1], 2.0);
    scaled_matrix.add(0, 1, -1e-20).unwrap();
    assert!(EquilibratedSparseLu::new(&scaled_matrix, Some(factorization.symbolic())).is_err());
    EquilibratedSparseLu::new(&scaled_matrix, None).unwrap();
    // Unscaled symbolic metadata is compatible when the assembled pattern matches.
    let (scaled_matrix, _) = matrices(&[&[2.0, 1.0], &[0.0, 3.0]]);
    EquilibratedSparseLu::new(
        &scaled_matrix,
        Some(scaled_matrix.factorize().unwrap().symbolic()),
    )
    .unwrap();
    // Fold E before frequency multiplication: cancelling original duplicates
    // must not overflow separately or invent complex structural entries.
    let (matrix, _) = matrices(&[&[1.0]]);
    let (mut extreme_matrix, _) = matrices(&[&[f64::MAX]]);
    extreme_matrix.add(0, 0, -f64::MAX).unwrap();
    let factorization =
        EquilibratedComplexLu::from_operators(&matrix, &extreme_matrix, 2.0).unwrap();
    assert_eq!(
        factorization.solve(&[Complex::real(3.0)]).unwrap(),
        vec![Complex::real(3.0)]
    );
}

#[test]
fn singular_homogeneous_nonunique_and_ideal_source_loop_remain_failures() {
    for values in [
        &[&[1.0, 0.0][..], &[0.0, 0.0][..]][..], // zero row and column
        &[&[1.0, 0.0][..], &[2.0, 0.0][..]][..], // zero column only
        &[&[1e-20, 2e-20][..], &[2e20, 4e20][..]][..],
        &[
            &[1.0, 1.0, 1.0][..],
            &[1.0, 0.0, 0.0][..],
            &[1.0, 0.0, 0.0][..],
        ][..], // parallel ideal voltage sources
    ] {
        let (s, d) = matrices(values);
        assert!(EquilibratedSparseLu::new(&s, None).is_err());
        assert!(EquilibratedDenseLu::new(&d).is_err());
        assert!(
            EquilibratedComplexLu::from_operators(&s, &SparseMatrix::new(s.rows(), s.cols()), 0.0)
                .is_err()
        );
    }
}

#[test]
fn dimensions_nonfinite_duplicate_and_frequency_overflow_are_errors() {
    for (s, d) in [
        (SparseMatrix::new(0, 0), Matrix::zeros(0, 0).unwrap()),
        (SparseMatrix::new(2, 3), Matrix::zeros(2, 3).unwrap()),
    ] {
        assert!(EquilibratedSparseLu::new(&s, None).is_err());
        assert!(EquilibratedDenseLu::new(&d).is_err());
        assert!(EquilibratedComplexLu::from_operators(&s, &s, 0.0).is_err());
    }
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let (s, d) = matrices(&[&[v]]);
        assert!(EquilibratedSparseLu::new(&s, None).is_err());
        assert!(EquilibratedDenseLu::new(&d).is_err());
        assert!(EquilibratedComplexLu::from_operators(&s, &s, 0.0).is_err());
    }
    let (mut s, _) = matrices(&[&[f64::MAX]]);
    s.add(0, 0, f64::MAX).unwrap();
    assert!(EquilibratedSparseLu::new(&s, None).is_err());
    let zero = SparseMatrix::new(1, 1);
    assert!(EquilibratedComplexLu::from_operators(&s, &zero, 0.0).is_err());
    assert!(EquilibratedComplexLu::from_operators(&zero, &s, 0.0).is_err());
    let (one, _) = matrices(&[&[1.0]]);
    for w in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(EquilibratedComplexLu::from_operators(&one, &zero, w).is_err());
    }
    assert!(EquilibratedComplexLu::from_operators(&one, &SparseMatrix::new(2, 2), 0.0).is_err());
    let (e, _) = matrices(&[&[f64::MAX]]);
    assert!(EquilibratedComplexLu::from_operators(&one, &e, 2.0).is_err());
    let (e, _) = matrices(&[&[1e-300]]);
    assert!(EquilibratedComplexLu::from_operators(&one, &e, 1e-300).is_err());
    let (s, d) = matrices(&[&[1.0]]);
    let sf = EquilibratedSparseLu::new(&s, None).unwrap();
    let df = EquilibratedDenseLu::new(&d).unwrap();
    for b in [Vector::zeros(2), Vector::from_slice(&[f64::NAN])] {
        assert!(sf.solve(&b).is_err());
        assert!(df.solve(&b).is_err());
    }
}

#[test]
fn coefficient_rhs_solution_and_original_residual_range_failures_are_explicit() {
    // Row normalization would destroy the tiny off-diagonal; never drop it.
    let (s, d) = matrices(&[&[1e300, 1e-300], &[0.0, 1.0]]);
    assert!(EquilibratedSparseLu::new(&s, None).is_err());
    assert!(EquilibratedDenseLu::new(&d).is_err());
    assert!(EquilibratedComplexLu::from_operators(&s, &SparseMatrix::new(2, 2), 0.0).is_err());
    for (coefficient, rhs) in [(1e-200, f64::MAX), (1e200, 1e-200), (1e200, 1e-100)] {
        let (s, d) = matrices(&[&[coefficient]]);
        let sf = EquilibratedSparseLu::new(&s, None).unwrap();
        let df = EquilibratedDenseLu::new(&d).unwrap();
        // Third case overflows the original-unit normwise residual scale only
        // when checking a deliberately enormous candidate, not during solve.
        if oracle_math::equal(rhs, 1e-100) {
            assert!(
                sf.check_residual(&Vector::zeros(1), &Vector::from_slice(&[f64::MAX]))
                    .is_err()
            );
            assert!(
                df.check_residual(&Vector::zeros(1), &Vector::from_slice(&[f64::MAX]))
                    .is_err()
            );
        } else {
            assert!(sf.solve(&Vector::from_slice(&[rhs])).is_err());
            assert!(df.solve(&Vector::from_slice(&[rhs])).is_err());
            let cf =
                EquilibratedComplexLu::from_operators(&s, &SparseMatrix::new(1, 1), 0.0).unwrap();
            assert!(cf.solve(&[Complex::new(rhs, rhs)]).is_err());
        }
    }
    // Column recovery itself can overflow, even with finite scaled y.
    let (s, _) = matrices(&[&[0.0, 1e70], &[1e-70, 1e70]]);
    let sf = EquilibratedSparseLu::new(&s, None).unwrap();
    assert!(sf.solve(&Vector::from_slice(&[0.0, f64::MAX])).is_err());
    // RHS scaling stays normal; the physical solution would underflow.
    let (s, _) = matrices(&[&[1e200]]);
    let sf = EquilibratedSparseLu::new(&s, None).unwrap();
    assert!(sf.solve(&Vector::from_slice(&[1e-140])).is_err());
}

#[test]
fn exponent_bounds_extremes_and_subnormal_input_are_deterministic() {
    for v in [f64::MAX, f64::MIN_POSITIVE, f64::from_bits(1)] {
        let (s, _) = matrices(&[&[v]]);
        let f = EquilibratedSparseLu::new(&s, None).unwrap();
        let scaling = f.scaling();
        for &s in scaling.row_factors().iter().chain(scaling.column_factors()) {
            assert!(s.is_finite() && s > 0.0 && s >= 2.0_f64.powi(-512) && s <= 2.0_f64.powi(512));
        }
        // Zero RHS remains valid even when physical residual arithmetic at
        // nonzero RHS would overflow; no unscaled inverse rank check is added.
        assert_eq!(f.solve(&Vector::zeros(1)).unwrap(), Vector::zeros(1));
    }
}

/// The linearisation of `b o 0 v=log(v(in))` beside `vin in 0 dc 2` at a 0 V
/// Newton start: a 1e32 slope (C's `PTdivide` fudge) and a -1e99 value.
fn behavioural_zero_start() -> (SparseMatrix, Vector) {
    let mut m = SparseMatrix::new(4, 4);
    for (r, c, v) in [
        (0, 0, 1e-3),
        (0, 2, 1.0),
        (1, 1, 1e-3),
        (1, 3, 1.0),
        (2, 0, 1.0),
        (3, 0, -1e32),
        (3, 1, 1.0),
    ] {
        m.add(r, c, v).unwrap();
    }
    (m, Vector::from_slice(&[0.0, 0.0, 2.0, -1e99]))
}

#[test]
fn curtis_reid_balancing_solves_the_behavioural_zero_start_cycle() {
    let (m, rhs) = behavioural_zero_start();
    let balanced = EquilibratedSparseLu::new_balanced(&m, None).unwrap();
    for factor in balanced
        .scaling()
        .row_factors()
        .iter()
        .chain(balanced.scaling().column_factors())
    {
        assert_eq!(factor.log2().fract(), 0.0, "power of two: {factor}");
    }
    // Refinement recovers the 2 V source exactly beside the 1e99 unknown.
    let refined = balanced
        .solve_refined(
            &rhs,
            RefinementPolicy {
                max_steps: 3,
                target_backward_error: 1e-12,
            },
        )
        .unwrap();
    assert_eq!(refined.status, RefinementStatus::TargetMet);
    assert!(refined.quality.maximum <= 1e-12);
    let x = &refined.solution;
    assert_eq!(x.as_slice()[0], 2.0);
    assert!((x.as_slice()[1] / (oracle_math::add_product(-1e99, 1e32, 2.0)) - 1.0).abs() < 1e-15);
    assert!((x.as_slice()[2] + 2e-3).abs() < 1e-18);
    assert!((x.as_slice()[3] / 1e96 - 1.0).abs() < 1e-15);
    balanced.check_residual(&rhs, x).unwrap();
}

#[test]
fn balancing_keeps_singular_and_empty_systems_rejected() {
    let mut singular = SparseMatrix::new(2, 2);
    for (r, c, v) in [(0, 0, 1.0), (0, 1, 2.0), (1, 0, 2.0), (1, 1, 4.0)] {
        singular.add(r, c, v).unwrap();
    }
    assert!(EquilibratedSparseLu::new_balanced(&singular, None).is_err());
    let mut empty_row = SparseMatrix::new(2, 2);
    empty_row.add(0, 0, 1.0).unwrap();
    empty_row.add(0, 1, 1.0).unwrap();
    assert!(EquilibratedSparseLu::new_balanced(&empty_row, None).is_err());
}

#[test]
fn refinement_reports_explicit_policy_and_exhaustion_status() {
    let (matrix, _) = matrices(&[&[2., 1.], &[1., 3.]]);
    let factor = EquilibratedSparseLu::new(&matrix, None).unwrap();
    let rhs = Vector::from_slice(&[1., 0.]);
    assert!(
        factor
            .solve_refined(
                &rhs,
                RefinementPolicy {
                    max_steps: usize::MAX,
                    target_backward_error: 0.,
                }
            )
            .is_err()
    );
    assert!(
        factor
            .solve_refined(
                &rhs,
                RefinementPolicy {
                    max_steps: 0,
                    target_backward_error: f64::NAN,
                }
            )
            .is_err()
    );
    let report = factor
        .solve_refined(
            &rhs,
            RefinementPolicy {
                max_steps: 0,
                target_backward_error: 0.,
            },
        )
        .unwrap();
    assert_eq!(report.corrections, 0);
    assert!(report.solution.is_finite());
    assert!(report.quality.maximum.is_finite());
    assert_eq!(
        report.status,
        if report.quality.maximum == 0. {
            RefinementStatus::TargetMet
        } else {
            RefinementStatus::Exhausted
        }
    );
}

/// Diagnostic overhead is measured against the same sparse factor solve
/// with telemetry absent, not a different matrix/solver configuration.
/// This manual benchmark is intentionally ignored by CI timing assertions.
#[test]
#[ignore = "manual, machine-dependent latency measurement"]
fn original_backward_error_enabled_vs_disabled_cost() {
    use ngspice_rs::maths::SparseLu;
    use ngspice_rs::maths::equilibration::OriginalResidual;
    use std::hint::black_box;
    use std::time::Instant;

    for order in [32, 128, 512] {
        let mut matrix = SparseMatrix::new(order, order);
        let mut entries = Vec::with_capacity(3 * order);
        for row in 0..order {
            for (col, coefficient) in [
                (row, 4.),
                (row.saturating_sub(1), -1.),
                ((row + 1).min(order - 1), -1.),
            ] {
                if col == row && !oracle_math::equal(coefficient, 4.) {
                    continue;
                }
                matrix.add(row, col, coefficient).unwrap();
                entries.push((row, col, coefficient));
            }
        }
        let factors = SparseLu::new(&matrix, None).unwrap();
        let rhs = Vector::from_slice(&vec![1.; order]);
        let reference = OriginalResidual::real(order, &entries, false).unwrap();
        let samples = 150;
        let start = Instant::now();
        for _ in 0..samples {
            black_box(factors.solve(&rhs).unwrap());
        }
        let uninstrumented = start.elapsed();
        let start = Instant::now();
        let mut measured_max = 0_f64;
        for _ in 0..samples {
            let solution = factors.solve(&rhs).unwrap();
            let quality = reference
                .evaluate(rhs.as_slice(), solution.as_slice())
                .unwrap();
            measured_max = measured_max.max(quality.maximum);
            black_box(quality);
        }
        let instrumented = start.elapsed();
        eprintln!(
            "original-error n={order} sample={samples} base_ns={} quality_ns={} incremental_ns={} max_error={measured_max:.3e}",
            uninstrumented.as_nanos() / samples,
            instrumented.as_nanos() / samples,
            instrumented
                .as_nanos()
                .saturating_sub(uninstrumented.as_nanos())
                / samples
        );
    }
}
