//! Deterministic nonsymmetric, indefinite and scaled sparse ordering workloads.
use std::hint::black_box;
use std::sync::Arc;
use std::time::{Duration, Instant};

use ngspice_rs::maths::{FactorWork, Pattern, PivotTolerances, SparseLu, SparseMatrix, Vector};

type Stamp = (usize, usize, f64);

fn next_index(seed: &mut u64, n: usize) -> usize {
    *seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
    (*seed >> 32) as usize % n
}

fn nonsymmetric(n: usize, scaled: bool) -> Vec<Stamp> {
    let mut stamps = Vec::new();
    let mut seed = 303_u64;
    for row in 0..n {
        let scale = if scaled {
            2_f64.powi(i32::try_from(row % 33).unwrap() - 16)
        } else {
            1.
        };
        stamps.push((row, row, 0.));
        stamps.push((row, (row + n / 3) % n, 8. * scale));
        for k in 0..3 {
            let col = next_index(&mut seed, n);
            let value = if k == 1 { -0.25 } else { 0.125 };
            stamps.push((row, col, value * scale));
        }
    }
    stamps
}

fn irregular_mna(nodes: usize) -> Vec<Stamp> {
    let mut stamps = Vec::new();
    let mut seed = 61_u64;
    for row in 0..nodes {
        stamps.push((row, row, 0.125));
        let other = if row % 7 == 0 {
            0
        } else {
            next_index(&mut seed, nodes)
        };
        if row != other {
            stamps.extend([
                (row, row, 0.5),
                (other, other, 0.5),
                (row, other, -0.5),
                (other, row, -0.5),
            ]);
        }
    }
    // Independent ideal voltage constraints. The block [G B; B^T 0]
    // is indefinite but nonsingular because G is positive definite and B
    // contains distinct unit columns. Leave branch diagonals structural zero.
    for source in 0..nodes / 3 {
        let branch = nodes + source;
        let node = source * 3;
        stamps.extend([(branch, branch, 0.), (node, branch, 1.), (branch, node, 1.)]);
    }
    stamps
}

fn matrix(n: usize, stamps: &[Stamp]) -> SparseMatrix {
    let pattern = Arc::new(Pattern::new(n, stamps.iter().map(|&(r, c, _)| (r, c))).unwrap());
    let mut matrix = SparseMatrix::bound(pattern).unwrap();
    for &(r, c, value) in stamps {
        matrix.add(r, c, value).unwrap();
    }
    matrix.fold_duplicates();
    matrix
}

fn qualify(
    matrix: &SparseMatrix,
    rhs: &Vector,
    exact: &Vector,
    solution: &Vector,
) -> (f64, f64, u64) {
    let ax = matrix.mul_vector(solution).unwrap();
    let mut forward = 0_f64;
    let mut residual = 0_f64;
    let mut digest = 0xcbf2_9ce4_8422_2325_u64;
    for ((&value, &expected), (&actual_rhs, &target_rhs)) in solution
        .as_slice()
        .iter()
        .zip(exact.as_slice())
        .zip(ax.as_slice().iter().zip(rhs.as_slice()))
    {
        forward = forward.max((value - expected).abs());
        residual = residual.max((actual_rhs - target_rhs).abs() / target_rhs.abs().max(1.));
        digest = (digest ^ value.to_bits()).wrapping_mul(0x100_0000_01b3);
    }
    // Manufacturing and verification do not depend on either ordering.
    assert!(
        solution.is_finite() && forward < 1e-7 && residual < 1e-8,
        "forward={forward:e}, scaled residual={residual:e}"
    );
    (forward, residual, digest)
}

fn workload(name: &str, n: usize, stamps: &[Stamp], repeats: u32, relative: f64) {
    let mut original = matrix(n, stamps);
    original.set_pivot_tolerances(PivotTolerances {
        relative,
        ..PivotTolerances::DEFAULT
    });
    let mut changed = original.clone();
    let row_scale = stamps
        .iter()
        .filter(|&&(row, _, _)| row == 0)
        .map(|&(_, _, v)| v.abs())
        .fold(0., f64::max);
    changed.add(0, 0, row_scale / 256.).unwrap();
    changed.fold_duplicates();
    let exact = Vector::from(
        (0..n)
            .map(|i| f64::from(u32::try_from(i % 17).unwrap()) / 16. - 0.5)
            .collect::<Vec<_>>(),
    );
    let rhs = original.mul_vector(&exact).unwrap();
    let changed_rhs = changed.mul_vector(&exact).unwrap();
    let mut order_time = Duration::ZERO;
    let mut refactor_time = Duration::ZERO;
    let mut solve_time = Duration::ZERO;
    let mut work = FactorWork::default();
    let mut fill = 0;
    let mut errors = (0_f64, 0_f64);
    let mut digest = 0_u64;
    for _ in 0..repeats {
        let start = Instant::now();
        let factors = SparseLu::new(black_box(&original), None).unwrap();
        order_time += start.elapsed();
        work += factors.factor_work();
        fill = factors.factor_storage().fill_entries();
        let start = Instant::now();
        let solution = factors.solve(black_box(&rhs)).unwrap();
        solve_time += start.elapsed();
        let (f, r, bits) = qualify(&original, &rhs, &exact, &solution);
        errors = (errors.0.max(f), errors.1.max(r));
        digest = (digest ^ bits).wrapping_mul(0x100_0000_01b3);
        let start = Instant::now();
        let refactored = SparseLu::new(black_box(&changed), Some(factors.symbolic())).unwrap();
        refactor_time += start.elapsed();
        work += refactored.factor_work();
        let solution = refactored.solve(&changed_rhs).unwrap();
        let (f, r, bits) = qualify(&changed, &changed_rhs, &exact, &solution);
        errors = (errors.0.max(f), errors.1.max(r));
        digest = (digest ^ bits).wrapping_mul(0x100_0000_01b3);
    }
    assert_eq!(work.pivot_searches, u64::from(repeats));
    assert_eq!(work.fixed_refactors, u64::from(repeats));
    println!(
        "case={name},n={n},repeats={repeats},order_ns={},refactor_ns={},solve_ns={},fill={fill},searches={},refactors={},forward={:e},residual={:e},digest={digest:016x}",
        order_time.as_nanos(),
        refactor_time.as_nanos(),
        solve_time.as_nanos(),
        work.pivot_searches,
        work.fixed_refactors,
        errors.0,
        errors.1
    );
}

#[test]
fn pivot_ordering_smoke() {
    workload("tiny", 8, &nonsymmetric(8, false), 2, 1e-3);
    workload("small_mna", 16, &irregular_mna(12), 2, 1e-3);
    workload("small_scaled", 16, &nonsymmetric(16, true), 2, 0.1);
}

#[test]
#[ignore = "opt-in sparse ordering performance workloads"]
fn pivot_ordering_workloads() {
    workload("tiny", 8, &nonsymmetric(8, false), 256, 1e-3);
    workload("random_sparse", 256, &nonsymmetric(256, false), 16, 1e-3);
    workload("irregular_mna", 512, &irregular_mna(384), 16, 1e-3);
    workload("ill_conditioned", 256, &nonsymmetric(256, true), 16, 0.1);
}

fn phase_matrix() -> (SparseMatrix, Vector, Vector) {
    let n = 1024_usize;
    let mut stamps = Vec::new();
    for i in 0..n {
        stamps.push((i, i, 0.125));
        for j in [
            i.checked_add(32).filter(|&j| j < n),
            (i % 32 < 31).then_some(i + 1),
        ]
        .into_iter()
        .flatten()
        {
            stamps.extend([(i, i, 1.), (j, j, 1.), (i, j, -1.), (j, i, -1.)]);
        }
    }
    let matrix = matrix(n, &stamps);
    let exact = Vector::from(
        (0..n)
            .map(|i| f64::from(u32::try_from(i % 17).unwrap()) / 16. - 0.5)
            .collect::<Vec<_>>(),
    );
    let rhs = matrix.mul_vector(&exact).unwrap();
    (matrix, exact, rhs)
}

#[test]
#[ignore = "isolated fixed-factorization performance"]
fn fixed_refactor_phase() {
    let (original, exact, _) = phase_matrix();
    let mut changed = original.clone();
    changed.add(0, 0, 0.03125).unwrap();
    changed.fold_duplicates();
    let rhs = changed.mul_vector(&exact).unwrap();
    let factors = SparseLu::new(&original, None).unwrap();
    let start = Instant::now();
    let mut last = None;
    for _ in 0..1024 {
        let factors = SparseLu::new(black_box(&changed), Some(factors.symbolic())).unwrap();
        assert_eq!(factors.factor_work().fixed_refactors, 1);
        last = Some(black_box(factors));
    }
    let elapsed = start.elapsed();
    let last = last.unwrap();
    let errors = qualify(&changed, &rhs, &exact, &last.solve(&rhs).unwrap());
    println!(
        "elapsed_ns={}, errors={errors:?}, fill={}",
        elapsed.as_nanos(),
        last.factor_storage().fill_entries()
    );
}

#[test]
#[ignore = "isolated retained-solve performance"]
fn retained_solve_phase() {
    let (matrix, exact, rhs) = phase_matrix();
    let factors = SparseLu::new(&matrix, None).unwrap();
    let mut workspace = Vec::new();
    let mut result = Vector::default();
    let start = Instant::now();
    for _ in 0..8192 {
        factors
            .solve_into(black_box(&rhs), &mut workspace, &mut result, false)
            .unwrap();
        black_box(&result);
    }
    let elapsed = start.elapsed();
    let errors = qualify(&matrix, &rhs, &exact, &result);
    println!(
        "elapsed_ns={}, errors={errors:?}, fill={}",
        elapsed.as_nanos(),
        factors.factor_storage().fill_entries()
    );
}
