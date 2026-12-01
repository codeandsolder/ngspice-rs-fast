//! Independent physical-rate witnesses shared by the heterostructure tests.
#[path = "physical_rate.rs"]
pub mod residual;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::primitives::SpiceResult;
use residual::static_residual;

#[track_caller]
/// Compare physical witnesses with independently supplied relative and absolute tolerances.
///
/// # Panics
/// If the values disagree beyond the combined tolerance.
pub fn close(actual: f64, expected: f64, rel: f64, abs: f64) {
    assert!(
        (actual - expected).abs() <= rel.mul_add(expected.abs(), abs),
        "{actual:e} != {expected:e}"
    );
}

fn assert_conserved(values_by_kind: &[(&str, &Vector)]) {
    // KCL is homogeneous in the stamped branch magnitudes. Account for
    // rounding in the node accumulations and the final reduction, rather
    // than comparing cancellation of megampere extrapolations to a fixed
    // sub-picoampere absolute tolerance.
    for (kind, v) in values_by_kind {
        let values = v.as_slice();
        let magnitude: f64 = values.iter().map(|value| value.abs()).sum();
        let imbalance: f64 = values.iter().sum();
        let terms = f64::from(u32::try_from(values.len()).unwrap());
        let budget = (terms + 8.) * f64::EPSILON * magnitude;
        assert!(
            imbalance.abs() <= budget,
            "{kind} KCL: {imbalance:e} exceeds roundoff {budget:e}; node values {values:?}"
        );
    }
}

/// Independently compare static residual, rate and its two Jacobians.
///
/// The scalar witness evaluates the unintegrated load and unswept capacitance
/// matrix, never a discretized companion Jacobian. Any coexisting exact
/// charge must be linear; its signed value is independently supplied.
///
/// # Errors
/// Propagates DAE, circuit load and scalar evaluation failures.
///
/// # Panics
/// If a required rate stamp is absent, conservation fails or the analytic derivative disagrees with the resolved scalar witness.
pub fn assert_partials(
    circuit: &Circuit,
    context: &ModelContext,
    state: &[Vector],
    scale: f64,
    intrinsic_rows: &[usize],
    exact_charge: &[(usize, f64)],
) -> SpiceResult<()> {
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(context, TransientTiming::new(scale, 5e-6, scale)?)?;
    let history = circuit.state_history()?;
    let residual = |x: &Vector| static_residual(circuit, context, &history, x);
    let n = circuit.unknown_count();
    let point = dae.evaluate_taylor(state, 0., scale, Limit::Right)?;
    let rate = point.rate.as_ref().unwrap();
    let scalar = residual(&state[0])?;
    let system = circuit.small_signal_system(context, &state[0])?;
    let cap = &system.e;
    let current = cap.mul_vector(&state[1])?;
    for r in 0..n {
        close(
            point.residual[0].get(r).unwrap(),
            scalar.get(r).unwrap(),
            2e-10,
            1e-13,
        );
        close(
            rate.residual[0].get(r).unwrap() + point.charge[1].get(r).unwrap() / scale,
            current.get(r).unwrap() / scale,
            2e-10,
            1e-17,
        );
        let expected = exact_charge
            .iter()
            .find(|(row, _)| *row == r)
            .map_or(0., |(_, q)| *q);
        close(point.charge[0].get(r).unwrap(), expected, 1e-12, 1e-25);
        for col in 0..n {
            close(
                rate.velocity_jacobian[0].get(r, col) + point.capacitance[0].get(r, col),
                cap.get(r, col),
                2e-10,
                1e-23,
            );
        }
    }
    assert_conserved(&[
        ("static current", &point.residual[0]),
        ("exact charge", &point.charge[0]),
        ("storage current", &rate.residual[0]),
    ]);
    // A series-only matrix entry has the same exact derivative in the
    // ordinary Newton stamp. Compare those directly to avoid subtracting
    // unrelated, potentially enormous intrinsic currents.
    // Two nested fourth-order centered stencils, independent of the
    // analytic result. The larger initial step also resolves weak series
    // partials when a large nonlinear current shares the same residual row.
    let h = 2e-3;
    for col in 0..n {
        let sample = |delta: f64| -> SpiceResult<(Vector, Vector)> {
            let mut x = state[0].clone();
            x.as_mut_slice()[col] += delta;
            Ok((
                residual(&x)?,
                circuit
                    .small_signal_system(context, &x)?
                    .e
                    .mul_vector(&state[1])?,
            ))
        };
        let pairs = [h, h * 0.5, h * 0.25]
            .map(|step| -> SpiceResult<_> { Ok((sample(-step)?, sample(step)?)) });
        let [coarse, middle, fine] = pairs;
        let [coarse, middle, fine] = [coarse?, middle?, fine?];
        for r in 0..n {
            let linear = !intrinsic_rows.contains(&r) || !intrinsic_rows.contains(&col);
            if linear {
                close(
                    point.conductance[0].get(r, col),
                    system.a.get(r, col),
                    2e-10,
                    1e-13,
                );
            }
            for (kind, actual, divisor, absolute, select) in [
                ("static", point.conductance[0].get(r, col), 1., 1e-10, 0),
                ("rate", rate.state_jacobian[0].get(r, col), scale, 1e-15, 1),
            ] {
                if linear && select == 0 {
                    continue;
                }
                let derivative = |pair: &((Vector, Vector), (Vector, Vector)), step: f64| {
                    let (lo, hi) = if select == 0 {
                        (&pair.0.0, &pair.1.0)
                    } else {
                        (&pair.0.1, &pair.1.1)
                    };
                    (hi.get(r).unwrap() - lo.get(r).unwrap()) / (2. * step * divisor)
                };
                let d0 = derivative(&coarse, h);
                let d1 = derivative(&middle, h * 0.5);
                let d2 = derivative(&fine, h * 0.25);
                let first = 4.0f64.mul_add(d1, -d0) / 3.;
                let second = 4.0f64.mul_add(d2, -d1) / 3.;
                let budget = 3e-6f64.mul_add(second.abs(), absolute);
                // The fourth-order truncation estimate is independent of
                // the germ. Insist that the witness itself is resolved.
                assert!(
                    (first - second).abs() <= 15. * budget,
                    "unresolved {kind} derivative ({r},{col}), {first:e} vs {second:e}; bias {:?}",
                    state[0].as_slice()
                );
                assert!(
                    (actual - second).abs() <= budget,
                    "{kind} derivative ({r},{col}): {actual:e} vs {second:e}, coarse {first:e}; bias {:?}",
                    state[0].as_slice()
                );
            }
        }
    }
    Ok(())
}

/// Composite Simpson quadrature of the independent scalar capacitance
/// one-forms on a closed rectangular trajectory in the two drive biases.
///
/// # Errors
/// Propagates errors from the scalar capacitance evaluator at any quadrature point.
pub fn rectangle(
    caps: impl Fn(f64, f64) -> SpiceResult<[f64; 2]>,
    [first_start, first_end, second_start, second_end]: [f64; 4],
) -> SpiceResult<([f64; 2], [f64; 2])> {
    const INTERVALS: u32 = 256;
    let initial = caps(first_start, second_start)?;
    let mut increments = [0.; 2];
    for (axis, start, end, held) in [
        (0, first_start, first_end, second_start),
        (1, second_start, second_end, first_end),
        (0, first_end, first_start, second_end),
        (1, second_end, second_start, first_start),
    ] {
        let step = (end - start) / f64::from(INTERVALS);
        let mut sum = 0.;
        for k in 0..=INTERVALS {
            let v = step.mul_add(f64::from(k), start);
            let cap = if axis == 0 {
                caps(v, held)?[0]
            } else {
                caps(held, v)?[1]
            };
            sum = f64::mul_add(
                cap,
                if k == 0 || k == INTERVALS {
                    1.
                } else if k % 2 == 0 {
                    2.
                } else {
                    4.
                },
                sum,
            );
        }
        increments[axis] += sum * step / 3.;
    }
    Ok((
        [initial[0] * first_start, initial[1] * second_start],
        increments,
    ))
}
