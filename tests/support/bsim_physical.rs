// Common physical germ witness for native and source-bound BSIM devices.
// Included at each integration-test crate root; no exported test-only API.

#[track_caller]
fn germ_close(actual: f64, expected: f64, absolute: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= 3e-7f64.mul_add(actual.abs().max(expected.abs()), absolute),
        "{label}: actual {actual:e}, expected {expected:e}"
    );
}

fn verify_bsim_germ(
    c: &ngspice_rs::devices::Circuit,
    model: &ngspice_rs::devices::ModelContext,
    polarity: f64,
) -> ngspice_rs::primitives::SpiceResult<()> {
    use ngspice_rs::devices::{Limit, TransientTiming};
    use ngspice_rs::maths::Vector;
    let prepared = c.prepare_run();
    let mut dae = prepared.prepare_physical_dae(model, TransientTiming::new(1e-6, 1e-3, 1e-6)?)?;
    let nodes = c.device("m1").unwrap().terminals();
    let mut rows = Vec::new();
    let mut bound_nodes = Vec::new();
    for &node in nodes {
        if let Some(row) = c.unknowns().node_row(node)
            && !rows.contains(&row)
        {
            rows.push(row);
            bound_nodes.push(node);
        }
    }
    let hidden = c
        .nodes()
        .get("m1#charge")
        .and_then(|node| c.unknowns().node_row(node));
    if let Some(hidden) = hidden {
        assert!(
            rows.contains(&hidden),
            "NQS charge-deficit row is not sampled"
        );
    }
    // A tied external body/source does not imply zero intrinsic body bias
    // when the source has series resistance. Exercise each side of the
    // junction, keeping the complete smooth sampling interval on that
    // side. Branch-crossing trajectories are tested independently.
    let source_biases: &[f64] = if nodes[2] == nodes[3] {
        &[-0.004, 0.004]
    } else {
        &[-0.001]
    };
    for &source_bias in source_biases {
        for (gate, drain, body) in [
            (0.5, 0.2, -0.3),
            (2.5, 1.8, -0.3),
            (2.0, -0.5, -0.8),
            (2.5, 0.3, 0.1),
        ] {
            let mut state = vec![Vector::zeros(c.unknown_count()); 9];
            for (i, &row) in rows.iter().enumerate() {
                let name = &c.nodes().node(bound_nodes[i]).unwrap().name;
                let nominal = match name.as_str() {
                    "d" => drain + 0.001,
                    "g" => gate + 0.001,
                    "s" => source_bias,
                    "b" => body + 0.001,
                    "m1#charge" => 2e-6,
                    _ if name.contains("drain") => drain,
                    _ if name.contains("gate") => gate,
                    _ if name.contains("source") => 0.,
                    _ if name.contains("body") => body,
                    _ => panic!("unexpected BSIM internal node {name}"),
                };
                let slope = if Some(row) == hidden {
                    1e-7
                } else {
                    [0.002, -0.003, 0.004, -0.001][i % 4]
                };
                state[0].set(row, polarity * nominal)?;
                state[1].set(row, polarity * slope)?;
                state[2].set(row, polarity * slope * 0.01)?;
            }
            let taylor = dae.evaluate_taylor(&state, 0., 1e-6, Limit::Right)?;
            let label = format!(
                "p={polarity} source_bias={source_bias} gate={gate} drain={drain} body={body}"
            );
            verify_bsim_samples(&mut dae, &taylor, &state, &rows, &label)?;
            for (f, q) in taylor.residual.iter().zip(&taylor.charge) {
                germ_close(
                    rows.iter()
                        .filter(|&&row| Some(row) != hidden)
                        .map(|&row| f.get(row).unwrap())
                        .sum(),
                    0.,
                    1e-10,
                    "coefficient KCL",
                );
                germ_close(
                    rows.iter()
                        .filter(|&&row| Some(row) != hidden)
                        .map(|&row| q.get(row).unwrap())
                        .sum(),
                    0.,
                    1e-21,
                    "coefficient charge conservation",
                );
            }
        }
    }
    Ok(())
}

fn verify_bsim_samples(
    dae: &mut ngspice_rs::devices::physical_dae::PhysicalDae<'_, '_>,
    taylor: &ngspice_rs::devices::physical_dae::PhysicalDaeTaylor,
    state: &[ngspice_rs::maths::Vector],
    rows: &[usize],
    bias_label: &str,
) -> ngspice_rs::primitives::SpiceResult<()> {
    use ngspice_rs::{devices::Limit, maths::Vector};
    for t in [0., 0.125, 0.5] {
        let label = format!("{bias_label} t={t}");
        let mut sample = Vector::zeros(dae.unknown_count());
        for &row in rows {
            sample.set(
                row,
                state.iter().rev().fold(0., |v: f64, coefficient| {
                    v.mul_add(t, coefficient.get(row).unwrap())
                }),
            )?;
        }
        let scalar = dae.evaluate(&sample, t * 1e-6, Limit::Right)?;
        for &row in rows {
            let f = taylor
                .residual
                .iter()
                .rev()
                .fold(0., |v: f64, a| v.mul_add(t, a.get(row).unwrap()));
            let q = taylor
                .charge
                .iter()
                .rev()
                .fold(0., |v: f64, a| v.mul_add(t, a.get(row).unwrap()));
            germ_close(
                f,
                scalar.residual.get(row).unwrap(),
                1e-12,
                &format!("{label} F[{row}]"),
            );
            germ_close(
                q,
                scalar.charge.get(row).unwrap(),
                1e-21,
                &format!("{label} Q[{row}]"),
            );
            for &col in rows {
                let g = taylor
                    .conductance
                    .iter()
                    .rev()
                    .fold(0., |v: f64, a| v.mul_add(t, a.get(row, col)));
                let cap = taylor
                    .capacitance
                    .iter()
                    .rev()
                    .fold(0., |v: f64, a| v.mul_add(t, a.get(row, col)));
                germ_close(
                    g,
                    scalar.conductance.get(row, col),
                    1e-11,
                    &format!("{label} G[{row},{col}]"),
                );
                germ_close(
                    cap,
                    scalar.capacitance.get(row, col),
                    1e-20,
                    &format!("{label} C[{row},{col}]"),
                );
            }
        }
    }
    Ok(())
}
