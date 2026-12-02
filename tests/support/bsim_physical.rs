//! Common physical germ witness for native and source-bound BSIM devices.
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::primitives::SpiceResult;

#[track_caller]
fn close(actual: f64, expected: f64, absolute: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= absolute + 3e-7 * actual.abs().max(expected.abs()),
        "{label}: actual {actual:e}, expected {expected:e}"
    );
}

pub(super) fn verify_germ(c: &Circuit, model: &ModelContext, polarity: f64) -> SpiceResult<()> {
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
            for t in [0., 0.125, 0.5] {
                let label = format!(
                    "p={polarity} source_bias={source_bias} gate={gate} drain={drain} body={body} t={t}"
                );
                let mut sample = Vector::zeros(c.unknown_count());
                for &row in &rows {
                    sample.set(
                        row,
                        state.iter().rev().fold(0., |v: f64, coefficient| {
                            v.mul_add(t, coefficient.get(row).unwrap())
                        }),
                    )?;
                }
                let scalar = dae.evaluate(&sample, t * 1e-6, Limit::Right)?;
                for &row in &rows {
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
                    close(
                        f,
                        scalar.residual.get(row).unwrap(),
                        1e-12,
                        &format!("{label} F[{row}]"),
                    );
                    close(
                        q,
                        scalar.charge.get(row).unwrap(),
                        1e-21,
                        &format!("{label} Q[{row}]"),
                    );
                    for &col in &rows {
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
                        close(
                            g,
                            scalar.conductance.get(row, col),
                            1e-11,
                            &format!("{label} G[{row},{col}]"),
                        );
                        close(
                            cap,
                            scalar.capacitance.get(row, col),
                            1e-20,
                            &format!("{label} C[{row},{col}]"),
                        );
                    }
                }
            }
            for (f, q) in taylor.residual.iter().zip(&taylor.charge) {
                close(
                    rows.iter()
                        .filter(|&&row| Some(row) != hidden)
                        .map(|&row| f.get(row).unwrap())
                        .sum(),
                    0.,
                    1e-10,
                    "coefficient KCL",
                );
                close(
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
