//! Coupled BSIM3 conservative and augmented physical time equations.
use std::{fmt::Write as _, path::Path};

use anyhow::{Context, Result};
use model_kernel_api::PointBuffer;
use ngspice_rs::{
    analysis::{Plot, RunConfig},
    devices::{Circuit, Limit, ModelContext, ModelResolver, TransientTiming, bsim3},
    maths::Vector,
    netlist::{Parser, ast::Netlist, source::parse_deck_text},
};

fn deck(body: &str) -> Result<Netlist> {
    Ok(Parser::new().parse_deck(&parse_deck_text(
        Path::new("bsim3-taylor.cir"),
        &format!("BSIM3 Taylor\n{body}\n.end\n"),
    ))?)
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{label}: {actual:.16e} != {expected:.16e}"
    );
}

fn node_row(circuit: &Circuit, name: &str) -> Result<usize> {
    circuit
        .unknowns()
        .node_row(circuit.nodes().get(name).context("missing node")?)
        .context("missing row")
}

fn scalar_at(plot: &Plot, name: &str, index: usize) -> Result<f64> {
    Ok(plot
        .value(name, index)
        .with_context(|| format!("missing {name}"))?
        .re)
}

/// The ordinary exact DAE uses scalar prepared F/Q/G/C; the Taylor route
/// uses the same law at coefficient zero, but independently gathers and
/// binds its coordinates. This exercises aliased MNA rows and both sides.
#[test]
fn physical_taylor_matches_scalar_at_every_bound_row() -> Result<()> {
    let mut witnesses = 0;
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for capmod in 0..=3 {
            for xpart in [0., 0.5, 1.] {
                for (nqs, acnqs) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                    for (nrd, nrs, bulk) in [(0, 0, "b"), (2, 0, "s"), (0, 3, "b"), (2, 3, "s")] {
                        let netlist = deck(&format!(
                            "m1 d g s {bulk} nn l=1u w=10u m=2 nrd={nrd} nrs={nrs} ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} nqsmod={nqs} acnqsmod={acnqs} rsh=10 cgdo=1e-10 cgso=2e-10 cj=1e-3 cjsw=1e-10"
                        ))?;
                        let circuit = Circuit::from_netlist(&netlist)?;
                        let prepared = circuit.prepare_run();
                        let width = circuit.unknown_count();
                        let [drain, gate, source] = [
                            node_row(&circuit, "d")?,
                            node_row(&circuit, "g")?,
                            node_row(&circuit, "s")?,
                        ];
                        let deficit = circuit
                            .nodes()
                            .get("m1#charge")
                            .and_then(|node| circuit.unknowns().node_row(node));
                        assert_eq!(deficit.is_some(), nqs == 1);
                        for (temperature, direction) in [(27., 1.), (85., -1.)] {
                            let label = format!(
                                "{family} cap={capmod} xpart={xpart} nqs={nqs}/{acnqs} series={nrd}/{nrs} bulk={bulk} T={temperature} dir={direction}"
                            );
                            let model = ModelContext::new(temperature, 27.);
                            let mut dae = prepared.prepare_physical_dae(
                                &model,
                                TransientTiming::new(1e-12, 1e-9, 1e-12)?,
                            )?;
                            assert_eq!(dae.unknown_count(), width);
                            let mut state = vec![Vector::zeros(width); 3];
                            // For a tied body, reverse bias is deliberately small.
                            let vd: f64 = if bulk == "s" {
                                0.05 * direction
                            } else {
                                0.8 * direction
                            };
                            for (row, value, slope) in [
                                (drain, vd + 0.4, -0.002),
                                (gate, 2.4, 0.003),
                                (source, 0.4, 0.001),
                            ] {
                                state[0].set(row, polarity * value)?;
                                state[1].set(row, polarity * slope)?;
                            }
                            if bulk == "b" {
                                let b = node_row(&circuit, "b")?;
                                state[0].set(b, polarity * (vd.min(0.) - 0.1))?;
                                state[1].set(b, -0.0007 * polarity)?;
                            }
                            for (name, row, drop) in [
                                ("m1#drain", drain, -0.003 * direction),
                                ("m1#source", source, 0.002 * direction),
                            ] {
                                if let Some(prime) = circuit
                                    .nodes()
                                    .get(name)
                                    .and_then(|node| circuit.unknowns().node_row(node))
                                {
                                    let value = f64::mul_add(
                                        polarity,
                                        drop,
                                        state[0].get(row).context("row")?,
                                    );
                                    let slope = 0.0003f64
                                        .mul_add(polarity, state[1].get(row).context("row")?);
                                    state[0].set(prime, value)?;
                                    state[1].set(prime, slope)?;
                                }
                            }
                            if let Some(deficit) = deficit {
                                state[0].set(deficit, -polarity * 1.8e-6)?;
                                state[1].set(deficit, polarity * 2.7e-7)?;
                                state[2].set(deficit, -polarity * 1.2e-8)?;
                            }
                            for side in [Limit::Right, Limit::Left] {
                                let jet = dae
                                    .evaluate_taylor(&state, 0., 1e-12, side)
                                    .with_context(|| label.clone())?;
                                let scalar = dae.evaluate(&state[0], 0., side)?;
                                verify_bound_germ(&jet, scalar, &state[1], deficit, &label);
                                witnesses += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(witnesses, 1536);
    Ok(())
}

/// Independent time marching of the scalar augmented state equation. The
/// producer supplies F and dQ/dx, never a Taylor coefficient or companion.
/// The test's RK4 advances only the one actual deficit coordinate; prescribed
/// terminal waveforms are evaluated exactly at each substep.
macro_rules! trajectory_case {
    ($name:ident, $family:literal, $polarity:expr, $direction:expr, $capmod:expr, $xpart:expr, $acnqs:expr, $temperature:expr) => {
        #[test]
        fn $name() -> Result<()> {
            let case = TrajectoryCase {
                family: $family,
                polarity: $polarity,
                direction: $direction,
                capmod: $capmod,
                xpart: $xpart,
                acnqs: $acnqs,
                temperature: $temperature,
            };
            let error = independent_trajectory(case, 0.125e-12)?;
            assert!(
                error <= 1.,
                "{case:?}: normalized trajectory error {error:e}"
            );
            Ok(())
        }
    };
}

trajectory_case!(nmos_reverse_capmod_0, "nmos", 1., -1., 0, 0., 0, 27.);
trajectory_case!(nmos_reverse_capmod_1, "nmos", 1., -1., 1, 0.5, 1, 85.);
trajectory_case!(nmos_reverse_capmod_2, "nmos", 1., -1., 2, 1., 0, 27.);
trajectory_case!(nmos_reverse_capmod_3, "nmos", 1., -1., 3, 0., 1, 85.);
trajectory_case!(nmos_forward_capmod_0, "nmos", 1., 1., 0, 0., 0, 27.);
trajectory_case!(nmos_forward_capmod_1, "nmos", 1., 1., 1, 0.5, 1, 85.);
trajectory_case!(nmos_forward_capmod_2, "nmos", 1., 1., 2, 1., 0, 27.);
trajectory_case!(nmos_forward_capmod_3, "nmos", 1., 1., 3, 0., 1, 85.);
trajectory_case!(pmos_reverse_capmod_0, "pmos", -1., -1., 0, 0., 0, 27.);
trajectory_case!(pmos_reverse_capmod_1, "pmos", -1., -1., 1, 0.5, 1, 85.);
trajectory_case!(pmos_reverse_capmod_2, "pmos", -1., -1., 2, 1., 0, 27.);
trajectory_case!(pmos_reverse_capmod_3, "pmos", -1., -1., 3, 0., 1, 85.);
trajectory_case!(pmos_forward_capmod_0, "pmos", -1., 1., 0, 0., 0, 27.);
trajectory_case!(pmos_forward_capmod_1, "pmos", -1., 1., 1, 0.5, 1, 85.);
trajectory_case!(pmos_forward_capmod_2, "pmos", -1., 1., 2, 1., 0, 27.);
trajectory_case!(pmos_forward_capmod_3, "pmos", -1., 1., 3, 0., 1, 85.);

#[test]
fn reverse_capmod_zero_deficit_timestep_convergence() -> Result<()> {
    let case = TrajectoryCase {
        family: "nmos",
        polarity: 1.,
        direction: -1.,
        capmod: 0,
        xpart: 0.,
        acnqs: 0,
        temperature: 27.,
    };
    let coarse = independent_trajectory(case, 0.5e-12)?;
    let fine = independent_trajectory(case, 0.125e-12)?;
    assert!(
        fine <= 1. && fine < coarse,
        "coarse={coarse:e}, fine={fine:e}"
    );
    Ok(())
}

#[derive(Clone, Copy, Debug)]
struct TrajectoryCase {
    family: &'static str,
    polarity: f64,
    direction: f64,
    capmod: i32,
    xpart: f64,
    acnqs: i32,
    temperature: f64,
}

fn independent_trajectory(case: TrajectoryCase, step: f64) -> Result<f64> {
    let (netlist, ramp) = trajectory_input(case, step)?;
    let ReferenceRamp {
        begin,
        end,
        slope,
        duration,
    } = ramp;
    let TrajectoryCase {
        family,
        direction,
        capmod,
        xpart,
        acnqs,
        temperature,
        polarity,
    } = case;
    let config = RunConfig::from_netlist(&netlist)?;
    let model = config.context().model_context();
    let resolver = ModelResolver::new(&netlist.models)?;
    let instance = &netlist.devices[0];
    let selection = resolver.resolve(instance)?.context("missing model")?;
    let (artifact, prepared) = bsim3::model_parameters(&selection)?
        .physical_model(&model)?
        .compile_occurrence(instance, [11; 16])?;
    let mut circuit = config.circuit(&netlist)?;
    let label =
        format!("{family} {direction} cap={capmod} xpart={xpart} acnqs={acnqs} T={temperature}");
    let plot = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())
        .with_context(|| label.clone())?;
    let width = artifact.descriptor().equations.len();
    assert_eq!(width, 5);
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let mut evaluate =
        |t: f64, z: f64, active: bool, solved: Option<[f64; 4]>| -> Result<(f64, [f64; 4])> {
            let mut voltage = [0.; 5];
            for i in 0..4 {
                voltage[i] = slope[i].mul_add(t.min(duration), begin[i]);
            }
            if let Some(solved) = solved {
                voltage[..4].copy_from_slice(&solved);
            }
            voltage[4] = z;
            let mut point = buffer.point();
            artifact.evaluate(&prepared, &voltage, &mut point)?;
            Ok(reference_deficit_rate(
                point.current,
                point.capacitance,
                if active { slope } else { [0.; 4] },
            ))
        };
    let mut errors = TrajectoryError::default();
    let mut record = |actual, expected, relative, absolute, time, name: &str| {
        errors.record([actual, expected], [relative, absolute], time, name, &label);
    };
    let (time, z) =
        compare_trajectory_samples(&plot, &ramp, step, &label, &mut evaluate, &mut record)?;
    let [final_z, final_charge, final_current] = accepted_deficit_history(&circuit)?;
    record(final_z, z, 1e-3, 2e-9, time, "final deficit");
    let (rate, _) = evaluate(time, z, false, None)?;
    let mut point = buffer.point();
    artifact.evaluate(
        &prepared,
        &[end[0], end[1], end[2], end[3], final_z],
        &mut point,
    )?;
    let scale = 2. * polarity;
    close(final_charge, point.charge[4] / scale, 3e-8, 1e-25, &label);
    close(
        final_current,
        -point.current[4] / scale,
        2e-3,
        2e-10,
        &label,
    );
    assert!(rate.is_finite());
    eprintln!(
        "{label}, step={step:e}: max normalized error {:e}; {}",
        errors.ratio, errors.worst
    );
    Ok(errors.ratio)
}

fn accepted_deficit_history(circuit: &ngspice_rs::devices::Circuit) -> Result<[f64; 3]> {
    let states = circuit
        .final_transient_state()
        .context("missing accepted state")?;
    let ordinal = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "m1")
        .context("missing device")?;
    let slots = circuit.state_rows(ordinal).context("missing history")?;
    Ok([
        states[slots.start + 28],
        states[slots.start + 29],
        states[slots.start + 30],
    ])
}

fn verify_bound_germ(
    jet: &ngspice_rs::devices::physical_dae::PhysicalDaeTaylor,
    scalar: &ngspice_rs::devices::physical_dae::PhysicalDaePoint,
    direction: &Vector,
    deficit: Option<usize>,
    label: &str,
) {
    let width = direction.as_slice().len();
    for row in 0..width {
        close(
            jet.residual[0].as_slice()[row],
            scalar.residual.as_slice()[row],
            3e-8,
            1e-12,
            label,
        );
        close(
            jet.charge[0].as_slice()[row],
            scalar.charge.as_slice()[row],
            3e-8,
            1e-25,
            label,
        );
        for col in 0..width {
            close(
                jet.conductance[0].get(row, col),
                scalar.conductance.get(row, col),
                3e-8,
                1e-12,
                label,
            );
            close(
                jet.capacitance[0].get(row, col),
                scalar.capacitance.get(row, col),
                3e-8,
                1e-24,
                label,
            );
        }
        let derivative = |matrix: &ngspice_rs::maths::SparseMatrix| {
            (0..width)
                .map(|col| matrix.get(row, col) * direction.as_slice()[col])
                .sum::<f64>()
        };
        close(
            jet.residual[1].as_slice()[row],
            derivative(&jet.conductance[0]),
            3e-8,
            1e-13,
            label,
        );
        close(
            jet.charge[1].as_slice()[row],
            derivative(&jet.capacitance[0]),
            3e-8,
            1e-25,
            label,
        );
    }
    for vector in jet.residual.iter().chain(&jet.charge) {
        let sum = vector
            .as_slice()
            .iter()
            .enumerate()
            .filter(|(row, _)| Some(*row) != deficit)
            .map(|(_, value)| value)
            .sum::<f64>();
        let norm = vector
            .as_slice()
            .iter()
            .map(|value| value.abs())
            .sum::<f64>();
        close(sum, 0., 0., 1e-12_f64.mul_add(norm, 1e-15), label);
    }
}

#[derive(Clone, Copy)]
struct ReferenceRamp {
    begin: [f64; 4],
    end: [f64; 4],
    slope: [f64; 4],
    duration: f64,
}

fn trajectory_input(case: TrajectoryCase, step: f64) -> Result<(Netlist, ReferenceRamp)> {
    let TrajectoryCase {
        family,
        polarity,
        direction,
        capmod,
        xpart,
        acnqs,
        temperature,
    } = case;
    let duration = 0.2e-9;
    let begin = [direction.mul_add(0.1, 0.4), 1.3, 0.4, -0.5].map(|v| polarity * v);
    let end = [direction.mul_add(0.8, 0.4), 2.9, 0.4, -0.8].map(|v| polarity * v);
    let slope = std::array::from_fn::<_, 4, _>(|i| (end[i] - begin[i]) / duration);
    let mut body = format!(
        "m1 d g s b nn l=1u w=10u m=2 ad=2p as=1p pd=4u ps=3u\n.model nn {family} level=8 capmod={capmod} xpart={xpart} nqsmod=1 acnqsmod={acnqs} cgdo=1e-10 cgso=2e-10 cj=1e-3 cjsw=1e-10\n.temp {temperature}\n.options method=gear reltol=1e-7 abstol=1e-13 vntol=1e-9 chgtol=1e-18\nb1 rate 0 v=1n*ddt(v(g))\nr1 rate 0 1k\n"
    );
    for (i, pin) in ["d", "g", "s", "b"].into_iter().enumerate() {
        writeln!(
            body,
            "v{pin} {pin} 0 pwl(0 {} {duration:e} {} 1n {})",
            begin[i], end[i], end[i]
        )?;
    }
    writeln!(body, ".tran {step:e} 0.24n 0 {step:e}")?;
    Ok((
        deck(&body)?,
        ReferenceRamp {
            begin,
            end,
            slope,
            duration,
        },
    ))
}

fn compare_trajectory_samples(
    plot: &Plot,
    ramp: &ReferenceRamp,
    step: f64,
    label: &str,
    evaluate: &mut impl FnMut(f64, f64, bool, Option<[f64; 4]>) -> Result<(f64, [f64; 4])>,
    record: &mut impl FnMut(f64, f64, f64, f64, f64, &str),
) -> Result<(f64, f64)> {
    let ReferenceRamp {
        begin,
        slope,
        duration,
        ..
    } = *ramp;
    let mut time = 0.;
    let mut z = 0.;
    for i in 0..plot.point_count() {
        let target = scalar_at(plot, "time", i)?;
        loop {
            if time >= target {
                break;
            }
            let active = time < duration;
            let boundary = if active { target.min(duration) } else { target };
            let remaining = boundary - time;
            let delta = remaining.min(step / 20.);
            let next_time = if remaining <= step / 20. {
                boundary
            } else {
                time + delta
            };
            anyhow::ensure!(next_time > time, "RK4 reference time cannot advance");
            let midpoint = 0.5_f64.mul_add(delta, time);
            let half = 0.5 * delta;
            let k1 = evaluate(time, z, active, None)?.0;
            let k2 = evaluate(midpoint, half.mul_add(k1, z), active, None)?.0;
            let k3 = evaluate(midpoint, half.mul_add(k2, z), active, None)?.0;
            let k4 = evaluate(next_time, delta.mul_add(k3, z), active, None)?.0;
            z = (delta / 6.).mul_add(2.0_f64.mul_add(k3, 2.0_f64.mul_add(k2, k1)) + k4, z);
            time = next_time;
        }
        // Exclude the exact derivative discontinuity from current
        // comparisons; the charge state itself stays continuous.
        let got = scalar_at(plot, "v(m1#charge)", i)?;
        record(got, z, 1e-3, 2e-9, target, "deficit");
        if target > step && (target - duration).abs() > step {
            let (_, expected) = evaluate(target, z, target < duration, None)?;
            // The prescribed ramp is the independent trajectory oracle.
            // Instantaneous branch parity must use the actual solved pin
            // coordinates: one ULP of PWL rounding can select the opposite
            // side of the discontinuous small-channel partition switch.
            let mut solved = [0.; 4];
            for (row, name) in ["v(d)", "v(g)", "v(s)", "v(b)"].into_iter().enumerate() {
                solved[row] = scalar_at(plot, name, i)?;
                close(
                    solved[row],
                    slope[row].mul_add(target.min(duration), begin[row]),
                    1e-7,
                    1e-9,
                    label,
                );
            }
            let (_, at_solved_deficit) = evaluate(target, got, target < duration, Some(solved))?;
            close(
                scalar_at(plot, "v(rate)", i)?,
                if target < duration {
                    1e-9 * slope[1]
                } else {
                    0.
                },
                1e-7,
                1e-8,
                label,
            );
            for (row, name) in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"].into_iter().enumerate() {
                let actual = -scalar_at(plot, name, i)?;
                close(
                    actual,
                    at_solved_deficit[row],
                    1e-6,
                    2e-12,
                    &format!("{label}, t={target:e}, {name} at solved deficit"),
                );
                record(actual, expected[row], 2e-3, 2e-10, target, name);
            }
        }
    }
    Ok((time, z))
}

#[derive(Default)]
struct TrajectoryError {
    ratio: f64,
    worst: String,
}

impl TrajectoryError {
    fn record(
        &mut self,
        [actual, expected]: [f64; 2],
        [relative, absolute]: [f64; 2],
        time: f64,
        name: &str,
        label: &str,
    ) {
        let ratio = (actual - expected).abs()
            / relative.mul_add(actual.abs().max(expected.abs()), absolute);
        assert!(ratio.is_finite(), "{label}: nonfinite {name} at {time:e}");
        if ratio > self.ratio {
            self.ratio = ratio;
            self.worst = format!("{name} t={time:e}: {actual:e} vs {expected:e}");
        }
    }
}

fn reference_deficit_rate(
    current: &[f64],
    capacitance: &[f64],
    drive: [f64; 4],
) -> (f64, [f64; 4]) {
    const WIDTH: usize = 5;
    let qrate = |row| {
        (0..4)
            .map(|col| capacitance[row * WIDTH + col] * drive[col])
            .sum::<f64>()
    };
    let rate = -(current[4] + qrate(4)) / capacitance[4 * WIDTH + 4];
    let currents = std::array::from_fn(|row| {
        capacitance[row * WIDTH + 4].mul_add(rate, current[row] + qrate(row))
    });
    (rate, currents)
}
