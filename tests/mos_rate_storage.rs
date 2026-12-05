//! Physical Meyer storage: path integrals and independent state/rate partials.

use ngspice_conformance::arithmetic as oracle_math;

#[path = "support/physical_rate.rs"]
mod physical_rate;

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use std::path::Path;

const COX: f64 = 3.9 * 8.854_214_871e-12 / 20e-9 * 100e-6 * 1000e-6;

fn deck(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("meyer-path.cir"),
        &format!("Meyer history\n{body}\n.end\n"),
    ))
}

fn model(level: u8, family: &str, sign: f64) -> String {
    let gain = if level == 6 { "kc=50u" } else { "kp=50u" };
    format!(
        "m1 d g 0 b mm w=1000u l=100u\n.model mm {family}(level={level} vto={sign} gamma=0 phi=0.6 {gain} tox=20n)"
    )
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual:e} != {expected:e} within {tolerance:e}"
    );
}

#[test]
fn meyer_nonexact_rate_has_distinct_state_and_velocity_partials() -> SpiceResult<()> {
    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        let c = Circuit::from_netlist(&deck(&model(1, family, sign))?)?;
        let run = c.prepare_run();
        let mut dae = run.prepare_physical_dae(
            &ModelContext::default(),
            TransientTiming::new(1e-6, 5e-6, 1e-6)?,
        )?;
        let row = |name| c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
        let [gate, bulk, drain] = ["g", "b", "d"].map(row);
        let mut state = vec![Vector::zeros(c.unknown_count()); 4];
        // vgs = 0.55 + 0.02 u - 0.01 u²; vbs = -0.3 + 0.03 u + 0.005 u².
        for (degree, vg, vb) in [
            (0, 0.55, -0.3),
            (1, 0.02, 0.03),
            (2, -0.01, 0.005),
            (3, 0., 0.),
        ] {
            state[degree].set(gate, sign * vg)?;
            state[degree].set(bulk, sign * vb)?;
        }
        state[0].set(drain, sign * 0.1)?;
        let scale = 1e-6;
        let right = dae.evaluate_taylor(&state, 0., scale, Limit::Right)?;
        let left = dae.evaluate_taylor(&state, 0., scale, Limit::Left)?;
        let rate = right.rate.as_ref().unwrap();
        let other = left.rate.as_ref().unwrap();
        let c = COX / 0.6;
        // Cgb = c*(1-vgs), i = sign*Cgb*(vgs'-vbs').
        let cap = [0.45 * c, -0.02 * c, 0.01 * c];
        let dv = [-0.01 / scale, -0.03 / scale, 0.];
        for k in 0..3 {
            let expected = sign * (0..=k).map(|j| cap[j] * dv[k - j]).sum::<f64>();
            close(rate.residual[k].get(gate).unwrap(), expected, 1e-17);
            close(rate.residual[k].get(bulk).unwrap(), -expected, 1e-17);
            close(rate.state_jacobian[k].get(gate, gate), -c * dv[k], 1e-17);
            close(rate.state_jacobian[k].get(gate, bulk), 0., 1e-20);
            close(rate.velocity_jacobian[k].get(gate, gate), cap[k], 1e-20);
            close(rate.velocity_jacobian[k].get(gate, bulk), -cap[k], 1e-20);
            close(other.residual[k].get(gate).unwrap(), expected, 1e-17);
            close(other.state_jacobian[k].get(gate, gate), -c * dv[k], 1e-17);
            close(other.velocity_jacobian[k].get(gate, gate), cap[k], 1e-20);
        }
        // A memoryless charge evaluation must not reinterpret this one-form.
        assert!(dae.evaluate(&state[0], 0., Limit::Right).is_err());
    }
    Ok(())
}

fn closed_loop(level: u8, family: &str, sign: f64, step: &str, method: &str) -> SpiceResult<f64> {
    let body = format!(
        "vd d 0 {}\nvg g 0 PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nvb b 0 PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nb1 rate 0 v=1u*ddt(v(g))\nr1 rate 0 1k\n{}\n.options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-16\n.tran {step} 4u 0 {step}",
        sign * 0.1,
        sign * 0.5,
        sign * 0.6,
        sign * 0.6,
        sign * 0.5,
        sign * 0.5,
        -sign * 0.3,
        -sign * 0.3,
        -sign * 0.4,
        -sign * 0.4,
        -sign * 0.3,
        model(level, family, sign)
    );
    let netlist = deck(&body)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let plan = config.plan_for(&netlist.analyses[0])?;
    let mut circuit = config.circuit(&netlist)?;
    let plots = plan.run_plots(&mut circuit, &config.context())?;
    let plot = &plots[0];
    let mut samples = 0;
    for i in 0..plot.point_count() {
        let time = plot.value("time", i).unwrap().re;
        // Exclude exact knots, where the solver publishes one-sided rates.
        if [0., 1e-6, 2e-6, 3e-6, 4e-6]
            .iter()
            .any(|k| (time - k).abs() < 1e-12)
        {
            continue;
        }
        let vg = sign * plot.value("v(g)", i).unwrap().re;
        let cap = COX * (1. - vg) / 0.6;
        let dv = if time < 2e-6 { 1e5 } else { -1e5 };
        close(-plot.value("i(vg)", i).unwrap().re, sign * cap * dv, 2e-10);
        samples += 1;
    }
    assert!(samples > 50);
    let index = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "m1")
        .unwrap();
    let slots = circuit.state_rows(index).unwrap();
    let snapshot = circuit.final_transient_state().unwrap();
    // Initial arbitrary C-compatible charge offset, then genuine path integral.
    let initial = 0.8 * COX * 0.5 / 0.6;
    Ok(snapshot[slots.start + 8] - initial)
}

#[test]
fn closed_meyer_bias_loop_accumulates_nonzero_charge() -> SpiceResult<()> {
    let expected = -COX * 0.01 / 0.6;
    for level in [1, 2, 3, 6, 9] {
        for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
            for method in ["trap", "gear"] {
                let coarse = closed_loop(level, family, sign, "20n", method)?;
                let fine = closed_loop(level, family, sign, "5n", method)?;
                let error = (fine - expected).abs();
                assert!(
                    error <= (coarse - expected).abs() + 1e-16,
                    "level={level} {family} {method}: {coarse:e}, {fine:e}, {expected:e}"
                );
                assert!(
                    error < expected.abs() * 0.02,
                    "level={level} {family} {method}: {fine:e}, {expected:e}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn mos6_fractional_saturation_voltage_does_not_obscure_analytic_cutoff_germ() -> SpiceResult<()> {
    // The usual NV=1/2 is singular at cutoff, but the saturated NC=1
    // channel current and the floor-limited Meyer law have exact germs.
    // Exercise both physical orientations, polarities and per-unit M scaling.
    const MULTIPLIER: f64 = 3.;
    const SCALE: f64 = 1e-6;
    const GATE_SLOPE: f64 = 0.1;
    const BETA: f64 = 50e-6 * 10.;
    for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
        for mode in [1., -1.] {
            let c = Circuit::from_netlist(&deck(&format!(
                "m1 d g s b mm w=1000u l=100u m={MULTIPLIER}\n.model mm {family}(level=6 vto={polarity} gamma=0 gamma1=0 sigma=0 phi=0.6 kc=50u kv=2 nv=0.5 nc=1 tox=20n)"
            ))?)?;
            let run = c.prepare_run();
            let dae = run.prepare_physical_dae(
                &ModelContext::default(),
                TransientTiming::new(SCALE, 5e-6, SCALE)?,
            )?;
            let row = |name| c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
            let [drain, gate, source, bulk] = ["d", "g", "s", "b"].map(row);
            let (low, high) = if mode > 0. {
                (source, drain)
            } else {
                (drain, source)
            };
            let mut state = vec![Vector::zeros(c.unknown_count()); 65];
            state[0].set(high, 2. * polarity)?;
            state[0].set(bulk, -0.2 * polarity)?;
            state[0].set(gate, polarity)?;
            state[1].set(gate, GATE_SLOPE * polarity)?;
            for limit in [Limit::Left, Limit::Right] {
                let point = dae.evaluate_taylor(&state, 0., SCALE, limit)?;
                let rates = point.rate.as_ref().unwrap();
                let enabled = limit == Limit::Right;
                let current_slope = if enabled {
                    polarity * MULTIPLIER * BETA * GATE_SLOPE
                } else {
                    0.
                };
                close(point.residual[1].get(high).unwrap(), current_slope, 1e-17);
                close(point.residual[1].get(low).unwrap(), -current_slope, 1e-17);
                let gm = if enabled { MULTIPLIER * BETA } else { 0. };
                close(point.conductance[0].get(high, gate), gm, 1e-17);
                let gate_current = polarity * MULTIPLIER * (2. * COX / 3.) * GATE_SLOPE / SCALE;
                close(rates.residual[0].get(gate).unwrap(), gate_current, 1e-16);
                close(rates.residual[0].get(low).unwrap(), -gate_current, 1e-16);
                close(rates.residual[0].get(high).unwrap(), 0., 1e-18);
                let cap_slope = if enabled {
                    0.
                } else {
                    MULTIPLIER * COX * 4. / (3. * 0.6) * GATE_SLOPE
                };
                close(rates.velocity_jacobian[1].get(gate, low), -cap_slope, 1e-20);
                let bulk_slope = if enabled {
                    0.
                } else {
                    -MULTIPLIER * COX / 0.6 * GATE_SLOPE
                };
                close(
                    rates.velocity_jacobian[1].get(gate, bulk),
                    -bulk_slope,
                    1e-20,
                );
                for (degree, residual) in rates.residual[..64].iter().enumerate() {
                    let sum: f64 = residual.as_slice().iter().sum();
                    close(sum, 0., 1e-16);
                    if degree > 1 {
                        close(residual.get(gate).unwrap(), 0., 1e-16);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
#[expect(
    clippy::too_many_lines,
    reason = "the scalar DC and AC reference, physical rates and terminal incidence are checked on the same device bias"
)]
fn classic_mos_full_physical_rates_match_unintegrated_scalar_values() -> SpiceResult<()> {
    // These are independent evaluations of scalar DC residual and AC
    // capacitance, not finite differences of integrated companion stamps.
    // The historical C load Jacobian is not used as the derivative oracle.
    const SCALE: f64 = 1e-6;
    // Reconstructing DC residuals from a*x-rhs cancels the series
    // conductance terms. Use a larger centered step to resolve the
    // sub-nanoampere weak-inversion partials without relaxing the bound.
    const H: f64 = 2e-5;
    let context = ModelContext::default();
    let mos3_effects = [
        "gamma=0.4 theta=0.12",
        "nsub=1e16 xj=0.25u nfs=2e11 delta=0.5 eta=0.3 theta=0.12 kappa=0.45",
        "nsub=1e16 xj=0.25u nfs=2e11 delta=0.5 eta=0.3 theta=0.12 kappa=0.45 vmax=1.5e5",
        "nsub=1e16 xj=0.25u nfs=2e11 delta=0.5 eta=0.3 theta=0.12 kappa=0 vmax=1.5e5",
    ];
    for (level, effects) in [
        (
            2,
            &[
                "gamma=0.4 lambda=0.04",
                "nsub=1e16 gamma=0.6 xj=0.25u nfs=2e11 delta=0.5 ucrit=2e4 uexp=0.15",
                "nsub=1e16 gamma=0.6 xj=0.25u nfs=2e11 delta=0.5 ucrit=2e4 uexp=0.15 vmax=5e4 neff=2",
                "gamma=0 lambda=0.04 vmax=5e4 nfs=2e11",
                "nsub=2e16 xj=0.25u lambda=0.1 delta=0.3 ucrit=1e4 uexp=0.2 vmax=5e4",
            ][..],
        ),
        (3, &mos3_effects[..]),
        (9, &mos3_effects[..]),
    ] {
        for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
            for effects in effects {
                let device_circuit = Circuit::from_netlist(&deck(&format!(
                    "m1 d g s b mm w=10u l=2u m=2.3\n.model mm {family}(level={level} vto={} phi=0.6 kp=50u tox=20n rd=7 rs=3 cbd=12p cbs=8p cgso=0.4n cgdo=0.3n cgbo=0.2n {effects})",
                    polarity * 0.8
                ))?)?;
                let run = device_circuit.prepare_run();
                let dae =
                    run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6, SCALE)?)?;
                let row = |name| {
                    device_circuit
                        .unknowns()
                        .node_row(device_circuit.nodes().get(name).unwrap())
                        .unwrap()
                };
                let [reference_drain, reference_gate, source, bulk, dp, sp] = [
                    "d",
                    "g",
                    "s",
                    "b",
                    "m1#internal#drain",
                    "m1#internal#source",
                ]
                .map(row);
                let unknown_count = device_circuit.unknown_count();
                let history = device_circuit.state_history()?;
                let static_residual = |x: &Vector| {
                    physical_rate::static_residual(&device_circuit, &context, &history, x)
                };
                // Weak/strong inversion, normal/inverse, forward and reverse
                // body bias, linear and saturated velocity-limited regions.
                for (gate, drain, body) in [
                    (0.15, 0.2_f64, -0.5),
                    (0.5, 2., -0.8),
                    (1.6, 0.15, -0.4),
                    (2.2, 3., -0.5),
                    (1.5, -0.25, 0.08),
                    (2.1, -2., -0.2),
                ] {
                    let (low, high) = if drain > 0. { (sp, dp) } else { (dp, sp) };
                    let mut state = vec![Vector::zeros(unknown_count); 4];
                    for (index, value, slope) in [
                        (low, 0., 0.015),
                        (high, drain.abs(), -0.022),
                        (reference_gate, gate, 0.031),
                        (bulk, body, -0.018),
                        (
                            reference_drain,
                            if drain > 0. { drain + 0.03 } else { -0.03 },
                            0.01,
                        ),
                        (
                            source,
                            if drain > 0. { -0.02 } else { -drain + 0.02 },
                            -0.04,
                        ),
                    ] {
                        state[0].set(index, polarity * value)?;
                        state[1].set(index, polarity * slope)?;
                    }
                    let point = dae
                        .evaluate_taylor(&state, 0., SCALE, Limit::Right)
                        .unwrap_or_else(|err| {
                            panic!("{level} {family} {effects} {gate} {drain} {body}: {err:?}")
                        });
                    let rates = point.rate.as_ref().unwrap();
                    let scalar = static_residual(&state[0])?;
                    let ss = device_circuit.small_signal_system(&context, &state[0])?;
                    let scalar_rate = ss.e.mul_vector(&state[1])?;
                    for r in 0..unknown_count {
                        close(
                            point.residual[0].get(r).unwrap(),
                            scalar.get(r).unwrap(),
                            2e-13,
                        );
                        close(
                            rates.residual[0].get(r).unwrap()
                                + point.charge[1].get(r).unwrap() / SCALE,
                            scalar_rate.get(r).unwrap() / SCALE,
                            2e-13,
                        );
                        for col in 0..unknown_count {
                            close(
                                rates.velocity_jacobian[0].get(r, col)
                                    + point.capacitance[0].get(r, col),
                                ss.e.get(r, col),
                                2e-20,
                            );
                        }
                    }
                    for col in 0..unknown_count {
                        let (mut lo, mut hi) = (state[0].clone(), state[0].clone());
                        lo.as_mut_slice()[col] -= H;
                        hi.as_mut_slice()[col] += H;
                        let (fl, fh) = (static_residual(&lo)?, static_residual(&hi)?);
                        let cl = device_circuit
                            .small_signal_system(&context, &lo)?
                            .e
                            .mul_vector(&state[1])?;
                        let ch = device_circuit
                            .small_signal_system(&context, &hi)?
                            .e
                            .mul_vector(&state[1])?;
                        for r in 0..unknown_count {
                            let expected = (fh.get(r).unwrap() - fl.get(r).unwrap()) / (2. * H);
                            let actual = point.conductance[0].get(r, col);
                            assert!(
                                (actual - expected).abs()
                                    <= oracle_math::product_add(2e-6, expected.abs(), 2e-11),
                                "level={level} {family} {effects} gate={gate} drain={drain} row={r} col={col}: G {actual:e} != {expected:e}"
                            );
                            let expected =
                                (ch.get(r).unwrap() - cl.get(r).unwrap()) / (2. * H * SCALE);
                            let actual = rates.state_jacobian[0].get(r, col)
                                + point.capacitance[1].get(r, col) / SCALE;
                            assert!(
                                (actual - expected).abs()
                                    <= oracle_math::product_add(1e-5, expected.abs(), 1e-12),
                                "level={level} {family} {effects} gate={gate} drain={drain} row={r} col={col}: dI/dx {actual:e} != {expected:e}"
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn overlap_only_mos_storage_is_integrable() -> SpiceResult<()> {
    for (level, gain) in [(1, "kp=50u"), (6, "kc=50u")] {
        for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
            for overlaps in ["", "cgso=1n cgdo=2n cgbo=3n"] {
                let c = Circuit::from_netlist(&deck(&format!(
                    "m1 d g s b mm w=10u l=2u m=2\n.model mm {family}(level={level} vto={polarity} {gain} phi=0.6 cbd=12p cbs=8p {overlaps})"
                ))?)?;
                let run = c.prepare_run();
                let mut dae = run.prepare_physical_dae(
                    &ModelContext::default(),
                    TransientTiming::new(1e-6, 5e-6, 1e-6)?,
                )?;
                let n = c.unknown_count();
                let mut state = vec![Vector::zeros(n); 3];
                for (name, value, slope) in [
                    ("d", 1.5, 0.03),
                    ("g", 2., 0.05),
                    ("s", 0.1, 0.01),
                    ("b", -0.3, -0.02),
                ] {
                    let row = c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
                    state[0].set(row, polarity * value)?;
                    state[1].set(row, polarity * slope)?;
                }
                let taylor = dae.evaluate_taylor(&state, 0., 1e-6, Limit::Right)?;
                assert!(taylor.rate.is_none());
                let scalar = dae.evaluate(&state[0], 0., Limit::Right)?;
                let cq = scalar.capacitance.mul_vector(&state[1])?;
                for r in 0..n {
                    close(
                        taylor.charge[0].get(r).unwrap(),
                        scalar.charge.get(r).unwrap(),
                        1e-23,
                    );
                    close(taylor.charge[1].get(r).unwrap(), cq.get(r).unwrap(), 1e-23);
                    close(
                        taylor.residual[0].get(r).unwrap(),
                        scalar.residual.get(r).unwrap(),
                        2e-15,
                    );
                    for col in 0..n {
                        close(
                            taylor.capacitance[0].get(r, col),
                            scalar.capacitance.get(r, col),
                            1e-23,
                        );
                        close(
                            taylor.conductance[0].get(r, col),
                            scalar.conductance.get(r, col),
                            2e-15,
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn meyer_capable_state_layout_does_not_depend_on_oxide_selection() -> SpiceResult<()> {
    for (level, gain) in [(1, "kp=50u"), (6, "kc=50u")] {
        let mut layout = None;
        for (oxide, expected_rates) in [("", 0), ("tox=20n", 3)] {
            let n = deck(&format!(
                "vd d 0 1\nvg g 0 PWL(0 1 1u 2)\nm1 d g 0 0 mm w=10u l=2u\n.model mm nmos(level={level} vto=1 phi=0.6 {gain} {oxide})\n.tran 10n 1u 0 10n"
            ))?;
            let config = RunConfig::from_netlist(&n)?;
            let mut c = config.circuit(&n)?;
            let index = c.devices().iter().position(|d| d.name() == "m1").unwrap();
            let slots = c.state_rows(index).unwrap();
            let first = *layout.get_or_insert_with(|| slots.len());
            assert_eq!(slots.len(), first, "level {level}, {oxide}");
            let mut rates = 0;
            c.devices()[index].physical_rate_histories(&mut |_| {
                rates += 1;
                Ok(())
            })?;
            assert_eq!(rates, expected_rates);
            let plan = config.plan_for(&n.analyses[0])?;
            plan.run(&mut c, &config.context())?;
            let accepted = c.final_transient_state().unwrap();
            assert!(accepted[slots].iter().all(|v| v.is_finite()));
        }
    }
    Ok(())
}
