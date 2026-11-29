//! Physical Meyer storage: path integrals and independent state/rate partials.
use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use std::path::Path;

const COX: f64 = 3.9 * 8.854214871e-12 / 20e-9 * 100e-6 * 1000e-6;

fn deck(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("meyer-path.cir"),
        &format!("Meyer history\n{body}\n.end\n"),
    ))
}

fn model(family: &str, sign: f64) -> String {
    format!(
        "m1 d g 0 b mm w=1000u l=100u\n.model mm {family}(level=1 vto={sign} gamma=0 phi=0.6 kp=50u tox=20n)"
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
        let c = Circuit::from_netlist(&deck(&model(family, sign))?)?;
        let run = c.prepare_run();
        let mut dae =
            run.prepare_physical_dae(&ModelContext::default(), TransientTiming::new(1e-6, 5e-6)?)?;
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

fn closed_loop(family: &str, sign: f64, step: &str, method: &str) -> SpiceResult<f64> {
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
        model(family, sign)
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
    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for method in ["trap", "gear"] {
            let coarse = closed_loop(family, sign, "20n", method)?;
            let fine = closed_loop(family, sign, "5n", method)?;
            let error = (fine - expected).abs();
            assert!(
                error <= (coarse - expected).abs() + 1e-16,
                "{family} {method}: {coarse:e}, {fine:e}, {expected:e}"
            );
            assert!(
                error < expected.abs() * 0.02,
                "{family} {method}: {fine:e}, {expected:e}"
            );
        }
    }
    Ok(())
}
