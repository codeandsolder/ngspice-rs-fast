//! MESA coefficients depend on prime-node biases, but their independent
//! rate drives are the prime-prime voltages. KS adds a third control.
#[path = "support/physical_rate_checks.rs"]
mod physical_rate;
use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use physical_rate::close;
use std::path::Path;

const SCALE: f64 = 1e-6;
fn deck(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("mesa-rates.cir"),
        &format!("MESA physical storage\n{body}\n.end\n"),
    ))
}

#[test]
fn mesa_all_levels_and_prime_topologies_match_scalar_partials() -> SpiceResult<()> {
    for (level, extra) in [
        (2, "alpha=0.2 theta=0.03"),
        (3, "beta=0.0085 ndu=1e22 ndelta=6e24"),
        (4, "gamma=2.5 nmax=4e16 cas=0.9 cbs=1.1"),
    ] {
        for topology in ["", "rd=7 rs=3 rg=5 ri=13 rf=17"] {
            for family in ["nmf", "pmf"] {
                let c = Circuit::from_netlist(&deck(&format!(
                    "z1 d g s mm l=1.2u w=14u m=2.3 td=55 ts=25\n.model mm {family}(level={level} m=2.7 mc=2.4 ks=0.12 vsg=0.2 ag=0.11 rdi=40 rsi=20 rtc1=0.002 {extra} {topology})"
                ))?)?;
                let row = |name| {
                    c.nodes()
                        .get(name)
                        .and_then(|node| c.unknowns().node_row(node))
                };
                let d = row("d").unwrap();
                let g = row("g").unwrap();
                let s = row("s").unwrap();
                let dp = row("z1#drain").unwrap_or(d);
                let gp = row("z1#gate").unwrap_or(g);
                let sp = row("z1#source").unwrap_or(s);
                let spp = row("z1#gs").unwrap_or(sp);
                let dpp = row("z1#gd").unwrap_or(dp);
                let distinct = !topology.is_empty();
                for [gs, gd, source] in [
                    [-3.1, -3.9, 0.2],
                    [-1.3, -1.7, -0.1],
                    [-0.4, -1.3, 0.2],
                    [-0.7, 0.1, -0.25],
                    [0.2, -0.6, 0.3],
                    [-20., -21., 0.4],
                ] {
                    let mut state = vec![Vector::zeros(c.unknown_count()); 4];
                    for (i, v, slope) in [
                        (gp, source + gs, 0.017),
                        (sp, source, -0.035),
                        (dp, source + gs - gd, 0.041),
                    ] {
                        state[0].set(i, v)?;
                        state[1].set(i, slope)?;
                    }
                    if distinct {
                        for (i, v, slope) in [
                            (g, source + gs + 0.02, 0.032),
                            (s, source - 0.02, -0.015),
                            (d, source + gs - gd + 0.03, 0.021),
                            (spp, source - 0.04, 0.055),
                            (dpp, source + gs - gd + 0.05, -0.025),
                        ] {
                            state[0].set(i, v)?;
                            state[1].set(i, slope)?;
                        }
                    }
                    physical_rate::assert_partials(
                        &c,
                        &ModelContext::default(),
                        &state,
                        SCALE,
                        &[gp, dp, sp],
                        &[],
                    )
                    .unwrap_or_else(|e| {
                        panic!("level {level}, {family}, {topology}, {gs}, {gd}: {e}")
                    });
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mesa_regular_zero_drain_germs_and_nonanalytic_exponents() -> SpiceResult<()> {
    for level in [2, 3, 4] {
        for (exponent, regular) in [(3., true), (2.5, false)] {
            let c = Circuit::from_netlist(&deck(&format!(
                "z1 d g 0 mm l=1u w=10u ts=30 td=40\n.model mm nmf(level={level} m={exponent} mc=3)"
            ))?)?;
            let row = |name| c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
            let run = c.prepare_run();
            let dae = run.prepare_physical_dae(
                &ModelContext::default(),
                TransientTiming::new(SCALE, 5e-6, SCALE)?,
            )?;
            let mut state = vec![Vector::zeros(c.unknown_count()); 65];
            state[0].set(row("g"), -0.6)?;
            state[1].set(row("d"), 0.07)?;
            let left = dae.evaluate_taylor(&state, 0., SCALE, Limit::Left);
            let right = dae.evaluate_taylor(&state, 0., SCALE, Limit::Right);
            if regular {
                let left = left?;
                let right = right?;
                for r in 0..c.unknown_count() {
                    close(
                        left.residual[0].get(r).unwrap(),
                        right.residual[0].get(r).unwrap(),
                        1e-12,
                        1e-20,
                    );
                    for col in 0..c.unknown_count() {
                        close(
                            left.rate.as_ref().unwrap().velocity_jacobian[0].get(r, col),
                            right.rate.as_ref().unwrap().velocity_jacobian[0].get(r, col),
                            1e-12,
                            1e-24,
                        );
                    }
                }
            } else {
                assert!(
                    left.is_err() && right.is_err(),
                    "nonanalytic level {level} crossing"
                );
            }
        }
    }
    Ok(())
}

/// The physical trajectory is driven around a closed rectangle. The
/// independent scalar oracle integrates the AC coefficients with Simpson's
/// rule, not the physical solver's charge-history or integration code.
#[test]
fn mesa_closed_bias_loop_retains_accumulated_charges() -> SpiceResult<()> {
    for level in [2, 3, 4] {
        let model = format!(".model mm nmf(level={level} m=3 mc=3)");
        let device_circuit = Circuit::from_netlist(&deck(&format!(
            "z1 d g 0 mm l=1u w=10u ts=30 td=40\n{model}"
        ))?)?;
        let row = |name| {
            device_circuit
                .unknowns()
                .node_row(device_circuit.nodes().get(name).unwrap())
                .unwrap()
        };
        let [g, d] = ["g", "d"].map(row);
        let context = ModelContext::default();
        let caps = |gs: f64, gd: f64| -> SpiceResult<[f64; 2]> {
            let mut state_vector = Vector::zeros(device_circuit.unknown_count());
            state_vector.set(g, gs)?;
            state_vector.set(d, gs - gd)?;
            let capacitance = device_circuit
                .small_signal_system(&context, &state_vector)?
                .e;
            let drain = -capacitance.get(g, d);
            Ok([capacitance.get(g, g) - drain, drain])
        };
        let [first_bias, second_bias, c0, d0] = [-0.8, -0.4, -1.6, -1.2];
        let (offset, increments) =
            physical_rate::rectangle(caps, [first_bias, second_bias, c0, d0])?;
        assert!(increments.iter().any(|q| q.abs() > 1e-17));
        for method in ["trap", "gear"] {
            let body = format!(
                "vgs g 0 PWL(0 {first_bias} 1u {second_bias} 2u {second_bias} 3u {first_bias} 4u {first_bias})\nvgd g d PWL(0 {c0} 1u {c0} 2u {d0} 3u {d0} 4u {c0})\nb1 rate 0 v=1u*ddt(v(g))\nr1 rate 0 1k\nz1 d g 0 mm l=1u w=10u ts=30 td=40\n{model}\n.options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-18\n.tran 5n 4u 0 5n"
            );
            let netlist = deck(&body)?;
            let config = RunConfig::from_netlist(&netlist)?;
            let plan = config.plan_for(&netlist.analyses[0])?;
            let mut circuit = config.circuit(&netlist)?;
            plan.run_plots(&mut circuit, &config.context())?;
            let index = circuit
                .devices()
                .iter()
                .position(|dev| dev.name() == "z1")
                .unwrap();
            let range = circuit.state_rows(index).unwrap();
            let state = circuit.final_transient_state().unwrap();
            for (i, slot) in [14, 16].into_iter().enumerate() {
                close(
                    state[range.start + slot] - offset[i],
                    increments[i],
                    0.01,
                    1e-17,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn mesa_deep_cutoff_avoids_exponential_overflow_in_physical_germs() -> SpiceResult<()> {
    for level in [2, 3, 4] {
        let circuit = Circuit::from_netlist(&deck(&format!(
            "z1 d g 0 zz l=1u w=10u\n.model zz nmf(level={level} m=3 mc=3 ggr=0)"
        ))?)?;
        let context = ModelContext::default();
        let run = circuit.prepare_run();
        let dae = run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6, SCALE)?)?;
        let row = |name| {
            circuit
                .unknowns()
                .node_row(circuit.nodes().get(name).unwrap())
                .unwrap()
        };
        let [g, d] = ["g", "d"].map(row);
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 4];
        state[0].set(g, -1000.)?;
        state[0].set(d, 0.3)?;
        state[1].set(g, 0.01)?;
        let point = dae.evaluate_taylor(&state, 0., SCALE, Limit::Right)?;
        let cap = circuit.small_signal_system(&context, &state[0])?.e;
        let rate = point.rate.as_ref().unwrap();
        for r in 0..circuit.unknown_count() {
            for c in 0..circuit.unknown_count() {
                close(
                    rate.velocity_jacobian[0].get(r, c),
                    cap.get(r, c),
                    1e-12,
                    1e-24,
                );
                close(rate.state_jacobian[0].get(r, c), 0., 0., 1e-24);
            }
        }
    }
    Ok(())
}
