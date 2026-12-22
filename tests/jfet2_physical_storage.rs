//! Continuous gate and power histories in the physical-only state arena.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use std::path::Path;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= oracle_math::product_add(2e-12, expected.abs(), 1e-17),
        "{actual:e} != {expected:e}"
    );
}

#[test]
fn filter_rows_are_independent_and_preserve_electrical_kcl() -> SpiceResult<()> {
    for (family, polarity) in [("njf", 1.), ("pjf", -1.)] {
        for (gate_tau, power_tau) in [(0., 0.), (2e-7, 0.), (0., 3e-7), (2e-7, 3e-7)] {
            let text = format!(
                "Parker physical equations\nj1 d g s jm m=2 area=3\n.model jm {family}(level=2 vto=-2 beta=1m lambda=0 cgs=3p cgd=1p cds=2p taug={gate_tau} taud={power_tau} delta=0.1)\n.end\n"
            );
            let deck = Parser::new()
                .parse_deck(&parse_deck_text(Path::new("jfet2-physical.cir"), &text))?;
            let circuit = Circuit::from_netlist(&deck)?;
            let prepared = circuit.prepare_run();
            let model = ModelContext::default();
            let mut dae =
                prepared.prepare_physical_dae(&model, TransientTiming::new(1e-7, 1e-5, 1e-7)?)?;
            let n = circuit.unknown_count();
            let width = n + if gate_tau > 0. { 2 } else { 0 } + usize::from(power_tau > 0.);
            assert_eq!(dae.unknown_count(), width);
            let row = |name| {
                circuit
                    .unknowns()
                    .node_row(circuit.nodes().get(name).unwrap())
                    .unwrap()
            };
            let [drain, gate, source] = ["d", "g", "s"].map(row);
            for orientation in [1., -1.] {
                let mut state = vec![Vector::zeros(width); 3];
                state[0].set(gate, -polarity)?;
                state[0].set(drain, polarity * orientation * 0.3)?;
                state[1].set(gate, 0.02 * polarity)?;
                state[1].set(drain, -0.01 * polarity)?;
                if gate_tau > 0. {
                    state[0].set(n, -0.7)?;
                    state[0].set(n + 1, -1.6)?;
                    state[1].set(n, 0.04)?;
                    state[1].set(n + 1, -0.05)?;
                }
                if power_tau > 0. {
                    state[0].set(width - 1, 0.002)?;
                    state[1].set(width - 1, 0.0001)?;
                }
                for limit in [Limit::Right, Limit::Left] {
                    let result = dae.evaluate_taylor(&state, 0., 1e-7, limit)?;
                    for v in [
                        &result.residual[0],
                        &result.charge[0],
                        &result.rate.as_ref().unwrap().residual[0],
                    ] {
                        close(
                            v.get(drain).unwrap() + v.get(gate).unwrap() + v.get(source).unwrap(),
                            0.,
                        );
                    }
                    close(
                        result.charge[0].get(drain).unwrap(),
                        polarity * orientation * 0.3 * 12e-12,
                    );
                    close(result.capacitance[0].get(drain, drain), 12e-12);
                    if gate_tau > 0. {
                        let high = if orientation > 0. { -1. } else { -0.7 };
                        let low = if orientation > 0. { -1.3 } else { -1. };
                        close(result.residual[0].get(n).unwrap(), -0.7 - high);
                        close(result.residual[0].get(n + 1).unwrap(), -1.6 - low);
                        for (row, value) in [(n, -0.7), (n + 1, -1.6)] {
                            close(result.charge[0].get(row).unwrap(), gate_tau * value);
                            close(result.capacitance[0].get(row, row), gate_tau);
                            close(result.conductance[0].get(row, row), 1.);
                        }
                    }
                    if power_tau > 0. {
                        close(result.charge[0].get(width - 1).unwrap(), power_tau * 0.002);
                        close(result.capacitance[0].get(width - 1, width - 1), power_tau);
                        close(result.conductance[0].get(width - 1, width - 1), 1.);
                    }
                }
                assert!(dae.evaluate(&state[0], 0., Limit::Right).is_err());
            }
        }
    }
    Ok(())
}

/// Exact response of a first-order filter initially in equilibrium to a
/// linear ramp of duration t followed by a constant input for hold seconds.
fn ramp_filter(initial: f64, final_value: f64, ramp: f64, hold: f64, tau: f64) -> f64 {
    let slope = (final_value - initial) / ramp;
    oracle_math::sub_product(
        final_value,
        slope * tau * (-(-ramp / tau).exp_m1()),
        (-hold / tau).exp(),
    )
}

#[test]
fn derivative_array_retains_filter_history_across_forcing_corners() -> SpiceResult<()> {
    use ngspice_rs::analysis::RunConfig;
    let (ramp, hold) = (1e-6, 1e-6);
    let (gate_tau, power_tau) = (5e-7, 4e-7);
    let drain = 0.2;
    let power = |gate: f64| {
        1e-3 * drain * (oracle_math::product_sub(2. * (gate + 2.), drain, drain * drain))
    };
    for method in ["trap", "gear"] {
        let text = format!(
            "Parker independent histories\nvd d 0 0.2\nvg g 0 PWL(0 -1 1u -0.5 2u -0.5)\n\
             b1 rate 0 v=1u*ddt(v(g))\nr1 rate 0 1k\n\
             j1 d g 0 jm\n.model jm njf(level=2 vto=-2 beta=1m lambda=0 p=2 q=2 z=0 vst=0 xi=1000 \
             taug={gate_tau} taud={power_tau} delta=0.1 cgs=3p cgd=1p cds=2p)\n\
             .options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-18\n\
             .tran 5n 2u 0 5n\n.end\n"
        );
        let netlist =
            Parser::new().parse_deck(&parse_deck_text(Path::new("jfet2-filter.cir"), &text))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let plan = config.plan_for(&netlist.analyses[0])?;
        let mut circuit = config.circuit(&netlist)?;
        plan.run_plots(&mut circuit, &config.context())?;
        let index = circuit
            .devices()
            .iter()
            .position(|dev| dev.name() == "j1")
            .unwrap();
        let slots = circuit.state_rows(index).unwrap();
        let values = circuit.final_transient_state().unwrap();
        let state = |slot| values[slots.start + slot];
        let gs = ramp_filter(-1., -0.5, ramp, hold, gate_tau);
        let gd = ramp_filter(-1.2, -0.7, ramp, hold, gate_tau);
        let expected_power = ramp_filter(power(-1.), power(-0.5), ramp, hold, power_tau);
        for (slot, expected, tolerance) in
            [(17, gs, 1e-4), (16, gd, 1e-4), (15, expected_power, 1e-8)]
        {
            assert!(
                (state(slot) - expected).abs() <= tolerance,
                "{method}: slot {slot}: {} != {expected}",
                state(slot)
            );
        }
        // The extra state pairs retain the independent physical rate,
        // not an approximation obtained by integrating the legacy load.
        for (slot, input, tau) in [
            (23, -0.5, gate_tau),
            (25, -0.7, gate_tau),
            (27, power(-0.5), power_tau),
        ] {
            let actual = oracle_math::product_add(tau, state(slot + 1), state(slot));
            assert!(
                (actual - input).abs() <= oracle_math::product_add(2e-8, input.abs(), 1e-12),
                "{method}: physical relaxation residual {actual:e} != {input:e}"
            );
        }
        close(state(29), 2e-12 * drain);
        close(state(13), 2e-12 * drain);
    }
    Ok(())
}

#[test]
fn gate_history_remains_sorted_and_continuous_when_drain_reverses() -> SpiceResult<()> {
    use ngspice_rs::analysis::RunConfig;
    let tau = 5e-7;
    // The high drive starts constant, then ramps upwards. The low drive
    // ramps first, then holds. Neither stored filter is swapped at VDS=0.
    let expected_high = ramp_filter(-1., -0.8, 0.5e-6, 1e-6, tau);
    let expected_low = ramp_filter(-1.2, -1., 0.5e-6, 1.5e-6, tau);
    for method in ["trap", "gear"] {
        let text = format!(
            "Parker inverse crossing\nvd d 0 PWL(0 0.2 1u -0.2 2u -0.2)\nvg g 0 -1\n\
             b1 rate 0 v=1u*ddt(v(d))\nr1 rate 0 1k\n\
             j1 d g 0 jm\n.model jm njf(level=2 vto=-2 beta=1m lambda=0 p=2 q=2 z=0 vst=0 xi=1000 \
             taug={tau} taud=4e-7 delta=0.1 cgs=3p cgd=1p cds=2p)\n\
             .options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-18\n\
             .tran 5n 2u 0 5n\n.end\n"
        );
        let netlist =
            Parser::new().parse_deck(&parse_deck_text(Path::new("jfet2-crossing.cir"), &text))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let plan = config.plan_for(&netlist.analyses[0])?;
        let mut circuit = config.circuit(&netlist)?;
        plan.run_plots(&mut circuit, &config.context())?;
        let index = circuit
            .devices()
            .iter()
            .position(|dev| dev.name() == "j1")
            .unwrap();
        let slots = circuit.state_rows(index).unwrap();
        let values = circuit.final_transient_state().unwrap();
        let state = |slot| values[slots.start + slot];
        for (slot, expected, input) in [(23, expected_high, -0.8), (25, expected_low, -1.)] {
            assert!(
                (state(slot) - expected).abs() <= 1e-4,
                "{method}: filter {slot}: {} != {expected}",
                state(slot)
            );
            assert!(
                (oracle_math::product_add(tau, state(slot + 1), state(slot)) - input).abs() <= 2e-8
            );
        }
        close(state(17), state(23));
        close(state(16), state(25));
        close(state(29), -2e-12 * 0.2);
    }
    Ok(())
}

#[test]
fn memoryless_parameterization_retains_only_exact_drain_charge() -> SpiceResult<()> {
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("jfet2-memoryless.cir"),
        "Parker memoryless limit\nj1 d g 0 jm m=2 area=3\n.model jm njf(level=2 vto=-2 cgs=0 cgd=0 cds=2p taug=0 taud=0)\n.end\n",
    ))?;
    let circuit = Circuit::from_netlist(&deck)?;
    let run = circuit.prepare_run();
    let mut dae = run.prepare_physical_dae(
        &ModelContext::default(),
        TransientTiming::new(1e-7, 1e-5, 1e-7)?,
    )?;
    assert_eq!(dae.unknown_count(), circuit.unknown_count());
    let row = |name| {
        circuit
            .unknowns()
            .node_row(circuit.nodes().get(name).unwrap())
            .unwrap()
    };
    let [g, d] = ["g", "d"].map(row);
    let mut state = vec![Vector::zeros(dae.unknown_count()); 3];
    state[0].set(g, -1.)?;
    state[0].set(d, 0.3)?;
    state[1].set(d, 0.01)?;
    let taylor = dae.evaluate_taylor(&state, 0., 1e-7, Limit::Right)?;
    assert!(taylor.rate.is_none());
    let point = dae.evaluate(&state[0], 0., Limit::Right)?;
    close(point.charge.get(d).unwrap(), 0.3 * 12e-12);
    close(point.capacitance.get(d, d), 12e-12);
    close(point.charge.get(g).unwrap(), 0.);
    Ok(())
}
