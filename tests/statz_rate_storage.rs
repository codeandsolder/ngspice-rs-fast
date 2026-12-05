//! Independent Statz charge, Hessian, and closed-bias-loop witnesses.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use std::path::Path;

const AREA: f64 = 2.;
const M: f64 = 2.3;
const SCALE: f64 = 1e-6;
const VTO: f64 = -1.5;
const ALPHA: f64 = 2.;

fn deck(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("statz-path.cir"),
        &format!("Statz physical rates\n{body}\n.end\n"),
    ))
}

/// The ordinary radical expression and its independently differentiated
/// first and second partials, with no Taylor or reference-load operations.
struct Charge {
    total: f64,
    partials: [f64; 2],
    hessian: [[f64; 2]; 2],
}
fn oracle(bias: [f64; 2], caps: [f64; 2], pb: f64) -> Charge {
    oracle_on_side(bias, caps, pb, None)
}

fn oracle_on_side(
    [gs, gd]: [f64; 2],
    [cgs, cgd]: [f64; 2],
    pb: f64,
    below_clamp: Option<bool>,
) -> Charge {
    let (cgs, cgd) = (AREA * cgs, AREA * cgd);
    let width = ALPHA.recip();
    let difference = gs - gd;
    let span = difference.hypot(width);
    let high = 0.5 * (gs + gd + span);
    let low = 0.5 * (gs + gd - span);
    let weights = [
        oracle_math::product(0.5, 1. + difference / span),
        0.5 * (1. - difference / span),
    ];
    let high_curvature = 0.5 * width * width / span.powi(3);
    let threshold_difference = high - VTO;
    let threshold_span = threshold_difference.hypot(0.2);
    let bounded = 0.5 * (high + VTO + threshold_span);
    let slope = oracle_math::product(0.5, 1. + threshold_difference / threshold_span);
    let curvature = 0.02 / threshold_span.powi(3);
    let (depletion, slope_q, curvature_q) = if cgs == 0. {
        (0., 0., 0.)
    } else {
        let voltage = bounded.min(0.5);
        let root = (1. - voltage / pb).sqrt();
        (
            cgs * (oracle_math::product_add(2. * pb, 1. - root, (bounded - voltage) / root)),
            cgs / root,
            if below_clamp.unwrap_or(bounded < 0.5) {
                cgs / (2. * pb * root.powi(3))
            } else {
                0.
            },
        )
    };
    let first = oracle_math::product_sub(slope_q, slope, cgd);
    let second = oracle_math::product_add(curvature_q * slope, slope, slope_q * curvature);
    Charge {
        total: cgd.mul_add(low, depletion),
        partials: weights.map(|w| first.mul_add(w, cgd)),
        hessian: std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                second.mul_add(
                    weights[i] * weights[j],
                    first * high_curvature * if i == j { 1. } else { -1. },
                )
            })
        }),
    }
}

fn close(actual: f64, expected: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= oracle_math::add_product(absolute, 2e-12, expected.abs()),
        "{actual:e} != {expected:e}"
    );
}

fn model(family: &str, [cgs, cgd]: [f64; 2], pb: f64, series: &str) -> String {
    format!(
        ".model zz {family}(level=1 vto={VTO} alpha={ALPHA} beta=2m lambda=0.03 b=0.3 cgs={cgs} cgd={cgd} pb={pb} {series})"
    )
}

#[test]
fn statz_state_and_velocity_partials_match_independent_charge_hessian() -> SpiceResult<()> {
    let context = ModelContext::default();
    for (family, pol) in [("nmf", 1.), ("pmf", -1.)] {
        for (caps, pb) in [
            ([5e-12, 1e-12], 1.2),
            ([5e-12, 0.], 1.2),
            ([0., 1e-12], 0.4),
        ] {
            let circuit = Circuit::from_netlist(&deck(&format!(
                "z1 d g s zz area={AREA} m={M}\n{}",
                model(family, caps, pb, "rd=7 rs=3")
            ))?)?;
            let run = circuit.prepare_run();
            let mut dae =
                run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6, SCALE)?)?;
            let row = |name| {
                circuit
                    .unknowns()
                    .node_row(circuit.nodes().get(name).unwrap())
                    .unwrap()
            };
            let [d, g, s, dp, sp] = ["d", "g", "s", "z1#drain", "z1#source"].map(row);
            let controls = [[g, sp], [g, dp]];
            let incidence = |branch: usize, index: usize| {
                if index == controls[branch][0] {
                    1.
                } else if index == controls[branch][1] {
                    -1.
                } else {
                    0.
                }
            };
            let n = circuit.unknown_count();
            for bias in [
                [-2.1, -3.2],
                [-0.8, -1.7],
                [-2.2, -0.7],
                [-0.9, -0.9],
                [0.65, -0.2],
            ] {
                let mut state = vec![Vector::zeros(n); 4];
                for (index, value, slope) in [
                    (g, 0., 0.017),
                    (sp, -bias[0], -0.035),
                    (dp, -bias[1], 0.041),
                    (d, -bias[1] + 0.03, 0.021),
                    (s, -bias[0] - 0.02, -0.015),
                ] {
                    state[0].set(index, pol * value)?;
                    state[1].set(index, pol * slope)?;
                }
                let witness = oracle(bias, caps, pb);
                let velocity = [0.052 / SCALE, -0.024 / SCALE];
                for limit in [Limit::Right, Limit::Left] {
                    let point = dae.evaluate_taylor(&state, 0., SCALE, limit)?;
                    let rate = point.rate.as_ref().unwrap();
                    for row in 0..n {
                        let expected = (0..2)
                            .map(|k| {
                                incidence(k, row) * pol * M * witness.partials[k] * velocity[k]
                            })
                            .sum::<f64>();
                        close(rate.residual[0].get(row).unwrap(), expected, 1e-17);
                        close(point.charge[0].get(row).unwrap(), 0., 1e-25);
                        for col in 0..n {
                            let vpartial = (0..2)
                                .map(|k| {
                                    incidence(k, row) * incidence(k, col) * M * witness.partials[k]
                                })
                                .sum::<f64>();
                            let xpartial = (0..2)
                                .map(|k| {
                                    incidence(k, row)
                                        * M
                                        * velocity[k]
                                        * (0..2)
                                            .map(|j| witness.hessian[k][j] * incidence(j, col))
                                            .sum::<f64>()
                                })
                                .sum::<f64>();
                            close(rate.velocity_jacobian[0].get(row, col), vpartial, 1e-22);
                            close(rate.state_jacobian[0].get(row, col), xpartial, 1e-17);
                        }
                    }
                }
                assert!(dae.evaluate(&state[0], 0., Limit::Right).is_err());
            }
        }
    }
    Ok(())
}

fn loop_charge(family: &str, pol: f64, method: &str, step: &str) -> SpiceResult<[f64; 2]> {
    let [a, b, c, d] = [-1.2, -0.8, -1.9, -1.4];
    let caps = [5e-12, 1e-12];
    let body = format!(
        "vgs g 0 PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nvgd g d PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nb1 rate 0 v=1u*ddt(v(g))\nr1 rate 0 1k\nz1 d g 0 zz area={AREA} m={M}\n{}\n.options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-18\n.tran {step} 4u 0 {step}",
        pol * a,
        pol * b,
        pol * b,
        pol * a,
        pol * a,
        pol * c,
        pol * c,
        pol * d,
        pol * d,
        pol * c,
        model(family, caps, 1.2, "beta=0")
    );
    let netlist = deck(&body)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let plan = config.plan_for(&netlist.analyses[0])?;
    let mut circuit = config.circuit(&netlist)?;
    plan.run_plots(&mut circuit, &config.context())?;
    let index = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "z1")
        .unwrap();
    let range = circuit.state_rows(index).unwrap();
    let state = circuit.final_transient_state().unwrap();
    let offset = oracle([a, c], caps, 1.2).total;
    Ok([
        state[range.start + 9] - offset,
        state[range.start + 11] - offset,
    ])
}

#[test]
fn closed_statz_bias_loop_preserves_total_charge_but_changes_its_partition() -> SpiceResult<()> {
    let [a, b, c, d] = [-1.2, -0.8, -1.9, -1.4];
    let charge_at_bias = |gs, gd| oracle([gs, gd], [5e-12, 1e-12], 1.2).total;
    // Integrate each straight segment exactly using the total-charge
    // potential: only the branch whose drive changes accumulates charge.
    let expected =
        charge_at_bias(b, c) - charge_at_bias(a, c) + charge_at_bias(a, d) - charge_at_bias(b, d);
    assert!(expected.abs() > 1e-14);
    for (family, pol) in [("nmf", 1.), ("pmf", -1.)] {
        for method in ["trap", "gear"] {
            let coarse = loop_charge(family, pol, method, "20n")?;
            let fine = loop_charge(family, pol, method, "5n")?;
            for (k, expected) in [expected, -expected].into_iter().enumerate() {
                assert!((fine[k] - expected).abs() <= (coarse[k] - expected).abs() + 1e-17);
                close(fine[k], expected, expected.abs() * 0.01);
            }
            close(fine[0] + fine[1], 0., expected.abs() * 0.01);
        }
    }
    Ok(())
}

#[test]
fn absent_statz_storage_has_no_nonexact_rate_coordinates() -> SpiceResult<()> {
    let circuit = Circuit::from_netlist(&deck(&format!(
        "z1 d g 0 zz\n{}",
        model("nmf", [0., 0.], 0.4, "")
    ))?)?;
    let run = circuit.prepare_run();
    let mut dae = run.prepare_physical_dae(
        &ModelContext::default(),
        TransientTiming::new(SCALE, 5e-6, SCALE)?,
    )?;
    let mut point = Vector::zeros(circuit.unknown_count());
    let gate = circuit
        .unknowns()
        .node_row(circuit.nodes().get("g").unwrap())
        .unwrap();
    point.set(gate, 0.8)?;
    let scalar = dae.evaluate(&point, 0., Limit::Right)?;
    assert_eq!(scalar.charge.get(gate), Some(0.));
    let taylor = dae.evaluate_taylor(
        &[point, Vector::zeros(circuit.unknown_count())],
        0.,
        SCALE,
        Limit::Right,
    )?;
    assert!(taylor.rate.is_none());
    assert_eq!(taylor.charge[0].get(gate), Some(0.));
    Ok(())
}

#[test]
fn depletion_continuation_has_distinct_one_sided_rate_jacobians() -> SpiceResult<()> {
    let caps = [5e-12, 1e-12];
    let pb = 1.2;
    // Equal junction voltages: the first smooth maximum is v+1/(2 alpha).
    // Invert the second smooth maximum at its 0.5 V continuation boundary.
    let clamp = 0.5 - 0.2_f64.powi(2) / (4. * (0.5 - VTO)) - 0.5 / ALPHA;
    let slope = 0.02;
    for (family, pol) in [("nmf", 1.), ("pmf", -1.)] {
        let circuit = Circuit::from_netlist(&deck(&format!(
            "z1 d g 0 zz area={AREA} m={M}\n{}",
            model(family, caps, pb, "")
        ))?)?;
        let run = circuit.prepare_run();
        let dae = run.prepare_physical_dae(
            &ModelContext::default(),
            TransientTiming::new(SCALE, 5e-6, SCALE)?,
        )?;
        let gate = circuit
            .unknowns()
            .node_row(circuit.nodes().get("g").unwrap())
            .unwrap();
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 3];
        state[0].set(gate, pol * clamp)?;
        state[1].set(gate, pol * slope)?;
        let mut partials = [0.; 2];
        for (index, (limit, below)) in [(Limit::Left, true), (Limit::Right, false)]
            .into_iter()
            .enumerate()
        {
            let witness = oracle_on_side([clamp; 2], caps, pb, Some(below));
            let point = dae.evaluate_taylor(&state, 0., SCALE, limit)?;
            let rate = point.rate.as_ref().unwrap();
            let cap = M * witness.partials.iter().sum::<f64>();
            let partial = M * slope / SCALE * witness.hessian.iter().flatten().sum::<f64>();
            close(
                rate.residual[0].get(gate).unwrap(),
                pol * cap * slope / SCALE,
                1e-17,
            );
            close(rate.velocity_jacobian[0].get(gate, gate), cap, 1e-22);
            let actual = rate.state_jacobian[0].get(gate, gate);
            close(actual, partial, 1e-17);
            partials[index] = actual;
        }
        // Charge and capacitance are continuous; the depletion curvature is not.
        assert!((partials[0] - partials[1]).abs() > 1e-8);
    }
    Ok(())
}
