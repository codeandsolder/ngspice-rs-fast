//! HFET incremental storage, scalar and physical derivative-array cross-checks.
#[path = "support/physical_rate.rs"]
mod physical_rate;
use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, source::parse_deck_text};
use ngspice_rs::primitives::SpiceResult;
use std::path::Path;

const SCALE: f64 = 1e-6;
const QUADRATURE_INTERVALS: u32 = 256;
const MODEL: &str = "level=6 cf=1p rdi=40 rsi=20 js=0.1 ggr=0.03 lambda=0.1 p=0.6";
fn deck(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("hfet-rates.cir"),
        &format!("HFET physical storage\n{body}\n.end\n"),
    ))
}
fn close(actual: f64, expected: f64, rel: f64, abs: f64) {
    assert!(
        (actual - expected).abs() <= rel * expected.abs() + abs,
        "{actual:e} != {expected:e}"
    );
}

#[test]
fn full_hfet2_physical_partials_match_unintegrated_scalar_values() -> SpiceResult<()> {
    for (family, pol) in [("nhfet", 1.), ("phfet", -1.)] {
        for extra in ["", "eta2=2 d2=0.3u", "m=2.7 mc=2.4 delta=0.1"] {
            let circuit = Circuit::from_netlist(&deck(&format!(
                "z1 d g s zz l=1.2u w=14u m=2.3 temp=45\n.model zz {family}({MODEL} rd=7 rs=3 {extra})"
            ))?)?;
            let context = ModelContext::default();
            let run = circuit.prepare_run();
            let dae = run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6)?)?;
            let row = |name| {
                circuit
                    .unknowns()
                    .node_row(circuit.nodes().get(name).unwrap())
                    .unwrap()
            };
            let [d, g, s, dp, sp] = ["d", "g", "s", "z1#drain", "z1#source"].map(row);
            let n = circuit.unknown_count();
            let history = circuit.state_history()?;
            let residual =
                |x: &Vector| physical_rate::static_residual(&circuit, &context, &history, x);
            for [gs, gd] in [
                [-2.5, -3.],
                [0.2, -0.5],
                [0.8, -1.],
                [0.2, 0.7],
                [1.2, 2.],
                [-20., -21.],
            ] {
                let mut state = vec![Vector::zeros(n); 4];
                for (index, value, slope) in [
                    (g, 0., 0.017),
                    (sp, -gs, -0.035),
                    (dp, -gd, 0.041),
                    (d, -gd + 0.03, 0.021),
                    (s, -gs - 0.02, -0.015),
                ] {
                    state[0].set(index, pol * value)?;
                    state[1].set(index, pol * slope)?;
                }
                let point = dae
                    .evaluate_taylor(&state, 0., SCALE, Limit::Right)
                    .unwrap_or_else(|e| panic!("{family} {extra} {gs} {gd}: {e}"));
                let rate = point.rate.as_ref().unwrap();
                let scalar = residual(&state[0])?;
                let cap = circuit.small_signal_system(&context, &state[0])?.e;
                let current = cap.mul_vector(&state[1])?;
                for r in 0..n {
                    close(
                        point.residual[0].get(r).unwrap(),
                        scalar.get(r).unwrap(),
                        2e-10,
                        1e-13,
                    );
                    close(
                        rate.residual[0].get(r).unwrap(),
                        current.get(r).unwrap() / SCALE,
                        2e-10,
                        1e-17,
                    );
                    close(point.charge[0].get(r).unwrap(), 0., 0., 1e-25);
                    for col in 0..n {
                        close(
                            rate.velocity_jacobian[0].get(r, col),
                            cap.get(r, col),
                            2e-10,
                            1e-23,
                        );
                    }
                }
                // Centered scalar constitutive differences, not an integrated
                // load Jacobian. Historical C Newton signs need not be exact.
                let h = 2e-5;
                for col in 0..n {
                    let mut lo = state[0].clone();
                    let mut hi = lo.clone();
                    lo.as_mut_slice()[col] -= h;
                    hi.as_mut_slice()[col] += h;
                    let (fl, fh) = (residual(&lo)?, residual(&hi)?);
                    let cl = circuit
                        .small_signal_system(&context, &lo)?
                        .e
                        .mul_vector(&state[1])?;
                    let ch = circuit
                        .small_signal_system(&context, &hi)?
                        .e
                        .mul_vector(&state[1])?;
                    for r in 0..n {
                        close(
                            point.conductance[0].get(r, col),
                            (fh.get(r).unwrap() - fl.get(r).unwrap()) / (2. * h),
                            3e-6,
                            1e-10,
                        );
                        close(
                            rate.state_jacobian[0].get(r, col),
                            (ch.get(r).unwrap() - cl.get(r).unwrap()) / (2. * h * SCALE),
                            3e-6,
                            1e-15,
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn hfet2_zero_drain_has_regular_integer_power_one_sided_germs() -> SpiceResult<()> {
    let c = Circuit::from_netlist(&deck(&format!(
        "z1 d g 0 zz l=1u w=10u\n.model zz nhfet({MODEL})"
    ))?)?;
    let run = c.prepare_run();
    let dae =
        run.prepare_physical_dae(&ModelContext::default(), TransientTiming::new(SCALE, 5e-6)?)?;
    let row = |name| c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
    let [g, d] = ["g", "d"].map(row);
    let mut state = vec![Vector::zeros(c.unknown_count()); 65];
    state[0].set(g, 0.6)?;
    state[1].set(d, 0.07)?;
    let left = dae.evaluate_taylor(&state, 0., SCALE, Limit::Left)?;
    let right = dae.evaluate_taylor(&state, 0., SCALE, Limit::Right)?;
    let lr = left.rate.as_ref().unwrap();
    let rr = right.rate.as_ref().unwrap();
    for r in 0..c.unknown_count() {
        close(
            left.residual[0].get(r).unwrap(),
            right.residual[0].get(r).unwrap(),
            1e-12,
            1e-20,
        );
        for col in 0..c.unknown_count() {
            close(
                lr.velocity_jacobian[0].get(r, col),
                rr.velocity_jacobian[0].get(r, col),
                1e-12,
                1e-24,
            );
        }
    }
    Ok(())
}

/// Independent scalar quadrature of each non-exact one-form along a
/// rectangle, with no numerical integration companion in the oracle.
fn expected_loop(
    family: &str,
    pol: f64,
    model: &str,
    [a, b, c0, d0]: [f64; 4],
) -> SpiceResult<([f64; 2], [f64; 2])> {
    let c = Circuit::from_netlist(&deck(&format!(
        "z1 d g 0 zz l=1u w=10u\n.model zz {family}({model})"
    ))?)?;
    let row = |name| c.unknowns().node_row(c.nodes().get(name).unwrap()).unwrap();
    let [g, d] = ["g", "d"].map(row);
    let context = ModelContext::default();
    let caps = |gs: f64, gd: f64| -> SpiceResult<[f64; 2]> {
        let mut x = Vector::zeros(c.unknown_count());
        x.set(g, pol * gs)?;
        x.set(d, pol * (gs - gd))?;
        let e = c.small_signal_system(&context, &x)?.e;
        let gd = -e.get(g, d);
        Ok([e.get(g, g) - gd, gd])
    };
    let initial = caps(a, c0)?;
    let mut increments = [0.; 2];
    for (axis, start, end, held) in [(0, a, b, c0), (1, c0, d0, b), (0, b, a, d0), (1, d0, c0, a)] {
        let h = (end - start) / f64::from(QUADRATURE_INTERVALS);
        let mut sum = 0.;
        for k in 0..=QUADRATURE_INTERVALS {
            let v = h.mul_add(f64::from(k), start);
            let cap = if axis == 0 {
                caps(v, held)?[0]
            } else {
                caps(held, v)?[1]
            };
            sum += cap
                * if k == 0 || k == QUADRATURE_INTERVALS {
                    1.
                } else if k % 2 == 0 {
                    2.
                } else {
                    4.
                };
        }
        increments[axis] += sum * h / 3.;
    }
    Ok(([initial[0] * a, initial[1] * c0], increments))
}

fn run_closed_loop(
    family: &str,
    pol: f64,
    model: &str,
    slots: [usize; 2],
    corners: [f64; 4],
) -> SpiceResult<()> {
    let (offset, increment) = expected_loop(family, pol, model, corners)?;
    assert!(
        increment.iter().any(|q| q.abs() > 1e-18),
        "{family} {model}: {increment:?}"
    );
    let [a, b, c, d] = corners;
    for method in ["trap", "gear"] {
        let body = format!(
            "vgs g 0 PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nvgd g d PWL(0 {} 1u {} 2u {} 3u {} 4u {})\nb1 rate 0 v=1u*ddt(v(g))\nr1 rate 0 1k\nz1 d g 0 zz l=1u w=10u\n.model zz {family}({model})\n.options method={method} reltol=1e-7 abstol=1p vntol=1n chgtol=1e-18\n.tran 5n 4u 0 5n",
            pol * a,
            pol * b,
            pol * b,
            pol * a,
            pol * a,
            pol * c,
            pol * c,
            pol * d,
            pol * d,
            pol * c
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
        for (i, slot) in slots.into_iter().enumerate() {
            close(
                state[range.start + slot] - offset[i],
                increment[i],
                0.01,
                1e-17,
            );
        }
    }
    Ok(())
}

#[test]
fn hfet_closed_bias_loop_retains_reference_charge_offsets() -> SpiceResult<()> {
    for (family, pol) in [("nhfet", 1.), ("phfet", -1.)] {
        for (model, slots) in [(MODEL, [9, 11]), (HFET1_MODEL, [16, 18])] {
            run_closed_loop(family, pol, model, slots, [0.4, 0.9, -0.5, -0.1])?;
        }
    }
    Ok(())
}

const MESA_MODELS: [&str; 3] = [
    "level=2 m=3 mc=3 alpha=0.2 theta=0.05",
    "level=3 rdi=2.7 rsi=2.7 mu=0.2 m=2.2 vto=-2.04 eta=1.5 lambda=0.04 tc=0.001 sigma0=0.02 vsigma=0.1 vsigmat=1.37 delta=5 beta=0.0085 ndu=1e22 ndelta=6e24 du=0.035e-6 th=0.01e-6",
    "level=4 m=3 mc=3 mu=0.3 gamma=2.5 nmax=4e16 cas=0.9 cbs=1.1 epsi=1.142189e-10",
];

#[test]
fn mesa_all_levels_retain_nonintegrable_charge_history() -> SpiceResult<()> {
    for model in MESA_MODELS {
        run_closed_loop("nmf", 1., model, [14, 16], [-1.4, -0.9, -2.3, -1.9])?;
    }
    Ok(())
}

const HFET1_MODEL: &str = "level=5 rdi=40 rsi=20 js1s=1e-8 js1d=1e-8 ggr=0.03 lambda=0.1 cds=2p";
const THERMIONIC: &str = "gatemod=1 a1=0.02 a2=0.5 mv1=3 cm3=0.17 kappa=0.1 fgds=1e6 delf=1e5";

#[test]
fn hfet1_prime_prime_storage_and_thermionic_partials_match_scalar_laws() -> SpiceResult<()> {
    for (family, pol) in [("nhfet", 1.), ("phfet", -1.)] {
        for extra in ["", "eta2=2 d2=0.3u", THERMIONIC] {
            let model = format!("{family}({HFET1_MODEL} rd=7 rs=3 rg=5 ri=1k rf=2k {extra})");
            let circuit = Circuit::from_netlist(&deck(&format!(
                "z1 d g s zz l=1.2u w=14u m=2.3 temp=45\n.model zz {model}"
            ))?)?;
            check_prime_prime(
                &circuit,
                pol,
                2e-12,
                &model,
                &[[-2.5, -3.], [0.2, -0.5], [0.8, -1.], [0.2, 0.7], [1.2, 2.]],
            )?;
        }
    }
    Ok(())
}

#[test]
fn mesa_prime_prime_storage_and_bias_corrections_match_scalar_laws() -> SpiceResult<()> {
    for variant in MESA_MODELS {
        let model = format!("nmf({variant} rd=7 rs=3 rg=5 ri=1k rf=2k ks=0.07 vsg=0.2 ag=0.05)");
        let circuit = Circuit::from_netlist(&deck(&format!(
            "z1 d g s zz l=1.2u w=14u m=2.3 td=45 ts=40\n.model zz {model}"
        ))?)?;
        check_prime_prime(
            &circuit,
            1.,
            0.,
            &model,
            &[
                [-2.5, -3.],
                [-1.2, -1.9],
                [-0.5, -1.8],
                [-1.3, -0.9],
                [0.2, 0.6],
            ],
        )?;
    }
    Ok(())
}

fn check_prime_prime(
    circuit: &Circuit,
    pol: f64,
    cds: f64,
    label: &str,
    biases: &[[f64; 2]],
) -> SpiceResult<()> {
    let context = ModelContext::default();
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6)?)?;
    let row = |name| {
        circuit
            .unknowns()
            .node_row(circuit.nodes().get(name).unwrap())
            .unwrap()
    };
    let [d, g, s, dp, sp, gp, dpp, spp] = [
        "d",
        "g",
        "s",
        "z1#drain",
        "z1#source",
        "z1#gate",
        "z1#gd",
        "z1#gs",
    ]
    .map(row);
    let n = circuit.unknown_count();
    let history = circuit.state_history()?;
    let residual = |x: &Vector| physical_rate::static_residual(circuit, &context, &history, x);
    for &[gs, gd] in biases {
        let mut state = vec![Vector::zeros(n); 4];
        for (index, value, slope) in [
            (gp, 0., 0.017),
            (sp, -gs, -0.035),
            (dp, -gd, 0.041),
            (dpp, -gd + 0.08, 0.08),
            (spp, -gs + 0.06, -0.06),
            (d, -gd + 0.03, 0.021),
            (s, -gs - 0.02, -0.015),
            (g, 0.09, 0.023),
        ] {
            state[0].set(index, pol * value + 0.25)?;
            state[1].set(index, pol * slope)?;
        }
        let point = dae
            .evaluate_taylor(&state, 0., SCALE, Limit::Right)
            .unwrap_or_else(|e| panic!("{label} {gs} {gd}: {e}"));
        let rate = point.rate.as_ref().unwrap();
        let scalar = residual(&state[0])?;
        let cap = circuit.small_signal_system(&context, &state[0])?.e;
        let displacement = cap.mul_vector(&state[1])?;
        for r in 0..n {
            close(
                point.residual[0].get(r).unwrap(),
                scalar.get(r).unwrap(),
                2e-10,
                1e-13,
            );
            close(
                rate.residual[0].get(r).unwrap() + point.charge[1].get(r).unwrap() / SCALE,
                displacement.get(r).unwrap() / SCALE,
                2e-10,
                1e-17,
            );
            let q = if r == dp {
                2.3 * cds * pol * (gs - gd)
            } else if r == sp {
                -2.3 * cds * pol * (gs - gd)
            } else {
                0.
            };
            close(point.charge[0].get(r).unwrap(), q, 1e-12, 1e-25);
            for col in 0..n {
                close(
                    rate.velocity_jacobian[0].get(r, col) + point.capacitance[0].get(r, col),
                    cap.get(r, col),
                    2e-10,
                    1e-23,
                );
            }
        }
        // Independent state/velocity partials, including the gate
        // modulation cross terms and distinct prime-prime drives.
        let h = 2e-5;
        for col in 0..n {
            let mut lo = state[0].clone();
            let mut hi = lo.clone();
            lo.as_mut_slice()[col] -= h;
            hi.as_mut_slice()[col] += h;
            let (fl, fh) = (residual(&lo)?, residual(&hi)?);
            let cl = circuit
                .small_signal_system(&context, &lo)?
                .e
                .mul_vector(&state[1])?;
            let ch = circuit
                .small_signal_system(&context, &hi)?
                .e
                .mul_vector(&state[1])?;
            for r in 0..n {
                close(
                    point.conductance[0].get(r, col),
                    (fh.get(r).unwrap() - fl.get(r).unwrap()) / (2. * h),
                    5e-6,
                    1e-10,
                );
                close(
                    rate.state_jacobian[0].get(r, col),
                    (ch.get(r).unwrap() - cl.get(r).unwrap()) / (2. * h * SCALE),
                    5e-6,
                    1e-15,
                );
            }
        }
        for v in [&point.residual[0], &point.charge[0], &rate.residual[0]] {
            close(v.as_slice().iter().sum(), 0., 0., 1e-13);
        }
    }
    Ok(())
}

#[test]
fn mesa_deep_cutoff_avoids_exponential_overflow_in_physical_germs() -> SpiceResult<()> {
    for model in MESA_MODELS {
        let circuit = Circuit::from_netlist(&deck(&format!(
            "z1 d g 0 zz l=1u w=10u\n.model zz nmf({model} ggr=0)"
        ))?)?;
        let context = ModelContext::default();
        let run = circuit.prepare_run();
        let dae = run.prepare_physical_dae(&context, TransientTiming::new(SCALE, 5e-6)?)?;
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
