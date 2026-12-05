//! Diode physics (#86) through the production analysis paths, checked against
//! independent closed forms rather than C. C-golden comparisons of the same
//! physics (`m7_*` fixtures) live in `xtask golden verify`.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::analysis::{Plot, RunConfig};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use std::path::Path;

const K_OVER_Q: f64 = 1.380_648_52e-23 / 1.602_176_620_8e-19;
const GMIN: f64 = 1e-12;

fn simulate(body: &str) -> Plot {
    simulate_observed(body, &[])
}

fn simulate_observed(body: &str, observations: &[String]) -> Plot {
    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("diode_physics.cir"),
            &format!("diode physics\n{body}\n.end\n"),
        ))
        .unwrap();
    let config = RunConfig::from_netlist(&n).unwrap();
    let mut circuit = config.circuit(&n).unwrap();
    circuit.set_observations(observations).unwrap();
    let request = config.plan_for(&n.analyses[0]).unwrap();
    request.run(&mut circuit, &config.context()).unwrap()
}
fn real(plot: &Plot, name: &str, point: usize) -> f64 {
    plot.value(name, point).unwrap().re
}

/// `diotemp.c` breakdown matching, stopped like C at RELTOL (`CKTreltol`).
fn matched_breakdown(bv: f64, ibv: f64, is: f64, vt: f64, nbv: f64, reltol: f64) -> f64 {
    let mut x = oracle_math::sub_product(bv, nbv * vt, oracle_math::log_sum(1., ibv / is));
    for _ in 0..25 {
        x = oracle_math::sub_product(bv, nbv * vt, (ibv / is + 1. - x / vt).ln());
        let matched = is * (oracle_math::exp_delta((bv - x) / (nbv * vt)) + x / vt);
        if (matched - ibv).abs() <= reltol * ibv {
            break;
        }
    }
    x
}

#[test]
fn zener_regulator_operating_point_satisfies_the_breakdown_law() {
    // Tight tolerances: with ngspice's defaults (reltol 1e-3, vntol 1e-6)
    // NIiter returns the iterate its last load used (CKTrhsOld), and C
    // ngspice (SPARSE) gives v(out) = 5.186604179174052 (the port's value
    // bit for bit), where the junction current misses the breakdown law by
    // 2.4e-3 relative (8e-5 V of the 5.19 V). RELTOL also stops diotemp.c's
    // breakdown matching, mirrored by `matched_breakdown`.
    let reltol = 1e-12;
    let p = simulate(
        "vin in 0 dc 12\nrs in out 100\ndz 0 out dz\nrl out 0 2k\n\
         .model dz d(is=5e-14 n=1.05 bv=5.1 ibv=5m nbv=1.3)\n\
         .options reltol=1e-12 vntol=1e-15 abstol=1e-18\n.op",
    );
    let vout = real(&p, "v(out)", 0);
    assert!((5.1..5.4).contains(&vout), "{vout}");
    // Current from anode (ground) to cathode (out) through the junction.
    let id = -((12. - vout) / 100. - vout / 2000.);
    let vt = K_OVER_Q * 300.15;
    let xbv = matched_breakdown(5.1, 5e-3, 5e-14, vt, 1.3, reltol);
    let vd = -vout;
    let law = oracle_math::product_add(-5e-14, (-(xbv + vd) / (1.3 * vt)).exp(), GMIN * vd);
    assert!((id - law).abs() <= 1e-7 * law.abs(), "{id} vs {law}");
    // The knee: the junction carries IBV at V = -BV.
    let at_bv = -5e-14 * (-(xbv - 5.1) / (1.3 * vt)).exp();
    assert!((at_bv + 5e-3).abs() < 1e-6 * 5e-3, "{at_bv}");
}

#[test]
fn temperature_sweep_follows_the_saturation_current_law() {
    // A forward diode on a 1 mA current source with series resistance, TNOM
    // 35 C, EG/XTI and TRS: v = N Vt ln(I/IS(T) + 1) + I RS(T).
    let p = simulate(
        "i1 0 a dc 1m\nd1 a 0 dm\n\
         .model dm d(is=2e-14 n=1.05 eg=1.2 xti=2.5 tnom=35 rs=5 trs1=3m)\n\
         .options reltol=1e-12 vntol=1e-15 abstol=1e-18\n\
         .dc temp -40 125 15",
    );
    // Tight tolerances, as for the zener: with ngspice's defaults C ngspice
    // (SPARSE) sweeps v(a) = 0.8296523385601169, 0.8026055747083235, ...
    // (the port's values bit for bit), 1.4e-4 V from the law at -25 C.
    assert_eq!(p.point_count(), 12);
    let tn = 35. + 273.15;
    let mut previous = f64::INFINITY;
    for point in 0..p.point_count() {
        let celsius = oracle_math::add_product(
            -40.,
            15.,
            oracle_math::exact_integer(point).expect("reference integer fits binary64"),
        );
        let t = celsius + 273.15;
        let vte = 1.05 * K_OVER_Q * t;
        let is = 2e-14
            * (oracle_math::add_product((t / tn - 1.) * 1.2 / vte, 2.5 / 1.05, (t / tn).ln()))
                .exp();
        let rs = 5. * (oracle_math::add_product(1., 3e-3, t - tn));
        let v = real(&p, "v(a)", point);
        // Solve the junction (with gmin) for its voltage independently.
        let current = 1e-3;
        let mut vd = vte * oracle_math::log_sum(current / is, 1.);
        for _ in 0..50 {
            let f =
                oracle_math::product_add(is, oracle_math::exp_delta(vd / vte), GMIN * vd) - current;
            vd -= f / (is * (vd / vte).exp() / vte + GMIN);
        }
        let expected = oracle_math::add_product(vd, current, rs);
        assert!(
            (v - expected).abs() < 1e-7,
            "{celsius} C: {v} vs {expected}"
        );
        assert!(v < previous, "forward voltage falls when heated");
        previous = v;
    }
}

#[test]
fn sidewall_current_and_charge_add_like_a_wider_bottom_junction() {
    // With a shared characteristic, JSW*PJ adds to IS*AREA and CJSW*PJ (same
    // potential and grading) to CJO*AREA, at any temperature.
    for temperature in ["27", "100"] {
        let p = simulate(&format!(
            ".options temp={temperature}\n\
             i1 0 a dc 1m ac 1\nd1 a 0 dsw pj=10\n\
             i2 0 b dc 1m ac 1\nd2 b 0 dsum\n\
             .model dsw d(is=1e-14 jsw=1e-15 cjo=10p cjsw=1p vj=0.8 vjsw=0.8 m=0.4 mjsw=0.4 \
             fc=0.5 fcs=0.5)\n\
             .model dsum d(is=2e-14 cjo=20p vj=0.8 m=0.4 fc=0.5)\n\
             .ac dec 3 1k 1g",
        ));
        for point in 0..p.point_count() {
            let (a, b) = (
                p.value("v(a)", point).unwrap(),
                p.value("v(b)", point).unwrap(),
            );
            assert!((a - b).magnitude() <= 1e-9 * b.magnitude(), "{a} vs {b}");
        }
    }
}

#[test]
fn transient_conserves_the_temperature_adjusted_depletion_charge() {
    // A reverse ramp charges only depletion charge (TLEVC 1 linear laws at
    // 77 C). The source's integrated current equals the closed-form charge
    // change of the bottom and sidewall junctions (leakage is negligible).
    let p = simulate(
        ".options temp=77\n\
         v1 in 0 pwl(0 0 1u 3 5u 3)\nr1 in k 1k\nd1 0 k dc pj=4\n\
         .model dc d(is=1e-20 cjo=20p vj=0.8 m=0.45 tlevc=1 cta=1.5m tpb=1.8m \
         cjsw=1p vjsw=0.6 mjsw=0.3 ctp=2m tphp=1m)\n\
         .tran 10n 5u 0 10n",
    );
    let time = p.column("time").unwrap();
    let current = p.column("i(v1)").unwrap();
    let mut delivered = 0.;
    for k in 1..time.len() {
        delivered += oracle_math::product(
            oracle_math::product(0.5, current[k].re + current[k - 1].re),
            time[k].re - time[k - 1].re,
        );
    }
    let dt = 77. + 273.15 - 300.15;
    let charge =
        |v: f64, c: f64, p: f64, m: f64| c * p * (1. - (1. - v / p).powf(1. - m)) / (1. - m);
    let vd = -real(&p, "v(k)", p.point_count() - 1);
    let bottom = charge(
        vd,
        20e-12 * (oracle_math::add_product(1., 1.5e-3, dt)),
        oracle_math::sub_product(0.8, 1.8e-3, dt),
        0.45,
    );
    let sidewall = charge(
        vd,
        4e-12 * (oracle_math::add_product(1., 2e-3, dt)),
        oracle_math::sub_product(0.6, 1e-3, dt),
        0.3,
    );
    // i(v1) flows from + through the source: the source delivers -i(v1).
    // The junction anode is ground, so its charge is Q(-v(k)).
    let expected = -(bottom + sidewall);
    assert!(
        (-delivered - expected).abs() < 2e-3 * expected.abs(),
        "{delivered} vs {expected}"
    );
}

#[test]
fn reused_circuit_rederives_breakdown_at_the_resolved_reltol() {
    use ngspice_rs::analysis::{AnalysisContext, AnalysisInput};
    use ngspice_rs::primitives::AnalysisKind;

    let n = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("breakdown-reuse.cir"),
            "breakdown reuse\nv1 a 0 dc -5.1 ac 1\nd1 a 0 dm\n.model dm d(is=1e-11 bv=5 ibv=2e-9 nbv=1.3)\n.end\n",
        ))
        .unwrap();
    let config = RunConfig::from_netlist(&n).unwrap();
    // Intentionally keep Newton convergence identical at every physical
    // context, isolating the model-temperature derivation.
    let plan = config
        .plan(AnalysisInput::with_arguments(
            AnalysisKind::OperatingPoint,
            ["rtol=1e-12", "vntol=1e-15", "abstol=1e-18"],
        ))
        .unwrap();
    let mut circuit = config.circuit(&n).unwrap();
    let mut first = None;
    for (iteration, reltol) in [1e-3, 1e-9, 1e-3, 1e-9].into_iter().enumerate() {
        let context = AnalysisContext {
            reltol,
            ..config.context()
        };
        let plot = plan.run(&mut circuit, &context).unwrap();
        let current = real(&plot, "i(v1)", 0);
        let vt = K_OVER_Q * 300.15;
        let xbv = matched_breakdown(5., 2e-9, 1e-11, vt, 1.3, reltol);
        let expected =
            oracle_math::product_add(1e-11, ((5.1 - xbv) / (1.3 * vt)).exp(), 5.1 * GMIN);
        assert!(
            (current - expected).abs() <= oracle_math::product_add(1e-8, expected.abs(), 1e-18),
            "RELTOL={reltol}: {current} vs {expected}"
        );
        if iteration == 0 {
            first = Some(current);
        } else if iteration == 1 {
            assert!((current - first.unwrap()).abs() > 1e-3 * current.abs());
        } else if iteration == 2 {
            assert_eq!(current.to_bits(), first.unwrap().to_bits());
        }
    }

    for reltol in [0., -1., f64::NAN, f64::INFINITY] {
        let invalid = AnalysisContext {
            reltol,
            ..config.context()
        };
        assert!(plan.run(&mut circuit, &invalid).is_err());
    }
}

#[test]
fn soft_recovery_ac_has_the_physical_relaxation_pole() {
    // Independently eliminate the charge coordinate from
    // q + VP*TT*dq/dt = TT*I(v). The signed input admittance is
    // G * [1 + (1-VP)*s*TT/(1+VP*s*TT)] with CJO=0.
    for (temp, vp, scale) in [
        (27., 0., 1e6),
        (27., 0.01, 1e6),
        (27., 0.05, 1.),
        (27., 0.05, 1e6),
        (27., 0.05, 1e9),
        (27., 1., 1e6),
        (77., 0.05, 1e6),
    ] {
        let p = simulate(&format!(
            ".options temp={temp} reltol=1e-9 vntol=1e-12 abstol=1e-15\n\
             v1 a 0 dc 0.7 ac 1\nd1 a 0 dm\n\
             .model dm d(is=1e-14 tt=100n ttt1=0.003 ttt2=1e-5 vp={vp} qpscale={scale})\n\
             .ac dec 3 10k 10g"
        ));
        let t = temp + 273.15;
        let vt = K_OVER_Q * t;
        let is = 1e-14
            * (oracle_math::add_product((t / 300.15 - 1.) * 1.11 / vt, 3., (t / 300.15).ln()))
                .exp();
        let g = is * (0.7 / vt).exp() / vt + GMIN;
        let dt = temp - 27.;
        let tt = 100e-9
            * (oracle_math::add_product(oracle_math::add_product(1., 0.003, dt), 1e-5 * dt, dt));
        for k in 0..p.point_count() {
            let wtt = std::f64::consts::TAU * real(&p, "frequency", k) * tt;
            let x = vp * wtt;
            let denom = oracle_math::add_product(1., x, x);
            let re = g * (1. + (1. - vp) * wtt * x / denom);
            let im = g * (1. - vp) * wtt / denom;
            let measured = p.value("i(v1)", k).unwrap();
            let bound = oracle_math::product_add(2e-6, re.hypot(im), 1e-12);
            assert!(
                (measured.re + re).hypot(measured.im + im) < bound,
                "T={temp} VP={vp} scale={scale} wTT={wtt}: {measured:?} vs {}, {}",
                -re,
                -im
            );
        }
    }
}

#[test]
fn inactive_recovery_reduces_to_the_original_junction_without_an_auxiliary_node() {
    let run = |parameters: &str| {
        simulate(&format!(
            "v1 a 0 dc .7 ac 1\nd1 a 0 dm\n.model dm d(is=1e-14 cjo=1p {parameters})\n.ac dec 3 1k 1g"
        ))
    };
    for (lhs, rhs) in [("tt=100n", "tt=100n vp=0"), ("tt=0", "tt=0 vp=0.05")] {
        let a = run(lhs);
        let b = run(rhs);
        assert_eq!(a.column("i(v1)").unwrap(), b.column("i(v1)").unwrap());
        assert!(b.column("v(d1#qp)").is_none());
    }
}

#[test]
fn soft_recovery_transient_conserves_physical_charge_independent_of_coordinate_scale() {
    // An ideal voltage source holds the junction at 0.7 V before a finite
    // ramp to 0.2 V. The inhomogeneous recovery ODE can be integrated
    // analytically over the ramp, followed by exponential relaxation.
    let tt: f64 = 100e-9;
    let vp = 0.05;
    let tau = vp * tt;
    let vt = K_OVER_Q * 300.15;
    let saturation = 1e-14;
    let initial_v = 0.7;
    let final_v = 0.2;
    let ramp_start = 100e-9;
    let ramp_duration = 1e-9;
    let ramp_end = ramp_start + ramp_duration;
    let rate = (initial_v - final_v) / ramp_duration;
    let k = rate / vt;
    let decay = (-ramp_duration / tau).exp();
    let current = |v: f64| oracle_math::product_add(saturation, (v / vt).exp_m1(), GMIN * v);
    let initial_q = tt * current(initial_v);
    let exponential = saturation * (initial_v / vt).exp() * ((-k * ramp_duration).exp() - decay)
        / (oracle_math::sub_product(1., k, tau));
    let linear = GMIN
        * (oracle_math::sub_product(
            oracle_math::add_product(final_v, rate, tau),
            oracle_math::add_product(initial_v, rate, tau),
            decay,
        ));
    let final_q = oracle_math::product_add(
        initial_q,
        decay,
        tt * (oracle_math::sub_product(exponential, saturation, 1. - decay) + linear),
    );
    let equilibrium = tt * current(final_v);
    let excess = |t: f64| (final_q - equilibrium) * (-(t - ramp_end) / tau).exp();
    for method in ["trap", "gear"] {
        for scale in [1., 1e6, 1e9] {
            let p = simulate(&format!(
                "v1 a 0 pwl(0 0.7 100n 0.7 101n 0.2 160n 0.2)\n\
                 d1 a 0 dm\n.model dm d(is=1e-14 tt=100n vp={vp} qpscale={scale})\n\
                 .options method={method} reltol=1e-6 vntol=1e-9 abstol=1e-14\n\
                 .tran 50p 160n 0 50p"
            ));
            let time = p.column("time").unwrap();
            let input = p.column("i(v1)").unwrap();
            let first = time.partition_point(|v| v.re < ramp_end + 0.25e-9);
            assert!(first + 1 < time.len());
            let mut integral = 0.;
            let conduction = current(final_v);
            for i in first..time.len() {
                let expected = (1. - vp) * excess(time[i].re) / tau;
                let recovery = input[i].re + conduction;
                assert!(
                    (recovery - expected).abs()
                        <= oracle_math::product_add(2e-3, expected.abs(), 1e-8),
                    "{method} scale={scale} t={}: {recovery} vs {expected}",
                    time[i].re
                );
                if i > first {
                    let previous = input[i - 1].re + conduction;
                    integral += oracle_math::product(
                        oracle_math::product(0.5, recovery + previous),
                        time[i].re - time[i - 1].re,
                    );
                }
            }
            let expected = (1. - vp) * (excess(time[first].re) - excess(time.last().unwrap().re));
            assert!(
                (integral - expected).abs() <= 2e-3 * expected.abs(),
                "{method} scale={scale}: integrated {integral} vs {expected}"
            );
        }
    }
}

#[test]
fn soft_recovery_approaches_the_instantaneous_diffusion_limit() {
    let run = |vp: f64| {
        simulate(&format!(
            "v1 a 0 dc .7 ac 1\nd1 a 0 dm\n.model dm d(is=1e-14 tt=100n vp={vp})\n.ac dec 3 1k 1meg"
        ))
    };
    let baseline = run(0.);
    let small = run(1e-8);
    for point in 0..baseline.point_count() {
        let want = baseline.value("i(v1)", point).unwrap();
        let actual = small.value("i(v1)", point).unwrap();
        assert!(
            (actual - want).magnitude() <= 2e-8 * want.magnitude(),
            "point={point}: {actual:?} vs {want:?}"
        );
    }
}

#[test]
fn soft_recovery_observations_are_external_terminal_quantities() {
    for rs in [0., 10.] {
        let n = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("diode_recovery_observations.cir"),
                &format!(
                    "diode recovery observations\nv1 a 0 pulse(1 -1 20n 1n 1n 2u 5u)\n\
                     d1 a 0 dm\n.model dm d(is=1e-14 tt=100n vp=.05 rs={rs} cjo=1p)\n\
                     .options reltol=1e-6 vntol=1n abstol=1e-14\n\
                     .save v(a) i(v1) @d1[i] @d1[p]\n.tran 100p 100n 0 100p\n.end\n"
                ),
            ))
            .unwrap();
        let config = RunConfig::from_netlist(&n).unwrap();
        let mut circuit = config.circuit(&n).unwrap();
        circuit
            .set_observations(&["@d1[i]".into(), "@d1[p]".into()])
            .unwrap();
        let request = config.plan_for(&n.analyses[0]).unwrap();
        let plot = request.run(&mut circuit, &config.context()).unwrap();
        for point in 0..plot.point_count() {
            let current = real(&plot, "@d1[i]", point);
            let input = real(&plot, "i(v1)", point);
            let power = real(&plot, "@d1[p]", point);
            let voltage = real(&plot, "v(a)", point);
            assert!((current + input).abs() <= oracle_math::add_product(1e-12, 1e-6, input.abs()));
            assert!(
                (oracle_math::sub_product(power, voltage, current)).abs()
                    <= oracle_math::add_product(1e-12, 1e-6, power.abs())
            );
        }
    }
}

#[test]
fn physical_derivative_chain_with_native_diode_preserves_kcl() {
    for method in ["gear", "trap"] {
        let p = simulate(&format!(
            "v1 in 0 PWL(0 2 1m 3)\nb1 first 0 v=1m*ddt(v(in))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\nd1 in 0 dm\n.model dm d(is=1e-18 n=10)\n.options method={method} reltol=1e-8 vntol=1e-9\n.tran 1u 50u 0 1u uic"
        ));
        let vt = 10. * K_OVER_Q * 300.15;
        for i in 0..p.point_count() {
            let t = real(&p, "time", i);
            let v = 1000_f64.mul_add(t, 2.);
            let current = oracle_math::product_add(1e-18, (v / vt).exp_m1(), GMIN * v);
            assert!((real(&p, "v(in)", i) - v).abs() < 1e-11);
            assert!((real(&p, "v(first)", i) - 1.).abs() < 1e-10);
            assert!(real(&p, "v(out)", i).abs() < 1e-10);
            assert!((real(&p, "i(v1)", i) + current).abs() < 1e-17);
        }
    }
}

#[test]
fn physical_derivative_chain_with_charged_diode_preserves_kcl() {
    for method in ["gear", "trap"] {
        let p = simulate(&format!(
            "v1 in 0 PWL(0 -0.4 1m 0.6)\nb1 first 0 v=1m*ddt(v(in))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\nd1 in 0 dm\n.model dm d(is=1e-12 n=10 cjo=20p vj=0.8 m=0.4 tt=5n)\n.options method={method} reltol=1e-8 vntol=1e-9\n.tran 1u 50u 0 1u uic"
        ));
        let vt = 10. * K_OVER_Q * 300.15;
        for i in 0..p.point_count() {
            let t = real(&p, "time", i);
            let v = 1000_f64.mul_add(t, -0.4);
            let current = oracle_math::product_add(1e-12, (v / vt).exp_m1(), GMIN * v);
            let conductance = oracle_math::product_add(1e-12 / vt, (v / vt).exp(), GMIN);
            let cap =
                oracle_math::product_add(20e-12, (1. - v / 0.8).powf(-0.4), 5e-9 * conductance);
            assert!((real(&p, "v(first)", i) - 1.).abs() < 1e-10);
            assert!(real(&p, "v(out)", i).abs() < 1e-10);
            assert!(
                (oracle_math::add_product(real(&p, "i(v1)", i) + current, 1000., cap)).abs()
                    < 1e-15
            );
        }
    }
}

#[test]
fn device_local_diode_charges_on_shared_node_have_independent_history() {
    // The two depletion charges share a KCL row but have separate companion
    // histories. At M=0 their sum is a linear capacitor; the reverse leakage
    // is negligible, and the gmin term is included in the closed form.
    for method in ["gear", "trap"] {
        let p = simulate(&format!(
            "v1 in 0 PWL(0 0 1m 1)\nr1 in a 1k\nd1 0 a dm1\nd2 0 a dm2\n.model dm1 d(is=1e-18 n=10 cjo=0.3u m=0)\n.model dm2 d(is=1e-18 n=10 cjo=0.7u m=0)\nb1 first 0 v=1m*ddt(v(a))\nb2 out 0 v=1m*ddt(v(first))\nr2 out 0 1k\n.options method={method} reltol=1e-8 vntol=1e-9\n.tran 1u 100u 0 1u uic"
        ));
        let dc_gain = 1. / (oracle_math::add_product(1., 2. * GMIN, 1000.));
        let tau = 1e-3 * dc_gain;
        for i in 0..p.point_count() {
            let t = real(&p, "time", i);
            let e = (-t / tau).exp();
            let v = 1000. * dc_gain * (oracle_math::add_product(t, tau, e - 1.));
            let first = dc_gain * (1. - e);
            let second = 1e-3 * dc_gain / tau * e;
            assert!((real(&p, "v(a)", i) - v).abs() < 1e-6);
            assert!((real(&p, "v(first)", i) - first).abs() < 1e-6);
            assert!((real(&p, "v(out)", i) - second).abs() < 1e-6);
        }
    }
}

#[test]
fn diode_recovery_state_participates_in_physical_derivative_array() {
    for method in ["gear", "trap"] {
        let p = simulate_observed(
            &format!(
                "v1 in 0 PWL(0 0 1u 0.05)\nd1 in 0 dm\n.model dm d(is=1e-8 tt=1u vp=0.5 qpscale=1e6)\nb1 first 0 v=1u*ddt(v(in))\nb2 out 0 v=1u*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1e-9\n.tran 10n 0.5u 0 10n uic"
            ),
            &["@d1[i]".into(), "@d1[p]".into()],
        );
        let slope = 50_000.;
        let a = slope / (K_OVER_Q * 300.15);
        let tau = 0.5e-6;
        for i in 0..p.point_count() {
            let t = real(&p, "time", i);
            let exponential = (a * t).exp();
            let decay = (-t / tau).exp();
            let current = oracle_math::product_add(1e-8, (a * t).exp_m1(), GMIN * slope * t);
            let qdot = oracle_math::product_add(
                1e-6 * 1e-8 * a / (oracle_math::add_product(1., a, tau)),
                exponential - decay,
                1e-6 * GMIN * slope * (1. - decay),
            );
            assert!((real(&p, "v(first)", i) - 0.05).abs() < 1e-10);
            assert!(real(&p, "v(out)", i).abs() < 1e-10);
            assert!(
                (oracle_math::add_product(real(&p, "i(v1)", i) + current, 0.5, qdot)).abs() < 2e-12
            );
            assert!((real(&p, "@d1[i]", i) + real(&p, "i(v1)", i)).abs() < 1e-13);
            assert!(
                (oracle_math::sub_product(
                    real(&p, "@d1[p]", i),
                    real(&p, "@d1[i]", i),
                    real(&p, "v(in)", i)
                ))
                .abs()
                    < 1e-15
            );
        }
    }
}

#[test]
fn derivative_array_diode_observation_respects_ground_and_series_nodes() {
    for resistance in [0., 10.] {
        for reverse in [false, true] {
            for method in ["gear", "trap"] {
                let (terminals, sign) = if reverse { ("0 in", -1.) } else { ("in 0", 1.) };
                let p = simulate_observed(
                    &format!(
                        "v1 in 0 PWL(0 0 1m 1)\nd1 {terminals} dm\n.model dm d(is=1e-12 n=10 cjo=20p rs={resistance})\nb1 first 0 v=1m*ddt(v(in))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1e-9\n.tran 1u 20u 0 1u uic"
                    ),
                    &["@d1[i]".into(), "@d1[p]".into()],
                );
                for i in 0..p.point_count() {
                    let expected = -sign * real(&p, "i(v1)", i);
                    assert!((real(&p, "@d1[i]", i) - expected).abs() < 2e-13);
                    assert!(
                        (oracle_math::sub_product(
                            real(&p, "@d1[p]", i),
                            expected * sign,
                            real(&p, "v(in)", i)
                        ))
                        .abs()
                            < 1e-15
                    );
                }
            }
        }
    }
}

#[test]
fn constitutive_crossings_localize_reverse_and_depletion_regions_in_both_directions() {
    // Separate the differentiated input from the triangular junction
    // drive: the latter changes its slope at the known source event.
    // The four constitutive events are interior to the two affine spans.
    let thermal = 2. * K_OVER_Q * 300.15;
    let rate = 850_000.;
    let cap = 20e-12;
    let forward = 0.4;
    let reverse = -3. * thermal;
    let expected_times = [
        (reverse + 0.25) / rate,
        (forward + 0.25) / rate,
        1e-6 + (0.6 - forward) / rate,
        1e-6 + (0.6 - reverse) / rate,
    ];
    for method in ["gear", "trap"] {
        let plot = simulate_observed(
            &format!(
                "v1 in 0 PWL(0 -0.25 1u 0.6 2u -0.25)\nd1 in 0 dm\n.model dm d(is=1e-12 n=2 cjo=20p vj=.8 m=.5 fc=.5)\nvaux aux 0 PWL(0 0 3u 3)\nb1 first 0 v=1u*ddt(v(aux))\nb2 out 0 v=1u*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1n\n.tran 50n 1.99u 0 50n uic"
            ),
            &["@d1[i]".into(), "@d1[p]".into()],
        );
        let mut seen = [false; 4];
        for index in 0..plot.point_count() {
            let at = |name| real(&plot, name, index);
            let time = at("time");
            let voltage = at("v(in)");
            for (hit, expected) in seen.iter_mut().zip(expected_times) {
                *hit |= (time - expected).abs() < 1e-13;
            }
            assert!((at("@d1[i]") + at("i(v1)")).abs() < 1e-12);
            assert!((oracle_math::sub_product(at("@d1[p]"), voltage, at("@d1[i]"))).abs() < 1e-14);
            if (time - 1e-6).abs() < 1e-15 {
                continue;
            }
            let slope = if time < 1e-6 { rate } else { -rate };
            let current = if voltage < reverse {
                -1e-12 * (1. + (3. * thermal / (std::f64::consts::E * voltage)).powi(3))
            } else {
                1e-12 * (voltage / thermal).exp_m1()
            };
            let capacitance = if voltage < forward {
                cap / (1. - voltage / 0.8).sqrt()
            } else {
                cap * (0.625_f64.mul_add(voltage - forward, 0.5)) / 0.5_f64.powf(1.5)
            };
            let predicted = GMIN.mul_add(voltage, slope.mul_add(capacitance, current));
            assert!(
                (at("@d1[i]") - predicted).abs() < 1e-11,
                "{method}: t={time:e} v={voltage:e} expected {predicted:e}, got {:e}",
                at("@d1[i]")
            );
        }
        assert!(seen.into_iter().all(|hit| hit), "{method}: {seen:?}");
    }
}

#[test]
fn state_driven_coincident_depletion_crossings_preserve_charge_and_kcl() {
    // The current source fixes total charge, not the voltage or its
    // crossing time. Two distinct storage laws have the same continuation
    // voltage, and the behavioural derivative has a corner there as well.
    let charge_cap = |v: f64, cap: f64, grading: f64| {
        let q = |v: f64| 0.8 * cap / (1. - grading) * (1. - (1. - v / 0.8).powf(1. - grading));
        let edge = cap * 0.5_f64.powf(-grading);
        let slope = edge * grading / 0.4;
        if v < 0.4 {
            (q(v), cap * (1. - v / 0.8).powf(-grading))
        } else {
            let delta = v - 0.4;
            (
                oracle_math::add_product(q(0.4), delta, (0.5 * slope).mul_add(delta, edge)),
                slope.mul_add(delta, edge),
            )
        }
    };
    let event = (charge_cap(0.4, 1e-9, 0.5).0 + charge_cap(0.4, 0.5e-9, 0.25).0) / 1e-3;
    for method in ["gear", "trap"] {
        let plot = simulate_observed(
            &format!(
                "i1 0 x 1m\nd1 x 0 dm1\nd2 x 0 dm2\n.model dm1 d(is=1e-30 cjo=1n vj=.8 m=.5 fc=.5)\n.model dm2 d(is=1e-30 cjo=.5n vj=.8 m=.25 fc=.5)\nb1 first 0 v=1u*ddt(v(x))\nb2 out 0 v=1u*ddt(v(first))\nbcorner corner 0 v=1u*ddt(abs(v(x)-.4))\nr1 out 0 1k\nr2 corner 0 1k\n.ic v(x)=0\n.options method={method} gmin=0 reltol=1e-8 vntol=1n\n.tran 20n 1u 0 20n uic"
            ),
            &["@d1[i]".into(), "@d2[i]".into()],
        );
        let mut hit = false;
        for i in 0..plot.point_count() {
            let at = |name| real(&plot, name, i);
            let time = at("time");
            let voltage = at("v(x)");
            let (q1, c1) = charge_cap(voltage, 1e-9, 0.5);
            let (q2, c2) = charge_cap(voltage, 0.5e-9, 0.25);
            let rate = 1e-3 / (c1 + c2);
            assert!((oracle_math::sub_product(q1 + q2, 1e-3, time)).abs() < 5e-15);
            assert!((at("@d1[i]") + at("@d2[i]") - 1e-3).abs() < 1e-11);
            assert!((oracle_math::sub_product(at("@d1[i]"), c1, rate)).abs() < 1e-11);
            assert!((oracle_math::sub_product(at("@d2[i]"), c2, rate)).abs() < 1e-11);
            assert!((oracle_math::sub_product(at("v(first)"), 1e-6, rate)).abs() < 1e-8);
            let corner = (voltage - 0.4).abs() < 1e-8;
            if corner && (time - event).abs() < 5e-12 && at("v(corner)") > 0. {
                hit = true;
            }
            if !corner {
                let expected = 1e-6 * rate * (voltage - 0.4).signum();
                assert!((at("v(corner)") - expected).abs() < 1e-8);
            }
        }
        assert!(
            hit,
            "{method}: missing coincident right-hand event at {event:e}"
        );
    }
}

#[test]
fn depletion_crossing_at_final_endpoint_keeps_consistent_terminal_rate() {
    for method in ["gear", "trap"] {
        let plot = simulate_observed(
            &format!(
                "v1 in 0 PWL(0 0 1u .8)\nd1 in 0 dm\n.model dm d(is=1e-30 cjo=1n vj=.8 m=.5 fc=.5)\nb1 first 0 v=1u*ddt(v(in))\nb2 out 0 v=1u*ddt(v(first))\nr1 out 0 1k\n.options method={method} gmin=0 reltol=1e-8 vntol=1n\n.tran 50n .5u 0 50n uic"
            ),
            &["@d1[i]".into()],
        );
        let i = plot.point_count() - 1;
        assert!((real(&plot, "time", i) - 0.5e-6).abs() < 1e-18);
        assert!((real(&plot, "v(in)", i) - 0.4).abs() < 1e-10);
        let current = 800_000. * 1e-9 / 0.5_f64.sqrt();
        assert!((real(&plot, "@d1[i]", i) - current).abs() < 1e-12);
        assert!((real(&plot, "@d1[i]", i) + real(&plot, "i(v1)", i)).abs() < 1e-12);
    }
}

#[test]
fn active_high_injection_current_jump_uses_the_right_hand_germ() {
    // At the reference activation floor I=1e-18 A, a small configured
    // knee makes the current law genuinely discontinuous. There is no
    // storage in this device, so the current jump is admissible.
    let thermal = K_OVER_Q * 300.15;
    let rate = 40_000.;
    let event = thermal * 2_f64.ln() / rate;
    for method in ["gear", "trap"] {
        let plot = simulate_observed(
            &format!(
                "v1 in 0 PWL(0 0 1u .04)\nd1 in 0 dm\n.model dm d(is=1e-18 ikf=1e-18)\nvaux aux 0 PWL(0 0 2u 2)\nb1 first 0 v=1u*ddt(v(aux))\nb2 out 0 v=1u*ddt(v(first))\nr1 out 0 1k\n.options method={method} gmin=0 reltol=1e-8 abstol=1e-25 vntol=1e-12\n.tran 40n .99u 0 40n uic"
            ),
            &["@d1[i]".into()],
        );
        let mut hit = false;
        for i in 0..plot.point_count() {
            let at = |name| real(&plot, name, i);
            let time = at("time");
            let intrinsic = 1e-18 * (at("v(in)") / thermal).exp_m1();
            let limited = intrinsic / (1. + (intrinsic.max(0.) / 1e-18).sqrt());
            assert!((at("@d1[i]") + at("i(v1)")).abs() < 1e-24);
            let at_boundary = (time - event).abs() < 1e-14;
            if at_boundary && (at("@d1[i]") - 0.5e-18).abs() < 1e-24 {
                hit = true;
            }
            if !at_boundary {
                let expected = if time < event { intrinsic } else { limited };
                assert!((at("@d1[i]") - expected).abs() < 1e-24);
            }
        }
        assert!(
            hit,
            "{method}: missing right-hand high injection event at {event:e}"
        );
    }
}
