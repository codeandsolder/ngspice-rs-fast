//! MOS1 completion (#88): Meyer gate charge, series resistance, junction
//! geometry, process extraction and temperature, checked against independent
//! restatements of `mos1temp.c`/`mos1load.c`/`DEVqmeyer` and finite
//! differences. C-golden comparisons live in `xtask golden verify`.

use ngspice_conformance::arithmetic as oracle_math;

use mos_jfet::{bias, close, entry, op, residual, row};

use ngspice_device_tests as mos_jfet;
use ngspice_rs::devices::{
    AnalysisMode, Circuit, Forcing, Limit, LoadRequest, ModelContext, StateHistory, TransientTiming,
};
use ngspice_rs::maths::integrator::{Coefficients, DEFAULT_XMU, IntegrationMethod, StepHistory};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::NodeKind;
use std::path::Path;

const BOLTZMANN: f64 = 1.380_648_52e-23;
const CHARGE: f64 = 1.602_176_620_8e-19;
const K_OVER_Q: f64 = BOLTZMANN / CHARGE;
const REFTEMP: f64 = 300.15;
const EPS0: f64 = 8.854_214_871e-12;
const GMIN: f64 = 1e-12;

const FIXTURE: mos_jfet::Fixture = mos_jfet::Fixture {
    path: "m7.cir",
    title: "M7",
};
fn deck(body: &str) -> ngspice_rs::netlist::ast::Netlist {
    FIXTURE.deck(body).unwrap()
}
fn circuit(body: &str) -> Circuit {
    FIXTURE.circuit(body).unwrap()
}
fn band_gap(t: f64) -> f64 {
    1.16 - 7.02e-4 * t * t / (t + 1108.)
}
fn pbfact(t: f64) -> f64 {
    let arg = -band_gap(t) / (2. * BOLTZMANN * t) + 1.115_087_7 / (BOLTZMANN * 2. * REFTEMP);
    -2. * K_OVER_Q * t * (oracle_math::product_add(1.5, (t / REFTEMP).ln(), CHARGE * arg))
}

/// The MOS1 state window of the (single) MOS device in `c`.
fn mos_states<'a>(c: &Circuit, values: &'a [f64]) -> &'a [f64] {
    let index = c
        .devices()
        .iter()
        .position(|d| d.designator() == 'm')
        .unwrap();
    &values[c.state_rows(index).unwrap()]
}

/// `DEVqmeyer` restated for the linear region (vgst > 0, vds < vdsat).
fn meyer_linear(vgst: f64, vds: f64, cox: f64) -> (f64, f64) {
    let vdsat = vgst.max(0.025);
    let vddif = oracle_math::product_sub(2., vdsat, vds);
    (
        cox / 3. * (1. - (vdsat - vds).powi(2) / vddif.powi(2)),
        cox / 3. * (1. - vdsat * vdsat / vddif.powi(2)),
    )
}

const SATURATED: &str = "vd d 0 3\nvg g 0 2\nvb b 0 -0.5\nm1 d g 0 b mm w=10u l=2u\n\
    .model mm nmos(vto=0.8 kp=50u gamma=0.5 phi=0.7 tox=20n ld=0.1u cgso=0.4n cgdo=0.3n cgbo=0.2n)";

#[test]
fn operating_point_meyer_charge_and_ac_capacitance_are_two_halves_plus_overlap() {
    let device_circuit = circuit(SATURATED);
    let solved = bias(&device_circuit).unwrap();
    let cox = 3.9 * EPS0 / 20e-9 * 1.8e-6 * 10e-6;
    let (ovs, ovd, ovb) = (0.4e-9 * 10e-6, 0.3e-9 * 10e-6, 0.2e-9 * 1.8e-6);
    let state_values = mos_states(&device_circuit, solved.trial.values());
    // mos1load.c (TRANOP): q = v * (2 half + overlap). Saturation: the
    // gate-source half is Cox/3, the others are zero.
    close(state_values[4], 2. * (2. * cox / 3. + ovs), 1e-12, 0.).unwrap();
    // vgd = 2 - 3 = -1 V.
    close(state_values[6], -ovd, 1e-12, 0.).unwrap();
    close(state_values[8], 2.5 * ovb, 1e-12, 0.).unwrap();
    for derivative in [5, 7, 9] {
        assert_eq!(state_values[derivative], 0.);
    }
    // mos1acld.c: the same capacitances, j omega times.
    let system = device_circuit
        .small_signal_system(&ModelContext::default(), &solved.values)
        .unwrap();
    let (g, d, b) = (
        row(&device_circuit, "g").unwrap(),
        row(&device_circuit, "d").unwrap(),
        row(&device_circuit, "b").unwrap(),
    );
    close(
        entry(&system.e, g, g),
        2. * cox / 3. + ovs + ovd + ovb,
        1e-12,
        0.,
    )
    .unwrap();
    close(entry(&system.e, g, d), -ovd, 1e-12, 0.).unwrap();
    close(entry(&system.e, g, b), -ovb, 1e-12, 0.).unwrap();
    close(entry(&system.e, d, d), ovd, 1e-12, 0.).unwrap();
}

fn transient_load(
    device_circuit: &Circuit,
    history: &StateHistory,
    coefficients: &Coefficients,
    state_vector: &Vector,
) -> (SparseMatrix, Vector, ngspice_rs::devices::TrialState) {
    let unknown_count = device_circuit.unknown_count();
    let dt = coefficients.dt();
    let mut matrix = SparseMatrix::new(unknown_count, unknown_count);
    let mut rhs = Vector::zeros(unknown_count);
    let mut trial = history.trial();
    device_circuit
        .load(
            &LoadRequest {
                mode: AnalysisMode::Transient { time: dt, dt },
                solution: state_vector,
                model_context: &ModelContext::default(),
                integration: Some(coefficients),
                history,
                forcing: Some(Forcing {
                    limit: Limit::Right,
                    timing: TransientTiming::new(dt, 10. * dt, dt).unwrap(),
                }),
            },
            &mut matrix,
            &mut rhs,
            &mut trial,
        )
        .unwrap();
    (matrix, rhs, trial)
}

#[test]
fn transient_meyer_charge_advances_with_the_averaged_half_capacitances() {
    // Linear region (small vds): every Meyer half depends on the bias.
    let device_circuit = circuit(
        "vd d 0 0.2\nvg g 0 2\nvb b 0 0\nm1 d g 0 b mm w=10u l=2u\n\
         .model mm nmos(vto=0.8 kp=50u tox=20n cgso=0.4n cgdo=0.3n)",
    );
    let solved = bias(&device_circuit).unwrap();
    let mut history = device_circuit.state_history().unwrap();
    history.initialize(solved.trial).unwrap();
    let cox = 3.9 * EPS0 / 20e-9 * 2e-6 * 10e-6;
    let (ovs, ovd) = (0.4e-9 * 10e-6, 0.3e-9 * 10e-6);
    let (gs1, gd1) = meyer_linear(2. - 0.8, 0.2, cox);
    let old = mos_states(&device_circuit, history.accepted(1).unwrap()).to_vec();
    // State layout: charges (each followed by its current) at 4/6/8,
    // DEVqmeyer halves at 14/15/16 (mos1.rs `slot`).
    close(old[14], gs1, 1e-12, 0.).unwrap();
    close(old[15], gd1, 1e-12, 0.).unwrap();
    close(
        old[4],
        2. * (oracle_math::product_add(2., gs1, ovs)),
        1e-12,
        0.,
    )
    .unwrap();
    close(
        old[6],
        1.8 * (oracle_math::product_add(2., gd1, ovd)),
        1e-12,
        0.,
    )
    .unwrap();
    // Move the gate and drain: the new charge is the old one plus the voltage
    // step times (half(new) + half(old) + overlap).
    let mut state_vector = solved.values;
    state_vector.as_mut_slice()[row(&device_circuit, "g").unwrap()] = 2.3;
    state_vector.as_mut_slice()[row(&device_circuit, "d").unwrap()] = 0.35;
    let dt = 1e-9;
    let coefficients = StepHistory::new()
        .trial(IntegrationMethod::Trapezoidal, 1, dt, DEFAULT_XMU)
        .unwrap();
    let (matrix, _, trial) =
        transient_load(&device_circuit, &history, &coefficients, &state_vector);
    let state_values = mos_states(&device_circuit, trial.values());
    let (gs, gd) = meyer_linear(2.3 - 0.8, 0.35, cox);
    close(state_values[14], gs, 1e-12, 0.).unwrap();
    close(state_values[15], gd, 1e-12, 0.).unwrap();
    let qgs = oracle_math::add_product(old[4], 2.3 - 2., gs + gs1 + ovs);
    let qgd = oracle_math::add_product(old[6], (2.3 - 0.35) - 1.8, gd + gd1 + ovd);
    close(state_values[4], qgs, 1e-12, 0.).unwrap();
    close(state_values[6], qgd, 1e-12, 0.).unwrap();
    // Backward Euler: the derivative is (q - q1) / dt and the companion
    // conductance is the averaged capacitance / dt (mos1load.c NIintegrate).
    close(state_values[5], (qgs - old[4]) / dt, 1e-10, 0.).unwrap();
    close(state_values[7], (qgd - old[6]) / dt, 1e-10, 0.).unwrap();
    let (g, d) = (
        row(&device_circuit, "g").unwrap(),
        row(&device_circuit, "d").unwrap(),
    );
    close(entry(&matrix, g, d), -(gd + gd1 + ovd) / dt, 1e-12, 0.).unwrap();
}

/// `r(x) = A(x) x - b(x)` of one load, for finite differences.
#[test]
fn transient_companion_jacobian_is_exact_where_the_meyer_halves_are_constant() {
    // Saturation: the halves are Cox/3, 0, 0 regardless of a small
    // perturbation; junction depletion charge, series resistance and the
    // channel all have exact derivatives.
    let device_circuit = circuit(
        "vd d 0 3\nvg g 0 2\nvb b 0 -0.5\nm1 d g 0 b mm w=10u l=2u ad=20p as=20p pd=24u ps=24u\n\
         .model mm nmos(vto=0.8 kp=50u gamma=0.5 phi=0.7 lambda=0.03 tox=20n rd=40 rs=30\n\
         + cj=0.5m cjsw=0.4n mjsw=0.33 cgso=0.4n cgdo=0.3n cgbo=0.2n)",
    );
    let solved = bias(&device_circuit).unwrap();
    let mut history = device_circuit.state_history().unwrap();
    history.initialize(solved.trial).unwrap();
    let dt = 1e-9;
    let mut steps = StepHistory::new();
    let first = steps
        .trial(IntegrationMethod::Trapezoidal, 1, dt, DEFAULT_XMU)
        .unwrap();
    steps.accept(&first);
    let coefficients = steps
        .trial(IntegrationMethod::Trapezoidal, 2, dt, DEFAULT_XMU)
        .unwrap();
    let mut state_vector = solved.values;
    state_vector.as_mut_slice()[row(&device_circuit, "g").unwrap()] += 0.05;
    state_vector.as_mut_slice()[row(&device_circuit, "d").unwrap()] -= 0.1;
    let (jacobian, _, _) = transient_load(&device_circuit, &history, &coefficients, &state_vector);
    let unknown_count = device_circuit.unknown_count();
    for col in 0..unknown_count {
        let increment = 1e-6;
        let mut low = state_vector.clone();
        let mut high = state_vector.clone();
        low.as_mut_slice()[col] -= increment;
        high.as_mut_slice()[col] += increment;
        let (al, bl, _) = transient_load(&device_circuit, &history, &coefficients, &low);
        let (ah, bh, _) = transient_load(&device_circuit, &history, &coefficients, &high);
        let rl = residual(&al, &bl, &low).unwrap();
        let rh = residual(&ah, &bh, &high).unwrap();
        for r in 0..unknown_count {
            let numerical = (rh[r] - rl[r]) / (2. * increment);
            close(numerical, entry(&jacobian, r, col), 1e-6, 1e-9).unwrap();
        }
    }
}

#[test]
fn dc_jacobian_with_series_resistance_body_bias_geometry_and_temperature() {
    for (case, body) in [
        // Saturation, reverse body bias, RSH squares, area junctions, 80 C.
        "vd c 0 3\nvg g 0 2\nvs e 0 0\nvb bulk 0 -0.5\n\
         m1 c g e bulk mm w=10u l=2u nrd=2 nrs=3 ad=20p as=20p pd=24u ps=24u temp=80\n\
         .model mm nmos(vto=0.8 kp=50u gamma=0.5 phi=0.7 lambda=0.03 rsh=20 js=1e-4)",
        // Triode with forward body bias (GAMMA > 0, sarg > 0).
        "vd c 0 0.3\nvg g 0 2\nvs e 0 0\nvb bulk 0 0.3\nm1 c g e bulk mm w=10u l=2u\n\
         .model mm nmos(vto=0.8 kp=50u gamma=0.5 phi=0.7 lambda=0.03 rd=50 rs=40)",
        // Forward body bias beyond 2 PHI: sarg clamps at zero.
        "vd c 0 1\nvg g 0 2\nvs e 0 0\nvb bulk 0 0.5\nm1 c g e bulk mm w=10u l=2u\n\
         .model mm nmos(vto=0.8 kp=50u gamma=0.5 phi=0.2 lambda=0.03 rd=50)",
        // Reversed drain/source (inverse mode), PMOS, process extraction.
        "vd c 0 0.5\nvg g 0 -2\nvs e 0 0\nvb bulk 0 0.6\nm1 c g e bulk mm w=8u l=1u dtemp=20\n\
         .model mm pmos(tox=25n nsub=1e16 nss=2e10 u0=250 lambda=0.02 rs=60)",
    ]
    .into_iter()
    .enumerate()
    {
        // mos1load.c stamps gmbs = gm * gamma / (2 sarg) also in forward body
        // bias (sarg > 0 above vbs = 0), which is not the derivative of its
        // own von there (that is gm * gamma / (2 sqrt(phi))): the columns
        // that move vbs (bulk, internal source) of the second deck are C's
        // matrix, not the exact Jacobian.
        let c_gmbs = case == 1;
        let c = circuit(body);
        mos_jfet::check_dc_jacobian(
            &c,
            body,
            1e-6,
            1e-10,
            mos_jfet::JacobianMatrices::SmallSignal,
            |node| c_gmbs && matches!(node, "bulk" | "m1#source"),
        )
        .unwrap();
    }
}

#[test]
fn series_resistance_creates_internal_nodes_carrying_the_drain_current() {
    let mut c = circuit(
        "vd d 0 3\nvg g 0 2\nm1 d g 0 0 mm w=10u l=2u nrd=4\n\
         .model mm nmos(vto=0.8 kp=50u rsh=25 rs=60)",
    );
    for (name, present) in [("m1#drain", true), ("m1#source", true)] {
        let node = c.nodes().get(name);
        assert_eq!(node.is_some(), present, "{name}");
        assert_eq!(
            c.nodes().node(node.unwrap()).unwrap().kind,
            NodeKind::Internal
        );
    }
    let solved = bias(&c).unwrap();
    let (d, drain, source) = (
        solved.values.as_slice()[row(&c, "d").unwrap()],
        solved.values.as_slice()[row(&c, "m1#drain").unwrap()],
        solved.values.as_slice()[row(&c, "m1#source").unwrap()],
    );
    let p = op(&mut c).unwrap();
    let id = -p.value("i(vd)", 0).unwrap().re;
    // The channel sees the internal nodes: square law at vgs' and vds'.
    let (vgs, vds) = (2. - source, drain - source);
    assert!(vgs - 0.8 <= vds);
    let channel = 0.5 * 50e-6 * 5. * (vgs - 0.8).powi(2);
    // Bulk (ground) junctions: the drain one is reverse biased beyond -3 Vt
    // (constant -IS), the source one sits at -v(m1#source).
    let vt = K_OVER_Q * REFTEMP;
    let bulk_to_source =
        oracle_math::product_sub(1e-14, oracle_math::exp_delta(-source / vt), GMIN * source);
    // RSH * NRD = 100 ohm drain carries the whole drain-terminal current;
    // the explicit RS = 60 ohm carries the channel plus the source junction.
    close((d - drain) / 100., id, 1e-9, 1e-18).unwrap();
    close(
        id,
        oracle_math::add_product(channel + 1e-14, GMIN, drain),
        1e-9,
        1e-18,
    )
    .unwrap();
    close(source / 60., channel + bulk_to_source, 1e-9, 1e-18).unwrap();
    // No RD/RS/RSH: no internal nodes.
    let plain = circuit("vd d 0 3\nvg g 0 2\nm1 d g 0 0 mm\n.model mm nmos(rd=0)");
    assert!(plain.nodes().get("m1#drain").is_none());
    assert!(plain.nodes().get("m1#source").is_none());
}

#[test]
fn process_extraction_follows_mos1temp() {
    // TOX and NSUB with KP/VTO/GAMMA/PHI all derived (TPG defaults to 1).
    let mut c =
        circuit("vd d 0 4\nvg g 0 3\nm1 d g 0 0 mm w=10u l=2u\n.model mm nmos(tox=25n nsub=1e16)");
    let tnom = REFTEMP;
    let vtnom = K_OVER_Q * tnom;
    let cox = 3.9 * EPS0 / 25e-9;
    let kp = 600. * cox * 1e-4;
    let density: f64 = 1e16 * 1e6;
    let phi = (2. * vtnom * (density / 1.45e16).ln()).max(0.1);
    let eg = band_gap(tnom);
    let gamma = (2. * 11.7 * EPS0 * CHARGE * density).sqrt() / cox;
    let wkfng = oracle_math::sub_product(oracle_math::add_product(3.25, 0.5, eg), 0.5, eg);
    let vfb = wkfng - (oracle_math::add_product(oracle_math::add_product(3.25, 0.5, eg), 0.5, phi));
    let vto = oracle_math::add_product(vfb, gamma, phi.sqrt()) + phi;
    let p = op(&mut c).unwrap();
    let id = 0.5 * kp * 5. * (3. - vto).powi(2);
    // Reverse drain junction: IS plus gmin * 4 V.
    close(
        -p.value("i(vd)", 0).unwrap().re,
        oracle_math::add_product(id + 1e-14, 4., GMIN),
        1e-9,
        1e-15,
    )
    .unwrap();
    // TPG = -1 flips the gate work function by the band gap; NSS shifts
    // the flat band by -q NSS / Cox.
    let mut c = circuit(
        "vd d 0 4\nvg g 0 3\nm1 d g 0 0 mm w=10u l=2u\n\
         .model mm nmos(tox=25n nsub=1e16 tpg=-1 nss=1e11 kp=40u)",
    );
    let vfb = (oracle_math::add_product(oracle_math::add_product(3.25, 0.5, eg), 0.5, eg))
        - (oracle_math::add_product(oracle_math::add_product(3.25, 0.5, eg), 0.5, phi))
        - 1e11 * 1e4 * CHARGE / cox;
    let vto = oracle_math::add_product(vfb, gamma, phi.sqrt()) + phi;
    let p = op(&mut c).unwrap();
    close(
        -p.value("i(vd)", 0).unwrap().re,
        oracle_math::add_product(
            oracle_math::product_add(0.5 * 40e-6 * 5., (3. - vto).powi(2), 1e-14),
            4.,
            GMIN,
        ),
        1e-9,
        1e-15,
    )
    .unwrap();
}

#[test]
fn temperature_scales_kp_threshold_and_saturation_current_per_mos1temp() {
    let mut c = circuit(
        "vd d 0 4\nvg g 0 3\nm1 d g 0 0 mm w=10u l=2u temp=100\n\
         .model mm nmos(vto=0.9 kp=60u phi=0.65 is=1e-13)",
    );
    let (t, tn) = (373.15, REFTEMP);
    let ratio = t / tn;
    let kp = 60e-6 / (ratio * ratio.sqrt());
    let tphi = t / REFTEMP * (0.65 - pbfact(tn)) / (tn / REFTEMP) + pbfact(t);
    let vbi = oracle_math::add_product(
        oracle_math::add_product(0.9, 0.5, band_gap(tn) - band_gap(t)),
        0.5,
        tphi - 0.65,
    );
    let is = 1e-13 * (-band_gap(t) / (K_OVER_Q * t) + band_gap(tn) / (K_OVER_Q * tn)).exp();
    let p = op(&mut c).unwrap();
    close(
        -p.value("i(vd)", 0).unwrap().re,
        oracle_math::add_product(
            oracle_math::product_add(0.5 * kp * 5., (3. - vbi).powi(2), is),
            4.,
            GMIN,
        ),
        1e-9,
        1e-15,
    )
    .unwrap();
    // The same device at its nominal temperature is the plain square law.
    let mut nominal = circuit(
        "vd d 0 4\nvg g 0 3\nm1 d g 0 0 mm w=10u l=2u\n.model mm nmos(vto=0.9 kp=60u phi=0.65 is=1e-13)",
    );
    let p = op(&mut nominal).unwrap();
    close(
        -p.value("i(vd)", 0).unwrap().re,
        oracle_math::add_product(
            oracle_math::product_add(0.5 * 60e-6 * 5., (3f64 - 0.9).powi(2), 1e-13),
            4.,
            GMIN,
        ),
        1e-12,
        1e-15,
    )
    .unwrap();
}

#[test]
fn only_the_meyer_gate_charges_control_the_timestep() {
    let c = circuit(SATURATED);
    let mos = c.devices().iter().find(|d| d.designator() == 'm').unwrap();
    // mos1trun.c: CKTterr on qgs, qgd and qgb only.
    assert_eq!(mos.truncation_slots(), vec![4, 6, 8]);
}

#[test]
fn unported_and_invalid_mos1_inputs_fail_explicitly() {
    // OFF and the IC vector are ported (#99, mos1load.c/mos1ic.c), and so are
    // the noise parameters (#100, mos1noi.c).
    for body in [
        "m1 d g 0 0 mm\n.model mm nmos(kf=1e-25 af=1.2 nlev=3 gdsnoi=2)",
        "m1 d g 0 0 mm off\n.model mm nmos",
        "m1 d g 0 0 mm ic=1,2,3 icvds=1\n.model mm nmos",
    ] {
        Circuit::from_netlist(&deck(body)).unwrap();
    }
    for body in [
        // NSUB below the intrinsic density (mos1temp.c "Nsub < Ni").
        "m1 d g 0 0 mm\n.model mm nmos(tox=20n nsub=1e9)",
        // RSH with zero drain squares: C divides by zero.
        "m1 d g 0 0 mm nrd=0\n.model mm nmos(rsh=10)",
        // Explicit RD=0 next to RSH: C would create a floating node.
        "m1 d g 0 0 mm\n.model mm nmos(rd=0 rsh=10)",
        // Nonpositive effective length.
        "m1 d g 0 0 mm l=1u\n.model mm nmos(ld=0.6u)",
        // Non-integer gate type.
        "m1 d g 0 0 mm\n.model mm nmos(tox=20n nsub=1e16 tpg=0.5)",
        "m1 d g 0 0 mm\n.model mm nmos(mjsw=1)",
    ] {
        assert!(Circuit::from_netlist(&deck(body)).is_err(), "{body}");
    }
}

#[test]
fn new_m7_fixtures_parse_write_parse_with_a_fixed_point() {
    for name in [
        "m7_mos1_inverter_tran",
        "m7_mos1_ring_tran",
        "m7_mos1_meyer_ac",
        "m7_mos1_process_dc",
    ] {
        let n = Parser::new()
            .parse_file(
                ngspice_conformance::fixtures::workspace_root()
                    .unwrap()
                    .join(format!("conformance/netlists/{name}.cir")),
            )
            .unwrap();
        let text = ngspice_rs::netlist::write_netlist(&n).unwrap();
        let round = Parser::new()
            .parse_deck(&parse_deck_text(Path::new("round.cir"), &text))
            .unwrap();
        assert!(ngspice_rs::netlist::semantic_eq(&n, &round));
        assert_eq!(text, ngspice_rs::netlist::write_netlist(&round).unwrap());
    }
}

#[test]
#[expect(
    clippy::too_many_lines,
    reason = "the predictor, history and initial-transient companion checks share the same MOS state"
)]
fn meyer_predictor_preserves_history_and_initial_transient_omits_gate_companions() {
    use ngspice_rs::devices::IterationPhase;

    let device_circuit = circuit(
        "m1 d g s b mm w=10u l=2u\n\
         .model mm nmos(vto=0.8 kp=50u tox=20n phi=0.7)",
    );
    let unknown_count = device_circuit.unknown_count();
    let context = ModelContext::default();
    let mut history = device_circuit.state_history().unwrap();
    let point = |vg, vd, vb| {
        let mut state_vector = Vector::zeros(unknown_count);
        for (terminal, value) in [("g", vg), ("d", vd), ("s", 0.), ("b", vb)] {
            state_vector.as_mut_slice()[row(&device_circuit, terminal).unwrap()] = value;
        }
        state_vector
    };
    let mut steps = StepHistory::new();
    for (vg, vd, vb, dt) in [(0.2, 0.3, -0.1, 0.7e-9), (2.1, 0.5, -0.2, 1.1e-9)] {
        let state_vector = point(vg, vd, vb);
        let mut matrix = SparseMatrix::new(unknown_count, unknown_count);
        let mut rhs = Vector::zeros(unknown_count);
        let mut trial = history.trial();
        device_circuit
            .load_device(
                0,
                device_circuit.devices()[0].as_ref(),
                &LoadRequest {
                    mode: AnalysisMode::OperatingPoint,
                    solution: &state_vector,
                    model_context: &context,
                    integration: None,
                    history: &history,
                    forcing: None,
                },
                &mut matrix,
                &mut rhs,
                &mut trial,
            )
            .unwrap();
        history.commit(trial).unwrap();
        let coefficients = steps
            .trial(IntegrationMethod::Trapezoidal, 1, dt, DEFAULT_XMU)
            .unwrap();
        steps.accept(&coefficients);
    }
    let past = [
        history.accepted(1).unwrap().to_vec(),
        history.accepted(2).unwrap().to_vec(),
    ];
    let state_vector = point(1.7, 0.9, -0.3);
    let dt = 0.9e-9;
    for method in [
        IntegrationMethod::Trapezoidal,
        IntegrationMethod::Gear { order: 2 },
    ] {
        let coefficients = steps.trial(method, 2, dt, DEFAULT_XMU).unwrap();
        let ratio = coefficients.predictor_ratio();
        for initial in [true, false] {
            let mut matrix = SparseMatrix::new(unknown_count, unknown_count);
            let mut rhs = Vector::zeros(unknown_count);
            let mut trial = history
                .trial_in(IterationPhase::Predict, None)
                .unwrap()
                .with_device_limiting(false)
                .with_initial_transient(initial);
            device_circuit
                .load_device(
                    0,
                    device_circuit.devices()[0].as_ref(),
                    &LoadRequest {
                        mode: AnalysisMode::Transient { time: dt, dt },
                        solution: &state_vector,
                        model_context: &context,
                        integration: Some(&coefficients),
                        history: &history,
                        forcing: None,
                    },
                    &mut matrix,
                    &mut rhs,
                    &mut trial,
                )
                .unwrap();
            let state = mos_states(&device_circuit, trial.values());
            let mut conductance = [0.; 3];
            for (k, slot) in [4, 6, 8].into_iter().enumerate() {
                let q1 = past[0][slot];
                let q2 = past[1][slot];
                let q = oracle_math::product_sub(1. + ratio, q1, ratio * q2);
                assert_eq!(state[slot].to_bits(), q.to_bits());
                let cap = state[14 + k] + past[0][14 + k] + 0.;
                let expected = coefficients
                    .integrate(&[q, q1, q2], Some(past[0][slot + 1]), cap)
                    .unwrap();
                assert_eq!(
                    state[slot + 1].to_bits(),
                    if initial {
                        0_f64.to_bits()
                    } else {
                        expected.derivative.to_bits()
                    }
                );
                if !initial {
                    conductance[k] = expected.conductance;
                }
            }
            let g = row(&device_circuit, "g").unwrap();
            let diagonal = conductance[1] + conductance[0] + conductance[2];
            if diagonal == 0. {
                // SparseMatrix omits zero stamps; an empty f64 sum is -0.
                assert_eq!(entry(&matrix, g, g), 0.);
            } else {
                assert_eq!(entry(&matrix, g, g).to_bits(), diagonal.to_bits());
            }
            // An uncommitted predictor does not change either accepted vector.
            assert_eq!(history.accepted(1).unwrap(), past[0]);
            assert_eq!(history.accepted(2).unwrap(), past[1]);
        }
    }
}
