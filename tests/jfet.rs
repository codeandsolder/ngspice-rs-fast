//! JFET level 1 (#82, M10 slice 1): front end, model selection, regions of
//! operation against independent restatements of `jfetload.c`, finite-
//! difference Jacobians, gate charge, observations and explicit gaps.
//! C-golden comparisons live in `xtask golden verify` (`m10_jfet_*`).

use ngspice_conformance::arithmetic as oracle_math;

use mos_jfet::{close, entry, value};

use ngspice_device_tests as mos_jfet;
use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::{Circuit, ModelContext};
use ngspice_rs::netlist::ast::ParameterKind;
use ngspice_rs::netlist::write_netlist;
use ngspice_rs::primitives::{AnalysisKind, NodeKind, SpiceError};

const GMIN: f64 = 1e-12;

const FIXTURE: mos_jfet::Fixture = mos_jfet::Fixture {
    path: "jfet.cir",
    title: "JFET",
};
fn deck(body: &str) -> Result<ngspice_rs::netlist::ast::Netlist, SpiceError> {
    FIXTURE.deck(body)
}
fn circuit(body: &str) -> Result<Circuit, SpiceError> {
    FIXTURE.circuit(body)
}
fn run(c: &mut Circuit, kind: AnalysisKind, arguments: &[&str]) -> Plot {
    mos_jfet::run_request(c, kind, arguments).unwrap()
}
/// `jfetload.c` normal-mode drain current for `B = 1` (Shichman-Hodges).
fn square_law(beta: f64, lambda: f64, vto: f64, vgs: f64, vds: f64) -> f64 {
    let vgst = vgs - vto;
    if vgst <= 0. {
        0.
    } else if vgst <= vds {
        beta * (oracle_math::add_product(1., lambda, vds)) * vgst * vgst
    } else {
        beta * (oracle_math::add_product(1., lambda, vds))
            * vds
            * (oracle_math::product_sub(2., vgst, vds))
    }
}

#[test]
fn the_instance_grammar_follows_inp2j() {
    let netlist = deck(
        "j1 d g s jm 2.5 off ic=1,-0.5 m=3 temp=40 ic-vgs=-0.25\n\
         J2 D G S JM AREA=2 DTEMP=5 IC=0.7\n\
         .model jm njf",
    )
    .unwrap();
    let j1 = &netlist.devices[0];
    assert_eq!(j1.designator, 'j');
    assert_eq!(j1.nodes, ["d", "g", "s"]);
    assert_eq!(j1.model.as_deref(), Some("jm"));
    let names: Vec<&str> = j1.parameters.iter().map(|p| p.name.as_str()).collect();
    // The leading area is applied after the named setters, as INP2J does.
    assert_eq!(names, ["off", "ic", "m", "temp", "ic-vgs", "area"]);
    assert_eq!(j1.parameters[0].kind, ParameterKind::Flag);
    let ParameterKind::InitialConditions(components) = &j1.parameters[1].kind else {
        panic!("ic vector");
    };
    let components: Vec<(&str, &str)> = components
        .iter()
        .map(|c| (c.name.as_str(), c.value.text.as_str()))
        .collect();
    assert_eq!(components, [("ic-vds", "1"), ("ic-vgs", "-0.5")]);
    assert_eq!(netlist.devices[1].name, "j2");
    for body in [
        // Too many IC fields (jfetpar.c accepts one or two).
        "j1 d g s jm ic=1,2,3",
        // No model name.
        "j1 d g s",
        // An unknown instance setter.
        "j1 d g s jm w=1u",
        // A fourth terminal.
        "j1 d g s b jm",
    ] {
        let error = circuit(&format!("{body}\n.model jm njf\nv1 d 0 1"))
            .err()
            .unwrap_or_else(|| panic!("{body}: accepted"));
        assert!(
            matches!(
                error,
                SpiceError::Parse { .. }
                    | SpiceError::NotYetPorted { .. }
                    | SpiceError::Unsupported { .. }
            ),
            "{body}: {error}"
        );
    }
}

#[test]
fn level_selection_and_model_validation_are_explicit() {
    let base = "vd d 0 1\nvg g 0 0\nj1 d g 0 jm\n";
    assert!(circuit(&format!("{base}.model jm njf level=1")).is_ok());
    // inpdomod.c: level 0 is JFET level 1 too.
    assert!(circuit(&format!("{base}.model jm njf level=0")).is_ok());
    // Level 2 is the Parker-Skellern JFET2 (tests/jfet2.rs).
    assert!(circuit(&format!("{base}.model jm njf level=2")).is_ok());
    let level3 = circuit(&format!("{base}.model jm pjf level=3")).unwrap_err();
    assert!(level3.is_not_yet_ported(), "{level3}");
    for (model, what) in [
        ("njf(foo=1)", "unknown setter"),
        ("njf(fc=0.96)", "FC beyond jfettemp.c's clamp"),
        ("njf(is=0)", "nonpositive IS"),
        ("njf(pb=-2 vto=-2)", "nonpositive PB"),
        ("njf(pb=1 vto=1 b=0.5)", "PB equal to VTO (bFac)"),
    ] {
        assert!(
            circuit(&format!("{base}.model jm {model}")).is_err(),
            "{what}: {model}"
        );
    }
    // A wrong family for the J designator.
    assert!(circuit(&format!("{base}.model jm nmos")).is_err());
}

#[test]
fn regions_of_both_polarities_follow_the_square_law() {
    // VTO is negative for both polarities (it applies in the normalized
    // `type * v` frame of jfetload.c). B = 1 reduces the Sydney formulation to Shichman-Hodges; the gate
    // diodes are reverse biased, so the drain current is the channel current
    // minus the gate-drain diode current (-IS + gmin vgd).
    let (beta, lambda, vto) = (1.2e-3, 0.02, -2.);
    for (vgs, vds) in [(-3., 2.), (-1., 0.5), (-1., 3.), (0., 1.), (0., 4.)] {
        for (family, pol) in [("njf", 1.), ("pjf", -1.)] {
            let body = format!(
                "vd d 0 {}\nvg g 0 {}\nj1 d g 0 jm\n\
                 .model jm {family}(vto={vto} beta={beta} lambda={lambda})",
                pol * vds,
                pol * vgs,
            );
            let mut c = circuit(&body).unwrap();
            let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]);
            let leakage = oracle_math::add_product(-1e-14, GMIN, vgs - vds);
            let expected = square_law(beta, lambda, vto, vgs, vds) - leakage;
            // i(vd) is the current into the source's + terminal: minus the
            // drain current.
            close(
                -pol * value(&plot, "i(vd)", 0).unwrap(),
                expected,
                1e-9,
                1e-15,
            )
            .unwrap();
        }
    }
}

#[test]
fn inverse_mode_mirrors_the_normal_mode_current() {
    // Exchanging drain and source reverses the channel current exactly
    // (`jfetload.c`'s inverse branch, including the B tail and LAMBDA).
    let model = ".model jm njf(vto=-2 beta=1m lambda=0.05 b=0.7)";
    let forward = format!("vd d 0 1.5\nvg g 0 -0.5\nj1 d g 0 jm\n{model}");
    // The same bias with the drain and source terminals exchanged: the
    // device sees vds = -1.5, vgd = -0.5 and conducts from source to drain.
    let reverse = format!("vd d 0 1.5\nvg g 0 -0.5\nj1 0 g d jm\n{model}");
    let mut c = circuit(&forward).unwrap();
    let normal = -value(&run(&mut c, AnalysisKind::OperatingPoint, &[]), "i(vd)", 0).unwrap();
    let mut c = circuit(&reverse).unwrap();
    let inverse = -value(&run(&mut c, AnalysisKind::OperatingPoint, &[]), "i(vd)", 0).unwrap();
    close(inverse, normal, 1e-12, 1e-18).unwrap();
    // Sydney B tail: (1-B)/(PB-VTO) = 0.1, saturation cpart vgst^2 (B + bFac vgst).
    let vgst: f64 = 1.5;
    let expected = 1e-3
        * (oracle_math::add_product(1., 0.05, 1.5))
        * vgst
        * vgst
        * (oracle_math::add_product(0.7, 0.1, vgst));
    close(
        normal,
        oracle_math::add_product(expected + 1e-14, GMIN, 2.),
        1e-9,
        1e-15,
    )
    .unwrap();
}

#[test]
fn series_resistance_creates_source_then_drain_internal_nodes() {
    let c = circuit(
        "vd d 0 3\nvg g 0 0\nj1 d g 0 jm 2\n.model jm njf(rd=40 rs=30)\nj2 d g 0 jn\n.model jn njf",
    )
    .unwrap();
    let source = c.nodes().get("j1#source").expect("source prime");
    let drain = c.nodes().get("j1#drain").expect("drain prime");
    assert!(source < drain, "jfetset.c creates the source node first");
    for node in [source, drain] {
        assert_eq!(c.nodes().node(node).unwrap().kind, NodeKind::Internal);
    }
    assert!(c.nodes().get("j2#source").is_none() && c.nodes().get("j2#drain").is_none());
}

#[test]
fn the_dc_jacobian_matches_finite_differences_over_a_bias_grid() {
    let model = "jm njf(vto=-2 beta=1.2m lambda=0.03 rd=20 rs=15 is=1e-14 n=1.1 b=0.7)";
    let pmodel = "jm pjf(vto=-1.5 beta=0.8m lambda=0.02 b=1.3 rs=10 tcv=1m)";
    let bodies = mos_jfet::mirrored_bias_decks(
        &[
            (3., -1.),   // saturation
            (0.4, -0.5), // linear
            (-0.6, -1.), // inverse linear
            (-3., -2.5), // inverse saturation (gate relative to drain)
            (1., -2.6),  // cutoff
            (0.2, 0.55), // forward-biased gate
        ],
        |vd, vg| format!("vd d 0 {vd}\nvg g 0 {vg}\nj1 d g 0 jm 1.5 m=2 temp=70\n.model {model}"),
        |vd, vg| {
            format!(
                "vd d 0 {}\nvg g 0 {}\nj1 d g 0 jm dtemp=-15\n.model {pmodel}",
                -vd, -vg
            )
        },
    );
    for body in bodies {
        let c = circuit(&body).unwrap();
        mos_jfet::check_dc_jacobian(
            &c,
            &body,
            1e-6,
            1e-10,
            mos_jfet::JacobianMatrices::SmallSignalAndNewton,
            |_| false,
        )
        .unwrap();
    }
}

#[test]
fn ac_capacitance_is_the_gate_depletion_charge_derivative() {
    // jfetload.c: q = 2 PB C0 (1 - sqrt(1 - v/PB)) below FC*PB, C = C0/sqrt(...).
    let body = "vd d 0 5\nvg g 0 -1\nj1 d g 0 jm m=2\n\
                .model jm njf(vto=-3 beta=1m cgs=2p cgd=1p pb=0.8)";
    let c = circuit(body).unwrap();
    let context = ModelContext::default();
    let solved = ngspice_rs::analysis::bias::solve_dc(
        &c,
        &context,
        &ngspice_rs::analysis::newton::NewtonOptions::default(),
        &[],
        None,
        None,
    )
    .unwrap();
    let system = c.small_signal_system(&context, &solved.values).unwrap();
    let g = c.unknowns().node_row(c.nodes().get("g").unwrap()).unwrap();
    let d = c.unknowns().node_row(c.nodes().get("d").unwrap()).unwrap();
    let cgs = 2e-12 / (1f64 + 1. / 0.8).sqrt();
    let cgd = 1e-12 / (1f64 + 6. / 0.8).sqrt();
    close(entry(&system.e, g, g), 2. * (cgs + cgd), 1e-12, 0.).unwrap();
    close(entry(&system.e, g, d), -2. * cgd, 1e-12, 0.).unwrap();
}

#[test]
fn bias_observations_follow_jfetask() {
    // Saturation with B = 1: gm = 2 beta (1 + lambda vds) vgst, gds = lambda
    // beta vgst^2, both times m; PJF currents are reported normalized.
    for (family, pol) in [("njf", 1.), ("pjf", -1.)] {
        let body = format!(
            "vd d 0 {}\nvg g 0 {}\nj1 d g 0 jm 3 m=2\n\
             .model jm {family}(vto=-2 beta=1m lambda=0.02)\n\
             .dc vd {} {} {}",
            pol * 4.,
            pol * -0.5,
            pol * 4.,
            pol * 5.,
            pol * 1.,
        );
        let netlist = deck(&body).unwrap();
        let mut c = Circuit::from_netlist(&netlist).unwrap();
        c.set_observations(&[
            "@j1[gm]".into(),
            "@j1[gds]".into(),
            "@j1[id]".into(),
            "@j1[ig]".into(),
            "@j1[is]".into(),
            "@j1[vgs]".into(),
            "@j1[vgd]".into(),
            "@j1[area]".into(),
        ])
        .unwrap();
        let plot = run(
            &mut c,
            AnalysisKind::DcSweep,
            &[
                "vd",
                &format!("{}", pol * 4.),
                &format!("{}", pol * 5.),
                &format!("{}", pol * 1.),
            ],
        );
        let (beta, lambda, vgst, m, area) = (1e-3, 0.02, 1.5, 2., 3.);
        for (point, vds) in [(0, 4.), (1, 5.)] {
            close(
                value(&plot, "@j1[gm]", point).unwrap(),
                m * 2. * area * beta * (oracle_math::add_product(1., lambda, vds)) * vgst,
                1e-9,
                0.,
            )
            .unwrap();
            close(
                value(&plot, "@j1[gds]", point).unwrap(),
                m * lambda * area * beta * vgst * vgst,
                1e-9,
                1e-15,
            )
            .unwrap();
            let id = value(&plot, "@j1[id]", point).unwrap();
            close(
                id,
                -pol * value(&plot, "i(vd)", point).unwrap(),
                1e-9,
                1e-18,
            )
            .unwrap();
            assert!(id > 0., "{family}: normalized drain current {id}");
            close(
                value(&plot, "@j1[is]", point).unwrap(),
                -(id + value(&plot, "@j1[ig]", point).unwrap()),
                1e-9,
                1e-18,
            )
            .unwrap();
            close(value(&plot, "@j1[vgs]", point).unwrap(), -0.5, 1e-12, 0.).unwrap();
            close(
                value(&plot, "@j1[vgd]", point).unwrap(),
                -0.5 - vds,
                1e-12,
                0.,
            )
            .unwrap();
            close(
                value(&plot, "@j1[area]", point).unwrap(),
                m * area,
                1e-12,
                0.,
            )
            .unwrap();
        }
    }
}

#[test]
fn noise_distortion_and_sensitivity_are_refused_explicitly() {
    let body = "vd d 0 5\nvg g 0 dc -1 ac 1\nrl d o 1k\nvo o 0 0\nj1 d g 0 jm\n.model jm njf";
    let mut c = circuit(body).unwrap();
    let noise =
        AnalysisInput::with_arguments(AnalysisKind::Noise, ["v(d)", "vg", "dec", "2", "1k", "10k"])
            .resolve()
            .and_then(|plan| plan.run(&mut c, &AnalysisContext::default()));
    let error = noise.unwrap_err();
    assert!(error.is_not_yet_ported(), "{error}");
    assert!(error.to_string().contains("jfetnoi.c"), "{error}");
    let mut c = circuit(&body.replace("ac 1", "distof1 1")).unwrap();
    let disto = AnalysisInput::with_arguments(AnalysisKind::Distortion, ["dec", "2", "1k", "10k"])
        .resolve()
        .and_then(|plan| plan.run(&mut c, &AnalysisContext::default()));
    assert!(disto.unwrap_err().is_not_yet_ported());
    // `.sens` through the production front end (C: `cktsens.c`) is ported
    // (#164): the enumerated list is `jfet.c`'s tables, not the card's.
    let netlist = deck(&format!("{body}\n.sens v(o)")).unwrap();
    let config = ngspice_rs::analysis::RunConfig::from_netlist(&netlist).unwrap();
    let request = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut c = config.circuit(&netlist).unwrap();
    let plot = request.run(&mut c, &config.context()).unwrap();
    let names: Vec<&str> = plot
        .variables()
        .iter()
        .map(|variable| variable.name.as_str())
        .filter(|name| name.starts_with("v(j1"))
        .collect();
    // 20 model setters (`vto` is the redundant `vt0` alias) + 4 instance ones.
    assert_eq!(names.len(), 24, "{names:?}");
    assert!(names.contains(&"v(j1:vt0)"), "{names:?}");
    assert!(!names.contains(&"v(j1:vto)"), "{names:?}");
    assert!(names.contains(&"v(j1_area)"), "{names:?}");
}

#[test]
fn transient_gate_charge_drives_the_source_follower() {
    // A step on the gate of a follower charges CGS through RG: the gate
    // settles to the source level with a finite delay, and the charge state
    // is consumed by the trapezoidal integrator without error.
    {
        let body = "vdd vdd 0 10\nvin in 0 pulse(-1 1 10n 1n 1n 2u 4u)\nrg in g 20k\n\
             j1 vdd g s jm\nrs s 0 2k\n.model jm njf(vto=-2 beta=1m cgs=5p cgd=2p)";
        let mut c = circuit(body).unwrap();
        let plot = run(&mut c, AnalysisKind::Transient, &["5n", "1.5u"]);
        let last = plot.point_count() - 1;
        // Settled: the source follows the gate within a volt (vgs > vto).
        let (g, s) = (
            value(&plot, "v(g)", last).unwrap(),
            value(&plot, "v(s)", last).unwrap(),
        );
        close(g, 1., 1e-3, 1e-3).unwrap();
        assert!(s > 1. && s - g < 2., "{g} {s}");
    }
}

#[test]
fn off_instances_reach_the_c_operating_point() {
    // jfetload.c keeps a held `off` load nonconvergent through MODEINITFIX,
    // so C (built with -ffp-contract=off) finds this point only through
    // OPtran after every continuation fails. The port's held-off rule
    // reaches the same point without optran.c. C values, `print all` with
    // `numdgt=17`; the two paths round differently.
    let mut c = circuit(
        "vdd d 0 5\nvg g 0 -0.5\nrd d dd 1k\nj1 dd g 0 jn off\nj2 d g2 0 jp 2 off\n\
         rg g2 0 1meg\n.model jn njf(vto=-2 beta=1m rd=10 rs=10)\n\
         .model jp njf(level=2 vto=-2 beta=1m)",
    )
    .unwrap();
    let plot = run(&mut c, AnalysisKind::OperatingPoint, &[]);
    for (name, expected) in [
        ("v(dd)", 2.815_070_490_181_647),
        ("v(g2)", 5.019_986_077_956_033e-6),
        ("i(vdd)", -1.017_141_964_021_33e-2),
        ("i(vg)", 3.835_068_846_896_077e-12),
    ] {
        close(value(&plot, name, 0).unwrap(), expected, 1e-8, 1e-18).unwrap();
    }
}

#[test]
fn decks_round_trip_through_the_writer() {
    let netlist = deck(
        "j1 d g s jm 2 off ic=1,-0.5 m=3 temp=40\nj2 d g s jp ic-vds=0.2 dtemp=3\n\
         .model jm njf(vto=-2 beta=1m pjf njf)\n.model jp pjf(level=1 rs=10)",
    )
    .unwrap();
    let written = write_netlist(&netlist).unwrap();
    let again = deck(
        written
            .lines()
            .skip(1)
            .filter(|l| *l != ".end")
            .collect::<Vec<_>>()
            .join("\n")
            .as_str(),
    )
    .unwrap();
    assert_eq!(write_netlist(&again).unwrap(), written, "{written}");
}

/// A zero model RD/RS aliases the external and prime nodes. Perturbing the
/// resistance in the sensitivity replay cannot create an electrical edge.
#[test]
fn gate_device_alias_series_parameters_remain_unobservable() {
    for (designator, model) in [
        ("j", "njf level=1"),
        ("j", "njf level=2"),
        ("z", "nmf level=1"),
    ] {
        let card = format!(
            "vds 1 0 dc 1.5\nvis 1 2 dc 0\nvg 3 0 dc 0.5\n\
             {designator}1 2 3 0 gm area=2\n.model gm {model} rd=0 rs=0\n\
             .sens i(vis)"
        );
        let netlist = deck(&card).unwrap();
        let config = RunConfig::from_netlist(&netlist).unwrap();
        let request = config.plan_for(&netlist.analyses[0]).unwrap();
        let mut c = config.circuit(&netlist).unwrap();
        let plot = request.run(&mut c, &config.context()).unwrap();
        for field in ["rd", "rs"] {
            let column = format!("v({designator}1:{field})");
            assert_eq!(value(&plot, &column, 0).unwrap(), 0., "{model} {column}");
        }
    }
}

#[test]
fn physical_derivative_array_preserves_gate_charge_and_channel_kcl() -> Result<(), SpiceError> {
    use ngspice_rs::netlist::Parser;
    use ngspice_rs::netlist::source::parse_deck_text;
    use std::path::Path;
    // Drive both junctions through a smooth ramp in the linear and
    // saturation regions, including exchanged drain/source and polarity.
    for polarity in [1., -1.] {
        let model = if polarity > 0. { "njf" } else { "pjf" };
        for drain in [0.4, 2.4, -0.4] {
            for method in ["gear", "trap"] {
                let initial = -0.7;
                let rate: f64 = 100.;
                let end = oracle_math::add_product(initial, 1e-3, rate);
                let body = format!(
                    "JFET analytic derivative KCL\nvd d 0 {}\nvg g 0 PWL(0 {} 1m {})\nj1 d g 0 jm area=2 m=3\n.model jm {model}(vto=-2 beta=1m lambda=0.02 b=1 is=1e-15 n=10 cgs=20p cgd=30p pb=0.8)\nb1 first 0 v=1m*ddt(v(g))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1n\n.tran 1u 20u 0 1u uic\n.end\n",
                    polarity * drain,
                    polarity * initial,
                    polarity * end
                );
                let netlist = Parser::new()
                    .parse_deck(&parse_deck_text(Path::new("jfet-germ.cir"), &body))?;
                let config = RunConfig::from_netlist(&netlist)?;
                let mut c = config.circuit(&netlist)?;
                c.set_observations(&["@j1[i]".into()])?;
                let p = config
                    .plan_for(&netlist.analyses[0])?
                    .run(&mut c, &config.context())?;
                let vt = 10. * (1.380_648_52e-23 / 1.602_176_620_8e-19) * 300.15;
                for i in 0..p.point_count() {
                    let t = value(&p, "time", i).unwrap();
                    let vgs = rate.mul_add(t, initial);
                    let vgd = vgs - drain;
                    // Independent scalar reference: square-law channel and
                    // two depletion capacitors, each with its own charge.
                    let gate_current = |v: f64, cap: f64| {
                        let junction = if v < -3. * vt {
                            -2e-15 * (1. + (3. * vt / (std::f64::consts::E * v)).powi(3))
                        } else {
                            2e-15 * (v / vt).exp_m1()
                        };
                        oracle_math::add_product(junction, GMIN, v)
                            + rate * 2. * cap / (1. - v / 0.8).sqrt()
                    };
                    let sign: f64 = if drain >= 0. { 1. } else { -1. };
                    let active = if drain >= 0. { vgs } else { vgd };
                    let channel = sign * square_law(2e-3, 0.02, -2., active, drain.abs());
                    let gd = gate_current(vgd, 30e-12);
                    let gs = gate_current(vgs, 20e-12);
                    close(
                        value(&p, "@j1[i]", i).unwrap(),
                        -value(&p, "i(vd)", i).unwrap(),
                        1e-8,
                        1e-14,
                    )
                    .unwrap();
                    close(
                        value(&p, "v(first)", i).unwrap(),
                        polarity * rate * 1e-3,
                        1e-8,
                        1e-10,
                    )
                    .unwrap();
                    close(value(&p, "v(out)", i).unwrap(), 0., 0., 1e-9).unwrap();
                    close(
                        value(&p, "i(vd)", i).unwrap(),
                        -3. * polarity * (channel - gd),
                        1e-6,
                        1e-12,
                    )
                    .unwrap();
                    close(
                        value(&p, "i(vg)", i).unwrap(),
                        -3. * polarity * (gs + gd),
                        1e-5,
                        1e-14,
                    )
                    .unwrap();
                }
            }
        }
    }
    Ok(())
}

#[test]
fn physical_taylor_matches_scalar_dae_for_doping_tail_and_series_nodes() -> Result<(), SpiceError> {
    use ngspice_rs::devices::{Limit, TransientTiming};
    use ngspice_rs::maths::Vector;
    for family in ["njf", "pjf"] {
        let polarity = if family == "njf" { 1. } else { -1. };
        let mut c = circuit(&format!(
            "j1 d g s jm area=2 m=3\n.model jm {family}(vto=-2 beta=1m b=0.6 lambda=0.02 rd=7 rs=3 is=1p n=2 cgs=20p cgd=30p pb=0.8)"
        ))?;
        c.finalize()?;
        let prepared = c.prepare_run();
        let mut dae = prepared.prepare_physical_dae(
            &ModelContext::default(),
            TransientTiming::new(1e-6, 1e-3, 1e-6)?,
        )?;
        let rows =
            ["d", "g", "s", "j1#drain", "j1#source"].map(|name| mos_jfet::row(&c, name).unwrap());
        for (gate, drain) in [
            (-2.5, 0.3),
            (-0.9, 0.3),
            (-0.9, 3.),
            (-0.9, -0.5),
            (-0.9, -3.),
            (0.5, 0.2),
        ] {
            let mut state = vec![Vector::zeros(c.unknown_count()); 4];
            for (row, bias, slope) in [
                (rows[0], drain + 0.1, 0.02),
                (rows[1], gate, -0.03),
                (rows[2], -0.1, 0.04),
                (rows[3], drain, 0.05),
                (rows[4], 0., -0.01),
            ] {
                state[0].set(row, polarity * bias)?;
                state[1].set(row, polarity * slope)?;
            }
            let taylor = dae.evaluate_taylor(&state, 0., 1e-6, Limit::Right)?;
            let scalar = dae.evaluate(&state[0], 0., Limit::Right)?;
            for row in 0..c.unknown_count() {
                close(
                    taylor.residual[0].get(row).unwrap(),
                    scalar.residual.get(row).unwrap(),
                    1e-10,
                    1e-13,
                )
                .unwrap();
                close(
                    taylor.charge[0].get(row).unwrap(),
                    scalar.charge.get(row).unwrap(),
                    1e-10,
                    1e-20,
                )
                .unwrap();
                let mut current_rate = 0.;
                let mut charge_rate = 0.;
                for column in 0..c.unknown_count() {
                    let g = scalar.conductance.get(row, column);
                    let cap = scalar.capacitance.get(row, column);
                    close(taylor.conductance[0].get(row, column), g, 1e-10, 1e-13).unwrap();
                    close(taylor.capacitance[0].get(row, column), cap, 1e-10, 1e-20).unwrap();
                    current_rate += oracle_math::product(g, state[1].get(column).unwrap());
                    charge_rate += oracle_math::product(cap, state[1].get(column).unwrap());
                }
                close(
                    taylor.residual[1].get(row).unwrap(),
                    current_rate,
                    1e-10,
                    1e-13,
                )
                .unwrap();
                close(
                    taylor.charge[1].get(row).unwrap(),
                    charge_rate,
                    1e-10,
                    1e-20,
                )
                .unwrap();
            }
        }
    }
    Ok(())
}

#[test]
fn channel_cutoff_saturation_and_direction_are_physical_events() -> Result<(), SpiceError> {
    // Both gate and drain are ramped. The initial negative drain selects
    // reverse direction; the linear law must switch direction at zero.
    // Reverse cutoff is at 0.25us, direction at 0.5us. A second
    // device with fixed drain independently crosses forward cutoff
    // at 0.375us and saturation-to-linear at 0.625us.
    for method in ["gear", "trap"] {
        let n = deck(&format!(
            "vd d 0 PWL(0 -0.4 1u 0.4)\nvg g 0 PWL(0 -2.6 1u -1)\nvd2 d2 0 0.4\nj1 d g 0 jm\nj2 d2 g 0 jm\n.model jm njf(vto=-2 beta=1m lambda=0.02 b=1 is=1e-15 n=10)\nvaux aux 0 PWL(0 0 2u 2)\nb1 first 0 v=1u*ddt(v(aux))\nb2 out 0 v=1u*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1n\n.tran 50n .99u 0 50n uic"
        ))?;
        let config = RunConfig::from_netlist(&n)?;
        let mut circuit = config.circuit(&n)?;
        circuit.set_observations(&["@j1[i]".into(), "@j2[i]".into()])?;
        let plot = config
            .plan_for(&n.analyses[0])?
            .run(&mut circuit, &config.context())?;
        let mut seen = [false; 4];
        let thermal = 10. * (1.380_648_52e-23 / 1.602_176_620_8e-19) * 300.15;
        for index in 0..plot.point_count() {
            let at = |name| value(&plot, name, index).unwrap();
            let time = at("time");
            let gate = at("v(g)");
            let drain = at("v(d)");
            for (hit, expected) in seen.iter_mut().zip([0.25e-6, 0.375e-6, 0.5e-6, 0.625e-6]) {
                *hit |= (time - expected).abs() < 1e-13;
            }
            for (vds, source, observed) in [(drain, "i(vd)", "@j1[i]"), (0.4, "i(vd2)", "@j2[i]")] {
                let vgd = gate - vds;
                let junction = if vgd < -3. * thermal {
                    -1e-15 * (1. + (3. * thermal / (std::f64::consts::E * vgd)).powi(3))
                } else {
                    1e-15 * (vgd / thermal).exp_m1()
                };
                let active = if vds < 0. { vgd } else { gate };
                let channel = vds.signum() * square_law(1e-3, 0.02, -2., active, vds.abs());
                let expected = channel - GMIN.mul_add(vgd, junction);
                close(at(observed), -at(source), 1e-8, 1e-12).unwrap();
                close(at(observed), expected, 1e-6, 1e-12).unwrap();
            }
        }
        assert!(seen.into_iter().all(|hit| hit), "{method}: {seen:?}");
    }
    Ok(())
}
