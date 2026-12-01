//! Native continuous XSPICE switch qualification, including a live C DC
//! oracle and independent signed AC / transient differential checks.
use ngspice_rs::analysis::{AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::{Parser, semantic_eq, source::parse_deck_text, write_netlist};
use ngspice_rs::primitives::{AnalysisKind, Real, SpiceResult};
use std::path::Path;

fn parse(cards: &str) -> SpiceResult<ngspice_rs::netlist::ast::Netlist> {
    let text = format!("continuous switch\n{cards}\n.end\n");
    Parser::new().parse_deck(&parse_deck_text(Path::new("continuous.cir"), &text))
}

fn run(cards: &str, kind: AnalysisKind, arguments: &[&str]) -> SpiceResult<Plot> {
    let netlist = parse(cards)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    config
        .plan(AnalysisInput::with_arguments(
            kind,
            arguments.iter().copied(),
        ))?
        .run(&mut circuit, &config.context())
}

fn value(plot: &Plot, name: &str, index: usize) -> Real {
    plot.value(name, index).expect(name).re
}

fn close(label: &str, actual: Real, expected: Real, relative: Real, absolute: Real) {
    assert!(
        actual.is_finite()
            && (actual - expected).abs() <= expected.abs().mul_add(relative, absolute),
        "{label}: {actual:.17e} != {expected:.17e}"
    );
}

const MATRIX: &str = "\
Vctrl c 0 0
Vb1 p1 0 1
Vb2 p2 0 -2
Vb3 p3 0 1
Vb4 p4 0 -2
Vb5 p5 0 1
Vb6 p6 0 -2
Vb7 p7 0 1
Vb8 p8 0 -2
A1 %gd(c 0) %gd(p1 0) m1
A2 %g(c) %gd(p2 0) m2
A3 c 0 p3 0 m3
A4 %gd(c 0) %gd(p4 0) m4
A5 c p5 0 m5
A6 %vd(c 0) %gd(p6 0) m6
A7 %v(c) %gd(p7 0) m7
A8 %v(c) %gd(p8 0) m8
.model m1 pswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true r_cntl_in=100)
.model m2 pswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=true r_cntl_in=200)
.model m3 pswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=false r_cntl_in=400)
.model m4 pswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=false r_cntl_in=800)
.model m5 aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true limit=true)
.model m6 aswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=true limit=true)
.model m7 aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=false limit=true)
.model m8 aswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=false limit=true)
";

#[test]
fn continuous_dc_sweep_all_laws_threshold_directions_and_terminal_loading() -> SpiceResult<()> {
    let plot = run(
        MATRIX,
        AnalysisKind::DcSweep,
        &["vctrl", "-0.5", "4.5", ".5"],
    )?;
    assert_eq!(plot.point_count(), 11);
    for index in 0..plot.point_count() {
        let c = value(&plot, "v(c)", index);
        let t = ((c - 2.) / 2.).clamp(0., 1.);
        for (port, fraction, voltage) in [
            (1, t, 1.),
            (2, 1. - t, -2.),
            (3, t, 1.),
            (4, 1. - t, -2.),
            (5, t, 1.),
            (6, 1. - t, -2.),
            (7, t, 1.),
            (8, 1. - t, -2.),
        ] {
            let g = match port {
                1 | 2 => 100_f64.powf(fraction.powi(2) * 2_f64.mul_add(-fraction, 3.)) / 1000.,
                5 | 6 => 100_f64.powf(fraction) / 1000.,
                _ => 10_f64.mul_add(fraction, 1000. * (1. - fraction)).recip(),
            };
            let name = format!("i(vb{port})");
            close(
                &name,
                value(&plot, &name, index),
                -voltage * g,
                1e-10,
                1e-13,
            );
        }
        close(
            "control KCL",
            value(&plot, "i(vctrl)", index),
            -c * (1. / 100. + 1. / 200. + 1. / 400. + 1. / 800.),
            1e-10,
            1e-13,
        );
    }
    Ok(())
}

fn differential_deck(model: &str, c: Real, output: Real) -> String {
    let control = if model.starts_with("pswitch") {
        "%gd(c z)"
    } else {
        "%vd(c z)"
    };
    format!(
        "Vref z 0 5\nVc c z {c:.16e} ac .3\nVb p z {output:.16e} ac .7\nA1 {control} %gd(p z) m\n.model m {model}\n"
    )
}

#[test]
fn ac_is_the_signed_derivative_of_dc_current_including_clamped_regions() -> SpiceResult<()> {
    // Jointly perturb the differential control and output voltage.
    // Independent finite differences of converged DC, not an implementation
    // of the same analytic derivative formula.
    let models = [
        "pswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true r_cntl_in=100)",
        "pswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=true r_cntl_in=100)",
        "pswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=false r_cntl_in=100)",
        "pswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=false r_cntl_in=100)",
        "aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true limit=true)",
        "aswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=true limit=true)",
        "aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=false limit=true)",
        "aswitch(cntl_off=4 cntl_on=2 r_on=10 r_off=1k log=false limit=true)",
        "aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true limit=false)",
        "aswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=false limit=false)",
        "preprocess_timed_switch(ron=10 roff=1k vt=3 vh=-1 instantaneous=1 threshold_policy=1 delay_policy=2 td_on=1u td_off=1u)",
    ];
    let h = 1e-5;
    for model in models {
        for c in [1.5, 2.25, 3., 3.75, 4.5] {
            let dc = |direction: Real| {
                run(
                    &differential_deck(
                        model,
                        (direction * h).mul_add(0.3, c),
                        (direction * h).mul_add(0.7, -2.),
                    ),
                    AnalysisKind::OperatingPoint,
                    &[],
                )
            };
            let minus = dc(-1.)?;
            let plus = dc(1.)?;
            let ac = run(
                &differential_deck(model, c, -2.),
                AnalysisKind::Ac,
                &["lin", "1", "1k", "1k"],
            )?;
            for name in ["i(vb)", "i(vc)", "i(vref)"] {
                let expected = (value(&plus, name, 0) - value(&minus, name, 0)) / (2. * h);
                let actual = ac.value(name, 0).expect(name);
                close(model, actual.re, expected, 3e-7, 1e-9);
                close(name, actual.im, 0., 0., 1e-12);
            }
        }
    }
    Ok(())
}

const CURRENT_PORTS: &str = "\
Ictrl 0 x 0.4 ac 1
Vsen x y 0
Rsen y 0 1
Vcommon cm 0 5
Idiff cm ip 0.4 ac 1
Idir 0 si 0.4 ac 1
Vb1 p1 0 1
Vb2 p2 0 -2
Vb3 p3 0 1
A1 %vnam(Vsen) %gd(p1 0) model
A2 %id(ip cm) %gd(p2 0) model
A3 %i(si) %gd(p3 0) model
.model model aswitch(cntl_off=0 cntl_on=1 r_on=10 r_off=1k log=true limit=true)
";

#[test]
fn current_control_ports_and_scoped_named_branch_identity() -> SpiceResult<()> {
    let netlist = parse(CURRENT_PORTS)?;
    let written = write_netlist(&netlist)?;
    let reparsed =
        Parser::new().parse_deck(&parse_deck_text(Path::new("roundtrip.cir"), &written))?;
    assert!(semantic_eq(&netlist, &reparsed));
    let circuit = Circuit::from_netlist(&netlist)?;
    assert!(
        circuit.nodes().get("vsen").is_none(),
        "branch reference became a node"
    );
    let op = run(CURRENT_PORTS, AnalysisKind::OperatingPoint, &[])?;
    let ac = run(CURRENT_PORTS, AnalysisKind::Ac, &["lin", "1", "1k", "1k"])?;
    let g = 100_f64.powf(0.4) / 1000.;
    let derivative = g * 100_f64.ln();
    for (name, voltage) in [("i(vb1)", 1.), ("i(vb2)", -2.), ("i(vb3)", 1.)] {
        close(name, value(&op, name, 0), -voltage * g, 1e-10, 1e-13);
        close(
            name,
            value(&ac, name, 0),
            -voltage * derivative,
            1e-10,
            1e-13,
        );
    }
    close("sense current", value(&op, "i(vsen)", 0), 0.4, 1e-12, 1e-14);
    close(
        "differential current input",
        value(&op, "v(ip)", 0),
        5.,
        1e-12,
        1e-14,
    );
    close(
        "single current input",
        value(&op, "v(si)", 0),
        0.,
        0.,
        1e-14,
    );

    let scoped = "\
Vb1 p1 0 1
Vb2 p2 0 1
X1 p1 cell drive=.25
X2 p2 cell drive=.75
.subckt cell p params: drive=.5
Ictrl 0 x {drive} ac 1
Vsen x y 0
Rsen y 0 1
A1 %vnam(vsen) %gd(p 0) m
.model m aswitch(r_on=10 r_off=1k log=true limit=true)
.ends cell
";
    let op = run(scoped, AnalysisKind::OperatingPoint, &[])?;
    let ac = run(scoped, AnalysisKind::Ac, &["lin", "1", "1k", "1k"])?;
    for (name, control) in [("i(vb1)", 0.25), ("i(vb2)", 0.75)] {
        let expected = 100_f64.powf(control) / 1000.;
        close(name, value(&op, name, 0), -expected, 1e-10, 1e-13);
        close(
            name,
            value(&ac, name, 0),
            -expected * 100_f64.ln(),
            1e-10,
            1e-13,
        );
    }
    Ok(())
}

#[test]
fn transient_ramp_drives_the_physical_loaded_resistance() -> SpiceResult<()> {
    let cards = "\
Vc c 0 pwl(0 1.5 1u 1.5 3u 4.5 4u 4.5 6u 1.5)
Vb source 0 1
Rseries source out 100
A1 %gd(c 0) %gd(out 0) m
.model m pswitch(cntl_off=2 cntl_on=4 r_on=10 r_off=1k log=true r_cntl_in=200)
.options reltol=1e-8 abstol=1e-14 vntol=1e-10
";
    let plot = run(cards, AnalysisKind::Transient, &["10n", "6u", "0", "10n"])?;
    assert!(plot.point_count() > 500);
    for index in 0..plot.point_count() {
        let control = value(&plot, "v(c)", index);
        let t = ((control - 2.) / 2.).clamp(0., 1.);
        let g = 100_f64.powf(t.powi(2) * 2_f64.mul_add(-t, 3.)) / 1000.;
        let expected = 100_f64.mul_add(g, 1.).recip();
        close(
            "loaded resistance",
            value(&plot, "v(out)", index),
            expected,
            2e-6,
            1e-9,
        );
        close(
            "control input",
            value(&plot, "i(vc)", index),
            -control / 200.,
            1e-10,
            1e-13,
        );
        close(
            "output branch KCL",
            value(&plot, "i(vb)", index),
            -expected * g,
            2e-6,
            1e-11,
        );
    }
    Ok(())
}

#[test]
fn bounds_extrapolation_near_equal_thresholds_and_invalid_parameters() -> SpiceResult<()> {
    for (model, control, expected_r) in [
        ("pswitch(cntl_off=1 cntl_on=1 r_on=10 r_off=1k)", 1., 100.),
        ("pswitch(r_on=1u r_off=1e15)", 2., 1e-3),
        ("pswitch(r_on=1u r_off=1e15)", -1., 1e12),
        ("aswitch(r_on=10 r_off=1k limit=false)", -1., 1e5),
        ("aswitch(r_on=10 r_off=1k limit=false)", 2., 0.1),
        ("aswitch(r_on=10 r_off=1k log=false limit=false)", 2., 1e-9),
        (
            "aswitch(r_on=10 r_off=1k log=false limit=false)",
            -1.,
            1990.,
        ),
        ("aswitch(r_on=1u r_off=1k limit=true)", 2., 1e-3),
    ] {
        let op = run(
            &differential_deck(model, control, 1.),
            AnalysisKind::OperatingPoint,
            &[],
        )?;
        close(model, value(&op, "i(vb)", 0), -1. / expected_r, 1e-9, 1e-13);
    }
    for model in [
        "pswitch(r_cntl_in=0)",
        "pswitch(r_off=0)",
        "aswitch(cntl_off=2 cntl_on=2)",
        "aswitch(r_off=-1)",
        "aswitch(r_cntl_in=10)",
        "pswitch(limit=true)",
    ] {
        assert!(
            run(
                &differential_deck(model, 1., 1.),
                AnalysisKind::OperatingPoint,
                &[]
            )
            .is_err(),
            "{model}"
        );
    }
    for (port, model) in [
        ("%vnam(missing)", "aswitch"),
        ("%vnam(vctrl)", "pswitch"),
        ("%id(c c)", "aswitch"),
        ("%v(c)", "pswitch"),
    ] {
        let cards = format!("Vctrl c 0 1\nVb p 0 1\nA1 {port} %gd(p 0) m\n.model m {model}\n");
        assert!(
            run(&cards, AnalysisKind::OperatingPoint, &[]).is_err(),
            "{port} {model}"
        );
    }
    Ok(())
}

#[test]
#[ignore = "requires absolute NGSPICE_BIN; compares live C ngspice DC reference"]
fn native_dc_reference() -> SpiceResult<()> {
    use ngspice_conformance::ngspice::Scratch;
    use ngspice_conformance::process::{ProcessLimits, run as run_process};
    use ngspice_rs::analysis::RawFile;
    use std::fs;

    let binary = std::env::var_os("NGSPICE_BIN").expect("set absolute NGSPICE_BIN");
    assert!(Path::new(&binary).is_absolute());
    for (cards, analysis, kind, args, names) in [
        (
            MATRIX,
            "dc vctrl -0.5 4.5 .5",
            AnalysisKind::DcSweep,
            &["vctrl", "-0.5", "4.5", ".5"][..],
            &[
                "v(c)", "i(vb1)", "i(vb2)", "i(vb3)", "i(vb4)", "i(vb5)", "i(vb6)", "i(vb7)",
                "i(vb8)", "i(vctrl)",
            ][..],
        ),
        (
            CURRENT_PORTS,
            "op",
            AnalysisKind::OperatingPoint,
            &[][..],
            &[
                "i(vb1)", "i(vb2)", "i(vb3)", "i(vsen)", "v(ip)", "v(cm)", "v(si)",
            ][..],
        ),
    ] {
        let scratch = Scratch::new("c-continuous-switch").expect("scratch");
        let dir = scratch.path();
        let deck = format!(
            "c\n{cards}.control\nset filetype=ascii\nset numdgt=16\n{analysis}\nwrite result.raw\nquit\n.endc\n.end\n"
        );
        fs::write(dir.join("c.cir"), deck).expect("C deck");
        let output = run_process(&binary, dir, &["-n", "-b", "c.cir"], ProcessLimits::ORACLE)
            .expect("C run");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let raw = fs::read_to_string(dir.join("result.raw")).expect("C result");
        let reference = RawFile::parse(&raw)?.plots[0].plot.clone();
        let actual = run(cards, kind, args)?;
        assert_eq!(actual.point_count(), reference.point_count());
        for index in 0..actual.point_count() {
            for name in names {
                close(
                    name,
                    value(&actual, name, index),
                    value(&reference, name, index),
                    1e-9,
                    1e-12,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn accepted_pspice_producer_voltage_and_current_switches_execute_without_dialect_fallback()
-> SpiceResult<()> {
    use model_normalize_ngspice::{linked_source::RootKind, pspice};
    let text = br"Prepared continuous switches
Vdrive c 0 0
Rdrive c sense 1
Vsen sense 0 0
Vb1 p1 0 1
Vb2 p2 0 -2
S1 p1 0 c 0 mv
W1 p2 0 Vsen mi
.model mv VSWITCH(VON=4 VOFF=2 RON=10 ROFF=1k)
.model mi ISWITCH(ION=2 IOFF=4 RON=10 ROFF=1k)
.options GMIN=1e-5
.end
";
    let prepared = pspice::normalize_mapped(
        text,
        RootKind::Deck,
        &model_preprocess_command::WorkBudget::default(),
    )
    .map_err(|error| ngspice_rs::primitives::SpiceError::circuit(error.to_string()))?;
    assert_eq!(prepared.renamed.len(), 2);
    let native = String::from_utf8(prepared.mapped.model.bytes)
        .map_err(|error| ngspice_rs::primitives::SpiceError::circuit(error.to_string()))?;
    let netlist = Parser::new().parse_deck(&parse_deck_text(Path::new("prepared.cir"), &native))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    let plot = config
        .plan(AnalysisInput::with_arguments(
            AnalysisKind::DcSweep,
            ["vdrive", "1.5", "4.5", ".25"],
        ))?
        .run(&mut circuit, &config.context())?;
    for index in 0..plot.point_count() {
        let c = value(&plot, "v(c)", index);
        let t = ((c - 2.) / 2.).clamp(0., 1.);
        for (name, fraction, voltage) in [("i(vb1)", t, 1.), ("i(vb2)", 1. - t, -2.)] {
            let g = 100_f64.powf(fraction.powi(2) * 2_f64.mul_add(-fraction, 3.)) / 1000.;
            close(name, value(&plot, name, index), -voltage * g, 1e-9, 1e-12);
        }
        close(
            "unloaded sensing branch",
            value(&plot, "i(vsen)", index),
            c,
            1e-10,
            1e-12,
        );
        close(
            "PSpice control conductance",
            value(&plot, "i(vdrive)", index),
            -c * (1. + 1e-5),
            1e-10,
            1e-12,
        );
    }
    Ok(())
}

fn taylor_deck(model: &str, logarithmic: bool, bounded: bool, off: Real, on: Real) -> String {
    if model == "preprocess_timed_switch" {
        let (control, center) = if off < on { ("c z", 3.) } else { ("z c", -3.) };
        return format!(
            "A1 %vd({control}) %gd(p n) m\n.model m {model}(ron=10 roff=1k vt={center} vh=-1 instantaneous=1 threshold_policy=1 delay_policy=2 td_on=1u td_off=1u)"
        );
    }
    let (input, parameters) = if model == "pswitch" {
        ("gd", "r_cntl_in=200".to_owned())
    } else {
        ("vd", format!("limit={bounded}"))
    };
    format!(
        "A1 %{input}(c z) %gd(p n) m\n.model m {model}(cntl_off={off} cntl_on={on} r_on=10 r_off=1k log={logarithmic} {parameters})"
    )
}

fn reference_taylor_law(
    fraction: Real,
    width: Real,
    logarithmic: bool,
    cubic: bool,
    bounded: bool,
) -> (Real, Real) {
    let x = if bounded {
        fraction.clamp(0., 1.)
    } else {
        fraction
    };
    let flat = bounded && !(0. ..=1.).contains(&fraction);
    if logarithmic {
        let (exponent, slope) = if cubic {
            (x * x * 2_f64.mul_add(-x, 3.), 6. * x * (1. - x))
        } else {
            (x, 1.)
        };
        let resistance = 1000. * 0.01_f64.powf(exponent);
        if !bounded && resistance <= 1e-9 {
            (1e9, 0.)
        } else {
            (
                resistance.recip(),
                if flat {
                    0.
                } else {
                    -0.01_f64.ln() * slope / resistance / width
                },
            )
        }
    } else {
        let resistance = (-990_f64).mul_add(x, 1000.);
        if !bounded && resistance <= 1e-9 {
            (1e9, 0.)
        } else {
            (
                resistance.recip(),
                if flat {
                    0.
                } else {
                    990. / width / resistance / resistance
                },
            )
        }
    }
}

#[test]
fn continuous_physical_taylor_preserves_all_laws_and_one_sided_joins() -> SpiceResult<()> {
    use ngspice_rs::devices::{Limit, TransientTiming};
    use ngspice_rs::maths::Vector;
    for (model, logarithmic, cubic, bounded) in [
        ("pswitch", true, true, true),
        ("preprocess_timed_switch", true, true, true),
        ("pswitch", false, false, true),
        ("aswitch", true, false, true),
        ("aswitch", false, false, true),
        ("aswitch", true, false, false),
        ("aswitch", false, false, false),
    ] {
        for (off, on) in [(2., 4.), (4., 2.)] {
            let cards = taylor_deck(model, logarithmic, bounded, off, on);
            let netlist = parse(&cards)?;
            let config = RunConfig::from_netlist(&netlist)?;
            let circuit = config.circuit(&netlist)?;
            let rows = ["c", "z", "p", "n"].map(|name| {
                circuit
                    .unknowns()
                    .node_row(circuit.nodes().get(name).unwrap())
                    .unwrap()
            });
            let [cp, cn, positive, negative] = rows;
            let prepared = circuit.prepare_run();
            let dae = prepared.prepare_physical_dae(
                &config.context().model_context(),
                TransientTiming::new(1e-6, 1e-3, 1e-6)?,
            )?;
            let width = on - off;
            // Include the bounded joins and the unbounded floor. The
            // reference below is independent of the engine's local germs.
            let floor = if logarithmic {
                1e-12_f64.log(0.01)
            } else {
                (1e-9 - 1000.) / (10. - 1000.)
            };
            let mut fractions = vec![-0.2, 0., 0.3, 0.8, 1., 1.2];
            if !bounded {
                fractions.extend([floor - 0.01, floor + 0.01]);
            }
            for fraction in fractions {
                let mut state = vec![Vector::zeros(circuit.unknown_count()); 9];
                state[0].set(cp, fraction.mul_add(width, off) + 0.25)?;
                state[0].set(cn, 0.25)?;
                state[0].set(positive, -1.5)?;
                state[0].set(negative, 0.5)?;
                // Slow normalized control variation avoids crossing a join
                // inside either tested Taylor germ.
                let rate = if !bounded && !logarithmic && (fraction - floor).abs() < 0.02 {
                    1e-5
                } else {
                    0.002
                };
                state[1].set(cp, f64::mul_add(rate, width, 0.04))?;
                state[1].set(cn, 0.04)?;
                state[1].set(positive, 0.03)?;
                state[1].set(negative, -0.01)?;
                for (limit, tau) in [(Limit::Left, -0.1_f64), (Limit::Right, 0.1_f64)] {
                    let result = dae.evaluate_taylor(&state, 0., 1e-6, limit)?;
                    let series = |values: &[Vector], row| {
                        values.iter().rev().fold(0_f64, |sum, value| {
                            sum.mul_add(tau, value.get(row).unwrap())
                        })
                    };
                    let gradient = |row, col| {
                        result
                            .conductance
                            .iter()
                            .rev()
                            .fold(0_f64, |sum, matrix| sum.mul_add(tau, matrix.get(row, col)))
                    };
                    let fraction_at_time = rate.mul_add(tau, fraction);
                    let (conductance, slope) =
                        reference_taylor_law(fraction_at_time, width, logarithmic, cubic, bounded);
                    let voltage = 0.04_f64.mul_add(tau, -2.);
                    let expected = voltage * conductance;
                    close(
                        "output current",
                        series(&result.residual, positive),
                        expected,
                        1e-9,
                        1e-11,
                    );
                    close(
                        "negative current",
                        series(&result.residual, negative),
                        -expected,
                        1e-9,
                        1e-11,
                    );
                    close(
                        "output derivative",
                        gradient(positive, positive),
                        conductance,
                        1e-9,
                        1e-11,
                    );
                    close(
                        "output reverse derivative",
                        gradient(positive, negative),
                        -conductance,
                        1e-9,
                        1e-11,
                    );
                    close(
                        "control derivative",
                        gradient(positive, cp),
                        voltage * slope,
                        1e-8,
                        1e-11,
                    );
                    close(
                        "control reverse derivative",
                        gradient(positive, cn),
                        -voltage * slope,
                        1e-8,
                        1e-11,
                    );
                    let input_g = if model == "pswitch" { 0.005 } else { 0. };
                    let control = width.mul_add(fraction_at_time, off);
                    close(
                        "input loading",
                        series(&result.residual, cp),
                        input_g * control,
                        1e-10,
                        1e-13,
                    );
                    close(
                        "input loading derivative",
                        gradient(cp, cn),
                        -input_g,
                        1e-10,
                        1e-13,
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn derivative_arrays_follow_continuous_switches_and_current_ports() -> SpiceResult<()> {
    let cards = "\
Vctrl c 0 PWL(0 -0.5 2m 1.5)
Ictrl 0 x PWL(0 -0.5 2m 1.5)
Vsen x y 0
Rsen y 0 1
Vcommon cm 0 5
Idiff cm ip PWL(0 -0.5 2m 1.5)
Vb1 p1 0 1
Vb2 p2 0 -2
Vb3 p3 0 3
A1 %gd(c 0) %gd(p1 0) mp
A2 %id(ip cm) %gd(p2 0) ma
A3 %vnam(vsen) %gd(p3 0) ma
.model mp pswitch(cntl_off=0 cntl_on=1 r_on=10 r_off=1k log=true r_cntl_in=100)
.model ma aswitch(cntl_off=0 cntl_on=1 r_on=10 r_off=1k log=true limit=true)
B1 o1 0 v=1m*ddt(i(vb1))
B2 o2 0 v=1m*ddt(i(vb2))
B3 o3 0 v=1m*ddt(i(vb3))
R1 o1 0 1k
R2 o2 0 1k
R3 o3 0 1k
.options reltol=1e-8 vntol=1n";
    let p = run(cards, AnalysisKind::Transient, &["5u", "2m", "0", "20u"])?;
    let mut interior = 0;
    let mut exterior = 0;
    for k in 0..p.point_count() {
        let t = value(&p, "time", k);
        let x = 1000_f64.mul_add(t, -0.5);
        let z = x.clamp(0., 1.);
        let smooth = z * z * 2_f64.mul_add(-z, 3.);
        let gp = 100_f64.powf(smooth) / 1000.;
        let ga = 100_f64.powf(z) / 1000.;
        for (name, want) in [
            ("i(vb1)", -gp),
            ("i(vb2)", 2. * ga),
            ("i(vb3)", -3. * ga),
            ("i(vsen)", x),
            ("v(ip)", 5.),
        ] {
            close(name, value(&p, name, k), want, 1e-7, 1e-8);
        }
        // Exclude the exact derivative discontinuities of the exponential
        // clamps, while retaining samples on both sides of each event.
        if (x - 0.).abs() < 1e-7 || (x - 1.).abs() < 1e-7 || t == 0. || (t - 2e-3).abs() < 1e-12 {
            continue;
        }
        let active = x > 0. && x < 1.;
        let dp = if active {
            gp * 100_f64.ln() * 6. * z * (1. - z)
        } else {
            0.
        };
        let da = if active { ga * 100_f64.ln() } else { 0. };
        for (name, want) in [("v(o1)", -dp), ("v(o2)", 2. * da), ("v(o3)", -3. * da)] {
            close(name, value(&p, name, k), want, 2e-6, 1e-8);
        }
        if active {
            interior += 1;
        } else {
            exterior += 1;
        }
    }
    assert!(interior > 10 && exterior > 10);
    Ok(())
}
