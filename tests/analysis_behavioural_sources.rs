//! Behavioural sources through the production analyses (GitHub #79):
//! analytic OP/DC/AC/transient results, `temper` in a temperature sweep,
//! large exact steps that Newton must not damp, and explicit failures.
//!
//! The C goldens `bsource_op`, `bsource_dc`, `bsource_ac`, `bsource_tran`,
//! `evalue_op`, `gtable_dc` and `epoly_dc` are compared by
//! `cargo xtask golden verify`.

use ngspice_conformance::arithmetic as oracle_math;

use std::path::Path;

use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, Plot};
use ngspice_rs::devices::Circuit;
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};

fn circuit(body: &str) -> SpiceResult<Circuit> {
    let netlist = Parser::new().parse_deck(&parse_deck_text(
        Path::new("behavioural.cir"),
        &format!("behavioural\n{body}\n.end\n"),
    ))?;
    Circuit::from_netlist(&netlist)
}

fn run(body: &str, kind: AnalysisKind, args: &[&str]) -> SpiceResult<Plot> {
    AnalysisInput::with_arguments(kind, args.iter().copied())
        .resolve()
        .and_then(|plan| plan.run(&mut circuit(body)?, &AnalysisContext::default()))
}

fn value(plot: &Plot, name: &str, point: usize) -> f64 {
    plot.value(name, point)
        .unwrap_or_else(|| panic!("no {name}"))
        .re
}

fn close(got: f64, want: f64, relative: f64) {
    assert!(
        (got - want).abs() <= oracle_math::product_add(relative, want.abs(), 1e-12),
        "{got} != {want}"
    );
}

#[test]
fn a_nonlinear_operating_point_satisfies_the_device_equations() {
    // A diode-like B current from a 1 V source through 1k: the solved node
    // must satisfy KCL with the exponential (to Newton tolerance).
    let deck = "vin in 0 dc 1\nr1 in a 1k\nb1 a 0 i=1e-14*(exp(v(a)/0.025852)-1)";
    let kcl = |a: f64| {
        oracle_math::sub_product((1. - a) / 1e3, 1e-14, oracle_math::exp_delta(a / 0.025_852))
    };
    // ngspice's NIiter defaults (reltol 1e-3, vntol 1e-6) stop once the
    // update is within tolerance and return the iterate the last load used
    // (CKTrhsOld). C ngspice (SPARSE) gives v(a) = 0.6291468590192147 for
    // this deck, bit-identical to the port, with a KCL residual of
    // -2.16e-12 A, i.e. 5.8e-9 of the 3.7e-4 A branch current.
    let plot = run(deck, AnalysisKind::OperatingPoint, &[]).unwrap();
    let a = value(&plot, "v(a)", 0);
    close(a, 0.629_146_859_019_214_7, 1e-13);
    assert!(
        kcl(a).abs() < 1e-11,
        "KCL residual {} at v(a) = {a}",
        kcl(a)
    );
    // Requesting tighter Newton tolerances solves the law exactly.
    let plot = run(
        deck,
        AnalysisKind::OperatingPoint,
        &["rtol=1e-9", "vntol=1e-12"],
    )
    .unwrap();
    let a = value(&plot, "v(a)", 0);
    assert!(
        kcl(a).abs() < 1e-15,
        "KCL residual {} at v(a) = {a}",
        kcl(a)
    );
    assert!(a > 0.5 && a < 0.8, "{a}");
}

#[test]
fn large_exact_outputs_are_not_damped_to_small_steps() {
    // C applies no limiting to B sources: a 1000x gain on 5 V gives 5 kV in
    // one Newton step instead of thousands of 0.2 V steps, also next to a
    // junction (whose own node stays damped).
    let plot = run(
        "vin in 0 dc 5\nrin in 0 1k\nb1 o 0 v=1000*v(in)\nr1 o 0 1k\n\
         e1 o2 0 value={-20*v(in)}\nr2 o2 0 1k\nd1 o3 0 dmod\nr3 o 3 1meg\nr4 3 o3 1k\n\
         .model dmod d",
        AnalysisKind::OperatingPoint,
        &[],
    )
    .unwrap();
    close(value(&plot, "v(o)", 0), 5000., 1e-12);
    close(value(&plot, "v(o2)", 0), -100., 1e-12);
    // b1 also feeds 1 meg + 1k into the forward-biased diode.
    let diode = value(&plot, "v(o3)", 0);
    assert!(diode > 0.5 && diode < 0.9, "{diode}");
    close(
        value(&plot, "i(b1)", 0),
        -(5. + (5000. - diode) / 1.001e6),
        1e-9,
    );
}

#[test]
fn dc_sweeps_follow_the_expression_and_temper() {
    let plot = run(
        "vin in 0 dc 0\nrin in 0 1k\nb1 o 0 v=v(in)^2 + 2*v(in) - 1\nr1 o 0 1k",
        AnalysisKind::DcSweep,
        &["vin", "-2", "2", "0.5"],
    )
    .unwrap();
    for point in 0..plot.point_count() {
        let x = oracle_math::add_product(
            -2.,
            0.5,
            oracle_math::exact_integer(point).expect("reference integer fits binary64"),
        );
        close(
            value(&plot, "v(o)", point),
            oracle_math::product_add(x, x, 2. * x) - 1.,
            1e-9,
        );
    }
    // `temper` is the circuit temperature in Celsius; tc1 uses T - 27 C.
    let plot = run(
        "b1 o 0 v=temper\nr1 o 0 1k\nb2 p 0 v=1 tc1=0.01\nr2 p 0 1k",
        AnalysisKind::DcSweep,
        &["temp", "-23", "77", "50"],
    )
    .unwrap();
    for (point, temperature) in [-23., 27., 77.].into_iter().enumerate() {
        close(value(&plot, "v(o)", point), temperature, 1e-12);
        close(
            value(&plot, "v(p)", point),
            oracle_math::add_product(1., 0.01, temperature - 27.),
            1e-12,
        );
    }
}

#[test]
fn ac_uses_the_bias_point_derivative() {
    let plot = run(
        "vin in 0 dc 0.5 ac 1\nrin in 0 1k\nb1 o 0 v=3*v(in)^2 + i(vin)*1k\nr1 o 0 1k\n\
         b2 0 p i=2m*exp(v(in))\nr2 p 0 1k\nc2 p 0 1u",
        AnalysisKind::Ac,
        &["dec", "2", "10", "1k"],
    )
    .unwrap();
    for point in 0..plot.point_count() {
        // d/dv(in) of 3 v^2 is 3, and the AC current of vin is -1 mA.
        let o = plot.value("v(o)", point).unwrap();
        close(o.re, 3. - 1., 1e-12);
        assert!(o.im.abs() < 1e-12);
        let f = value(&plot, "frequency", point);
        let omega = 2. * std::f64::consts::PI * f;
        let g = 2e-3 * 0.5_f64.exp();
        // g into 1k || 1 uF.
        let admittance = ngspice_rs::primitives::Complex::new(1e-3, omega * 1e-6);
        let want = ngspice_rs::primitives::Complex::new(g, 0.) / admittance;
        let p = plot.value("v(p)", point).unwrap();
        assert!(
            (p - want).magnitude() <= 1e-10 * want.magnitude(),
            "{p} {want}"
        );
    }
}

#[test]
fn hertz_re_solves_the_operating_point_at_every_ac_frequency() {
    // acan.c (CKTvarHertz): the bias, and so the linearisation, follows the
    // frequency. d/dv(in) of v(in)^2 hertz is 2 v(in) hertz = f at 0.5 V;
    // hertz is 0 in the operating point.
    let body = "vin in 0 dc 0.5 ac 1\nrin in 0 1k\nb1 o 0 v=v(in)^2*hertz + hertz/1k\nr1 o 0 1k";
    let plot = run(body, AnalysisKind::Ac, &["lin", "3", "100", "300"]).unwrap();
    for point in 0..3 {
        let f = value(&plot, "frequency", point);
        close(value(&plot, "v(o)", point), f, 1e-12);
    }
    let op = run(body, AnalysisKind::OperatingPoint, &[]).unwrap();
    close(value(&op, "v(o)", 0), 0., 1e-12);
}

#[test]
fn transient_time_functions_are_evaluated_at_each_accepted_time() {
    let plot = run(
        "b1 o 0 v=sin(2*pi*1k*time) + pwl(time, 0, 0, 0.5m, 1, 1m, 0)\nr1 o 0 1k\n\
         b2 0 p i=1m*v(o)^2\nr2 p 0 1k",
        AnalysisKind::Transient,
        &["10u", "1m"],
    )
    .unwrap();
    assert!(plot.point_count() > 50);
    for point in 0..plot.point_count() {
        let t = value(&plot, "time", point);
        let pwl = if t <= 0.5e-3 {
            t / 0.5e-3
        } else {
            (1e-3 - t) / 0.5e-3
        };
        let o = (2. * std::f64::consts::PI * 1e3 * t).sin() + pwl;
        close(value(&plot, "v(o)", point), o, 1e-9);
        // b2 reads v(o) of the iterate its load used: NIiter returns that
        // iterate (CKTrhsOld) once successive iterates agree within vntol, so
        // v(p) may lag one pass by NIconvTest's tolerance, reltol |v| +
        // vntol (1e-3, 1e-6 V), as in ngspice.
        let p = value(&plot, "v(p)", point);
        assert!(
            (oracle_math::sub_product(p, o, o)).abs()
                <= oracle_math::product_add(1e-3, o * o, 1e-6),
            "{p} != {}",
            o * o
        );
    }
}

#[test]
fn singular_slopes_at_the_zero_start_converge_in_every_analysis() {
    // At the 0 V Newton start 1/x, sqrt, log and division have C's ~1e32
    // PTdivide-fudge slopes and log() is -1e99; the first linearisation is
    // well posed but needs the balanced, refined fallback solve (#79).
    let body = "vin in 0 dc 2 ac 1\nrin in 0 1k\n\
                b1 o1 0 v=1/v(in)\nr1 o1 0 1k\n\
                b2 o2 0 v=sqrt(v(in))\nr2 o2 0 1k\n\
                b3 o3 0 v=log(v(in))\nr3 o3 0 1k\n\
                b4 o4 0 v=2/v(in,0)\nr4 o4 0 1k\n\
                b5 0 o5 i=1m*log10(v(in))\nr5 o5 0 1k";
    let expected = |v: f64| [1. / v, v.sqrt(), v.ln(), 2. / v, v.log10()];
    let check = |plot: &Plot, point: usize, v: f64| {
        for (index, want) in expected(v).into_iter().enumerate() {
            close(
                value(plot, &format!("v(o{})", index + 1), point),
                want,
                1e-12,
            );
        }
    };
    check(
        &run(body, AnalysisKind::OperatingPoint, &[]).unwrap(),
        0,
        2.,
    );
    let dc = run(body, AnalysisKind::DcSweep, &["vin", "0.5", "3", "0.5"]).unwrap();
    for point in 0..dc.point_count() {
        check(&dc, point, value(&dc, "v(in)", point));
    }
    let tran = run(body, AnalysisKind::Transient, &["1u", "10u"]).unwrap();
    check(&tran, 0, 2.);
    let ac = run(body, AnalysisKind::Ac, &["dec", "1", "1", "10"]).unwrap();
    // d/dv of 1/v, sqrt v, ln v and 2/v at 2 V.
    close(value(&ac, "v(o1)", 0), -0.25, 1e-12);
    close(value(&ac, "v(o2)", 0), 0.5 / 2_f64.sqrt(), 1e-12);
    close(value(&ac, "v(o3)", 0), 0.5, 1e-12);
    close(value(&ac, "v(o4)", 0), -0.5, 1e-12);
}

#[test]
fn infinite_slopes_at_the_zero_start_name_the_offending_derivative() {
    // The positive-side slope of v(in)^0.5 is infinite at zero. C loads it and
    // carries a NaN iterate; the port stops naming the derivative node and
    // its arguments.
    let error = run(
        "vin in 0 dc 2\nrin in 0 1k\nb1 o 0 v=v(in)^0.5\nr1 o 0 1k",
        AnalysisKind::OperatingPoint,
        &[],
    )
    .unwrap_err();
    assert!(
        error
            .to_string()
            .contains("0, 0.5 out of range for pow_base_slope()"),
        "{error}"
    );
}

#[test]
fn evaluation_failures_stop_the_analysis_with_the_function_name() {
    let error = run(
        "vin in 0 dc -1\nrin in 0 1k\nb1 o 0 v=sqrt(v(in) + 0.5)\nr1 o 0 1k",
        AnalysisKind::OperatingPoint,
        &[],
    )
    .unwrap_err();
    assert!(error.to_string().contains("sqrt"), "{error}");
}

#[test]
fn table_and_poly_forms_simulate_through_the_lowered_devices() {
    // The XSPICE pwl map is flat outside the table and linear between
    // corners; the POLY(1) source is c0 + c1 x + c2 x^2.
    let plot = run(
        "vin in 0 dc 0.25\nrin in 0 1k\ne1 o 0 table {v(in)} = (0,0) (1,2) (2,3)\nr1 o 0 1k\n\
         e2 p 0 poly(1) in 0 1 2 4\nr2 p 0 1k\ng1 0 q in 0 0 1m 1m m=2\nr3 q 0 1k",
        AnalysisKind::OperatingPoint,
        &[],
    )
    .unwrap();
    close(value(&plot, "v(o)", 0), 0.5, 1e-12);
    close(value(&plot, "v(p)", 0), 1. + 0.5 + 0.25, 1e-12);
    close(
        value(&plot, "v(q)", 0),
        2. * (0.25e-3 + 0.0625e-3) * 1e3,
        1e-12,
    );
    close(value(&plot, "v(e1_int2)", 0), 0.25, 1e-12);
    assert!(plot.variable_index("i(ae1)").is_some());
    assert!(plot.variable_index("i(e2)").is_some());
}

#[test]
fn resolved_current_probes_share_one_physical_measurement_across_laws() -> SpiceResult<()> {
    let body = ".func sense(x) {i(r1)*x}\nvin in 0 dc 2 ac 1\nr1 in 0 1k\nb1 out 0 v=max(0,sense(1000))\nb2 other 0 v=1000*i(r1)\nr2 in 0 r={1000*(1+sense(1000))}\nb3 mon 0 v=1000*i(r2)";
    let mut circuit = circuit(body)?;
    let generated = circuit
        .devices()
        .iter()
        .filter(|d| d.name().starts_with("v__sense_"))
        .count();
    assert_eq!(generated, 1);
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut circuit, &AnalysisContext::default())?;
    close(value(&plot, "v(out)", 0), 2., 1e-12);
    close(value(&plot, "v(other)", 0), 2., 1e-12);
    close(value(&plot, "v(mon)", 0), 2. / 3., 1e-9);
    let ac = AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "1", "1000", "1000"])
        .resolve()?
        .run(&mut circuit, &AnalysisContext::default())?;
    close(value(&ac, "v(out)", 0), 1., 1e-12);
    close(value(&ac, "v(other)", 0), 1., 1e-12);
    close(value(&ac, "v(mon)", 0), 1. / 9., 1e-9);
    Ok(())
}

#[test]
fn lexical_shadowing_and_erased_macro_arguments_do_not_create_probes() -> SpiceResult<()> {
    let body = ".func i(x) {x*2}\n.func ignore(x) {3}\nv1 a 0 1\nr1 a 0 1k\nb1 out 0 v=i(4)\nb2 b 0 v=ignore(i(missing))";
    let mut circuit = circuit(body)?;
    assert_eq!(circuit.devices().len(), 4);
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut circuit, &AnalysisContext::default())?;
    close(value(&plot, "v(out)", 0), 8., 1e-12);
    close(value(&plot, "v(b)", 0), 3., 1e-12);
    Ok(())
}

#[test]
fn native_branch_probes_do_not_split_storage_or_voltage_source_terminals() -> SpiceResult<()> {
    let body = "v1 in 0 dc 1\nr1 in a 1k\nl1 a 0 1m\nb1 b 0 v=1000*i(l1)\nr2 b 0 1k\nb2 out 0 v=1000*i(b1)\ne1 c 0 value={2*v(b)}\nr3 c 0 1k\nb3 other 0 v=1000*i(e1)";
    let mut circuit = circuit(body)?;
    assert!(
        !circuit
            .devices()
            .iter()
            .any(|d| d.name().starts_with("v__sense_"))
    );
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut circuit, &AnalysisContext::default())?;
    close(value(&plot, "v(b)", 0), 1., 1e-12);
    close(value(&plot, "v(out)", 0), -1., 1e-12);
    close(value(&plot, "v(other)", 0), -2., 1e-12);
    Ok(())
}

#[test]
fn measurement_names_are_collision_safe_and_comma_probes_are_not_special() -> SpiceResult<()> {
    let body = "v1 a 0 2\nr1 a 0 1k\nv__sense_0 __sense_0 0 5\nv_r1 r1probe 0 4\nb1 out 0 v=max(0,i(r1)*1000)";
    let plot = run(body, AnalysisKind::OperatingPoint, &[])?;
    close(value(&plot, "v(out)", 0), 2., 1e-12);
    close(value(&plot, "v(__sense_0)", 0), 5., 1e-12);
    close(value(&plot, "v(r1probe)", 0), 4., 1e-12);
    let plot = run(
        "b1 b 0 v=max(0,i(b2))\nb2 c 0 i=1m\nr2 b 0 1\nr3 c 0 1",
        AnalysisKind::OperatingPoint,
        &[],
    )?;
    close(value(&plot, "v(b)", 0), 1e-3, 1e-12);
    Ok(())
}

#[test]
fn local_probe_bindings_follow_expanded_hierarchy() -> SpiceResult<()> {
    let body = ".subckt cell a b params: r=1k\n.func read(x) {i(r1)*x}\nr1 a 0 {r}\nb1 b 0 v=read(1000)\n.ends\nv1 a 0 2\nx1 a b cell r=1k\nx2 a c cell r=2k";
    let mut circuit = circuit(body)?;
    assert_eq!(
        circuit
            .devices()
            .iter()
            .filter(|d| d.name().starts_with("v__sense_"))
            .count(),
        2
    );
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut circuit, &AnalysisContext::default())?;
    close(value(&plot, "v(b)", 0), 2., 1e-12);
    close(value(&plot, "v(c)", 0), 1., 1e-12);
    Ok(())
}

#[test]
fn many_independent_current_probes_have_linear_measurement_count() -> SpiceResult<()> {
    use std::fmt::Write as _;
    let mut deck = String::from("v1 in 0 1\n");
    for index in 0..512 {
        writeln!(deck, "r{index} in 0 1k").unwrap();
        writeln!(
            deck,
            "b{index} out{index} 0 v=1000*(i(r{index})+i(r{index}))"
        )
        .unwrap();
    }
    let mut circuit = circuit(&deck)?;
    assert_eq!(
        circuit
            .devices()
            .iter()
            .filter(|d| d.name().starts_with("v__sense_"))
            .count(),
        512
    );
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()?
            .run(&mut circuit, &AnalysisContext::default())?;
    for index in 0..512 {
        close(value(&plot, &format!("v(out{index})"), 0), 2., 1e-12);
    }
    Ok(())
}

#[test]
fn polynomial_sources_retain_probe_identity_inside_and_outside_hierarchy() -> SpiceResult<()> {
    let body = ".subckt cell a b c\ne1 b 0 poly(1) a 0 1 2\nr1 b 0 1k\nb1 c 0 v=1000*i(e1)\n.ends\nv1 a 0 2\nx1 a b c cell\ne2 d 0 poly(1) a 0 1 2\nr2 d 0 1k\nb2 e 0 v=1000*i(e2)\ng1 f 0 poly(1) a 0 0 1m\nr3 f 0 1k\nb3 g 0 v=max(0,1000*i(g1))";
    let plot = run(body, AnalysisKind::OperatingPoint, &[])?;
    close(value(&plot, "v(c)", 0), -5., 1e-12);
    close(value(&plot, "v(e)", 0), -5., 1e-12);
    close(value(&plot, "v(g)", 0), 2., 1e-12);
    Ok(())
}

#[test]
fn scaled_nonlinear_current_converges_with_or_without_a_series_probe() {
    // KCL has the unique root 10 uV: I = V/100 + 1e9 V^3.
    // At that point the current source delivers 1 uA, regardless of
    // whether a zero-volt series source makes its branch current observable.
    for expression in [
        "v(out)^3 m=1e9",
        "1e9*v(out)^3",
        "v(out)^3 m=1e-9 reciprocm=1",
        "v(out)^3 m=5e8 temp=37 tc1=0.1",
        "-v(out)^3 m=-1e9",
    ] {
        for (connection, observation) in [
            ("b1 out 0 i=", ""),
            ("vprobe out sense 0\nb1 sense 0 i=", ""),
            (
                "b1 out 0 i=",
                "\nbobserve observed 0 v=1e6*i(b1)\nr2 observed 0 1k",
            ),
        ] {
            let body =
                format!("i1 0 out 1.1u\nr1 out 0 100\n{connection}{expression}{observation}");
            let plot = run(&body, AnalysisKind::OperatingPoint, &[]).unwrap();
            let v = value(&plot, "v(out)", 0);
            let current = 1e9 * v.powi(3);
            let residual = v / 100. + current - 1.1e-6;
            assert!(
                residual.abs() <= 1.1e-9 + 1e-12,
                "{body}: V={v:e}, residual={residual:e}"
            );
            if connection.starts_with("vprobe") {
                close(value(&plot, "i(vprobe)", 0), current, 1e-3);
            }
            if !observation.is_empty() {
                close(value(&plot, "v(observed)", 0), current * 1e6, 1e-3);
            }
        }
    }
}

#[test]
fn nonlinear_current_probe_preserves_the_manufactured_transient_solution() {
    // Manufactured solution V(t) = 10 uV + 10 uV (t / 1 ms)^2.
    // The forcing is G V + 1e9 V^3 + C dV/dt, with G=0.01 S, C=10 uF.
    // Its initial derivative is zero, so the DC operating point is exact.
    let forcing = "bdrive 0 out i=(10u+10u*(time/1m)^2)/100+1e9*(10u+10u*(time/1m)^2)^3+200u*time";
    for (connection, probed) in [
        ("b1 out 0 i=v(out)^3 m=1e9", false),
        ("vprobe out sense 0\nb1 sense 0 i=v(out)^3 m=1e9", true),
    ] {
        let body = format!("{forcing}\nr1 out 0 100\nc1 out 0 10u\n{connection}");
        let plot = run(&body, AnalysisKind::Transient, &["10u", "1m", "0", "10u"]).unwrap();
        assert!(plot.point_count() >= 100);
        let mut last = None;
        for point in 0..plot.point_count() {
            let t = value(&plot, "time", point);
            let v = value(&plot, "v(out)", point);
            let exact = 1e-5 * (1. + oracle_math::square(t / 1e-3));
            assert!(
                (v - exact).abs() <= 5e-3 * exact,
                "t={t:e}, {connection}: {v:e} != {exact:e}"
            );
            if let Some(previous) = last {
                assert!(t > previous && t - previous <= 1e-5 * (1. + 1e-9));
            }
            if probed {
                close(value(&plot, "i(vprobe)", point), 1e9 * v.powi(3), 1e-3);
            }
            last = Some(t);
        }
        close(last.unwrap(), 1e-3, 1e-12);
    }
}

#[test]
fn nonlinear_current_probe_does_not_regularize_a_singular_circuit() {
    // The floating nonlinear conductance leaves the common-mode voltage
    // unconstrained. Inserting a zero-voltage source cannot ground it.
    for connection in [
        "b1 a b i=1m*v(a,b)^3",
        "vprobe a sense 0\nb1 sense b i=1m*v(a,b)^3",
    ] {
        let body = format!("r1 a b 1k\n{connection}");
        assert!(
            run(&body, AnalysisKind::OperatingPoint, &[]).is_err(),
            "{body}"
        );
    }
}

#[test]
fn discontinuous_current_without_a_root_is_rejected_in_every_probe_topology() {
    // For V < 0, KCL requires V = +30 nV; for V > 0, it
    // requires V = -70 nV. At V = 0, u(0) = 0.5 also fails KCL.
    // Both voltage updates are below VNTOL, and the unscaled expression
    // changes by only 1 pA, but the actual branch current changes by 1 mA.
    for connection in [
        "b1 out 0 i=1p*u(v(out)) m=1e9",
        "vprobe out sense 0\nb1 sense 0 i=1p*u(v(out)) m=1e9",
        "b1 out 0 i=1p*u(v(out)) m=1e9\nbobserve observed 0 v=i(b1)\nr2 observed 0 1k",
    ] {
        let body = format!("i1 0 out 0.3m\nr1 out 0 100u\n{connection}");
        let error = run(&body, AnalysisKind::OperatingPoint, &[]).expect_err(&body);
        assert!(error.to_string().contains("Newton"), "{body}: {error}");
    }
}

#[test]
fn prepared_power_laws_reach_operating_point_and_complex_ac_stamps() {
    let deck = "vx x 0 dc 0 ac 1\nvp p 0 dc .5 ac 0\nbabs a 0 v=simetrix_abs_pow(v(x),v(p))\nbproduct b 0 v=simetrix_abs_pow_product(sgn(v(x)),v(x),-.5)\nvneg n 0 dc -2 ac 0\nvexp e 0 dc 3 ac 1\nbcaret c 0 v=simetrix_caret_pow(v(n),v(e))\nbpow d 0 v=simetrix_pow(v(n),v(e))";
    let op = run(deck, AnalysisKind::OperatingPoint, &[]).unwrap();
    for (node, expected) in [("v(a)", 0.), ("v(b)", 0.), ("v(c)", -8.), ("v(d)", -8.)] {
        close(value(&op, node, 0), expected, 1e-12);
    }
    let ac = run(deck, AnalysisKind::Ac, &["lin", "2", "1k", "2k"]).unwrap();
    for i in 0..ac.point_count() {
        for (node, expected) in [
            ("v(a)", 0.),
            ("v(b)", 0.),
            ("v(c)", 1_842.068_074_4),
            ("v(d)", -5.545_177_444_5),
        ] {
            let sample = ac.value(node, i).unwrap();
            close(sample.re, expected, 1e-10);
            assert_eq!(sample.im, 0.);
        }
    }
    let singular = "vx x 0 0\nb1 out 0 v=simetrix_abs_pow(v(x),-.5)";
    assert!(run(singular, AnalysisKind::OperatingPoint, &[]).is_err());
}

#[test]
fn wide_polynomial_matches_independent_quadratic_and_directional_jacobian() {
    use std::fmt::Write as _;
    const DIM: usize = 32;
    let mut body = String::new();
    let x = std::array::from_fn::<_, DIM, _>(|i| {
        (oracle_math::exact_integer(i).expect("reference integer fits binary64") - 16.) / 16.
    });
    let direction = std::array::from_fn::<_, DIM, _>(|i| {
        oracle_math::exact_integer(i + 1).expect("reference integer fits binary64") / 32.
    });
    for i in 0..DIM {
        writeln!(body, "v{i} n{i} 0 dc {} ac {}", x[i], direction[i]).unwrap();
    }
    write!(body, "eout out 0 poly({DIM})").unwrap();
    for i in 0..DIM {
        write!(body, " n{i} 0").unwrap();
    }
    let mut coefficients = vec!["2".to_owned()];
    let mut expected = 2.;
    let mut slope = 0.;
    for i in 0..DIM {
        let c = oracle_math::exact_integer(i % 7).expect("reference integer fits binary64") - 3.;
        coefficients.push(c.to_string());
        expected += oracle_math::product(c, x[i]);
        slope += oracle_math::product(c, direction[i]);
    }
    // Independently enumerate the dense quadratic, not the production
    // sparse cursor. More than 256 nonzero terms as well as written ones.
    for i in 0..DIM {
        for j in i..DIM {
            let c = oracle_math::exact_integer((i + j) % 7)
                .expect("reference integer fits binary64")
                - 3.;
            coefficients.push(c.to_string());
            expected += oracle_math::product(c * x[i], x[j]);
            slope += oracle_math::product(
                c,
                oracle_math::product_add(direction[i], x[j], x[i] * direction[j]),
            );
        }
    }
    assert_eq!(coefficients.len(), 561);
    writeln!(body, " {}\nrload out 0 1k", coefficients.join(" ")).unwrap();
    let op = run(&body, AnalysisKind::OperatingPoint, &[]).unwrap();
    close(value(&op, "v(out)", 0), expected, 1e-12);
    close(value(&op, "i(eout)", 0), -expected / 1000., 1e-12);
    let ac = run(&body, AnalysisKind::Ac, &["lin", "2", "1k", "2k"]).unwrap();
    for point in 0..ac.point_count() {
        close(value(&ac, "v(out)", point), slope, 1e-12);
        assert!(ac.value("v(out)", point).unwrap().im.abs() < 1e-12);
    }
}

#[test]
fn sparse_high_degree_polynomial_preserves_signed_powers_ac_and_transient() {
    let mut coefficients = vec!["0"; 302];
    for (degree, coefficient) in [(0, "1"), (1, "{k}"), (33, "-0.5"), (300, "2"), (301, "3")] {
        coefficients[degree] = coefficient;
    }
    let law = format!(
        ".param k=0.25\neout out 0 poly(1) in 0 {}\nrload out 0 1k",
        coefficients.join(" ")
    );
    let expected = |x: f64| {
        oracle_math::add_product(
            oracle_math::add_product(
                oracle_math::sub_product(oracle_math::add_product(1., 0.25, x), 0.5, x.powi(33)),
                2.,
                x.powi(300),
            ),
            3.,
            x.powi(301),
        )
    };
    let derivative = |x: f64| {
        oracle_math::add_product(
            oracle_math::add_product(
                oracle_math::sub_product(0.25, 16.5, x.powi(32)),
                600.,
                x.powi(299),
            ),
            903.,
            x.powi(300),
        )
    };
    let body = format!("vin in 0 dc -1 ac 1\n{law}");
    let op = run(&body, AnalysisKind::OperatingPoint, &[]).unwrap();
    close(value(&op, "v(out)", 0), expected(-1.), 1e-12);
    let ac = run(&body, AnalysisKind::Ac, &["lin", "2", "1k", "2k"]).unwrap();
    for point in 0..ac.point_count() {
        close(value(&ac, "v(out)", point), derivative(-1.), 1e-12);
    }
    // Qualify arithmetic independently of default Newton stopping error.
    let dc = run(
        &body,
        AnalysisKind::DcSweep,
        &[
            "vin",
            "-1",
            "1",
            "0.25",
            "rtol=1e-10",
            "vntol=1e-12",
            "abstol=1e-14",
        ],
    )
    .unwrap();
    for point in 0..dc.point_count() {
        close(
            value(&dc, "v(out)", point),
            expected(value(&dc, "v(in)", point)),
            1e-10,
        );
    }
    let transient = format!("vin in 0 pwl(0 -1 1m -0.98 2m 0.98 3m 1)\n{law}");
    let plot = run(
        &transient,
        AnalysisKind::Transient,
        &[
            "10u",
            "3m",
            "0",
            "10u",
            "rtol=1e-10",
            "vntol=1e-12",
            "abstol=1e-14",
        ],
    )
    .unwrap();
    assert!(plot.point_count() > 200);
    for point in 0..plot.point_count() {
        close(
            value(&plot, "v(out)", point),
            expected(value(&plot, "v(in)", point)),
            1e-8,
        );
    }
}

#[test]
fn zero_polynomial_terms_retain_control_validation_and_singleton_constant_semantics() {
    for body in [
        "v1 in 0 1\nr1 in 0 1\nfout 0 out poly(2) v1 missing 0 1 0\nrload out 0 1",
        "hout out 0 poly(1) missing 7\nrload out 0 1",
        "hout out 0 poly(1) missing 0 0 0\nrload out 0 1",
    ] {
        let error = circuit(body).unwrap_err();
        assert!(error.to_string().contains("missing"), "{error}");
    }
    let plot = run("v1 in 0 2\nr1 in 0 1\nhout h 0 poly(1) v1 5\nrh h 0 1\nfout 0 f poly(1) v1 0 1 0 -2 m=2\nrf f 0 1\neout e 0 poly(1) in 0 7\nre e 0 1", AnalysisKind::OperatingPoint, &[]).unwrap();
    close(value(&plot, "v(h)", 0), 5., 1e-12);
    close(value(&plot, "v(e)", 0), 7., 1e-12);
    // i(v1) = -2; output gain is -2 - 2*(-2)^3 = 14, times m=2.
    close(value(&plot, "v(f)", 0), 28., 1e-12);
}

#[test]
fn separator_free_value_sources_preserve_gain_polarity_and_branch_identity() {
    for separator in ["", " ", "=", " = "] {
        let body = format!(
            "Vin in 0 2\nEout out 0 VALUE{separator}{{2*V(in)}}\nRload out 0 1k\nEscale scaled 0 VALUE{separator}'V(in)' m=3\nRs scaled 0 1k\nGout 0 sink VALUE{separator}{{1m*V(in)}} m=2\nRg sink 0 1k\nBprobe probe 0 v=1000*i(Eout)\nRp probe 0 1k"
        );
        let plot = run(&body, AnalysisKind::OperatingPoint, &[]).unwrap();
        for (name, expected) in [
            ("v(out)", 4.),
            ("i(eout)", -4e-3),
            ("v(scaled)", 6.),
            ("v(sink)", 4.),
            ("v(probe)", -4.),
        ] {
            close(value(&plot, name, 0), expected, 1e-12);
        }
    }
}
