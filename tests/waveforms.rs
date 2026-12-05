//! PULSE/PWL source binding, C defaults, left/right limits and lazy breakpoints
//! through the production deck -> circuit -> linear-system path (#9).

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::devices::{Circuit, Limit, LinearSystem, TransientTiming, Waveform};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;
use std::f64::consts::PI;
use std::path::Path;

fn system(body: &str) -> LinearSystem {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("w.cir"),
            &format!("w\n{body}\n.end\n"),
        ))
        .unwrap();
    Circuit::from_netlist(&netlist)
        .unwrap()
        .linear_system()
        .unwrap()
}
fn timing(step: f64, end_time: f64) -> TransientTiming {
    TransientTiming::new(step, end_time, step).unwrap()
}
fn rhs(s: &LinearSystem, t: f64, limit: Limit) -> Vec<f64> {
    s.transient_rhs(t, limit).unwrap().as_slice().to_vec()
}

#[test]
fn voltage_and_current_pulses_bind_with_branch_and_node_signs() {
    // Rows: v(in)=0, v(out)=1, i(v1)=2. The V source drives its branch row; the
    // I source (current from first to second terminal) pulls out of node 1.
    let mut s = system(
        "v1 in 0 pulse(0 5 1m 1u 1u 2m 10m)\ni1 out 0 pulse(1m 3m 0 1u 1u 1m 4m)\nr1 in out 1k\nr2 out 0 1k",
    );
    s.bind_transient_timing(&timing(1e-6, 20e-3)).unwrap();
    assert_eq!(rhs(&s, 0., Limit::Right), [0., -1e-3, 0.]);
    assert_eq!(rhs(&s, 2e-3, Limit::Right), [0., -1e-3, 5.]);
    // I1 is high on [1u, 1.001m] of each 4 ms cycle.
    assert_eq!(rhs(&s, 0.5e-3, Limit::Right)[1], -3e-3);
    assert_eq!(rhs(&s, 4e-3 + 0.5e-3, Limit::Right)[1], -3e-3);
    assert_eq!(rhs(&s, 2.5e-3, Limit::Right)[1], -1e-3);
}

#[test]
fn dc_ac_and_time_forcing_stay_distinct() {
    let mut s = system("v1 in 0 dc 2 ac 3 pulse(7 9 0 1u 1u 1m 2m)\nr1 in 0 1k");
    s.bind_transient_timing(&timing(1e-6, 1e-2)).unwrap();
    assert_eq!(s.dc_rhs(None).unwrap().as_slice(), [0., 2.]);
    assert_eq!(s.ac_rhs()[1].re, 3.);
    assert_eq!(rhs(&s, 0.5e-3, Limit::Right)[1], 9.);
    // Without an explicit DC value, DC analyses see the time-zero level (V1).
    let s = system("v1 in 0 pulse(7 9)\nr1 in 0 1k");
    assert_eq!(s.dc_rhs(None).unwrap().as_slice(), [0., 7.]);
    let s = system("v1 in 0 pwl(1m 4 2m 8)\nr1 in 0 1k");
    assert_eq!(s.dc_rhs(None).unwrap().as_slice(), [0., 4.]);
}

#[test]
fn c_defaults_come_from_the_analysis_not_the_parser() {
    // TR=TF=step, PW=PER=stop: a 1 ms ramp, then a plateau for the whole run.
    let mut s = system("v1 in 0 pulse(0 1)\nr1 in 0 1k");
    assert!(s.transient_rhs(0.5e-3, Limit::Right).is_err());
    assert!(s.breakpoints_in(0., 1.).is_err());
    s.bind_transient_timing(&timing(1e-3, 1e-2)).unwrap();
    assert_eq!(rhs(&s, 0.5e-3, Limit::Right)[1], 0.5);
    assert_eq!(rhs(&s, 5e-3, Limit::Right)[1], 1.);
    let corners: Vec<_> = s
        .breakpoints_in(0., 1e-2)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(corners, [0., 1e-3, 1e-2]);
    // Exactly five fields: PW=0 (a triangle), not the stop time.
    let mut s = system("v1 in 0 pulse(0 1 0 1m 1m)\nr1 in 0 1k");
    s.bind_transient_timing(&timing(1e-4, 1e-2)).unwrap();
    assert_eq!(rhs(&s, 1e-3, Limit::Right)[1], 1.);
    assert_eq!(rhs(&s, 2e-3, Limit::Right)[1], 0.);
}

#[test]
fn the_last_waveform_setter_wins_like_c() {
    let s = system("v1 in 0 pwl(0 1 1 2) pulse(5 6 0 1 1 1 4)\nr1 in 0 1k");
    assert!(matches!(
        s.sources[0].waveform.as_ref(),
        Waveform::PulseDefaults(_)
    ));
    let s = system("v1 in 0 pulse(5 6 0 1 1 1 4) pwl(0 1 1 2)\nr1 in 0 1k");
    assert!(matches!(s.sources[0].waveform.as_ref(), Waveform::Pwl(_)));
}

#[test]
fn breakpoints_merge_across_sources_lazily_and_deduplicate() {
    let mut s = system(
        "v1 in 0 pulse(0 1 1 1 1 1 10)\nv2 a 0 pwl(0 0 1 1 2 1 3 0)\ni1 a in pulse(0 1 3 1 1 1 10)\nr1 in a 1\nr2 a 0 1",
    );
    s.bind_transient_timing(&timing(1e-3, 100.)).unwrap();
    let all: Vec<_> = s
        .breakpoints_in(0., 14.)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(all, [0., 1., 2., 3., 4., 5., 6., 11., 12., 13., 14.]);
    assert!(all.windows(2).all(|w| w[0] < w[1]));
    // A window starting mid-run, and an unbounded-looking run consumed lazily.
    let tail: Vec<_> = s
        .breakpoints_in(5., 11.)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(tail, [5., 6., 11.]);
    let mut fast = system("v1 in 0 pulse(0 1 0 1p 1p 1p 4p)\nr1 in 0 1k");
    fast.bind_transient_timing(&timing(1e-12, 1.)).unwrap();
    assert_eq!(
        fast.breakpoints_in(0., 1.)
            .unwrap()
            .take(1000)
            .collect::<Result<Vec<_>, _>>()
            .unwrap()
            .len(),
        1000
    );
    assert!(fast.breakpoints_in(2., 1.).is_err());
    assert!(fast.breakpoints_in(0., f64::NAN).is_err());
}

#[test]
fn invalid_decks_and_timing_are_explicit_errors() {
    for card in [
        "v1 in 0 pwl(1 1 1 2)",
        "v1 in 0 pwl(-1 1 1 2)",
        "v1 in 0 pulse(0 1 -1)",
        "v1 in 0 pulse(0 1 {a})",
    ] {
        let parsed = Parser::new().parse_deck(&parse_deck_text(
            Path::new("w.cir"),
            &format!("w\n{card}\nr1 in 0 1k\n.end\n"),
        ));
        // Unevaluated expressions may be refused by the parser or the factory,
        // but never accepted.
        if let Ok(netlist) = parsed {
            assert!(Circuit::from_netlist(&netlist).is_err(), "{card}");
        }
    }
    let s = system("v1 in 0 pulse(0 1 0 1m 1m 1m 5m)\nr1 in 0 1k");
    for bad in [(0., 1.), (1., 0.), (f64::NAN, 1.), (1., f64::INFINITY)] {
        assert!(TransientTiming::new(bad.0, bad.1, bad.0).is_err());
    }
    assert!(s.transient_rhs(f64::NAN, Limit::Right).is_err());
    assert!(matches!(
        s.sources[0].waveform.as_ref(),
        Waveform::PulseDefaults(_)
    ));
}

fn build_error(body: &str) -> String {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("w.cir"),
            &format!("w\n{body}\n.end\n"),
        ))
        .unwrap();
    match Circuit::from_netlist(&netlist) {
        Ok(_) => panic!("{body}: accepted"),
        Err(error) => error.to_string(),
    }
}

#[test]
fn source_functions_bind_with_c_defaults_and_signs() {
    // #94. Rows: v(a)=0, v(b)=1, then the branches in C's setup order (the
    // last card first): i(v2)=2, i(v1)=3.
    let mut s = system(
        "v1 a 0 sin(1 2)\nv2 b 0 exp(0 1)\ni1 a b sffm(0 1m)\ni2 b 0 am(0 1m 0.5 1k 10k)\nr1 a b 1k\nr2 b 0 1k",
    );
    // Unbound defaults are refused, never guessed.
    assert!(s.transient_rhs(0.1, Limit::Right).is_err());
    assert!(s.breakpoints_in(0., 1.).is_err());
    s.bind_transient_timing(&timing(1e-3, 1.)).unwrap();
    // SIN: FREQ = 1/stop = 1 Hz.
    let t = 0.125;
    let rhs = rhs(&s, t, Limit::Right);
    assert!((rhs[3] - (oracle_math::add_product(1., 2., (2. * PI * t).sin()))).abs() < 1e-12);
    // EXP: TD1 = TAU1 = step, TD2 = 2*step, TAU2 = step.
    let exp = |t: f64| (1. - (-(t - 1e-3) / 1e-3).exp()) - (1. - (-(t - 2e-3) / 1e-3).exp());
    assert!((rhs[2] - exp(t)).abs() < 1e-12);
    // SFFM: FC = 5 Hz, FM = 500 Hz, MDI limited to 0.01; I1 flows a -> b.
    let sffm =
        1e-3 * (oracle_math::product_add(2. * PI * 5., t, 0.01 * (2. * PI * 500. * t).sin())).sin();
    let am = (oracle_math::add_product(1e-3, 0.5, (2. * PI * 1e3 * t).sin()))
        * (2. * PI * 1e4 * t).sin();
    assert!((rhs[0] + sffm).abs() < 1e-15);
    assert!((rhs[1] - sffm + am).abs() < 1e-15);
    // Corners the port lands on: EXP TD1/TD2; SIN/SFFM/AM delays are zero.
    let corners: Vec<_> = s
        .breakpoints_in(0., 1.)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(corners, [0., 1e-3, 2e-3]);
}

#[test]
fn dc_levels_are_the_c_time_zero_values() {
    // vsrcload.c evaluates the function at time 0 when no DC value is given:
    // SIN gives VO + VA sin(PHASE), EXP gives V1 and SFFM/AM give zero.
    let s = system(
        "v1 a 0 sin(1 2 1k 0 0 30)\nv2 b 0 exp(3 4 1m)\nv3 c 0 sffm(5 1)\nv4 d 0 am(6 1)\n\
         v5 e 0 dc 7 sin(1 2)\nv6 f 0 pwl(0 1 1m 2) td=-0.5m\nr1 a 0 1\nr2 b 0 1\nr3 c 0 1\nr4 d 0 1\nr5 e 0 1\nr6 f 0 1",
    );
    let dc = s.dc_rhs(None).unwrap();
    // Branch rows follow C's setup order, the last card first.
    let dc: Vec<f64> = dc.as_slice()[6..].iter().rev().copied().collect();
    assert!((dc[0] - 2.).abs() < 1e-12, "{dc:?}");
    assert_eq!(&dc[1..], [3., 0., 0., 7., 1.5]);
}

#[test]
fn pulse_count_and_pwl_repeat_from_decks() {
    // #95: three pulses, then V1; repeated PWL with a delay.
    let mut s = system(
        "v1 a 0 pulse(0 1 1m 1m 1m 2m 10m 3)\ni1 b 0 pwl(0 0 1m 1m 2m 0) r=0 td=0.5m\nr1 a 0 1\nr2 b 0 1",
    );
    s.bind_transient_timing(&timing(1e-4, 50e-3)).unwrap();
    assert_eq!(rhs(&s, 23e-3, Limit::Right)[2], 1.);
    assert_eq!(rhs(&s, 32e-3, Limit::Right)[2], 0.);
    // I1 is a 2 ms triangle starting at 0.5 ms, pulled out of node b.
    assert!((rhs(&s, 1e-3, Limit::Right)[1] + 0.5e-3).abs() < 1e-15);
    assert!((rhs(&s, 10.5e-3 + 1e-3, Limit::Right)[1] + 1e-3).abs() < 1e-15);
    let close = |got: Vec<f64>, want: &[f64]| {
        assert_eq!(got.len(), want.len(), "{got:?}");
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-15, "{got:?}");
        }
    };
    close(
        s.breakpoints_in(0., 8e-3)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        &[
            0.5e-3, 1e-3, 1.5e-3, 2e-3, 2.5e-3, 3.5e-3, 4e-3, 4.5e-3, 5e-3, 5.5e-3, 6.5e-3, 7.5e-3,
        ],
    );
    // Past the third pulse only its final boundary (31 ms) and C's last
    // request (the end of the next rise, 32 ms) remain.
    close(
        s.breakpoints_in(29.6e-3, 33e-3)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        &[30.5e-3, 31e-3, 31.5e-3, 32e-3, 32.5e-3],
    );
    close(
        s.breakpoints_in(33e-3, 40e-3)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        &[
            33.5e-3, 34.5e-3, 35.5e-3, 36.5e-3, 37.5e-3, 38.5e-3, 39.5e-3,
        ],
    );
}

#[test]
fn unsupported_source_options_are_explicit() {
    for (body, needle) in [
        (
            "v1 a 0 pwl(0 0 1m 1) r=0.5m\nr1 a 0 1",
            "matches no time point",
        ),
        (
            "v1 a 0 pwl(0 0 1m 1) r=1m\nr1 a 0 1",
            "smaller than the last",
        ),
        (
            "v1 a 0 r=0 pwl(0 0 1m 1)\nr1 a 0 1",
            "without a preceding PWL",
        ),
        (
            "v1 a 0 pwl(0 0 1m 1) r=0 pwl(0 0 2m 1)\nr1 a 0 1",
            "after r=",
        ),
        ("v1 a 0 sin(0 1) td=1m\nr1 a 0 1", "without a PWL"),
        ("v1 a 0 sin(0 1 1k -1m)\nr1 a 0 1", "negative TD"),
        ("v1 a 0 exp(0 1 1m 1m -1m)\nr1 a 0 1", "negative TD2"),
    ] {
        let error = build_error(body);
        assert!(error.contains(needle), "{body}: {error}");
    }
}

#[test]
fn every_r_setter_is_validated_in_order_like_c() {
    // vsrcpar.c/isrcpar.c return E_PARMVAL for the invalid first r= even though
    // the later one is valid; the error points at the offending setter.
    for designator in ['v', 'i'] {
        let body = format!("{designator}1 a 0 pwl(0 0 1m 1) r=0.3m r=0\nr1 a 0 1");
        let error = build_error(&body);
        assert!(error.contains("matches no time point"), "{body}: {error}");
        assert!(error.contains("w.cir:2:22:"), "{body}: {error}");
        let body = format!("{designator}1 a 0 pwl(0 0 1m 1) r=0 r=2m\nr1 a 0 1");
        let error = build_error(&body);
        assert!(error.contains("smaller than the last"), "{body}: {error}");
        assert!(error.contains("w.cir:2:26:"), "{body}: {error}");
    }
    // Valid setters: the last wins, and r=-1 switches repetition off again.
    let s = system("v1 a 0 pwl(0 0 1m 1 2m 0) r=1m r=0\nr1 a 0 1");
    let Waveform::Pwl(pwl) = s.sources[0].waveform.as_ref() else {
        panic!("{:?}", s.sources[0].waveform);
    };
    assert_eq!(pwl.repeat(), Some(0));
    let s = system("v1 a 0 pwl(0 0 1m 1 2m 0) r=0 r=-1\nr1 a 0 1");
    let Waveform::Pwl(pwl) = s.sources[0].waveform.as_ref() else {
        panic!("{:?}", s.sources[0].waveform);
    };
    assert_eq!(pwl.repeat(), None);
}

#[test]
fn hand_built_function_asts_with_bad_field_counts_are_refused() {
    use ngspice_rs::netlist::ast::{NumericVectorEntry, ParameterKind, SourceWaveform};
    use ngspice_rs::primitives::SpiceError;
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("w.cir"),
            "w\nv1 a 0 sin(0 1 1k 0 0 0)\nr1 a 0 1k\n.end\n",
        ))
        .unwrap();
    let edit = |netlist: &ngspice_rs::netlist::ast::Netlist,
                change: &dyn Fn(&mut Vec<NumericVectorEntry>)| {
        let mut netlist = netlist.clone();
        let setter = &mut netlist.devices[0].parameters[0];
        let ParameterKind::Waveform(SourceWaveform::Function(f)) = &mut setter.kind else {
            panic!("expected a function waveform, got {:?}", setter.kind);
        };
        change(&mut f.values);
        let at = setter.location.clone();
        (netlist, at)
    };
    // A seventh SIN field must not be dropped silently: refused at that field.
    let (seven, _) = edit(&netlist, &|values| {
        let mut extra = values[5].clone();
        extra.source.text = "9".to_owned();
        values.push(extra);
    });
    let extra_at = match &seven.devices[0].parameters[0].kind {
        ParameterKind::Waveform(SourceWaveform::Function(f)) => f.values[6].source.location.clone(),
        _ => unreachable!(),
    };
    match Circuit::from_netlist(&seven) {
        Err(SpiceError::Unsupported { feature, location }) => {
            assert!(feature.contains("sin with 7 fields"), "{feature}");
            assert_eq!(location, Some(extra_at));
        }
        other => panic!("7-field SIN accepted: {other:?}"),
    }
    // Too few fields must not panic: refused at the setter.
    for keep in [0, 1] {
        let (short, setter_at) = edit(&netlist, &|values| values.truncate(keep));
        match Circuit::from_netlist(&short) {
            Err(SpiceError::Unsupported { feature, location }) => {
                assert!(
                    feature.contains(&format!("sin with {keep} fields")),
                    "{feature}"
                );
                assert_eq!(location, Some(setter_at));
            }
            other => panic!("{keep}-field SIN accepted: {other:?}"),
        }
    }
}

#[test]
fn expression_coefficients_match_literal_physics_for_every_waveform_family() {
    // Binary-exact parameter values ensure equality at the physical boundary,
    // without comparing two different decimal rounding paths.
    for (expression, literal) in [
        (
            "pulse({a} {a*2} {s} {s/2} {s/2} {s} {4*s} {a})",
            "pulse(2 4 .125 .0625 .0625 .125 .5 2)",
        ),
        (
            "pwl(0 {a} {s} {a*2} {2*s} {a}) r={0} td={-s/2}",
            "pwl(0 2 .125 4 .25 2) r=0 td=-.0625",
        ),
        (
            "sin({a} {a/2} {1/s} {s} {a} {a*15})",
            "sin(2 1 8 .125 2 30)",
        ),
        ("sine({a} {a/2})", "sine(2 1)"),
        (
            "exp({a} {a*2} {s} {s/2} {2*s} {s})",
            "exp(2 4 .125 .0625 .25 .125)",
        ),
        (
            "sffm({a} {a/2} {1/s} {a} {a*2} {s} {a*15} {a*30})",
            "sffm(2 1 8 2 4 .125 30 60)",
        ),
        (
            "am({a} {a/2} {a/4} {a} {1/s} {s} {a*15} {a*30})",
            "am(2 1 .5 2 8 .125 30 60)",
        ),
        (
            "trnoise({a/2} {s} {a/4} {a/4} {a} {s} {s/2})",
            "trnoise(1 .125 .5 .5 2 .125 .0625)",
        ),
        (
            "trrandom({a} {s} {s/2} {a/4} {a})",
            "trrandom(2 .125 .0625 .5 2)",
        ),
    ] {
        for designator in ['v', 'i'] {
            let make = |coefficients: &str| {
                system(&format!(
                    ".param a=2 s=.125\n{designator}1 in 0 {coefficients}\nr1 in 0 1k"
                ))
            };
            let mut actual = make(expression);
            let mut expected = make(literal);
            assert_eq!(
                actual.sources[0].waveform, expected.sources[0].waveform,
                "{expression}"
            );
            assert_eq!(actual.dc_rhs(None).unwrap(), expected.dc_rhs(None).unwrap());
            let binding = timing(0.015_625, 1.);
            actual.bind_transient_timing(&binding).unwrap();
            expected.bind_transient_timing(&binding).unwrap();
            for sample in [0., 0.0625, 0.125, 0.1875, 0.5, 0.75] {
                assert_eq!(
                    rhs(&actual, sample, Limit::Right),
                    rhs(&expected, sample, Limit::Right),
                    "{expression} at {sample}"
                );
            }
        }
    }
}

#[test]
fn waveform_coefficients_bind_to_nested_occurrences_not_definition_defaults() {
    let mut s = system(
        ".subckt inner x y params: height=1 period=1\nv1 x 0 pwl(0 0 {period/2} {height} {period} 0) r=0\ni1 y 0 pulse(0 {height/1000} 0 {period/8} {period/8} {period/2} {period})\n.ends\n.subckt outer x y params: a=1 b=1\nx1 x y inner height={a} period={b}\n.ends\nx1 a b outer a=2 b=.5\nx2 c d outer a=4 b=1\nr1 a 0 1k\nr2 b 0 1k\nr3 c 0 1k\nr4 d 0 1k",
    );
    s.bind_transient_timing(&timing(0.015_625, 2.)).unwrap();
    // Physical voltage/current pairs at the same time reflect independent
    // parameter values and periods, with current-source sign handled by MNA.
    let expected = system(
        "v1 a 0 pwl(0 0 .25 2 .5 0) r=0\ni1 b 0 pulse(0 2m 0 .0625 .0625 .25 .5)\nv2 c 0 pwl(0 0 .5 4 1 0) r=0\ni2 d 0 pulse(0 4m 0 .125 .125 .5 1)\nr1 a 0 1k\nr2 b 0 1k\nr3 c 0 1k\nr4 d 0 1k",
    );
    let mut expected = expected;
    expected
        .bind_transient_timing(&timing(0.015_625, 2.))
        .unwrap();
    for (actual, want) in s.sources.iter().zip(&expected.sources) {
        assert_eq!(actual.kind, want.kind);
        for time in [0., 0.0625, 0.125, 0.25, 0.5, 0.75, 1.25] {
            let a = actual.waveform.value_at(time, Limit::Right).unwrap();
            let b = want.waveform.value_at(time, Limit::Right).unwrap();
            assert!((a - b).abs() < 1e-14, "{}: {time} {a} != {b}", actual.name);
        }
    }
}
