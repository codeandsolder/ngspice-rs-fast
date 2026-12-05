//! Producer-to-solver tests for explicitly sided independent-source forcing.

use ngspice_conformance::arithmetic as oracle_math;

use std::fs;
use std::path::Path;

use model_normalize_ngspice::waveform::{Forcing, Knot, Repeat, ResolvedWaveform};
use ngspice_rs::analysis::{AnalysisInput, RunConfig};
use ngspice_rs::devices::prepared_waveform::PreparedForcing;
use ngspice_rs::devices::{Limit, TransientTiming, Waveform};
use ngspice_rs::netlist::Parser;
use ngspice_rs::primitives::AnalysisKind;
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Request, SourceInput, prepare,
};

fn knot(time: f64, left: f64, right: f64) -> Knot {
    Knot { time, left, right }
}

fn pwl(knots: Vec<Knot>, repeat: Option<Repeat>, dc: f64) -> PreparedForcing {
    PreparedForcing::new(ResolvedWaveform {
        dc,
        forcing: Forcing::PiecewiseLinear { knots, repeat },
        idle_in_pop: false,
    })
    .unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual:.17e} != {expected:.17e} (tolerance {tolerance})"
    );
}

#[test]
fn aperiodic_external_limits_and_adjacent_events_are_exact() {
    let next = 1_f64.next_up();
    let wave = pwl(
        vec![knot(-2., -1., 2.), knot(1., 5., 7.), knot(next, 7., 9.)],
        None,
        4.,
    );
    for (t, side, expected) in [
        (-3., Limit::Right, -1.),
        (-2., Limit::Left, -1.),
        (-2., Limit::Right, 2.),
        (0., Limit::Right, 4.),
        (1., Limit::Left, 5.),
        (1., Limit::Right, 7.),
        (next, Limit::Left, 7.),
        (next, Limit::Right, 9.),
        (3., Limit::Left, 9.),
    ] {
        close(wave.value_at(t, side).unwrap(), expected, 1e-15);
    }
    assert_eq!(
        wave.breakpoints_in(-3., 3.)
            .unwrap()
            .map(|e| e.unwrap().time.to_bits())
            .collect::<Vec<_>>(),
        [(-2_f64).to_bits(), 1_f64.to_bits(), next.to_bits()]
    );
}

#[test]
fn signed_cycles_hold_and_lazy_repetition_preserve_limits() {
    for origin in [-0.25, 0.25] {
        let wave = pwl(
            vec![knot(0., 6., 2.)],
            Some(Repeat {
                origin,
                period: 1.,
                hold: None,
                limit: None,
            }),
            0.,
        );
        for cycle in [-2., -1., 0., 1., 100.] {
            let t = origin + cycle;
            close(wave.value_at(t, Limit::Left).unwrap(), 6., 0.);
            close(wave.value_at(t, Limit::Right).unwrap(), 2., 0.);
            close(wave.value_at(t + 0.5, Limit::Right).unwrap(), 4., 0.);
        }
        let events = wave
            .breakpoints_in(0., 1e9)
            .unwrap()
            .take(3)
            .map(|e| e.unwrap().time)
            .collect::<Vec<_>>();
        let first = if origin < 0. { origin + 1. } else { origin };
        assert_eq!(events, [first, first + 1., first + 2.]);
    }
    let held = pwl(
        vec![knot(0., 6., 2.), knot(0.5, 2., 6.)],
        Some(Repeat {
            origin: 0.25,
            period: 1.,
            hold: Some(-3.),
            limit: None,
        }),
        -3.,
    );
    close(held.value_at(0.25, Limit::Left).unwrap(), -3., 0.);
    close(held.value_at(0.25, Limit::Right).unwrap(), 2., 0.);
    close(held.value_at(1.25, Limit::Left).unwrap(), 6., 0.);
    close(held.value_at(1.25, Limit::Right).unwrap(), 2., 0.);
    assert_eq!(held.breakpoints_in(-100., 0.2).unwrap().count(), 0);
}

#[test]
fn invalid_geometry_is_rejected_and_sine_respects_signed_delay() {
    let invalid = ResolvedWaveform {
        dc: 0.,
        forcing: Forcing::PiecewiseLinear {
            knots: vec![knot(0., 0., 1.), knot(0., 1., 2.)],
            repeat: None,
        },
        idle_in_pop: false,
    };
    assert!(PreparedForcing::new(invalid).is_err());
    let wave = PreparedForcing::new(ResolvedWaveform {
        dc: 0.,
        forcing: Forcing::Sine {
            offset: 1.,
            amplitude: 2.,
            frequency: 1.,
            delay: -0.25,
            damping: 0.4,
            hold_before_delay: false,
            phase: 0.,
            stop_after: None,
        },
        idle_in_pop: true,
    })
    .unwrap();
    close(
        wave.value_at(0., Limit::Right).unwrap(),
        oracle_math::add_product(1., 2., (-0.1_f64).exp()),
        1e-14,
    );
    assert!(wave.idle_in_pop());
    assert!(!wave.is_piecewise_linear());
}

fn prepare_deck(dir: &Path, source: &str, format: InputFormat) -> PreparedBundle {
    let input = dir.join("source.net");
    fs::write(&input, source).unwrap();
    let bundle = prepare(
        &Request {
            format,
            input: SourceInput::File(input),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )
    .unwrap();
    for artifact in bundle.artifacts() {
        fs::write(dir.join(&artifact.filename), &artifact.bytes).unwrap();
    }
    bundle
}

#[test]
fn rectangular_current_pulse_delivers_exact_charge_independent_of_step() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        r"* charge witness
I1 0 out PUL V1=0 V2=1m PERIOD=1m DRATIO=0.25 DELAY=125u OFF_UNTIL_DELAY=YES
C1 out 0 1u
.end
",
        InputFormat::ExpandedDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    for step in ["200u", "37u", "8u"] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &bundle.waveforms,
                    pwl_resistors: &bundle.pwl_resistors,
                    bsim3: Some(&bundle.bsim3),
                },
            )
            .unwrap();
        let timeline = circuit
            .source_timelines(TransientTiming::new(1e-5, 1e-3, 1e-5).unwrap())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert!(matches!(&timeline[0].waveform, Waveform::Prepared(_)));
        let events = timeline[0]
            .waveform
            .breakpoints_in(0., 1e-3)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(events.len(), 2);
        let mut input =
            AnalysisInput::with_arguments(AnalysisKind::Transient, [step, "1m", "0", step]);
        input.uic = true;
        let plot = input
            .resolve()
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
        for event in events {
            assert!(
                (0..plot.point_count())
                    .any(|i| plot.value("time", i).unwrap().re.to_bits() == event.to_bits()),
                "missing exact event {event:.17e}"
            );
        }
        close(
            plot.value("v(out)", plot.point_count() - 1).unwrap().re,
            0.25,
            1e-7,
        );
    }
}

#[test]
fn actual_linked_occurrences_bind_independently() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        r"* per-occurrence phase and shape
.param lo=2
X1 a 0 cell params: f=1k duty=0.5 edge=0 gate=0
X2 b 0 cell params: f=2k duty=0.25 edge=10u gate=1
.subckt cell p n params: f=1k duty=0.5 edge=0 gate=0
Vraw p n PUL V1={lo} V2=6 FREQ={f} T_RISE={edge} T_FALL=0 PWIDTH={duty/f} DELAY={0.75/f} OFF_UNTIL_DELAY={gate}
.ends
R1 a 0 1k
R2 b 0 1k
.end
",
        InputFormat::SimetrixDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    let timelines = circuit
        .source_timelines(TransientTiming::new(1e-5, 1e-3, 1e-5).unwrap())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(timelines.len(), 2);
    for timeline in &timelines {
        assert!(matches!(&timeline.waveform, Waveform::Prepared(_)));
    }
    let mut startup = timelines
        .iter()
        .map(|t| t.waveform.time_zero().unwrap())
        .collect::<Vec<_>>();
    startup.sort_by(f64::total_cmp);
    assert_eq!(startup, [2., 6.]);
    let mut duplicate = bundle.waveforms.clone();
    duplicate.push(duplicate[0].clone());
    assert!(
        config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &duplicate,
                    ..Default::default()
                }
            )
            .is_err()
    );
    let mut missing = bundle.waveforms;
    missing[0].source = "missing_source".into();
    assert!(
        config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &missing,
                    ..Default::default()
                }
            )
            .is_err()
    );
}

#[test]
#[expect(
    clippy::literal_string_with_formatting_args,
    reason = "braced expressions are SPICE fixture syntax, not Rust format arguments"
)]
fn explicit_root_candidate_rebinds_without_changing_source_rows_or_ac() {
    use std::sync::Arc;

    use model_normalize_ngspice::waveform::{
        Period, PreparedWaveform, PulseEdges, PulseSpec, WaveformSpec,
    };
    use ngspice_rs::devices::Circuit;
    use ngspice_rs::netlist::eval::{EvalBudget, ParamBinding, ParamScope};
    use ngspice_rs::netlist::source::parse_deck_text;

    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("deck.cir"),
            "candidate witness\n.param height=1\nV1 a 0 DC 0 AC 2 90\nR1 a 0 1k\n.end\n",
        ))
        .unwrap();
    let mut declarations = [PreparedWaveform {
        artifact: "deck.cir".into(),
        scope: Vec::new(),
        source: "v1".into(),
        spec: WaveformSpec::Pulse(PulseSpec {
            first: "0".into(),
            second: "{height}".into(),
            period: Period::Seconds("1m".into()),
            delay: "0".into(),
            hold_before_delay: "0".into(),
            edges: PulseEdges::Rectangular { duty: "0.5".into() },
        }),
        dc_override: None,
        idle_in_pop: "0".into(),
    }];
    for (height, dc_override) in [(1., None), (3., Some(7.)), (-2., Some(0.))] {
        declarations[0].dc_override = dc_override.map(|value: f64| value.to_string());
        let scope = ParamScope::resolve_instance(
            None,
            &[ParamBinding {
                name: "height".into(),
                value: height,
                location: netlist.location.clone(),
            }],
            &netlist.params,
            &mut EvalBudget::default(),
        )
        .unwrap();
        let mut circuit = Circuit::from_prepared_netlist_with_limits(
            &netlist,
            &ngspice_rs::devices::ModelContext::default(),
            ngspice_rs::devices::MutualLimits::default(),
            ngspice_rs::devices::ElaborationLimits::default(),
            Some(Arc::new(scope)),
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &declarations,
                ..Default::default()
            },
        )
        .unwrap();
        let linear = circuit.linear_system().unwrap();
        let [source] = linear.sources.as_slice() else {
            panic!("one independent source expected")
        };
        assert_eq!(source.name.as_str(), "v1");
        close(source.dc, dc_override.unwrap_or(height), 0.);
        close(source.waveform.value_at(0., Limit::Left).unwrap(), 0., 0.);
        close(
            source.waveform.value_at(0., Limit::Right).unwrap(),
            height,
            0.,
        );
        close(source.ac.re, 0., 1e-14);
        close(source.ac.im, 2., 1e-14);
        let op =
            AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
                .resolve()
                .unwrap()
                .run(
                    &mut circuit,
                    &ngspice_rs::analysis::AnalysisContext::default(),
                )
                .unwrap();
        close(
            op.value("v(a)", 0).unwrap().re,
            dc_override.unwrap_or(height),
            1e-12,
        );
        let plan = AnalysisInput::with_arguments(AnalysisKind::Transient, ["10u", "100u"])
            .resolve()
            .unwrap();
        let plot = plan
            .run(
                &mut circuit,
                &ngspice_rs::analysis::AnalysisContext::default(),
            )
            .unwrap();
        close(plot.value("v(a)", 0).unwrap().re, height, 1e-12);
    }
}

#[test]
fn rounded_periodic_knots_cannot_silently_collapse() {
    let period = 1.169_423_730_035_861e-89;
    let origin = -1.326_670_064_392_366_7e-90;
    let wave = pwl(
        vec![
            knot(0., 0., 0.),
            knot(9.999_089_847_601_106e-90, 0., 1.),
            knot(9.999_089_847_601_113e-90, 1., 0.),
        ],
        Some(Repeat {
            origin,
            period,
            hold: None,
            limit: None,
        }),
        0.,
    );
    let begin = 2_f64.mul_add(period, origin);
    let end = 3_f64.mul_add(period, origin);
    assert!(wave.breakpoints_in(begin, end).is_err());
    assert!(wave.value_at(begin, Limit::Right).is_err());
}

#[test]
fn prepared_knot_jets_use_exact_incoming_and_outgoing_segments() {
    let wave = Waveform::Prepared(pwl(
        vec![knot(-2., -1., 2.), knot(1., 5., 7.), knot(3., 3., 9.)],
        None,
        4.,
    ));
    for (time, limit, value, slope) in [
        (-3., Limit::Right, -1., 0.),
        (-2., Limit::Left, -1., 0.),
        (-2., Limit::Right, 2., 0.5),
        (0., Limit::Right, 4., 0.5),
        (1., Limit::Left, 5., 0.5),
        (1., Limit::Right, 7., -1.),
        (3., Limit::Left, 3., -1.),
        (3., Limit::Right, 9., 0.),
    ] {
        let jet = wave.taylor_at(time, 0.5, 3, limit).unwrap();
        assert_eq!(jet, [value, slope, 0., 0.]);
    }
}

#[test]
fn prepared_repeat_jets_follow_previous_cycle_and_startup_hold() {
    for hold in [None, Some(17.)] {
        let wave = Waveform::Prepared(pwl(
            vec![knot(0., 6., 2.), knot(0.25, 4., 8.)],
            Some(Repeat {
                origin: -0.25,
                period: 1.,
                hold,
                limit: None,
            }),
            0.,
        ));
        for cycle in [-2., -1., 0., 1., 100.] {
            if hold.is_some() && cycle < 0. {
                continue;
            }
            let t = -0.25 + cycle;
            let left = wave.taylor_at(t, 0.25, 2, Limit::Left).unwrap();
            if let Some(value) = hold.filter(|_| cycle == 0.) {
                assert_eq!(left, [value, 0., 0.]);
            } else {
                assert_eq!(left, [6., -2. / 3., 0.]);
            }
            assert_eq!(
                wave.taylor_at(t, 0.25, 2, Limit::Right).unwrap(),
                [2., 2., 0.]
            );
            assert_eq!(
                wave.taylor_at(t + 0.25, 0.25, 2, Limit::Left).unwrap(),
                [4., 2., 0.]
            );
            assert_eq!(
                wave.taylor_at(t + 0.25, 0.25, 2, Limit::Right).unwrap(),
                [8., -2. / 3., 0.]
            );
        }
    }
}

#[test]
fn prepared_affine_jets_do_not_overflow_duration_or_round_away_subnormals() {
    let max = f64::MAX;
    let wave = Waveform::Prepared(pwl(
        vec![knot(-max, -max, -max), knot(max, max, max)],
        None,
        0.,
    ));
    assert_eq!(
        wave.taylor_at(0., 1., 2, Limit::Right).unwrap(),
        [0., 1., 0.]
    );
    let tiny = f64::from_bits(1);
    let wave = Waveform::Prepared(pwl(
        vec![knot(-max, 0., 0.), knot(max / 2., tiny, tiny)],
        None,
        0.,
    ));
    assert_eq!(
        wave.taylor_at(-max, max, 1, Limit::Right).unwrap(),
        [0., tiny]
    );
}

#[test]
fn prepared_sine_jets_respect_delay_hold_and_exact_analytic_derivatives() {
    for hold in [false, true] {
        let wave = Waveform::Prepared(
            PreparedForcing::new(ResolvedWaveform {
                dc: 2.,
                forcing: Forcing::Sine {
                    offset: 2.,
                    amplitude: 3.,
                    frequency: 1.,
                    delay: -0.25,
                    damping: 2.,
                    hold_before_delay: hold,
                    phase: 0.,
                    stop_after: None,
                },
                idle_in_pop: false,
            })
            .unwrap(),
        );
        let phase = std::f64::consts::FRAC_PI_4;
        let damping = 0.25;
        let expected = [
            2.,
            3. * phase,
            -3. * damping * phase,
            3. * (oracle_math::product_sub(0.5 * damping * damping, phase, phase.powi(3) / 6.)),
        ];
        for limit in [Limit::Left, Limit::Right] {
            let actual = wave.taylor_at(-0.25, 0.125, 3, limit).unwrap();
            if hold && limit == Limit::Left {
                assert_eq!(actual, [2., 0., 0., 0.]);
            } else {
                for (a, b) in actual.into_iter().zip(expected) {
                    close(a, b, 2e-15);
                }
            }
        }
    }
}

fn derivative_deck(body: &str) -> (ngspice_rs::netlist::ast::Netlist, RunConfig) {
    let deck =
        format!("prepared derivative witness\n{body}\n.options reltol=1e-8 vntol=1n\n.end\n");
    let netlist = Parser::new()
        .parse_deck(&ngspice_rs::netlist::source::parse_deck_text(
            Path::new("derivative.cir"),
            &deck,
        ))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    (netlist, config)
}

fn derivative_declaration(
    spec: model_normalize_ngspice::waveform::WaveformSpec,
) -> model_normalize_ngspice::waveform::PreparedWaveform {
    model_normalize_ngspice::waveform::PreparedWaveform {
        artifact: "derivative.cir".into(),
        scope: Vec::new(),
        source: "v1".into(),
        spec,
        dc_override: None,
        idle_in_pop: "0".into(),
    }
}

#[test]
fn prepared_pwl_derivative_changes_slope_at_exact_event() {
    use model_normalize_ngspice::waveform::{SymbolicPoint, WaveformSpec};
    let (netlist, config) = derivative_deck("V1 in 0 0\nB1 out 0 v=1u*ddt(v(in))\nR1 out 0 1k");
    let declaration = derivative_declaration(WaveformSpec::PiecewiseLinear {
        segments: "2".into(),
        points: [("0", "0"), ("10u", "1"), ("20u", "0")]
            .map(|(time, value)| SymbolicPoint {
                time: time.into(),
                value: value.into(),
            })
            .to_vec(),
    });
    for method in ["method=trap", "method=gear"] {
        for uic in [false, true] {
            let mut circuit = config
                .prepared_circuit(
                    &netlist,
                    ngspice_rs::devices::subckt::PreparedDeclarations {
                        waveforms: std::slice::from_ref(&declaration),
                        ..Default::default()
                    },
                )
                .unwrap();
            let timelines = circuit
                .source_timelines(TransientTiming::new(1.7e-6, 25e-6, 1.7e-6).unwrap())
                .collect::<Result<Vec<_>, _>>()
                .unwrap();
            let events = timelines[0]
                .waveform
                .breakpoints_in(0., 25e-6)
                .unwrap()
                .collect::<Result<Vec<_>, _>>()
                .unwrap();
            assert_eq!(events.len(), 3);
            let mut input = AnalysisInput::with_arguments(
                AnalysisKind::Transient,
                ["1.7u", "25u", "0", "1.7u", method],
            );
            input.uic = uic;
            let plot = config
                .plan(input)
                .unwrap()
                .run(&mut circuit, &config.context())
                .unwrap();
            for event in &events {
                // UIC suppresses the t=0 output row by design.
                if uic && *event == 0. {
                    continue;
                }
                assert!(
                    (0..plot.point_count())
                        .any(|i| plot.value("time", i).unwrap().re.to_bits() == event.to_bits())
                );
            }
            for index in 0..plot.point_count() {
                let t = plot.value("time", index).unwrap().re;
                let expected = if t < events[1] {
                    0.1
                } else if t < events[2] {
                    -0.1
                } else {
                    0.
                };
                close(plot.value("v(out)", index).unwrap().re, expected, 1e-10);
                close(
                    plot.value("i(b1)", index).unwrap().re,
                    -expected * 1e-3,
                    1e-13,
                );
            }
        }
    }
}

#[test]
fn prepared_signed_sine_drives_nested_derivatives_and_kcl() {
    use model_normalize_ngspice::waveform::{SineDelay, WaveformSpec};
    let (netlist, config) = derivative_deck(
        "V1 in 0 0\nB1 first 0 v=1m*ddt(v(in))\nB2 out 0 v=1m*ddt(v(first))\nR1 out 0 1k",
    );
    let declaration = derivative_declaration(WaveformSpec::Sine {
        offset: "2".into(),
        amplitude: "0.5".into(),
        frequency: "1k".into(),
        delay: SineDelay::Seconds("-125u".into()),
        damping: "500".into(),
        hold_before_delay: "0".into(),
    });
    for method in ["method=trap", "method=gear"] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: std::slice::from_ref(&declaration),
                    ..Default::default()
                },
            )
            .unwrap();
        let mut input = AnalysisInput::with_arguments(
            AnalysisKind::Transient,
            ["2u", "80u", "0", "2u", method],
        );
        input.uic = true;
        let plot = config
            .plan(input)
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
        let omega = std::f64::consts::TAU;
        let decay = 0.5_f64;
        for index in 0..plot.point_count() {
            let elapsed =
                oracle_math::product_add(1e3, plot.value("time", index).unwrap().re, 0.125);
            let amplitude = 0.5 * (-decay * elapsed).exp();
            let (sin, cos) = (omega * elapsed).sin_cos();
            let first = amplitude * (oracle_math::product_sub(omega, cos, decay * sin));
            let second = amplitude
                * (oracle_math::product_sub(
                    oracle_math::product_sub(decay, decay, omega * omega),
                    sin,
                    2. * decay * omega * cos,
                ));
            close(plot.value("v(first)", index).unwrap().re, first, 1e-8);
            close(plot.value("v(out)", index).unwrap().re, second, 1e-8);
            close(
                plot.value("i(b2)", index).unwrap().re,
                -second * 1e-3,
                1e-11,
            );
        }
    }
}

#[test]
fn prepared_source_startup_bias_and_actual_jump_have_distinct_semantics() {
    use model_normalize_ngspice::waveform::{Period, PulseEdges, PulseSpec, WaveformSpec};
    let (netlist, config) = derivative_deck("V1 in 0 0\nB1 out 0 v=1u*ddt(v(in))\nR1 out 0 1k");
    let declaration = |delay: &str, held: bool| {
        derivative_declaration(WaveformSpec::Pulse(PulseSpec {
            first: "2".into(),
            second: "3".into(),
            period: Period::Seconds("1m".into()),
            delay: delay.into(),
            hold_before_delay: if held { "1" } else { "0" }.into(),
            edges: PulseEdges::Rectangular {
                duty: "0.75".into(),
            },
        }))
    };
    for method in ["method=trap", "method=gear"] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &[declaration("0", false)],
                    ..Default::default()
                },
            )
            .unwrap();
        let input = AnalysisInput::with_arguments(
            AnalysisKind::Transient,
            ["2u", "80u", "0", "2u", method],
        );
        let plot = config
            .plan(input)
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
        // Prepared bias is the declared right-limit startup, not an invented
        // pulse-low prehistory; there is no derivative impulse at zero.
        for index in 0..plot.point_count() {
            close(plot.value("v(in)", index).unwrap().re, 3., 1e-12);
            close(plot.value("v(out)", index).unwrap().re, 0., 1e-12);
        }
        for uic in [false, true] {
            let mut circuit = config
                .prepared_circuit(
                    &netlist,
                    ngspice_rs::devices::subckt::PreparedDeclarations {
                        waveforms: &[declaration("10u", true)],
                        ..Default::default()
                    },
                )
                .unwrap();
            let mut input = AnalysisInput::with_arguments(
                AnalysisKind::Transient,
                ["2u", "80u", "0", "2u", method],
            );
            input.uic = uic;
            let error = config
                .plan(input)
                .unwrap()
                .run(&mut circuit, &config.context())
                .expect_err("an actual source jump requires an impulse")
                .to_string();
            assert!(
                error.contains("source event") && error.contains("derivative input jumps"),
                "{error}"
            );
        }
    }
}

#[test]
fn prepared_periodic_jets_agree_with_every_generated_interval_at_wide_time_scales() {
    for exponent in [-300, -100, 0, 100, 300] {
        let period = 2_f64.powi(exponent);
        for origin in [-0.37 * period, 0.19 * period] {
            let wave = Waveform::Prepared(pwl(
                vec![
                    knot(0., -3., 5.),
                    knot(0.1 * period, 2., -4.),
                    knot(0.73 * period, 7., 1.),
                ],
                Some(Repeat {
                    origin,
                    period,
                    hold: None,
                    limit: None,
                }),
                0.,
            ));
            for cycle in [-1024_f64, -1., 0., 1., 1024., 1_048_576.] {
                let begin = cycle.mul_add(period, origin);
                let end = (cycle + 1.).mul_add(period, origin);
                let times = wave
                    .breakpoints_in(begin, end)
                    .unwrap()
                    .collect::<Result<Vec<_>, _>>()
                    .unwrap();
                assert_eq!(times.len(), 4);
                for interval in times.windows(2) {
                    let (a, b) = (interval[0], interval[1]);
                    let width = b - a;
                    let va = wave.value_at(a, Limit::Right).unwrap();
                    let vb = wave.value_at(b, Limit::Left).unwrap();
                    let slope = vb - va;
                    let right = wave.taylor_at(a, width, 2, Limit::Right).unwrap();
                    let left = wave.taylor_at(b, width, 2, Limit::Left).unwrap();
                    assert_eq!(right[0], va);
                    assert_eq!(left[0], vb);
                    close(right[1], slope, 2e-14);
                    close(left[1], slope, 2e-14);
                    assert_eq!(right[2], 0.);
                    assert_eq!(left[2], 0.);
                }
            }
        }
    }
}

#[test]
fn finite_repetition_preserves_exact_cutoff_and_does_not_scan_after_it() {
    use model_normalize_ngspice::waveform::RepeatLimit;
    for (cutoff, incoming, slope, expected_events) in [
        (1.5, 4., 1., vec![0., 0.5, 1., 1.5]),
        (1.75, 4., -2., vec![0., 0.5, 1., 1.5, 1.75]),
        (2., 2., -2., vec![0., 0.5, 1., 1.5, 2.]),
    ] {
        let wave = pwl(
            vec![knot(0., 2., 2.), knot(0.5, 4., 6.)],
            Some(Repeat {
                origin: 0.,
                period: 1.,
                hold: Some(0.),
                limit: Some(RepeatLimit {
                    time: cutoff,
                    value: -7.,
                }),
            }),
            2.,
        );
        assert_eq!(
            wave.breakpoints_in(0., f64::MAX)
                .unwrap()
                .map(|event| event.unwrap().time)
                .collect::<Vec<_>>(),
            expected_events
        );
        assert_eq!(
            wave.breakpoints_in(cutoff, f64::MAX)
                .unwrap()
                .map(|event| event.unwrap().time)
                .collect::<Vec<_>>(),
            [cutoff]
        );
        assert_eq!(
            wave.breakpoints_in(cutoff.next_up(), f64::MAX)
                .unwrap()
                .count(),
            0
        );
        close(wave.value_at(cutoff, Limit::Left).unwrap(), incoming, 0.);
        close(wave.value_at(cutoff, Limit::Right).unwrap(), -7., 0.);
        close(wave.value_at(f64::MAX, Limit::Left).unwrap(), -7., 0.);
        let waveform = Waveform::Prepared(wave);
        assert_eq!(
            waveform.taylor_at(cutoff, 0.25, 2, Limit::Left).unwrap(),
            [incoming, slope, 0.]
        );
        assert_eq!(
            waveform.taylor_at(cutoff, 0.25, 2, Limit::Right).unwrap(),
            [-7., 0., 0.]
        );
    }
}

#[test]
fn signed_and_finite_sine_uses_phase_and_exact_hold_boundaries() {
    let delay = 0.125;
    for (frequency, amplitude, damping, phase, cap, hold) in [
        (2., 3., 0.4, 30., Some(0.625), true),
        (-2., -3., -0.4, 30., Some(-0.625), true),
        (-2., 3., 0.4, -30., Some(-0.625), false),
        (0., -3., 0.4, 90., None, true),
        (2., 3., 0.4, 30., None, false),
    ] {
        let phase_rad = f64::to_radians(phase);
        let omega = frequency * std::f64::consts::TAU;
        let at = |elapsed: f64| {
            let a = amplitude * (-damping * elapsed).exp();
            let (sin, cos) = omega.mul_add(elapsed, phase_rad).sin_cos();
            (a.mul_add(sin, 1.), a * omega.mul_add(cos, -damping * sin))
        };
        let forcing = PreparedForcing::new(ResolvedWaveform {
            dc: 7.,

            idle_in_pop: false,
            forcing: Forcing::Sine {
                offset: 1.,
                amplitude,
                frequency,
                delay,
                damping,
                phase,
                hold_before_delay: hold,
                stop_after: cap,
            },
        })
        .unwrap();
        let events = forcing
            .breakpoints_in(-1., 2.)
            .unwrap()
            .map(|event| event.unwrap().time)
            .collect::<Vec<_>>();
        let mut expected = Vec::new();
        if hold {
            expected.push(delay);
        }
        if let Some(cap) = cap
            && (!hold || cap > 0.)
        {
            expected.push(delay + cap);
        }
        expected.sort_by(f64::total_cmp);
        assert_eq!(events, expected);
        close(forcing.dc(), 7., 0.);
        let wave = Waveform::Prepared(forcing);
        let mut samples = vec![-0.75, -0.25, 0., delay, 0.25, 1., 2.];
        samples.extend(expected);
        for time in samples {
            for side in [Limit::Left, Limit::Right] {
                let (elapsed, active) = if hold
                    && (time < delay || (oracle_math::equal(time, delay) && side == Limit::Left))
                {
                    (0., false)
                } else if let Some(cap) = cap
                    && (time > delay + cap
                        || (oracle_math::equal(time, delay + cap) && side == Limit::Right))
                {
                    (cap, false)
                } else {
                    (time - delay, true)
                };
                let (value, derivative) = at(elapsed);
                let jet = wave.taylor_at(time, 0.125, 2, side).unwrap();
                close(jet[0], value, 2e-13);
                close(jet[1], if active { 0.125 * derivative } else { 0. }, 2e-13);
                if !active {
                    close(jet[2], 0., 0.);
                }
            }
        }
    }
}

#[test]
fn exponential_independent_delays_and_analytic_derivatives() {
    use model_normalize_ngspice::waveform::ExponentialForcing;
    for (rise_delay, fall_delay) in [(-0.5, 0.25), (0.25, -0.5), (0., 0.), (0.25, 0.75)] {
        let exp = ExponentialForcing {
            initial: 1.,
            pulsed: 3.,
            rise_delay,
            fall_delay,
            rise_tau: 0.25,
            fall_tau: 0.5,
        };
        let transition = |time: f64, delay: f64, tau: f64, side| {
            if time < delay || (oracle_math::equal(time, delay) && side == Limit::Left) {
                (0., 0., 0.)
            } else {
                let e = (-(time - delay) / tau).exp();
                (-(-(time - delay) / tau).exp_m1(), e / tau, -e / (tau * tau))
            }
        };
        let expected = |time, side| {
            let r = transition(time, rise_delay, exp.rise_tau, side);
            let f = transition(time, fall_delay, exp.fall_tau, side);
            [2_f64.mul_add(r.0 - f.0, 1.), 2. * (r.1 - f.1), r.2 - f.2]
        };
        let forcing = PreparedForcing::new(ResolvedWaveform {
            dc: 7.,

            idle_in_pop: false,
            forcing: Forcing::Exponential(exp),
        })
        .unwrap();
        let mut events = vec![rise_delay, fall_delay];
        events.sort_by(f64::total_cmp);
        events.dedup();
        assert_eq!(
            forcing
                .breakpoints_in(-1., 3.)
                .unwrap()
                .map(|event| event.unwrap().time)
                .collect::<Vec<_>>(),
            events
        );
        let wave = Waveform::Prepared(forcing);
        let mut times = vec![-1., 0., 0.5, 1., 3.];
        times.extend(events);
        for time in times {
            for side in [Limit::Left, Limit::Right] {
                for (value, want) in wave
                    .taylor_at(time, 1., 2, side)
                    .unwrap()
                    .iter()
                    .zip(expected(time, side))
                {
                    close(*value, want, 2e-14);
                }
            }
        }
    }
}

#[test]
fn actual_ltspice_prepared_waveforms_drive_transient_with_exact_cutoffs() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        "* linked LTspice waveform witness\n.param cycle_count=1.5\nV1 a 0 DC 7 SINE(1 2 1Meg 1u 1e5 30 1.5)\nV2 b 0 EXP(1 3 5u 2u 1u 3u)\nI1 0 c PULSE(0 1 1u .1u .1u 8u 10u {cycle_count})\nR1 c 0 1\nV3 d 0 SINE(1 2 0 1u 1e5 30)\n.end\n",
        InputFormat::LtspiceDeck,
    );
    assert_eq!(bundle.waveforms.len(), 4);
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    let mut input =
        AnalysisInput::with_arguments(AnalysisKind::Transient, ["50n", "20u", "0", "50n"]);
    input.uic = true;
    let plot = config
        .plan(input)
        .unwrap()
        .run(&mut circuit, &config.context())
        .unwrap();
    let timelines = circuit
        .source_timelines(TransientTiming::new(50e-9, 20e-6, 50e-9).unwrap())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let pulse = timelines.iter().find(|source| source.name == "i1").unwrap();
    let cutoff = pulse
        .waveform
        .breakpoints_in(0., 20e-6)
        .unwrap()
        .last()
        .unwrap()
        .unwrap();
    // The parser's engineering-suffix multiplication can round differently
    // from a Rust decimal literal. Require the exact *bound* event in the plot.
    close(cutoff, 16e-6, 1e-19);
    for point in 0..plot.point_count() {
        let time = plot.value("time", point).unwrap().re;
        let elapsed = (time - 1e-6).clamp(0., 1.5e-6);
        let a = (2. * (-1e5 * elapsed).exp()).mul_add(
            (std::f64::consts::TAU * 1e6)
                .mul_add(elapsed, 30_f64.to_radians())
                .sin(),
            1.,
        );
        let rise = -(-(time - 5e-6).max(0.) / 2e-6).exp_m1();
        let fall = -(-(time - 1e-6).max(0.) / 3e-6).exp_m1();
        let b = 2_f64.mul_add(rise - fall, 1.);
        let phase = (time - 1e-6).max(0.) % 10e-6;
        // The accepted endpoint of a step landing on a discontinuity
        // is the incoming value; the restarted step uses the right limit.
        let c = if time > cutoff {
            0.
        } else {
            (phase / 1e-7)
                .min(1.)
                .min(((8.2e-6 - phase) / 1e-7).max(0.))
        };
        let d = 2_f64.mul_add(
            30_f64.to_radians().sin() * (-1e5 * (time - 1e-6).max(0.)).exp(),
            1.,
        );
        for (name, want) in [("v(a)", a), ("v(b)", b), ("v(c)", c), ("v(d)", d)] {
            close(plot.value(name, point).unwrap().re, want, 2e-8);
        }
    }
    assert!(
        (0..plot.point_count())
            .any(|point| plot.value("time", point).unwrap().re.to_bits() == cutoff.to_bits())
    );
}

#[test]
fn vendor_prepared_waveform_values_match_at_independent_samples() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        &include_str!("fixtures/ltspice_waveforms/waveforms-gear.cir")
            .replace(" plotwinsize=0", "")
            .replace(" numdgt=15", ""),
        InputFormat::LtspiceDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    let timelines = circuit
        .source_timelines(TransientTiming::new(20e-9, 20e-6, 20e-9).unwrap())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let waves = ["v1", "v2", "i1", "v3", "v4", "v5", "v6", "v7", "v8"].map(|name| {
        let source = timelines.iter().find(|source| source.name == name).unwrap();
        let Waveform::Prepared(wave) = &source.waveform else {
            panic!("expected prepared source {name}")
        };
        wave
    });
    assert_eq!(bundle.waveforms.len(), waves.len());
    close(waves[0].dc(), 7., 0.);
    let mut count = 0;
    for row in include_str!("fixtures/ltspice_waveforms/waveforms-gear.tsv").lines() {
        let numbers = row
            .split_ascii_whitespace()
            .map(|value| value.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let [time, expected @ ..] = numbers.as_slice() else {
            panic!("missing witness time")
        };
        assert_eq!(expected.len(), waves.len());
        // LTspice records a left landing value at zero for the negative
        // frequency train, and at its positive-delay counterpart's release.
        // The separate sided tests qualify both physical external limits.
        for (index, (wave, expected)) in waves.iter().zip(expected).enumerate() {
            let side = if (index == 5 && time.to_bits() == 0)
                || (index == 4 && time.to_bits() == 1e-6_f64.to_bits())
            {
                Limit::Left
            } else {
                Limit::Right
            };
            let actual = wave.value_at(*time, side).unwrap();
            assert!(
                (actual - expected).abs() <= 2e-10,
                "witness source {index} at {time:.17e}: {actual:.17e} != {expected:.17e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 139);
}

#[test]
fn deferred_exponential_binding_is_immutable_and_sided() {
    use model_normalize_ngspice::waveform::ExponentialDefaults;

    let wave = Waveform::Prepared(
        PreparedForcing::new(ResolvedWaveform {
            dc: 7.,
            forcing: Forcing::ExponentialDefaults(ExponentialDefaults {
                initial: 1.,
                pulsed: 3.,
                rise_delay: None,
                rise_tau: None,
                fall_delay: None,
                fall_tau: None,
                max_step_fraction: 0.001,
            }),
            idle_in_pop: false,
        })
        .unwrap(),
    );
    let declaration = wave.clone();
    assert!(wave.value_at(0., Limit::Right).is_err());
    assert!(wave.breakpoints_in(0., 1e-6).is_err());
    assert!(wave.taylor_at(0., 1e-9, 2, Limit::Right).is_err());
    for cap in [1e-9, 20e-9, 100e-9, 1e-9] {
        let timing = TransientTiming::new(100e-9, 2e-6, cap).unwrap();
        let delta = cap * 0.001;
        let concrete = wave.resolve(&timing).unwrap();
        let corners = concrete
            .breakpoints_in(0., 1e-6)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(corners.len(), 2);
        assert_eq!(corners[0].to_bits(), delta.to_bits());
        assert_eq!(corners[1].to_bits(), (2. * delta).to_bits());
        close(concrete.time_zero().unwrap(), 7., 0.);
        close(concrete.value_at(0., Limit::Right).unwrap(), 1., 0.);
        for t in [0., delta, 1.5 * delta, 2. * delta, 3. * delta] {
            let rise = -((delta - t).min(0.) / delta).exp_m1();
            let fall = -(2_f64.mul_add(delta, -t).min(0.) / delta).exp_m1();
            let expected = 2_f64.mul_add(rise - fall, 1.);
            close(concrete.value_at(t, Limit::Right).unwrap(), expected, 2e-15);
            close(
                wave.value_at_timed(t, Limit::Right, &timing).unwrap(),
                expected,
                2e-15,
            );
        }
        let left = concrete.taylor_at(delta, delta, 2, Limit::Left).unwrap();
        let right = concrete.taylor_at(delta, delta, 2, Limit::Right).unwrap();
        assert_eq!(left, [1., 0., 0.]);
        assert_eq!(right, [1., 2., -1.]);
        assert_eq!(wave, declaration);
    }
}

#[test]
fn deferred_ltspice_exp_uses_analysis_cap_for_rc_startup_and_direct_loads() {
    use model_preprocess_command::WorkBudget;
    use ngspice_rs::analysis::prepared_plan::PreparedAnalysisPlan;
    use ngspice_rs::devices::subckt::PreparedDeclarations;

    // Independent LTspice 24.0.12 observations: default tau = actual
    // maximum step / 1000, and a negative rise delay changes transient
    // startup even when the explicit operating-point bias is 7 V.
    for (tran, cap) in [
        ("100n 2u 0 20n", 20e-9),
        ("100n 2u 0 10n", 10e-9),
        ("100n 2u", 2e-6 / 1024.),
    ] {
        for nonlinear in ["", "B1 c 0 I=1m*v(c)*abs(v(c))\n"] {
            let dir = tempfile::tempdir().unwrap();
            let deck = format!(
                "EXP timing witness\nV1 a 0 DC 7 EXP(1 3 -10p 0 1u 20n)\nR1 a b 1k\nC1 b 0 1n\nI1 0 c EXP(1m 3m -10p 0 1u 20n)\nR2 c 0 1k\n{nonlinear}.op\n.tran {tran}\n.end\n"
            );
            let bundle = prepare_deck(dir.path(), &deck, InputFormat::LtspiceDeck);
            let netlist = Parser::new()
                .parse_file(dir.path().join(&bundle.primary.filename))
                .unwrap();
            let work = WorkBudget::default();
            let plan = PreparedAnalysisPlan::bind(
                ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
                bundle.analysis_plan.as_ref().unwrap(),
                PreparedDeclarations {
                    waveforms: &bundle.waveforms,
                    pwl_resistors: &bundle.pwl_resistors,
                    bsim3: Some(&bundle.bsim3),
                },
                |_, _| unreachable!("no sweep targets"),
                None,
                &work,
            )
            .unwrap();
            let startup = 2_f64.mul_add(-(-10e-12 / (cap * 0.001_f64)).exp_m1(), 1.);
            let mut seen = 0;
            plan.run(&work, |result| {
                for plot in result.plots {
                    if plot.column("time").is_none() {
                        close(plot.value("v(a)", 0).unwrap().re, 7., 1e-9);
                        close(plot.value("v(b)", 0).unwrap().re, 7., 1e-8);
                    } else {
                        close(plot.value("v(a)", 0).unwrap().re, startup, 1e-9);
                        close(plot.value("v(b)", 0).unwrap().re, startup, 1e-8);
                        // KCL with the quadratic load gives x + x² = startup.
                        let expected = if nonlinear.is_empty() {
                            startup
                        } else {
                            2. * startup / (1. + 4_f64.mul_add(startup, 1.).sqrt())
                        };
                        close(plot.value("v(c)", 0).unwrap().re, expected, 1e-7);
                    }
                    seen += 1;
                }
                Ok(())
            })
            .unwrap();
            assert_eq!(seen, 2);
        }
    }
}

#[test]
fn deferred_exp_matches_independent_ltspice_samples() {
    // Measured with LTspice 24.0.12 on an independent voltage source and
    // 1 kΩ load, using uncompressed transient output. Sample timestamps are
    // the actual vendor output timestamps, not interpolated nominal times.
    let cases = [
        (
            "0 2u 0 1n",
            1e-9,
            [
                (1.000_000_22e-6, 1.394_962_403_996_421),
                (1.000_001_019_999_999e-6, 2.278_810_119_267_919),
                (1.000_003_019_999_998e-6, 2.902_397_563_105_125),
                (1.800_023_000_000_023e-6, 2.481_602_364_117_141),
            ],
        ),
        (
            "0 2u 0 10n",
            10e-9,
            [
                (1.000_002_2e-6, 1.394_962_404_064_397),
                (1.000_010_2e-6, 2.278_810_119_664_986),
                (1.000_030_200_000_001e-6, 2.902_397_563_282_871),
                (1.800_229_999_999_997e-6, 2.481_295_704_168_206),
            ],
        ),
        (
            "0 2u 0 20n",
            20e-9,
            [
                (1.000_004_4e-6, 1.394_962_404_081_391),
                (1.000_020_4e-6, 2.278_810_119_672_622),
                (1.000_060_400_000_002e-6, 2.902_397_563_283_904),
                (1.800_46e-6, 2.480_955_045_333_511),
            ],
        ),
        (
            "0 2u 0 100n",
            100e-9,
            [
                (1.000_022e-6, 1.394_962_404_074_594),
                (1.000_102e-6, 2.278_810_119_657_35),
                (1.000_302_000_000_002e-6, 2.902_397_563_277_703),
                (1.802_3e-6, 2.478_232_593_473_902),
            ],
        ),
        (
            "100n 2u",
            2e-6 / 1024.,
            [
                (1.000_000_429_687_5e-6, 1.394_962_404_056_24),
                (1.000_001_992_187_5e-6, 2.278_810_119_842_139),
                (1.000_005_898_437_502e-6, 2.902_397_563_368_023),
                (1.800_826_171_875_007e-6, 2.480_412_860_520_232),
            ],
        ),
    ];
    for (tran, cap, samples) in cases {
        let dir = tempfile::tempdir().unwrap();
        let deck = format!(
            "EXP waveform witness\nV1 a 0 EXP(1 3 1u 0 1.5u 1u)\nR1 a 0 1k\n.tran {tran}\n.end\n"
        );
        let bundle = prepare_deck(dir.path(), &deck, InputFormat::LtspiceDeck);
        let netlist = Parser::new()
            .parse_file(dir.path().join(&bundle.primary.filename))
            .unwrap();
        let circuit = RunConfig::from_netlist(&netlist)
            .unwrap()
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &bundle.waveforms,
                    pwl_resistors: &bundle.pwl_resistors,
                    bsim3: Some(&bundle.bsim3),
                },
            )
            .unwrap();
        let timeline = circuit
            .source_timelines(TransientTiming::new(100e-9, 2e-6, cap).unwrap())
            .next()
            .unwrap()
            .unwrap();
        for (time, expected) in samples {
            close(
                timeline.waveform.value_at(time, Limit::Right).unwrap(),
                expected,
                1e-9,
            );
        }
    }
}

#[test]
fn nested_prepared_repeat_uses_exact_events_and_physical_slopes() {
    // Independently measured on LTspice 24.0.12 at half-second intervals.
    // The repeated inner body has nonzero first time and the outer body
    // has a relative-time suffix, so a simple periodic flattening is wrong.
    let source = "PWL REPEAT FOR 3 (0 1 1 3) REPEAT FOR 2 (.5 2 1.5 4) ENDREPEAT (+1 5) ENDREPEAT";
    let expected = [
        1., 2., 3., 2., 3., 4., 2., 3., 4., 4.5, 5., 4., 3., 2., 3., 4., 2., 3., 4., 4.5, 5., 4.,
        3., 2., 3., 4., 2., 3., 4., 4.5, 5., 5., 5.,
    ];
    let dir = tempfile::tempdir().unwrap();
    let deck = format!(
        "Nested repeat witness\nV1 a 0 {source}\nI1 0 b {source}\nR1 a 0 1\nR2 b 0 1\n.tran 0.125 16 0 0.125\n.end\n"
    );
    let bundle = prepare_deck(dir.path(), &deck, InputFormat::LtspiceDeck);
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    let timing = TransientTiming::new(0.125, 16., 0.125).unwrap();
    let sources = circuit
        .source_timelines(timing)
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(sources.len(), 2);
    for source in &sources {
        let waveform = &source.waveform;
        for (index, want) in expected.iter().enumerate() {
            let time = f64::from(u32::try_from(index).unwrap()) * 0.5;
            for side in [Limit::Left, Limit::Right] {
                close(waveform.value_at(time, side).unwrap(), *want, 1e-14);
            }
        }
        let times = waveform
            .breakpoints_in(0., 16.)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert!(times.len() > 15);
        for pair in times.windows(2) {
            let [a, b] = pair else {
                unreachable!("window of two")
            };
            assert!(a < b);
            let va = waveform.value_at(*a, Limit::Right).unwrap();
            let vb = waveform.value_at(*b, Limit::Left).unwrap();
            for (time, side, value) in [(*a, Limit::Right, va), (*b, Limit::Left, vb)] {
                let jet = waveform.taylor_at(time, b - a, 2, side).unwrap();
                close(jet[0], value, 1e-14);
                close(jet[1], vb - va, 1e-14);
                close(jet[2], 0., 0.);
            }
        }
    }
    let work = model_preprocess_command::WorkBudget::default();
    let plan = ngspice_rs::analysis::prepared_plan::PreparedAnalysisPlan::bind(
        ngspice_rs::netlist::ParsedDeck::electrical_only(netlist),
        bundle.analysis_plan.as_ref().unwrap(),
        ngspice_rs::devices::subckt::PreparedDeclarations {
            waveforms: &bundle.waveforms,
            pwl_resistors: &bundle.pwl_resistors,
            bsim3: Some(&bundle.bsim3),
        },
        |_, _| unreachable!("no sweep targets"),
        None,
        &work,
    )
    .unwrap();
    let mut seen = 0;
    plan.run(&work, |result| {
        for plot in result.plots {
            assert!(plot.point_count() > 0);
            for index in 0..plot.point_count() {
                let t = plot.value("time", index).unwrap().re;
                // The vendor samples bracket every physical segment endpoint.
                let upper =
                    (0..expected.len()).find(|&i| f64::from(u32::try_from(i).unwrap()) * 0.5 > t);
                let value = upper.map_or(expected[expected.len() - 1], |upper| {
                    let lower = upper - 1;
                    let fraction = 2_f64.mul_add(t, -f64::from(u32::try_from(lower).unwrap()));
                    fraction.mul_add(expected[upper] - expected[lower], expected[lower])
                });
                close(plot.value("v(a)", index).unwrap().re, value, 1e-10);
                close(plot.value("v(b)", index).unwrap().re, value, 1e-10);
            }
            seen += 1;
        }
        Ok(())
    })
    .unwrap();
    assert_eq!(seen, 1);
}

#[test]
fn structured_repeat_event_windows_seek_without_expansion_and_report_late_errors() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        "Large repeat witness\nV1 a 0 PWL REPEAT FOR 1000000000 REPEAT FOR 1000 (0 1 1 3 2 2) ENDREPEAT (+1 9) ENDREPEAT\nV2 b 0 PWL REPEAT FOREVER (0 1 .25 3 1 2) ENDREPEAT\nR1 a 0 1k\nR2 b 0 1k\n.end\n",
        InputFormat::LtspiceDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let mut circuit = RunConfig::from_netlist(&netlist)
        .unwrap()
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    let system = circuit.linear_system().unwrap();
    let timelines = circuit
        .source_timelines(TransientTiming::new(1., 1e16, 1.).unwrap())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let finite = &timelines
        .iter()
        .find(|source| source.name == "v1")
        .unwrap()
        .waveform;
    let end = 2_001_000_000_000.;
    let tail = finite
        .breakpoints_in(end - 2., end + 1.)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(tail.last().copied(), Some(end));
    close(finite.value_at(end + 1., Limit::Right).unwrap(), 9., 0.);
    let forever = &timelines
        .iter()
        .find(|source| source.name == "v2")
        .unwrap()
        .waveform;
    let boundary = 2_f64.powi(51);
    // Fractional knots cease to be distinguishable when the absolute
    // coordinate crosses the binary64 precision boundary.
    for end in [boundary, boundary + 2.] {
        let mut events = forever.breakpoints_in(boundary - 2., end).unwrap();
        assert!(events.next().unwrap().is_ok());
        assert!(events.collect::<Result<Vec<_>, _>>().is_err());
        let mut merged = system.breakpoints_in(boundary - 2., end).unwrap();
        assert!(merged.next().unwrap().is_ok());
        assert!(merged.collect::<Result<Vec<_>, _>>().is_err());
    }
}

fn clocked_pwl(knots: Vec<Knot>) -> PreparedForcing {
    use model_normalize_ngspice::waveform::TriggerControl;
    PreparedForcing::new(ResolvedWaveform {
        dc: 7.,
        forcing: Forcing::Triggered {
            control: TriggerControl::new("v(gate)".into(), Vec::new()),
            waveform: Box::new(Forcing::PiecewiseLinear {
                knots,
                repeat: None,
            }),
        },
        idle_in_pop: false,
    })
    .unwrap()
}

#[test]
fn trigger_clock_restarts_without_mutating_the_accepted_waveform() {
    use model_normalize_ngspice::waveform::TriggerClock;
    let forcing = clocked_pwl(vec![
        Knot {
            time: 0.,
            left: 1.,
            right: 2.,
        },
        Knot {
            time: 0.1,
            left: 3.,
            right: 5.,
        },
        Knot {
            time: 0.2,
            left: 7.,
            right: 7.,
        },
    ]);
    let disabled = TriggerClock::Disabled;
    assert_eq!(forcing.dc(), 7.);
    assert_eq!(
        forcing
            .trigger_control()
            .unwrap()
            .expressions()
            .collect::<Vec<_>>(),
        ["v(gate)"]
    );
    assert!(forcing.value_at(1., Limit::Right).is_err());
    assert!(forcing.breakpoints_in(0., 1.).is_err());
    for origin in [1., 5., 1000.] {
        let run = disabled.transition(origin, 1.).unwrap();
        let event = origin + 0.1;
        // The shifted event is not recovered by naive subtraction.
        assert_ne!((event - origin).to_bits(), 0.1_f64.to_bits());
        assert_eq!(
            forcing
                .clocked_next_event(disabled, origin, origin + 1.)
                .unwrap(),
            None
        );
        assert_eq!(
            forcing
                .clocked_next_event(run, origin, origin + 1.)
                .unwrap(),
            Some(event)
        );
        assert_eq!(
            forcing.clocked_next_event(run, event, origin + 1.).unwrap(),
            Some(origin + 0.2)
        );
        close(
            forcing.clocked_value(run, event, Limit::Left).unwrap(),
            3.,
            0.,
        );
        close(
            forcing.clocked_value(run, event, Limit::Right).unwrap(),
            5.,
            0.,
        );
        let left = forcing
            .clocked_taylor(run, event, 0.1, 2, Limit::Left)
            .unwrap();
        let right = forcing
            .clocked_taylor(run, event, 0.1, 2, Limit::Right)
            .unwrap();
        for (observed, expected) in left.iter().zip([3., 1., 0.]) {
            close(*observed, expected, 1e-14);
        }
        for (observed, expected) in right.iter().zip([5., 2., 0.]) {
            close(*observed, expected, 1e-14);
        }
        // A tentative falling transition cannot consume the old accepted clock.
        let rejected = run.transition(event, 0.).unwrap();
        assert_eq!(rejected, disabled);
        assert_eq!(
            forcing
                .clocked_taylor(rejected, event, 0.1, 2, Limit::Right)
                .unwrap(),
            [2., 0., 0.]
        );
        close(
            forcing.clocked_value(run, event, Limit::Right).unwrap(),
            5.,
            0.,
        );
        let restarted = rejected.transition(event + 1., 1.).unwrap();
        assert_eq!(
            forcing
                .clocked_next_event(restarted, event + 1., event + 2.)
                .unwrap(),
            Some(event + 1. + 0.1)
        );
        close(
            forcing
                .clocked_value(restarted, event + 1., Limit::Right)
                .unwrap(),
            2.,
            0.,
        );
    }
}

#[test]
fn trigger_clock_rejects_shifted_event_collisions_without_a_time_tolerance() {
    use model_normalize_ngspice::waveform::TriggerClock;
    let forcing = clocked_pwl(vec![
        Knot {
            time: 0.,
            left: 0.,
            right: 0.,
        },
        Knot {
            time: 1.,
            left: 1.,
            right: 2.,
        },
        Knot {
            time: 1.25,
            left: 3.,
            right: 4.,
        },
        Knot {
            time: 4.,
            left: 5.,
            right: 5.,
        },
    ]);
    let origin = 2_f64.powi(51);
    let clock = TriggerClock::Running { origin };
    assert!(
        forcing
            .clocked_next_event(clock, origin, origin + 1.)
            .is_err()
    );
    assert!(
        forcing
            .clocked_value(clock, origin + 1., Limit::Left)
            .is_err()
    );
    assert!(
        forcing
            .clocked_taylor(clock, origin + 1., 1., 2, Limit::Right)
            .is_err()
    );
    // Distinct events at a smaller absolute origin still retain both sides.
    let origin = 2_f64.powi(49);
    let clock = TriggerClock::Running { origin };
    assert_eq!(
        forcing
            .clocked_next_event(clock, origin, origin + 4.)
            .unwrap(),
        Some(origin + 1.)
    );
    assert_eq!(
        forcing
            .clocked_next_event(clock, origin + 1., origin + 4.)
            .unwrap(),
        Some(origin + 1.25)
    );
    close(
        forcing
            .clocked_value(clock, origin + 1., Limit::Right)
            .unwrap(),
        2.,
        0.,
    );
    close(
        forcing
            .clocked_value(clock, origin + 1.25, Limit::Left)
            .unwrap(),
        3.,
        0.,
    );
}

#[test]
fn prepared_trigger_controls_bind_to_each_lexical_electrical_occurrence() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        "Trigger occurrence witness\n.subckt cell p n ctl params: gain=2 thr=.25\n.func gate(x) {x > thr}\nVsense ctl local 0\nRlocal local n 1k\nVdrive p n DC {gain*3} PWL(0 2 3 {gain}) TRIGGER {gate(V(ctl)) & (I(Vsense)>0)} AC 2\n.ends cell\nVctl1 c 0 1\nVctl2 d 0 1\nX1 a 0 c cell\nX2 b 0 d cell gain=4\nR1 a 0 1k\nR2 b 0 1k\n.end\n",
        InputFormat::LtspiceDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config
        .prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: &bundle.waveforms,
                pwl_resistors: &bundle.pwl_resistors,
                bsim3: Some(&bundle.bsim3),
            },
        )
        .unwrap();
    for (name, control, branch, dc) in [
        ("v.x1.vdrive", "c", "v.x1.vsense", 6.),
        ("v.x2.vdrive", "d", "v.x2.vsense", 12.),
    ] {
        let device = circuit.device(name).unwrap();
        assert_eq!(device.external_terminals().len(), 2);
        let control_node = circuit.nodes().get(control).unwrap();
        assert!(device.terminals().contains(&control_node));
        assert_eq!(device.controlling_sources().len(), 1);
        assert_eq!(device.controlling_sources()[0].name, branch);
        let (_, waveform) = device.independent_waveform().unwrap();
        assert_eq!(waveform.time_zero().unwrap(), dc);
    }
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
    close(plot.value("v(a)", 0).unwrap().re, 6., 1e-10);
    close(plot.value("v(b)", 0).unwrap().re, 12., 1e-10);
    let ac = AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "2", "1k", "2k"])
        .resolve()
        .unwrap()
        .run(&mut circuit, &config.context())
        .unwrap();
    for index in 0..ac.point_count() {
        for node in ["v(a)", "v(b)"] {
            let value = ac.value(node, index).unwrap();
            close(value.re, 2., 1e-10);
            close(value.im, 0., 1e-10);
        }
    }
}

#[test]
fn triggered_sources_localize_nonlinear_control_and_restart_in_accepted_history() {
    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        "Trigger transient witness\nVctl ctl 0 PWL(0 0 2m 1 4m 0 6m 1 8m 0)\nVdrive vout 0 PWL(0 2 .5m 3 1m 4) TRIGGER {V(ctl)*V(ctl)+.25}\nIload 0 iout PWL(0 0 .5m 1m 1m 2m) TRIGGER {V(ctl)*V(ctl)+.25}\nRv vout 0 1k\nRi iout 0 1k\n.end\n",
        InputFormat::LtspiceDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    for step in ["1.7m", "370u", "83u"] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &bundle.waveforms,
                    pwl_resistors: &bundle.pwl_resistors,
                    bsim3: Some(&bundle.bsim3),
                },
            )
            .unwrap();
        circuit.set_observations(&["i(iload)".into()]).unwrap();
        let plot = AnalysisInput::with_arguments(AnalysisKind::Transient, [step, "8m", "0", step])
            .resolve()
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
        for boundary in [1e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 5.5e-3, 6e-3, 7e-3] {
            assert!(
                (0..plot.point_count())
                    .any(|i| (plot.value("time", i).unwrap().re - boundary).abs() < 1e-15),
                "missing clock boundary {boundary:e} with step {step}"
            );
        }
        for index in 0..plot.point_count() {
            let time = plot.value("time", index).unwrap().re;
            // At a falling threshold the driver publishes its right germ.
            // Compare away from the adjacent-representable-time bracket.
            if [3e-3, 7e-3].iter().any(|at| (time - at).abs() < 1e-15) {
                continue;
            }
            let elapsed = if (1e-3..3e-3).contains(&time) {
                time - 1e-3
            } else if (5e-3..7e-3).contains(&time) {
                time - 5e-3
            } else {
                0.
            };
            let current = 2. * time.min(1e-3);
            let voltage = oracle_math::add_product(2., 2000., elapsed.min(1e-3));
            close(plot.value("v(vout)", index).unwrap().re, voltage, 1e-8);
            close(
                plot.value("v(iout)", index).unwrap().re,
                current * 1e3,
                1e-8,
            );
            close(plot.value("i(iload)", index).unwrap().re, current, 1e-11);
            close(
                plot.value("i(vdrive)", index).unwrap().re,
                -voltage * 1e-3,
                1e-11,
            );
        }
    }
}

#[test]
fn independent_ltspice_trigger_samples_converge_to_exact_crossings() {
    let mut counts = [0; 3];
    for line in include_str!("fixtures/ltspice_waveforms/trigger-nonlinear.tsv").lines() {
        let mut fields = line.split_whitespace();
        let (index, cap) = match fields.next().unwrap() {
            "10u" => (0, 10e-6),
            "1u" => (1, 1e-6),
            "100n" => (2, 100e-9),
            other => panic!("unknown integration cap {other}"),
        };
        let values = fields
            .map(|field| field.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let [time, voltage, load_voltage, load_current, drive_current] = values[..] else {
            panic!("invalid independent trace row");
        };
        let elapsed = if (1e-3..3e-3).contains(&time) {
            time - 1e-3
        } else if (5e-3..7e-3).contains(&time) {
            time - 5e-3
        } else {
            0.
        };
        // The vendor quantizes the onset to an accepted step; the exact
        // physical crossing is independent of the chosen integration cap.
        close(
            voltage,
            oracle_math::add_product(2., 2000., elapsed.min(1e-3)),
            oracle_math::product_add(2000., cap, 1e-10),
        );
        close(drive_current, -voltage * 1e-3, 1e-12);
        close(load_current, 2. * time.min(1e-3), 1e-12);
        close(load_voltage, load_current * 1e3, 1e-10);
        counts[index] += 1;
    }
    assert_eq!(counts, [17; 3]);
}

#[test]
fn triggered_nonlinear_storage_matches_independent_reference() {
    use ngspice_rs::analysis::{
        OutputSampling, TimingSegment, TransientSchedule, companion_transient,
    };

    let dir = tempfile::tempdir().unwrap();
    let bundle = prepare_deck(
        dir.path(),
        "Triggered waveform nonlinear storage witness\nVctl ctl 0 PWL(0 0 2m 1 4m 0 6m 1 8m 0)\nVdrive drive 0 PWL(0 0 1m 1) TRIGGER {V(ctl)*V(ctl)+0.25}\nR1 drive load 1k\nC1 load 0 100n\nB1 load 0 I=0.001*V(load)*V(load)\n.options reltol=1e-8 vntol=1n abstol=1p\n.end\n",
        InputFormat::LtspiceDeck,
    );
    let netlist = Parser::new()
        .parse_file(dir.path().join(&bundle.primary.filename))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let reference = include_str!("fixtures/ltspice_waveforms/trigger-storage.tsv");
    for cap in [370e-6, 83e-6] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: &bundle.waveforms,
                    pwl_resistors: &bundle.pwl_resistors,
                    bsim3: Some(&bundle.bsim3),
                },
            )
            .unwrap();
        circuit.set_observations(&["i(c1)".into()]).unwrap();
        let mut input = AnalysisInput::new(AnalysisKind::Transient);
        input.transient_schedule = Some(
            TransientSchedule::new(
                0.,
                vec![TimingSegment {
                    until: 8e-3,
                    step: 250e-6,
                }],
                vec![TimingSegment {
                    until: 8e-3,
                    step: cap,
                }],
                cap,
                OutputSampling::Land,
            )
            .unwrap(),
        );
        let plan = config.plan(input).unwrap();
        let (plot, stats) = companion_transient(&mut circuit, &plan, &config.context()).unwrap();
        assert!(stats.accepted > plot.point_count());
        assert!(stats.restart_error_probes > 0);
        for line in reference.lines() {
            let values = line
                .split_ascii_whitespace()
                .map(|field| field.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let [time, drive, load, capacitor, source] = values[..] else {
                panic!("invalid independent reference row");
            };
            let index = (0..plot.point_count())
                .find(|&index| (plot.value("time", index).unwrap().re - time).abs() < 1e-15)
                .unwrap();
            // The vendor quantizes the enable event by at most one 100 ns
            // integration step: 100 uV of drive uncertainty for a 1 V/ms ramp.
            // Away from reset edges the RC load is contractive; the same
            // envelope covers its response, with 10 uV numerical allowance.
            for (name, value, tolerance) in [
                ("v(drive)", drive, 110e-6),
                ("v(load)", load, 110e-6),
                ("i(c1)", capacitor, 220e-9),
                ("i(vdrive)", source, 220e-9),
            ] {
                close(plot.value(name, index).unwrap().re, value, tolerance);
            }
        }
    }
}

#[test]
fn typed_current_source_clocks_share_voltage_source_event_semantics() {
    use model_normalize_ngspice::waveform::{
        LtspicePoint, LtspicePwl, LtspicePwlSection, LtspiceWaveform, TriggerControl, WaveformSpec,
    };

    let (netlist, config) = derivative_deck(
        "Vctl ctl 0 PWL(0 0 2m 1 4m 0 6m 1 8m 0)\nI1 0 load DC 0 AC 2\nR1 load 0 1k",
    );
    // Qualify the producer-neutral runtime contract directly. LTspice's
    // current-source syntax itself deliberately does not emit this law.
    let mut declaration = derivative_declaration(WaveformSpec::LtspiceTriggered {
        waveform: LtspiceWaveform::Pwl(LtspicePwl {
            sections: vec![LtspicePwlSection::Points(
                [("0", "0"), ("1m", "2m")]
                    .map(|(time, value)| LtspicePoint {
                        time: time.into(),
                        relative: false,
                        value: value.into(),
                    })
                    .to_vec(),
            )],
            time_scale: "1".into(),
            value_scale: "1".into(),
        }),
        control: TriggerControl::new("V(ctl)*V(ctl)+.25".into(), Vec::new()),
    });
    declaration.source = "i1".into();
    for step in ["1.7m", "83u"] {
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: std::slice::from_ref(&declaration),
                    ..Default::default()
                },
            )
            .unwrap();
        circuit.set_observations(&["i(i1)".into()]).unwrap();
        let plot = AnalysisInput::with_arguments(AnalysisKind::Transient, [step, "8m", "0", step])
            .resolve()
            .unwrap()
            .run(&mut circuit, &config.context())
            .unwrap();
        for index in 0..plot.point_count() {
            let time = plot.value("time", index).unwrap().re;
            if [3e-3, 7e-3].iter().any(|at| (time - at).abs() < 1e-15) {
                continue;
            }
            let elapsed = if (1e-3..3e-3).contains(&time) {
                time - 1e-3
            } else if (5e-3..7e-3).contains(&time) {
                time - 5e-3
            } else {
                0.
            };
            let current = 2. * elapsed.min(1e-3);
            close(
                plot.value("v(load)", index).unwrap().re,
                current * 1e3,
                1e-8,
            );
            close(plot.value("i(i1)", index).unwrap().re, current, 1e-11);
        }
    }
}

/// Integrate an independent first-order state over a prescribed affine input.
fn filtered_affine_segment(state: f64, start: f64, end: f64, dt: f64, tau: f64) -> f64 {
    let slope = (end - start) / dt;
    let offset = slope * tau;
    (state - start + offset).mul_add((-dt / tau).exp(), end - offset)
}

#[test]
#[expect(
    clippy::too_many_lines,
    reason = "the trigger, held value, and physical relaxation state are checked across one accepted trajectory"
)]
fn triggered_waveform_preserves_independent_physical_relaxation_states() {
    use model_normalize_ngspice::waveform::{
        LtspicePoint, LtspicePwl, LtspicePwlSection, LtspiceWaveform, TriggerControl, WaveformSpec,
    };

    // The local triangle returns to its initial voltage before disable,
    // eliminating ideal-source impulses while the internal states remain
    // out of equilibrium. A second enable must restart only the source clock.
    let mut declaration = derivative_declaration(WaveformSpec::LtspiceTriggered {
        waveform: LtspiceWaveform::Pwl(LtspicePwl {
            sections: vec![LtspicePwlSection::Points(
                [("0", "-1"), ("0.75u", "-0.5"), ("1.5u", "-1")]
                    .map(|(time, value)| LtspicePoint {
                        time: time.into(),
                        relative: false,
                        value: value.into(),
                    })
                    .to_vec(),
            )],
            time_scale: "1".into(),
            value_scale: "1".into(),
        }),
        control: TriggerControl::new("V(ctl)*V(ctl)+.25".into(), Vec::new()),
    });
    declaration.source = "vg".into();
    declaration.dc_override = Some("-1".into());
    let power = |gate: f64| 1e-3 * 0.2 * (oracle_math::product_sub(2. * (gate + 2.), 0.2, 0.04));
    let segments = [
        (0., -1.),
        (1e-6, -1.),
        (1.75e-6, -0.5),
        (2.5e-6, -1.),
        (5e-6, -1.),
        (5.75e-6, -0.5),
        (6.25e-6, -5. / 6.),
    ];
    let filter = |tau, input: &dyn Fn(f64) -> f64| {
        segments
            .windows(2)
            .fold(input(segments[0].1), |state_value, pair| {
                filtered_affine_segment(
                    state_value,
                    input(pair[0].1),
                    input(pair[1].1),
                    pair[1].0 - pair[0].0,
                    tau,
                )
            })
    };
    let expected = [
        filter(5e-7, &|gate| gate),
        filter(5e-7, &|gate| gate - 0.2),
        filter(4e-7, &power),
    ];
    for (method, cap) in [
        ("trap", "19n"),
        ("trap", "7n"),
        ("gear", "19n"),
        ("gear", "7n"),
    ] {
        let (netlist, config) = derivative_deck(&format!(
            "Vctl ctl 0 PWL(0 0 2u 1 4u 0 6u 1 8u 0)\n\
             Vd d 0 0.2\nVg g 0 DC -1\nJ1 d g 0 jm\n\
             .model jm njf(level=2 vto=-2 beta=1m lambda=0 p=2 q=2 z=0 vst=0 xi=1000 \
             taug=500n taud=400n delta=0.1 cgs=3p cgd=1p cds=2p)\n\
             .options method={method} abstol=1p chgtol=1e-18"
        ));
        let mut circuit = config
            .prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: std::slice::from_ref(&declaration),
                    ..Default::default()
                },
            )
            .unwrap();
        let plan = config
            .plan(AnalysisInput::with_arguments(
                AnalysisKind::Transient,
                ["25n", "6.25u", "0", cap],
            ))
            .unwrap();
        let (plot, stats) =
            ngspice_rs::analysis::companion_transient(&mut circuit, &plan, &config.context())
                .unwrap();
        eprintln!(
            "{method} {cap}: accepted={}, rejected={}",
            stats.accepted, stats.rejected
        );
        for index in 0..plot.point_count() {
            let time = plot.value("time", index).unwrap().re;
            let elapsed = if (1e-6..3e-6).contains(&time) {
                time - 1e-6
            } else if (5e-6..7e-6).contains(&time) {
                time - 5e-6
            } else {
                0.
            };
            let phase = (elapsed / 0.75e-6).min(2.);
            let gate = oracle_math::add_product(-1., 0.5, 1. - (phase - 1.).abs());
            close(plot.value("v(g)", index).unwrap().re, gate, 1e-8);
        }
        let index = circuit
            .devices()
            .iter()
            .position(|dev| dev.name() == "j1")
            .unwrap();
        let slots = circuit.devices()[index].physical_auxiliary_states();
        let state_rows = circuit.state_rows(index).unwrap();
        let values = circuit.final_transient_state().unwrap();
        assert_eq!(slots.len(), 3);
        for (((slot, expected), (tau, input)), tolerance) in slots
            .into_iter()
            .zip(expected)
            .zip([
                (5e-7_f64, -5. / 6.),
                (5e-7, -5. / 6. - 0.2),
                (4e-7, power(-5. / 6.)),
            ])
            .zip([1e-4, 1e-4, 1e-8])
        {
            let state_value = values[state_rows.start + slot];
            let rate = values[state_rows.start + slot + 1];
            eprintln!(
                "{method} {cap}: slot {slot}: actual {state_value:e}, expected {expected:e}, error {:e}, relaxation residual {:e}",
                state_value - expected,
                tau.mul_add(rate, state_value) - input
            );
            close(state_value, expected, tolerance);
            close(
                tau.mul_add(rate, state_value),
                input,
                oracle_math::product_add(2e-8, input.abs(), 1e-12),
            );
        }
    }
}

fn ordered_trigger_declaration(
    first: &str,
    following: &[&str],
) -> model_normalize_ngspice::waveform::PreparedWaveform {
    use model_normalize_ngspice::waveform::{
        LtspicePoint, LtspicePwl, LtspicePwlSection, LtspiceWaveform, TriggerControl, WaveformSpec,
    };
    derivative_declaration(WaveformSpec::LtspiceTriggered {
        waveform: LtspiceWaveform::Pwl(LtspicePwl {
            sections: vec![LtspicePwlSection::Points(
                [("0", "2"), ("1m", "4")]
                    .map(|(time, value)| LtspicePoint {
                        time: time.into(),
                        relative: false,
                        value: value.into(),
                    })
                    .to_vec(),
            )],
            time_scale: "1".into(),
            value_scale: "1".into(),
        }),
        control: TriggerControl::new(
            first.into(),
            following.iter().map(|value| (*value).to_owned()).collect(),
        ),
    })
}

#[test]
fn superseded_trigger_clauses_validate_without_creating_runtime_topology() {
    let (netlist, config) = derivative_deck("V1 out 0 0\nVctl ctl 0 1\nR1 ctl 0 1k\nR2 out 0 1k");
    let build = |first: &str, following: &[&str]| {
        let declaration = ordered_trigger_declaration(first, following);
        config.prepared_circuit(
            &netlist,
            ngspice_rs::devices::subckt::PreparedDeclarations {
                waveforms: std::slice::from_ref(&declaration),
                ..Default::default()
            },
        )
    };
    let baseline = build("v(ctl)", &[]).unwrap();
    let declaration = ordered_trigger_declaration("ddt(ddt(ddt(ddt(ddt(v(ctl))))))", &["v(ctl)"]);
    let bounded = ngspice_rs::devices::Circuit::from_prepared_netlist_with_limits(
        &netlist,
        &config.context().model_context(),
        ngspice_rs::devices::MutualLimits::default(),
        ngspice_rs::devices::ElaborationLimits {
            devices: baseline.devices().len(),
            ..Default::default()
        },
        None,
        ngspice_rs::devices::subckt::PreparedDeclarations {
            waveforms: std::slice::from_ref(&declaration),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(baseline.unknown_count(), bounded.unknown_count());
    assert_eq!(baseline.state_len(), bounded.state_len());
    assert_eq!(baseline.devices().len(), bounded.devices().len());
    // Every discarded clause is valid syntax, but would create a sense
    // branch/derivative state or fail evaluation if incorrectly executed.
    let mut repeated = build("ddt(v(ctl)) + i(R1)", &["sqrt(v(ctl)-2)", "v(ctl)"]).unwrap();
    assert_eq!(baseline.unknown_count(), repeated.unknown_count());
    assert_eq!(baseline.state_len(), repeated.state_len());
    assert_eq!(
        baseline
            .devices()
            .iter()
            .map(|device| device.name())
            .collect::<Vec<_>>(),
        repeated
            .devices()
            .iter()
            .map(|device| device.name())
            .collect::<Vec<_>>(),
    );
    let plot =
        AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
            .resolve()
            .unwrap()
            .run(&mut repeated, &config.context())
            .unwrap();
    close(plot.value("v(out)", 0).unwrap().re, 2., 1e-10);
}

#[test]
fn all_ordered_trigger_references_and_expression_operators_must_bind() {
    let (netlist, config) = derivative_deck("V1 out 0 0\nVctl ctl 0 1\nR1 out 0 1k");
    for invalid in [
        "v(missing)",
        "i(Vmissing)",
        "ddt(v(ctl),1)",
        "missing_function(v(ctl))",
        "missing_parameter",
    ] {
        for (first, last) in [(invalid, "v(ctl)"), ("v(ctl)", invalid)] {
            let declaration = ordered_trigger_declaration(first, &[last]);
            let result = config.prepared_circuit(
                &netlist,
                ngspice_rs::devices::subckt::PreparedDeclarations {
                    waveforms: std::slice::from_ref(&declaration),
                    ..Default::default()
                },
            );
            assert!(result.is_err(), "{first}; {last}");
        }
    }
}
