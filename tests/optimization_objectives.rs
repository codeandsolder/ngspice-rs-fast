//! Objective-only execution shares measurement policies with retained plots.
use ngspice_rs::analysis::optimization::objectives::{
    ObjectiveRequests, Observation, ObservationFailure, ObservationReduction, ObservationValue,
    PlotObjectivePlan, PlotObjectives, ScenarioPlan,
};
use ngspice_rs::analysis::{Plot, PlotFlags, PointSink, RunConfig, Variable, fourier, measure};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::{
    MeasureCard, MeasureEvent, MeasureRequest, MeasureStatistic, MeasureTransition, MeasureWindow,
    RequestedVector, VectorComponent, VectorRequest,
};
use ngspice_rs::netlist::eval::ParamScope;
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::{AnalysisKind, Complex, Real, SourceLoc};
use std::path::Path;

fn parsed(body: &str) -> ngspice_rs::netlist::parser::ParsedDeck {
    Parser::new()
        .parse_deck_with_output(&parse_deck_text(
            Path::new("objective.cir"),
            &format!("Objectives\n{body}\n.end\n"),
        ))
        .unwrap()
}

fn request(name: &str) -> VectorRequest {
    VectorRequest {
        vector: RequestedVector::Named {
            name: name.into(),
            component: None,
        },
        location: SourceLoc::new(Path::new("objective.cir").to_path_buf(), 1, 1),
    }
}

fn observation(name: &str, vector: &str, reduction: ObservationReduction) -> Observation {
    Observation {
        name: name.into(),
        vector: request(vector),
        reduction,
    }
}

fn header(width: usize) -> Plot {
    let mut plot = Plot::builder("tran1", "Transient Analysis", PlotFlags::Real);
    plot.push_variable(Variable::new("time", "time"));
    plot.push_variable(Variable::new("v(out)", "voltage"));
    plot.push_variable(Variable::new("v(ref)", "voltage"));
    for i in 3..width {
        plot.push_variable(Variable::new(format!("v(extra{i})"), "voltage"));
    }
    plot.build()
}

fn plot(rows: &[(Real, Real, Real)], width: usize) -> Plot {
    let mut plot = header(width);
    let mut row = vec![Complex::real(19.); width];
    for &(x, y, z) in rows {
        row[..3].copy_from_slice(&[Complex::real(x), Complex::real(y), Complex::real(z)]);
        plot.push_point(&row).unwrap();
    }
    plot
}

fn finish(plan: &ScenarioPlan, plot: &Plot, scope: &ParamScope) -> PlotObjectives {
    let mut sink = plan.sink(scope);
    sink.begin(&plot.header()).unwrap();
    for row in plot.rows() {
        sink.point(row).unwrap();
    }
    sink.end().unwrap();
    sink.finish().unwrap().remove(0)
}

#[test]
fn static_measurements_are_identical_without_retaining_rows() {
    let parsed = parsed(
        ".param base=2\n.func plus(x) {x+peak+base}\n\
         .meas tran derived param='plus(1)'\n\
         .meas tran peak MAX v(out) FROM=0.25 TO=3.75\n\
         .meas tran low MIN v(out)\n\
         .meas tran lo MIN_AT v(out)\n\
         .meas tran hi MAX_AT v(out)\n\
         .meas tran pp PP v(out)\n\
         .meas tran mean AVG v(out) FROM=0.25 TO=3.75\n\
         .meas tran area INTEG v(out) FROM=0.25 TO=3.75\n\
         .meas tran rms RMS v(out) FROM=0.25 TO=3.75\n\
         .meas tran lookup FIND v(out) AT=2.25\n\
         .meas tran rising WHEN v(out)=1 RISE=2\n\
         .meas tran moving WHEN v(out)=v(ref) CROSS=LAST\n\
         .meas tran distance TRIG v(out) VAL=1 RISE=1 TARG v(out) VAL=1 FALL=LAST",
    );
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let full = plot(
        &[
            (0., 0., 0.5),
            (0.5, 2., 0.5),
            (1., 0., 0.5),
            (1.5, 0., 0.5),
            (1.5, 2., 0.5),
            (2., 2., 1.),
            (2.5, 0., 1.),
            (3., 2., 1.),
            (3.5, 2., 1.),
            (4., 0., 1.),
        ],
        65,
    );
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            measurements: parsed.measurements.clone(),
            observations: vec![observation(
                "sample",
                "v(out)",
                ObservationReduction::At(2.25),
            )],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.required_columns(), [0, 1, 2]);
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let plan = ScenarioPlan::new(vec![bound]);
    let expected =
        measure::resolve_with_scope(&full, AnalysisKind::Transient, &parsed.measurements, &scope)
            .unwrap();
    let got = finish(&plan, &full, &scope);
    assert_eq!(got.measurements.unwrap(), expected);
    assert_eq!(got.retained_cells, 0);
    assert_eq!(got.accepted_points, 10);
    assert!(
        matches!(got.observations[0].value, Ok(ObservationValue::Scalar(point)) if point.value == Complex::real(1.))
    );
    // Reusing the same plan for another candidate does not reuse reductions.
    let second = plot(
        &[
            (0., 2., 1.),
            (1., 0., 1.),
            (2., 2., 1.),
            (3., 0., 1.),
            (4., 2., 1.),
        ],
        65,
    );
    assert_eq!(
        finish(&plan, &second, &scope).measurements,
        measure::resolve_with_scope(
            &second,
            AnalysisKind::Transient,
            &parsed.measurements,
            &scope
        )
    );
}

fn card(request: MeasureRequest) -> MeasureCard {
    let location = request_location();
    MeasureCard {
        analysis: AnalysisKind::Transient,
        analysis_location: location.clone(),
        name: "metric".into(),
        name_location: location.clone(),
        request,
        location,
    }
}

fn request_location() -> SourceLoc {
    SourceLoc::new(Path::new("objective.cir").to_path_buf(), 1, 1)
}

fn same_result(
    got: &ngspice_rs::primitives::SpiceResult<Vec<measure::Measurement>>,
    expected: &ngspice_rs::primitives::SpiceResult<Vec<measure::Measurement>>,
    card: &MeasureCard,
) {
    match (got, expected) {
        (Ok(got), Ok(expected)) => assert_eq!(got, expected, "{card:?}"),
        (Err(got), Err(expected)) => assert_eq!(
            std::mem::discriminant(got),
            std::mem::discriminant(expected),
            "{card:?}: {got} vs {expected}"
        ),
        _ => panic!("{card:?}: streamed {got:?}; retained {expected:?}"),
    }
}

fn window_requests(window: MeasureWindow) -> impl Iterator<Item = MeasureRequest> {
    let statistics = [
        MeasureStatistic::Min,
        MeasureStatistic::Max,
        MeasureStatistic::MinAt,
        MeasureStatistic::MaxAt,
        MeasureStatistic::PeakToPeak,
        MeasureStatistic::Avg,
        MeasureStatistic::Integ,
        MeasureStatistic::Rms,
    ];
    statistics
        .into_iter()
        .map(move |statistic| MeasureRequest::Statistic {
            statistic,
            operand: request("v(out)"),
            window,
        })
        .chain(
            [0., 0.5, 1., 1.5, 2., 4., 5.]
                .into_iter()
                .map(move |at| MeasureRequest::Find {
                    operand: request("v(out)"),
                    at,
                    at_location: request_location(),
                    window,
                }),
        )
        .chain(
            [0., 0.5, 1., 1.5, 2., 4., 5.]
                .into_iter()
                .map(move |at| MeasureRequest::AtEvent {
                    operand: request("v(out)"),
                    event: MeasureEvent::At {
                        at,
                        location: request_location(),
                    },
                    derivative: true,
                    window,
                }),
        )
        .chain(
            [
                MeasureTransition::First,
                MeasureTransition::Rise(2),
                MeasureTransition::Fall(1),
                MeasureTransition::Cross(2),
                MeasureTransition::Last,
            ]
            .into_iter()
            .flat_map(move |transition| {
                [
                    MeasureEvent::Crossing {
                        operand: request("v(out)"),
                        value: 0.,
                        value_location: request_location(),
                        transition,
                    },
                    MeasureEvent::VectorCrossing {
                        operand: request("v(out)"),
                        reference: request("v(ref)"),
                        transition,
                    },
                ]
                .into_iter()
                .flat_map(move |event| {
                    [
                        MeasureRequest::When {
                            event: event.clone(),
                            window,
                        },
                        MeasureRequest::AtEvent {
                            event: event.clone(),
                            operand: request("v(ref)"),
                            derivative: false,
                            window,
                        },
                        MeasureRequest::AtEvent {
                            event,
                            operand: request("v(ref)"),
                            derivative: true,
                            window,
                        },
                    ]
                })
            }),
        )
}

#[test]
fn windows_crossings_and_exact_query_groups_match_retained() {
    let scope = ParamScope::root(&[]).unwrap();
    let samples = [
        vec![
            (0., 0., 1.),
            (1., 2., 0.),
            (1., -1., 0.),
            (2., 1., 1.),
            (3., 1., 0.),
            (4., -2., 1.),
        ],
        vec![(0., 0., 1.), (1., 1., 1.), (1., 1., 1.), (2., 2., 1.)],
        vec![
            (0., 0., 1.),
            (1., Real::NAN, 1.),
            (2., 2., 1.),
            (3., 0., 1.),
        ],
        vec![(1., 0., 1.)],
        vec![],
    ];
    let mut count = 0;
    for rows in &samples {
        let full = plot(rows, 3);
        for from in [
            None,
            Some(-1.),
            Some(0.25),
            Some(1.),
            Some(1.25),
            Some(2.),
            Some(5.),
        ] {
            for to in [
                None,
                Some(0.),
                Some(0.75),
                Some(1.),
                Some(2.5),
                Some(4.),
                Some(6.),
            ] {
                let window = MeasureWindow { from, to };
                let requests = window_requests(window);
                for m in requests {
                    let card = card(m);
                    let bound = PlotObjectivePlan::bind(
                        &full,
                        AnalysisKind::Transient,
                        ObjectiveRequests {
                            measurements: vec![card.clone()],
                            ..ObjectiveRequests::default()
                        },
                    )
                    .unwrap();
                    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
                    let got = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
                    let expected = measure::resolve(
                        &full,
                        AnalysisKind::Transient,
                        std::slice::from_ref(&card),
                    );
                    same_result(&got.measurements, &expected, &card);
                    count += 1;
                }
            }
        }
    }
    eprintln!("{count} online/retained window, crossing and query cases");
}

#[test]
fn arbitrary_history_retains_only_raw_dependencies_and_shares_scalar_scope() {
    let parsed = parsed(
        ".param base=3\n.func shift(x) {x+peak+base}\n\
         .meas tran first param='shift(1)'\n\
         .meas tran peak MAX v(out)\n\
         .meas tran sample FIND v(out) AT={peak/4}\n\
         .meas tran PEAK FIND v(out) AT=0.75\n\
         .meas tran peak param='PEAK+base'\n\
         .meas tran latest param='shift(0)'\n\
         .meas tran deriv DERIV v(ref) AT=0.5",
    );
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let full = plot(&[(0., 0., 0.), (0.5, 1., 0.25), (1., 2., 1.)], 65);
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            measurements: parsed.measurements.clone(),
            retained_cell_limit: 6,
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.retained_columns(), [0, 1]);
    let got = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
    assert_eq!(got.retained_cells, 6);
    assert_eq!(
        got.measurements.unwrap(),
        measure::resolve_with_scope(&full, AnalysisKind::Transient, &parsed.measurements, &scope)
            .unwrap()
    );

    let limited = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            measurements: parsed.measurements,
            retained_cell_limit: 5,
            observations: vec![observation(
                "unaffected",
                "v(out)",
                ObservationReduction::Last,
            )],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    let got = finish(&ScenarioPlan::new(vec![limited]), &full, &scope);
    assert!(got.measurements.is_err());
    assert!(got.observations[0].value.is_ok());
    assert_eq!(got.retained_cells, 4);
}

#[test]
fn fourier_retains_narrow_raw_history_and_reuses_existing_transform() {
    let parsed = parsed(".four 1 v(out)");
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let mut full = header(65);
    let mut row = vec![Complex::ZERO; 65];
    for i in 0..=200 {
        let t = f64::from(i) / 200.;
        row[0] = Complex::real(t);
        row[1] = Complex::real((t * std::f64::consts::TAU).sin());
        full.push_point(&row).unwrap();
    }
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            fourier: parsed.fourier.clone(),
            retained_cell_limit: 402,
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.retained_columns(), [0, 1]);
    let got = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
    assert_eq!(
        got.fourier.unwrap(),
        fourier::resolve(&full, AnalysisKind::Transient, &parsed.fourier).unwrap()
    );
    assert_eq!(got.retained_cells, 402);
}

#[test]
fn invalid_observations_and_schema_lifecycle_are_explicit() {
    let scope = ParamScope::root(&[]).unwrap();
    let full = plot(&[(0., 0., 0.), (1., 1., 1.), (1., 2., 2.), (2., 3., 3.)], 3);
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            observations: vec![
                observation("outside", "v(out)", ObservationReduction::At(3.)),
                observation("jump", "v(out)", ObservationReduction::At(1.)),
                observation(
                    "trace",
                    "v(out)",
                    ObservationReduction::Trace { max_points: 3 },
                ),
                observation("last", "v(out)", ObservationReduction::Last),
            ],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    let plan = ScenarioPlan::new(vec![bound]);
    let got = finish(&plan, &full, &scope);
    assert_eq!(
        got.observations[0].value,
        Err(ObservationFailure::OutOfRange {
            at: 3.,
            range: Some((0., 2.))
        })
    );
    assert_eq!(
        got.observations[1].value,
        Err(ObservationFailure::Discontinuous)
    );
    assert_eq!(
        got.observations[2].value,
        Err(ObservationFailure::TraceLimit { max_points: 3 })
    );
    assert!(
        matches!(got.observations[3].value, Ok(ObservationValue::Scalar(point)) if point.value == Complex::real(3.))
    );
    let mut sink = plan.sink(&scope);
    assert!(sink.begin(&header(4)).is_err());
    assert!(sink.finish().is_err());
    let mut sink = plan.sink(&scope);
    sink.begin(&full.header()).unwrap();
    assert!(sink.point(&[Complex::ZERO]).is_err());
    assert!(sink.finish().is_err());
    let mut sink = plan.sink(&scope);
    sink.begin(&full.header()).unwrap();
    assert!(sink.finish().is_err());
}

#[test]
fn direct_queries_on_descending_sweep_preserve_traversal_and_measurement_policy() {
    let parsed = parsed(
        "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.dc V1 4 0 -1\n.meas dc lookup FIND v(out) AT=2",
    );
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let config = RunConfig::from_netlist(&parsed.netlist).unwrap();
    let analysis = config.plan_for(&parsed.netlist.analyses[0]).unwrap();
    let context = config.context();
    let mut reference = config.circuit(&parsed.netlist).unwrap();
    let full = analysis.run(&mut reference, &context).unwrap();
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::DcSweep,
        ObjectiveRequests {
            measurements: parsed.measurements.clone(),
            observations: vec![
                observation("exact", "v(out)", ObservationReduction::At(2.)),
                observation("interior", "v(out)", ObservationReduction::At(2.5)),
                observation("outside", "v(out)", ObservationReduction::At(5.)),
                observation("last", "v(out)", ObservationReduction::Last),
                observation(
                    "trace",
                    "v(out)",
                    ObservationReduction::Trace { max_points: 5 },
                ),
            ],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let plan = ScenarioPlan::new(vec![bound]);
    let mut candidate = config.circuit(&parsed.netlist).unwrap();
    let result = plan
        .run(&[analysis], &mut candidate, &context, &scope)
        .unwrap()
        .remove(0);
    assert_eq!(result.accepted_points, 5);
    assert_eq!(result.retained_cells, 0);
    assert_eq!(
        result.measurements,
        measure::resolve_with_scope(&full, AnalysisKind::DcSweep, &parsed.measurements, &scope)
    );
    assert!(result.measurements.is_err());
    for (i, coordinate, expected) in [(0, 2., 1.), (1, 2.5, 1.25), (3, 0., 0.)] {
        let Ok(ObservationValue::Scalar(value)) = &result.observations[i].value else {
            panic!("expected scalar {i}: {:?}", result.observations[i].value);
        };
        assert_eq!(value.coordinate, Some(coordinate));
        assert!((value.value.re - expected).abs() < 1e-12);
    }
    assert_eq!(
        result.observations[2].value,
        Err(ObservationFailure::OutOfRange {
            at: 5.,
            range: Some((0., 4.)),
        })
    );
    let Ok(ObservationValue::Trace(trace)) = &result.observations[4].value else {
        panic!("expected trace");
    };
    assert_eq!(
        trace.iter().map(|p| p.coordinate).collect::<Vec<_>>(),
        [Some(4.), Some(3.), Some(2.), Some(1.), Some(0.),]
    );
}

#[test]
fn directional_queries_use_adjacent_limits_and_reject_direction_changes() {
    let scope = ParamScope::root(&[]).unwrap();
    let mut builder = Plot::builder("ac1", "AC Analysis", PlotFlags::Complex);
    builder.push_variable(Variable::new("frequency", "frequency"));
    builder.push_variable(Variable::new("v(out)", "voltage"));
    let header = builder.build();
    let bound = PlotObjectivePlan::bind(
        &header,
        AnalysisKind::Ac,
        ObjectiveRequests {
            observations: vec![
                observation("above", "v(out)", ObservationReduction::At(2.5)),
                observation("jump", "v(out)", ObservationReduction::At(2.)),
                observation("below", "v(out)", ObservationReduction::At(1.5)),
                observation("outside", "v(out)", ObservationReduction::At(4.)),
            ],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    let plan = ScenarioPlan::new(vec![bound]);
    let rows = [
        (3., Complex::new(9., 12.)),
        (2., Complex::new(6., 8.)),
        (2., Complex::new(2., 4.)),
        (1., Complex::new(1., 2.)),
    ];
    let run = |rows: &[(Real, Complex)]| {
        let mut plot = header.header();
        for &(x, y) in rows {
            plot.push_point(&[Complex::real(x), y]).unwrap();
        }
        finish(&plan, &plot, &scope)
    };
    let got = run(&rows);
    for (i, coordinate, value) in [
        (0, 2.5, Complex::new(7.5, 10.)),
        (2, 1.5, Complex::new(1.5, 3.)),
    ] {
        assert!(matches!(got.observations[i].value,
            Ok(ObservationValue::Scalar(p)) if p.coordinate == Some(coordinate) && p.value == value));
    }
    assert_eq!(
        got.observations[1].value,
        Err(ObservationFailure::Discontinuous)
    );
    assert_eq!(
        got.observations[3].value,
        Err(ObservationFailure::OutOfRange {
            at: 4.,
            range: Some((1., 3.)),
        })
    );
    let mut reversed = rows;
    reversed.reverse();
    assert_eq!(run(&reversed), got);
    let mut nonmonotonic = rows.to_vec();
    nonmonotonic.push((3., Complex::ZERO));
    let result = run(&nonmonotonic);
    assert!(result.observations.iter().all(|r| matches!(&r.value,
        Err(ObservationFailure::Invalid(ngspice_rs::primitives::SpiceError::Unsupported { feature, .. }))
            if feature.contains("changes direction at point 4")
    )));
    // Axis nonfiniteness has priority even after finding a complete bracket
    // or observing a direction change.
    nonmonotonic.push((Real::NAN, Complex::ZERO));
    let result = run(&nonmonotonic);
    assert!(result.observations.iter().all(|r| matches!(&r.value,
        Err(ObservationFailure::Invalid(ngspice_rs::primitives::SpiceError::Numerical { message, .. }))
            if message.contains("point 5")
    )));
}

#[test]
#[expect(
    clippy::too_many_lines,
    reason = "the query plan and its selected sparse rows must preserve the same original request ordering"
)]
fn many_coordinate_queries_share_sparse_rows_and_preserve_request_order() {
    let scope = ParamScope::root(&[]).unwrap();
    let mut builder = Plot::builder("ac1", "AC Analysis", PlotFlags::Complex);
    builder.push_variable(Variable::new("frequency", "frequency"));
    for column in 0..64 {
        builder.push_variable(Variable::new(format!("v(c{column})"), "voltage"));
    }
    let header = builder.build();
    let mut observations = Vec::new();
    let mut expected = Vec::new();
    for index in 0..257_u32 {
        let at = f64::from((index * 41) % 257) / 64.;
        let (vector, value) = match index % 4 {
            0 => (
                RequestedVector::Named {
                    name: "v(c47)".into(),
                    component: None,
                },
                Complex::new(at * 48., at.mul_add(2., 47.)),
            ),
            1 => (
                RequestedVector::Voltage {
                    positive: "c47".into(),
                    negative: Some("c3".into()),
                },
                Complex::new(at * 44., 44.),
            ),
            2 => (
                RequestedVector::Named {
                    name: "v(c61)".into(),
                    component: Some(VectorComponent::Imaginary),
                },
                Complex::real(at.mul_add(2., 61.)),
            ),
            _ => (
                RequestedVector::Voltage {
                    positive: "0".into(),
                    negative: None,
                },
                Complex::ZERO,
            ),
        };
        observations.push(Observation {
            name: format!("query{index}"),
            vector: VectorRequest {
                vector,
                location: request_location(),
            },
            reduction: ObservationReduction::At(at),
        });
        expected.push((at, value));
    }
    // A repeated target and name is still a separate observation.
    observations.push(observations[137].clone());
    expected.push(expected[137]);
    observations.push(observation(
        "outside",
        "v(c47)",
        ObservationReduction::At(5.),
    ));
    observations.push(observation("last", "v(c63)", ObservationReduction::Last));
    let bound = PlotObjectivePlan::bind(
        &header,
        AnalysisKind::Ac,
        ObjectiveRequests {
            observations,
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.required_columns(), [0, 4, 48, 62, 64]);
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let plan = ScenarioPlan::new(vec![bound]);
    for coordinates in [[0., 1., 2., 2., 4.], [4., 2., 2., 1., 0.]] {
        let mut sink = plan.sink(&scope);
        sink.begin(&header).unwrap();
        let mut row = vec![Complex::ZERO; 65];
        for x in coordinates {
            row[0] = Complex::real(x);
            for (c, v) in (0_u32..64).zip(&mut row[1..]) {
                let c = f64::from(c);
                *v = Complex::new(x * (c + 1.), x.mul_add(2., c));
            }
            sink.point(&row).unwrap();
        }
        sink.end().unwrap();
        let result = sink.finish().unwrap().remove(0);
        assert_eq!(result.retained_cells, 0);
        for (index, (at, expected)) in expected.iter().enumerate() {
            let got = &result.observations[index];
            assert_eq!(
                got.name,
                format!("query{}", if index == 257 { 137 } else { index })
            );
            assert!(
                matches!(got.value, Ok(ObservationValue::Scalar(p))
                if p.coordinate == Some(*at) && p.value == *expected),
                "{index}: {got:?}"
            );
        }
        assert_eq!(
            result.observations[258].value,
            Err(ObservationFailure::OutOfRange {
                at: 5.,
                range: Some((0., 4.)),
            })
        );
        assert!(
            matches!(result.observations[259].value, Ok(ObservationValue::Scalar(p))
            if p.coordinate == Some(coordinates[4]) && p.value == row[64])
        );
    }
}

#[test]
fn coordinate_queries_can_project_zero_raw_operand_columns() {
    let scope = ParamScope::root(&[]).unwrap();
    let full = plot(&[(0., 1., 2.), (1., 3., 4.)], 3);
    let query = Observation {
        name: "ground".into(),
        vector: VectorRequest {
            vector: RequestedVector::Voltage {
                positive: "0".into(),
                negative: None,
            },
            location: request_location(),
        },
        reduction: ObservationReduction::At(0.5),
    };
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Transient,
        ObjectiveRequests {
            observations: vec![query],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.required_columns(), [0]);
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let result = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
    assert!(
        matches!(result.observations[0].value, Ok(ObservationValue::Scalar(p))
        if p.value == Complex::ZERO && p.coordinate == Some(0.5))
    );
}

#[test]
#[expect(
    clippy::too_many_lines,
    reason = "the full and sparse observation reductions are compared on the same transient samples"
)]
fn last_observations_use_only_the_final_sparse_row() {
    let scope = ParamScope::root(&[]).unwrap();
    let mut builder = Plot::builder("ac1", "AC Analysis", PlotFlags::Complex);
    builder.push_variable(Variable::new("frequency", "frequency"));
    for c in 0..64 {
        builder.push_variable(Variable::new(format!("v(c{c})"), "voltage"));
    }
    let full = builder.build();
    let observations = vec![
        Observation {
            name: "mag".into(),
            vector: VectorRequest {
                vector: RequestedVector::Named {
                    name: "v(c47)".into(),
                    component: Some(VectorComponent::Magnitude),
                },
                location: request_location(),
            },
            reduction: ObservationReduction::Last,
        },
        Observation {
            name: "diff".into(),
            vector: VectorRequest {
                vector: RequestedVector::Voltage {
                    positive: "c47".into(),
                    negative: Some("c3".into()),
                },
                location: request_location(),
            },
            reduction: ObservationReduction::Last,
        },
        observation(
            "trace",
            "v(c47)",
            ObservationReduction::Trace { max_points: 3 },
        ),
        observation("query", "v(c3)", ObservationReduction::At(2.)),
        observation("last", "v(c61)", ObservationReduction::Last),
        observation("last", "v(c47)", ObservationReduction::Last),
    ];
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Ac,
        ObjectiveRequests {
            observations,
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.required_columns(), [0, 4, 48, 62]);
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let plan = ScenarioPlan::new(vec![bound]);
    let mut row = vec![Complex::ZERO; 65];
    row[0] = Complex::real(Real::NAN);
    row[48] = Complex::real(Real::NAN);
    let first = row.clone();
    row[0] = Complex::real(2.);
    row[4] = Complex::new(1., 2.);
    row[48] = Complex::new(3., 4.);
    row[62] = Complex::new(5., 6.);
    let run = |rows: &[&[Complex]]| {
        let mut sink = plan.sink(&scope);
        sink.begin(&full).unwrap();
        for row in rows {
            sink.point(row).unwrap();
        }
        sink.end().unwrap();
        sink.finish().unwrap().remove(0)
    };
    let result = run(&[&first, &row]);
    assert_eq!(result.retained_cells, 0);
    for (i, value) in [
        (0, Complex::real(5.)),
        (1, Complex::new(2., 2.)),
        (4, Complex::new(5., 6.)),
        (5, Complex::new(3., 4.)),
    ] {
        assert!(
            matches!(result.observations[i].value, Ok(ObservationValue::Scalar(p))
            if p.coordinate == Some(2.) && p.value == value)
        );
    }
    for i in [2, 3] {
        assert!(matches!(
            result.observations[i].value,
            Err(ObservationFailure::Invalid(_))
        ));
    }
    let empty = run(&[]);
    for i in [0, 1, 4, 5] {
        assert_eq!(empty.observations[i].value, Err(ObservationFailure::Empty));
    }
    let mut bad = row.clone();
    bad[48] = Complex::real(Real::NAN);
    let result = run(&[&row, &bad]);
    for i in [0, 1, 5] {
        assert!(matches!(
            result.observations[i].value,
            Err(ObservationFailure::Invalid(_))
        ));
    }
    assert!(
        matches!(result.observations[4].value, Ok(ObservationValue::Scalar(p))
        if p.value == Complex::new(5., 6.))
    );
    bad[0] = Complex::real(Real::NAN);
    let result = run(&[&row, &bad]);
    for i in [0, 1, 4, 5] {
        assert!(matches!(
            result.observations[i].value,
            Err(ObservationFailure::Invalid(_))
        ));
    }
}

#[test]
fn last_ground_observation_on_axisless_plot_needs_no_raw_columns() {
    let scope = ParamScope::root(&[]).unwrap();
    let mut builder = Plot::builder("op1", "Operating Point", PlotFlags::Real);
    builder.push_variable(Variable::new("v(out)", "voltage"));
    let mut full = builder.build();
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::OperatingPoint,
        ObjectiveRequests {
            observations: vec![Observation {
                name: "ground".into(),
                vector: VectorRequest {
                    vector: RequestedVector::Voltage {
                        positive: "0".into(),
                        negative: None,
                    },
                    location: request_location(),
                },
                reduction: ObservationReduction::Last,
            }],
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.required_columns(), [] as [usize; 0]);
    let plan = ScenarioPlan::new(vec![bound]);
    assert_eq!(
        finish(&plan, &full, &scope).observations[0].value,
        Err(ObservationFailure::Empty)
    );
    full.push_point(&[Complex::real(Real::NAN)]).unwrap();
    let result = finish(&plan, &full, &scope);
    assert!(
        matches!(result.observations[0].value, Ok(ObservationValue::Scalar(p))
        if p.coordinate.is_none() && p.value == Complex::ZERO)
    );
}

#[test]
fn prepared_rc_scenario_reuses_scalar_objectives_across_candidates() {
    let parsed = parsed(
        "V1 in 0 dc 1 ac 1\nR1 in out 1k\nC1 out 0 1u\n.op\n.ac lin 3 100 300\n.meas ac gain FIND vm(out) AT=200",
    );
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let config = RunConfig::from_netlist(&parsed.netlist).unwrap();
    let analyses = parsed
        .netlist
        .analyses
        .iter()
        .map(|card| config.plan_for(card).unwrap())
        .collect::<Vec<_>>();
    let context = config.context();
    let mut full_circuit = config.circuit(&parsed.netlist).unwrap();
    let mut plans = Vec::new();
    let mut expected = Vec::new();
    for analysis in &analyses {
        for full in analysis.run_plots(&mut full_circuit, &context).unwrap() {
            let kind = analysis.kind();
            let requests = if kind == AnalysisKind::OperatingPoint {
                ObjectiveRequests {
                    observations: vec![observation("bias", "v(out)", ObservationReduction::Last)],
                    ..ObjectiveRequests::default()
                }
            } else {
                expected =
                    measure::resolve_with_scope(&full, kind, &parsed.measurements, &scope).unwrap();
                ObjectiveRequests {
                    measurements: parsed.measurements.clone(),
                    observations: vec![observation(
                        "response",
                        "v(out)",
                        ObservationReduction::At(200.),
                    )],
                    ..ObjectiveRequests::default()
                }
            };
            plans.push(PlotObjectivePlan::bind(&full, kind, requests).unwrap());
        }
    }
    let plan = ScenarioPlan::new(plans);
    for _ in 0..3 {
        let mut circuit = config.circuit(&parsed.netlist).unwrap();
        let got = plan.run(&analyses, &mut circuit, &context, &scope).unwrap();
        assert_eq!(got[1].measurements.as_ref().unwrap(), &expected);
        let ObservationValue::Scalar(point) = got[1].observations[0].value.as_ref().unwrap() else {
            panic!("expected scalar");
        };
        let w = std::f64::consts::TAU * 200. * 1e-3;
        let denominator = w.mul_add(w, 1.);
        let analytical = Complex::new(1. / denominator, -w / denominator);
        assert!((point.value.re - analytical.re).abs() < 1e-12);
        assert!((point.value.im - analytical.im).abs() < 1e-12);
        assert!(got.iter().all(|plot| plot.retained_cells == 0));
    }
}

#[test]
fn streaming_margins_and_frequency_observations_reuse_physical_scale() {
    let scope = ParamScope::root(&[]).unwrap();
    let mut builder = Plot::builder("ac1", "AC Analysis", PlotFlags::Complex);
    builder.push_variable(Variable::new("frequency", "frequency"));
    builder.push_variable(Variable::new("v(out)", "voltage"));
    let mut full = builder.build();
    for (frequency, magnitude, degrees) in [
        (1., 2., -80_f64),
        (10., 1., -150.),
        (100., 0.5, -200.),
        (1000., 0.25, -220.),
    ] {
        let phase = degrees.to_radians();
        full.push_point(&[
            Complex::real(frequency),
            Complex::new(magnitude * phase.cos(), magnitude * phase.sin()),
        ])
        .unwrap();
    }
    let parsed = parsed(".meas ac pm PHASE_MARGIN v(out)\n.meas ac gm GAIN_MARGIN v(out)");
    let bound = PlotObjectivePlan::bind(
        &full,
        AnalysisKind::Ac,
        ObjectiveRequests {
            measurements: parsed.measurements.clone(),
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    assert_eq!(bound.retained_columns(), [] as [usize; 0]);
    let got = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
    assert_eq!(
        got.measurements.unwrap(),
        measure::resolve(&full, AnalysisKind::Ac, &parsed.measurements).unwrap()
    );
    assert_eq!(got.retained_cells, 0);
    // Noise and sensitivity are valid direct frequency objectives even
    // though the deck measurement grammar does not admit them.
    for kind in [
        AnalysisKind::Noise,
        AnalysisKind::Sensitivity,
        AnalysisKind::Distortion,
    ] {
        let bound = PlotObjectivePlan::bind(
            &full,
            kind,
            ObjectiveRequests {
                observations: vec![observation("at", "v(out)", ObservationReduction::At(10.))],
                ..ObjectiveRequests::default()
            },
        )
        .unwrap();
        let got = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
        let ObservationValue::Scalar(point) = got.observations[0].value.as_ref().unwrap() else {
            panic!("expected scalar");
        };
        assert_eq!(point.value, full.rows().nth(1).unwrap()[1]);
        assert_eq!(got.retained_cells, 0);
    }
}

fn bench(retained: bool) {
    use std::time::Instant;
    let parsed = parsed(
        ".meas tran peak max v(out)\n.meas tran at_half find v(out) at=0.5\n.meas tran area integ v(out)\n.meas tran rms rms v(out)\n.meas tran cross when v(out)=0.5",
    );
    let scope = ParamScope::for_netlist(&parsed.netlist).unwrap();
    let header = header(65);
    let bound = PlotObjectivePlan::bind(
        &header,
        AnalysisKind::Transient,
        ObjectiveRequests {
            measurements: parsed.measurements.clone(),
            ..ObjectiveRequests::default()
        },
    )
    .unwrap();
    let plan = ScenarioPlan::new(vec![bound]);
    let mut row = vec![Complex::ZERO; 65];
    let count = 50_001_u32;
    let repeats = 20_u32;
    let start = Instant::now();
    let mut peak = 0;
    let mut checksum = 0.;
    for _ in 0..repeats {
        let mut full = header.header();
        let mut sink = plan.sink(&scope);
        if !retained {
            sink.begin(&header).unwrap();
        }
        for i in 0..count {
            let t = f64::from(i) / f64::from(count - 1);
            row[0] = Complex::real(t);
            row[1] = Complex::real(t);
            if retained {
                full.push_point(&row).unwrap();
            } else {
                sink.point(&row).unwrap();
            }
        }
        let values = if retained {
            peak = peak.max(full.cells().len());
            measure::resolve_with_scope(
                &full,
                AnalysisKind::Transient,
                &parsed.measurements,
                &scope,
            )
            .unwrap()
        } else {
            sink.end().unwrap();
            let result = sink.finish().unwrap().remove(0);
            peak = peak.max(result.retained_cells);
            result.measurements.unwrap()
        };
        checksum += values.iter().map(|value| value.value).sum::<Real>();
    }
    eprintln!(
        "retained={retained}; {repeats} candidates x {count} points x 65 columns; elapsed={:?}; peak cells={peak}; checksum={checksum}",
        start.elapsed()
    );
    assert!(
        f64::from(repeats)
            .mul_add(-(2.5 + 1_f64 / 3_f64.sqrt()), checksum)
            .abs()
            < 1e-8
    );
}

#[test]
#[ignore = "objective-only throughput and allocation benchmark"]
fn objective_only_batch() {
    bench(false);
}

#[test]
#[ignore = "full-plot baseline throughput and allocation benchmark"]
fn full_plot_batch() {
    bench(true);
}

#[test]
fn streaming_extreme_rms_crossing_and_derivative_keep_conditioned_arithmetic() {
    let scope = ParamScope::root(&[]).unwrap();
    let tiny = Real::from_bits(1);
    let offset = 2_f64.powi(50);
    let fixtures = [
        (
            ".meas tran m RMS v(out)",
            vec![
                (0., 1e308, 0.),
                (tiny, 1e308, 0.),
                (tiny, 0., 0.),
                (1e308, 0., 0.),
            ],
            vec![tiny.sqrt() * 1e154],
        ),
        (
            ".meas tran m RMS v(out)",
            vec![
                (0., tiny, 0.),
                (1., tiny, 0.),
                (2., tiny, 0.),
                (3., tiny, 0.),
            ],
            vec![tiny],
        ),
        (
            ".meas tran m WHEN v(out)=0\n.meas tran q FIND v(ref) WHEN v(out)=0\n.meas tran f FIND v(out) AT=2",
            vec![(0., -Real::MAX, 0.), (4., Real::MAX, 4.)],
            vec![2., 2., 0.],
        ),
        (
            ".meas tran m DERIV v(out) AT=2",
            vec![
                (0., offset, 0.),
                (1., offset + 1., 0.),
                (3., offset + 9., 0.),
            ],
            vec![4.],
        ),
    ];
    for (cards, rows, expected) in fixtures {
        let parsed = parsed(cards);
        let full = plot(&rows, 3);
        let bound = PlotObjectivePlan::bind(
            &full,
            AnalysisKind::Transient,
            ObjectiveRequests {
                measurements: parsed.measurements.clone(),
                ..ObjectiveRequests::default()
            },
        )
        .unwrap();
        assert_eq!(bound.retained_columns(), [] as [usize; 0]);
        let actual = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
        assert_eq!(actual.retained_cells, 0);
        let measurements = actual.measurements.unwrap();
        assert_eq!(
            measurements,
            measure::resolve(&full, AnalysisKind::Transient, &parsed.measurements).unwrap()
        );
        assert_eq!(measurements.len(), expected.len());
        for (measured, wanted) in measurements.iter().zip(expected) {
            assert!(
                (measured.value - wanted).abs() <= 8. * Real::EPSILON * wanted.abs(),
                "{cards}: {:?} != {wanted}",
                measured.value
            );
        }
    }
}

#[test]
fn signed_panel_range_survives_both_measurement_paths() {
    let scope = ParamScope::root(&[]).unwrap();
    let tiny = Real::from_bits(1);
    let fixtures = [
        ("AVG", vec![(0., 1e308, 0.), (2., 1e308, 0.)], Some(1e308)),
        (
            "AVG",
            vec![(0., 1e-300, 0.), (1e-100, 1e-300, 0.)],
            Some(1e-300),
        ),
        ("AVG", vec![(0., tiny, 0.), (tiny, tiny, 0.)], Some(tiny)),
        ("INTEG", vec![(0., 1e308, 0.), (2., 1e308, 0.)], None),
        (
            "INTEG",
            vec![
                (0., 1e308, 0.),
                (2., 1e308, 0.),
                (2., -1e308, 0.),
                (4., -1e308, 0.),
                (4., 1., 0.),
                (5., 1., 0.),
            ],
            Some(1.),
        ),
        (
            "INTEG",
            vec![
                (0., 1., 0.),
                (1., 1., 0.),
                (1., 1e308, 0.),
                (3., 1e308, 0.),
                (3., -1e308, 0.),
                (5., -1e308, 0.),
            ],
            Some(1.),
        ),
        (
            "INTEG",
            vec![
                (0., 1e308, 0.),
                (2., 1e308, 0.),
                (2., 1., 0.),
                (3., 1., 0.),
                (3., -1e308, 0.),
                (5., -1e308, 0.),
            ],
            Some(1.),
        ),
        (
            "AVG",
            vec![(0., -Real::MAX, 0.), (2., -Real::MAX, 0.)],
            Some(-Real::MAX),
        ),
        (
            "INTEG",
            vec![(0., 0., 0.), (1., 1., 0.), (2., 8., 0.), (3., 27., 0.)],
            Some(20.25),
        ),
    ];
    for (statistic, rows, expected) in fixtures {
        let parsed = parsed(&format!(".meas tran metric {statistic} v(out)"));
        let full = plot(&rows, 3);
        let bound = PlotObjectivePlan::bind(
            &full,
            AnalysisKind::Transient,
            ObjectiveRequests {
                measurements: parsed.measurements.clone(),
                ..ObjectiveRequests::default()
            },
        )
        .unwrap();
        let actual = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
        assert_eq!(actual.retained_cells, 0);
        let retained = measure::resolve(&full, AnalysisKind::Transient, &parsed.measurements);
        assert_eq!(actual.measurements, retained);
        match expected {
            Some(value) => assert_eq!(retained.unwrap()[0].value.to_bits(), value.to_bits()),
            None => assert!(retained.is_err()),
        }
    }
}

#[test]
fn extreme_crossings_match_between_retained_and_objective_only_streaming() {
    let scope = ParamScope::root(&[]).unwrap();
    let tiny = Real::from_bits(1);
    let fixtures = [
        (
            ".meas tran m WHEN v(out)=v(ref) RISE=1",
            vec![(0., -Real::MAX, Real::MAX), (4., Real::MAX, -Real::MAX)],
            2.,
        ),
        (
            ".meas tran m WHEN v(out)=v(ref) RISE=1",
            vec![(0., -Real::MAX, Real::MAX), (4., Real::MAX, 0.)],
            8. / 3.,
        ),
        (
            ".meas tran m WHEN v(out)=0 RISE=1",
            vec![(0., -tiny, 0.), (1e308, 1e308, 0.)],
            tiny,
        ),
        (
            ".meas tran m WHEN v(out)=v(ref) FALL=1",
            vec![(0., Real::MAX, -Real::MAX), (4., -Real::MAX, Real::MAX)],
            2.,
        ),
        (
            ".meas tran m WHEN v(out)=v(ref) RISE=1",
            vec![(0., -1., 1.), (1., -1., 1.), (1., 1., -1.)],
            1.,
        ),
        (
            ".meas tran m FIND v(ref) WHEN v(out)=v(ref) RISE=1",
            vec![(0., -Real::MAX, Real::MAX), (4., Real::MAX, -Real::MAX)],
            0.,
        ),
        (
            ".meas tran m TRIG v(out) VAL=0 RISE=1 TARG v(out) VAL=0 FALL=1",
            vec![
                (0., -Real::MAX, 0.),
                (1., Real::MAX, 0.),
                (2., -Real::MAX, 0.),
            ],
            1.,
        ),
    ];
    for (source, rows, wanted) in fixtures {
        let parsed = parsed(source);
        let full = plot(&rows, 3);
        let bound = PlotObjectivePlan::bind(
            &full,
            AnalysisKind::Transient,
            ObjectiveRequests {
                measurements: parsed.measurements.clone(),
                ..ObjectiveRequests::default()
            },
        )
        .unwrap();
        assert_eq!(bound.retained_columns(), [] as [usize; 0]);
        let streamed = finish(&ScenarioPlan::new(vec![bound]), &full, &scope);
        assert_eq!(streamed.retained_cells, 0);
        let retained = measure::resolve(&full, AnalysisKind::Transient, &parsed.measurements);
        assert_eq!(streamed.measurements, retained, "{source}");
        let value = retained.unwrap()[0].value;
        assert_eq!(
            value.to_bits(),
            wanted.to_bits(),
            "{source}: {value:e} vs {wanted:e}"
        );
    }
}
