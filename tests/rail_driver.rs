//! Conservative native rail-stage tests using independently measured currents
//! and explicitly constructed electrical networks.
use std::path::Path;

use model_kernel_mixed_signal::driver::{
    ComplementaryDriver, CurrentLimit, Linearization, RailMaterial,
    input::{InputShaper, RailRelativeLimit},
};
use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput, Plot},
    devices::{
        Circuit,
        code_model::rail_driver::{
            CommandInput, CommandSpec, EnableInput, Multiplier, RailDriver, RailDriverSpec,
            SmallSignalPolicy,
        },
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, NodeId, SpiceError, SpiceResult},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const NAMES: [&str; 10] = [
    "dd", "out", "ss", "plus", "minus", "second", "secondn", "mult", "multn", "enable",
];

fn rail(width: f64, leakage: f64, limit: Option<CurrentLimit>) -> RailMaterial {
    RailMaterial {
        compliance_voltage: width,
        leakage,
        thermal_conductance: 0.,
        limit,
    }
}

fn material(row: &[&str]) -> Result<(ComplementaryDriver, f64), Box<dyn std::error::Error>> {
    let [
        cross,
        source,
        sink,
        leak,
        source_max,
        source_knee,
        sink_max,
        sink_knee,
    ] = row
    else {
        return Err("invalid material fixture".into());
    };
    let limit = |maximum: &str, knee: &str| {
        if maximum == "-" && knee == "-" {
            Ok(None)
        } else {
            Ok::<_, Box<dyn std::error::Error>>(Some(CurrentLimit::new(
                maximum.parse()?,
                knee.parse()?,
            )?))
        }
    };
    let cross = cross.parse()?;
    let leak = leak.parse()?;
    let driver = ComplementaryDriver::from_current_command(
        cross,
        rail(source.parse()?, leak, limit(source_max, source_knee)?),
        rail(sink.parse()?, leak, limit(sink_max, sink_knee)?),
    )?;
    Ok((driver, cross))
}

fn command(nodes: [NodeId; 10]) -> CommandSpec {
    CommandSpec {
        input: CommandInput::Differential {
            primary: [nodes[3], nodes[4]],
            secondary: [None, None],
            shaper: InputShaper::default(),
            offset: 0.,
        },
        transconductance: 1.,
        multiplier: None,
        output_bounds: [None, None],
        enable: Some(EnableInput {
            node: nodes[9],
            threshold: Some(0.),
        }),
        minimum_supply: None,
        bias_command: None,
    }
}

fn forced_nodes(dc: [f64; 10], ac: [f64; 10]) -> SpiceResult<(Circuit, [NodeId; 10])> {
    use std::fmt::Write as _;
    let mut body = String::from("rail stage\n");
    for ((name, voltage), perturbation) in NAMES.into_iter().zip(dc).zip(ac) {
        writeln!(
            body,
            "v{name} {name} 0 dc {voltage:.17e} ac {perturbation:.17e}"
        )
        .map_err(|error| SpiceError::circuit(error.to_string()))?;
    }
    body.push_str(".end\n");
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("rail-stage.cir"), &body))?;
    let circuit = Circuit::from_netlist(&deck)?;
    let nodes = NAMES.map(|name| circuit.nodes().get(name).unwrap());
    Ok((circuit, nodes))
}

fn forced(
    dc: [f64; 10],
    ac: [f64; 10],
    material: ComplementaryDriver,
    policy: SmallSignalPolicy,
    bind: impl FnOnce([NodeId; 10]) -> CommandSpec,
) -> SpiceResult<Circuit> {
    let (mut circuit, nodes) = forced_nodes(dc, ac)?;
    circuit.add_device(Box::new(RailDriver::new(
        "driver",
        [nodes[0], nodes[1], nodes[2]],
        &RailDriverSpec {
            material,
            command: bind(nodes),
            small_signal: policy,
        },
    )?))?;
    circuit.finalize()?;
    Ok(circuit)
}

fn run(circuit: &mut Circuit, kind: AnalysisKind) -> SpiceResult<Plot> {
    let arguments: &[&str] = if kind == AnalysisKind::Ac {
        &["lin", "1", "1000", "1000"]
    } else {
        &[]
    };
    AnalysisInput::with_arguments(kind, arguments.iter().copied())
        .resolve()?
        .run(
            circuit,
            &AnalysisContext {
                gmin: 0.,
                ..Default::default()
            },
        )
}

fn currents(plot: &Plot) -> [f64; 3] {
    ["i(vdd)", "i(vout)", "i(vss)"].map(|name| {
        let value = plot.value(name, 0).unwrap();
        assert!(value.im.abs() < 1e-12, "{name}: {value:?}");
        value.re
    })
}

fn check(actual: [f64; 3], expected: [f64; 3], absolute: f64) {
    for (got, want) in actual.into_iter().zip(expected) {
        assert!(
            (got - want).abs() <= 2e-8_f64.mul_add(want.abs(), absolute),
            "got {got:.17e}, expected {want:.17e}"
        );
    }
    assert!(actual.iter().sum::<f64>().abs() <= absolute.max(1e-14));
}

fn observed(source: f64, sink: f64) -> [f64; 3] {
    [-source, source - sink, sink]
}

fn selected(cross: f64) -> SmallSignalPolicy {
    SmallSignalPolicy::Selected {
        material: Linearization {
            clamp_negative_gain: true,
            compliance_slope_scale: 1.,
        },
        crossover_slope: Some((cross, 2.)),
    }
}

#[test]
fn measured_dc_rail_currents() -> TestResult {
    for line in include_str!("fixtures/rail_driver/dc.tsv").lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let [
            _,
            params @ ..,
            voltage,
            upper_drop,
            lower_drop,
            enabled,
            source,
            sink,
        ] = fields.as_slice()
        else {
            return Err("invalid DC fixture".into());
        };
        let (driver, cross) = material(params)?;
        let lower: f64 = lower_drop.parse()?;
        let upper: f64 = upper_drop.parse()?;
        let mut dc = [0.; 10];
        dc[0] = upper + lower;
        dc[1] = lower;
        dc[3] = voltage.parse()?;
        dc[9] = enabled.parse()?;
        let mut circuit = forced(dc, [0.; 10], driver, selected(cross), command)?;
        check(
            currents(&run(&mut circuit, AnalysisKind::OperatingPoint)?),
            observed(source.parse()?, sink.parse()?),
            1e-12,
        );
    }
    Ok(())
}

#[test]
fn measured_ac_rail_tangents() -> TestResult {
    for line in include_str!("fixtures/rail_driver/ac.tsv").lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let [
            _,
            params @ ..,
            voltage,
            upper_drop,
            lower_drop,
            input_ac,
            upper_ac,
            lower_ac,
            source,
            sink,
        ] = fields.as_slice()
        else {
            return Err("invalid AC fixture".into());
        };
        let (driver, cross) = material(params)?;
        let lower: f64 = lower_drop.parse()?;
        let upper: f64 = upper_drop.parse()?;
        let mut dc = [0.; 10];
        dc[0] = upper + lower;
        dc[1] = lower;
        dc[3] = voltage.parse()?;
        dc[9] = 1.;
        let mut ac = [0.; 10];
        ac[1] = lower_ac.parse()?;
        ac[0] = upper_ac.parse::<f64>()? + ac[1];
        ac[3] = input_ac.parse()?;
        let mut circuit = forced(dc, ac, driver, selected(cross), command)?;
        check(
            currents(&run(&mut circuit, AnalysisKind::Ac)?),
            observed(source.parse()?, sink.parse()?),
            1e-10,
        );
    }
    Ok(())
}

#[test]
fn reversed_bounds_preserve_separate_newton_and_ac_coordinates() -> TestResult {
    let driver =
        ComplementaryDriver::from_current_command(0., rail(0.5, 0., None), rail(0.5, 0., None))?;
    let bind = |nodes| {
        let mut spec = command(nodes);
        spec.transconductance = 0.01;
        spec.multiplier = Some(Multiplier {
            terminals: [nodes[7], nodes[8]],
            offset: 0.,
        });
        spec.output_bounds = [Some(4.), Some(1.)];
        spec
    };
    let dc = [5., 2., 0., 0.5, 0., 0., 0., 2., 0., 1.];
    let mut ac = [0.; 10];
    ac[3] = 1.;
    let mut circuit = forced(dc, ac, driver, selected(0.), bind)?;
    // Selected current is +40 mA, affine current -20 mA. The selected
    // branch remains the upper rail, even when its affine current is negative.
    check(
        currents(&run(&mut circuit, AnalysisKind::OperatingPoint)?),
        observed(-0.02, 0.),
        1e-12,
    );
    check(
        currents(&run(&mut circuit, AnalysisKind::Ac)?),
        observed(0.02, 0.),
        1e-12,
    );
    let mut exact = forced(dc, ac, driver, SmallSignalPolicy::Physical, bind)?;
    check(
        currents(&run(&mut exact, AnalysisKind::Ac)?),
        [0.; 3],
        1e-12,
    );
    Ok(())
}

#[test]
fn exact_jacobian_matches_terminal_finite_differences() -> TestResult {
    let driver = ComplementaryDriver::from_current_command(
        0.002,
        rail(0.7, 0.0001, Some(CurrentLimit::new(0.005, 0.002)?)),
        rail(0.4, 0.0002, Some(CurrentLimit::new(0.004, 0.001)?)),
    )?;
    let bind = |nodes| {
        let mut spec = command(nodes);
        spec.input = CommandInput::Differential {
            primary: [nodes[3], nodes[4]],
            secondary: [Some(nodes[5]), Some(nodes[6])],
            shaper: InputShaper {
                upper: Some(RailRelativeLimit::new(-0.8, 0.2).unwrap()),
                lower: Some(RailRelativeLimit::new(0.1, 0.3).unwrap()),
            },
            offset: 0.1,
        };
        spec.transconductance = -0.003;
        spec.multiplier = Some(Multiplier {
            terminals: [nodes[7], nodes[8]],
            offset: 0.2,
        });
        spec.minimum_supply = Some(2.);
        spec
    };
    let dc = [4., 3.8, 1., 3.9, 2.1, 3.7, 2.9, 1.2, 1.8, 3.];
    let h = 1e-5;
    for basis in 0..10 {
        let mut ac = [0.; 10];
        ac[basis] = 1.;
        let mut center = forced(dc, ac, driver, SmallSignalPolicy::Physical, bind)?;
        let tangent = currents(&run(&mut center, AnalysisKind::Ac)?);
        let mut plus = dc;
        let mut minus = dc;
        plus[basis] += h;
        minus[basis] -= h;
        let mut plus = forced(plus, [0.; 10], driver, SmallSignalPolicy::Physical, bind)?;
        let mut minus = forced(minus, [0.; 10], driver, SmallSignalPolicy::Physical, bind)?;
        let high = currents(&run(&mut plus, AnalysisKind::OperatingPoint)?);
        let low = currents(&run(&mut minus, AnalysisKind::OperatingPoint)?);
        check(
            tangent,
            std::array::from_fn(|i| (high[i] - low[i]) / (2. * h)),
            2e-10,
        );
    }
    Ok(())
}

#[test]
fn secondary_candidates_keep_primary_loading_and_use_unloaded_bandwidth() -> TestResult {
    use ngspice_rs::devices::code_model::input_network::{
        DifferentialInputSpec, InputBufferPole, InputCandidates, PreparedDifferentialInput,
    };
    let driver = ComplementaryDriver::from_current_command(
        1e-5,
        rail(0.5, 1e-11, None),
        rail(0.5, 1e-11, None),
    )?;
    let mut count = 0;
    for line in include_str!("fixtures/rail_driver/secondary_ac.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = line.split('\t').collect();
        let [mode, lower, ft, basis, frequency, observations @ ..] = fields.as_slice() else {
            return Err("invalid secondary witness".into());
        };
        let lower = *lower == "1";
        let seci = if lower { 1. } else { 3. };
        let secn = if *mode == "both" {
            if lower { 1.2 } else { 3.2 }
        } else if lower {
            3.2
        } else {
            1.2
        };
        let dc = [5., 2.5, 0., 1.8, 1.5, secn, seci, 0., 0., 1.];
        let basis = match *basis {
            "dd" => 0,
            "ss" => 2,
            "non" => 3,
            "inv" => 4,
            "secn" => 5,
            "seci" => 6,
            _ => return Err("invalid excitation basis".into()),
        };
        let ac = std::array::from_fn(|index| f64::from(index == basis));
        let (mut circuit, nodes) = forced_nodes(dc, ac)?;
        let network = PreparedDifferentialInput::prepare(DifferentialInputSpec {
            compensation: None,
            buffer: (*ft == "1").then_some(InputBufferPole {
                resistance: 1.,
                capacitance: 1. / (100_000. * std::f64::consts::TAU),
            }),
            rail_capacitance: [[0.25e-9; 2]; 2],
            differential_capacitance: 1.75e-9,
            damping_scale: 1.,
        })?;
        let sense = network.bind(
            &mut circuit,
            "network",
            InputCandidates {
                primary: [nodes[3], nodes[4]],
                secondary: [Some(nodes[5]), Some(nodes[6])],
            },
            [nodes[0], nodes[2]],
        )?;
        let mut spec = command(nodes);
        spec.input = CommandInput::Differential {
            primary: sense.primary,
            secondary: sense.secondary,
            shaper: InputShaper::default(),
            offset: 0.,
        };
        spec.transconductance = 0.01;
        circuit.add_device(Box::new(RailDriver::new(
            "driver",
            [nodes[0], nodes[1], nodes[2]],
            &RailDriverSpec {
                material: driver,
                command: spec,
                small_signal: selected(1e-5),
            },
        )?))?;
        circuit.finalize()?;
        let plot =
            AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "1", *frequency, *frequency])
                .resolve()?
                .run(
                    &mut circuit,
                    &AnalysisContext {
                        gmin: 1e-8,
                        ..Default::default()
                    },
                )?;
        for (pair, name) in observations.chunks_exact(2).zip([
            "i(vplus)",
            "i(vminus)",
            "i(vsecondn)",
            "i(vsecond)",
            "i(vdd)",
            "i(vss)",
            "i(vout)",
        ]) {
            let expected = ngspice_rs::primitives::Complex::new(pair[0].parse()?, pair[1].parse()?);
            let actual = plot.value(name, 0).unwrap();
            assert!(
                (actual - expected).magnitude() <= 5e-8_f64.mul_add(expected.magnitude(), 5e-12),
                "{mode} {lower} {ft} {basis} {frequency} {name}: {actual:?} != {expected:?}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 96);
    Ok(())
}
