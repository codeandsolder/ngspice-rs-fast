//! Complete physical amplifier graphs, compared with independently measured
//! terminal spectra rather than idealized isolated gain blocks.
use model_kernel_mixed_signal::driver::{
    ComplementaryDriver, CurrentLimit, Linearization, RailMaterial, input::InputShaper,
};
use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput},
    devices::{
        Circuit, ElaborationLimits,
        code_model::{
            amplifier::{AmplifierPorts, AmplifierSpec, AmplifierStage, MillerStage},
            input_network::{DifferentialInputSpec, InputCandidates, PreparedDifferentialInput},
            rail_driver::SmallSignalPolicy,
            rational::LoadedVoltageSpec,
        },
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, Complex, NodeId, SpiceResult},
};
use std::path::Path;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const fn rail(compliance_voltage: f64, leakage: f64, limit: Option<CurrentLimit>) -> RailMaterial {
    RailMaterial {
        compliance_voltage,
        leakage,
        thermal_conductance: 0.,
        limit,
    }
}

fn stage(driver: ComplementaryDriver, gain: f64, cross: f64) -> AmplifierStage {
    AmplifierStage {
        driver,
        transconductance: gain,
        small_signal: SmallSignalPolicy::Selected {
            material: Linearization {
                clamp_negative_gain: true,
                compliance_slope_scale: 1.,
            },
            crossover_slope: Some((cross, 2.)),
        },
        bounds: [None; 2],
        minimum_supply: None,
        gmin_scale: [0.001; 2],
    }
}

fn inputs(phase: f64) -> SpiceResult<PreparedDifferentialInput> {
    PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: (phase > 0.).then(|| LoadedVoltageSpec {
            transfer_numerator: &[1., 1.],
            impedance_numerator: &[12.5, 6., 1.],
            denominator: &[31.25, 17.5, 6., 1.],
            frequency_scale: phase.recip(),
            initial: None,
        }),
        buffer: None,
        rail_capacitance: [[0.; 2]; 2],
        differential_capacitance: 0.,
        damping_scale: 1.,
    })
}

fn material(values: &[&str]) -> Result<AmplifierSpec, Box<dyn std::error::Error>> {
    let [
        gm1,
        gm2,
        g1,
        go,
        slew_current,
        capacitance,
        upper,
        lower,
        phase,
    ] = values
    else {
        return Err("invalid stage fixture".into());
    };
    let gm1: f64 = gm1.parse()?;
    let gm2: f64 = gm2.parse()?;
    let g1 = g1.parse()?;
    let go = go.parse()?;
    let slew_current: f64 = slew_current.parse()?;
    let knee = (0.1 * gm1).min(slew_current);
    let cross = (0.001 * gm1).min(0.01 * knee);
    let (input, input_cross) = if gm2 > 0. {
        let input = rail(0.0625, g1, Some(CurrentLimit::new(slew_current, knee)?));
        (
            ComplementaryDriver::from_current_command(cross, input, input)?,
            cross,
        )
    } else {
        let input = rail(0.0625, g1, None);
        (
            ComplementaryDriver::from_pole_command(
                slew_current,
                0.01 * slew_current,
                input,
                input,
            )?,
            0.,
        )
    };
    let output_cross = 0.001 * gm2.abs();
    let output = rail(0.25, go, None);
    Ok(AmplifierSpec {
        input: inputs(phase.parse()?)?,
        shaper: InputShaper::default(),
        input_offset: 0.,
        output: stage(
            ComplementaryDriver::from_current_command(output_cross, output, output)?,
            gm2,
            output_cross,
        ),
        miller: Some(MillerStage {
            input: stage(input, -gm2.signum() * gm1, input_cross),
            capacitance: capacitance.parse()?,
        }),
        output_capacitance: [upper.parse()?, lower.parse()?],
        current_noise: None,
    })
}

fn circuit(mode: &str, load: &str, spec: &AmplifierSpec) -> SpiceResult<Circuit> {
    let ac_in = usize::from(mode != "out");
    let ac_out = usize::from(mode == "out");
    let output = if matches!(mode, "forced" | "out") {
        format!("vout out 0 dc 2.5 ac {ac_out}")
    } else {
        format!("rload out ref {load}")
    };
    let body = format!(
        "native amplifier\nvdd dd 0 5\nvss ss 0 0\nvref ref 0 2.5\nvnon non 0 dc 2.5 ac {ac_in}\n{output}\n.end\n"
    );
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("amplifier.cir"), &body))?;
    let mut circuit = Circuit::from_netlist(&deck)?;
    let node = |name| circuit.nodes().get(name).unwrap();
    let output = node("out");
    let ports = AmplifierPorts {
        inputs: InputCandidates::primary([
            node("non"),
            if mode == "follower" {
                output
            } else {
                node("ref")
            },
        ]),
        rails: [node("dd"), node("ss")],
        output,
        multiplier: None,
        enable: None,
    };
    spec.bind(&mut circuit, "amp", ports)?;
    circuit.finalize()?;
    Ok(circuit)
}

#[test]
fn measured_complete_miller_amplifier_ac() -> TestResult {
    let context = AnalysisContext {
        gmin: 1e-8,
        reltol: 1e-8,
        ..Default::default()
    };
    let mut observations = include_str!("fixtures/native-amplifier/ac.tsv")
        .lines()
        .skip(1)
        .peekable();
    let mut count = 0;
    for line in include_str!("fixtures/native-amplifier/material.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = line.split('\t').collect();
        let [case, mode, load, values @ ..] = fields.as_slice() else {
            return Err("invalid case material".into());
        };
        let spec = material(values)?;
        let mut circuit = circuit(mode, load, &spec)?;
        while let Some(row) = observations.peek() {
            let fields: Vec<_> = row.split('\t').collect();
            let [id, frequency, values @ ..] = fields.as_slice() else {
                return Err("invalid AC observation".into());
            };
            if id != case {
                break;
            }
            let plot = AnalysisInput::with_arguments(
                AnalysisKind::Ac,
                ["lin", "1", *frequency, *frequency],
            )
            .resolve()?
            .run(&mut circuit, &context)?;
            for (name, value) in ["v(out)", "i(vdd)", "i(vss)", "i(vout)"]
                .into_iter()
                .zip(values.chunks_exact(2))
            {
                if value[0] == "-" {
                    continue;
                }
                let expected = Complex::new(value[0].parse()?, value[1].parse()?);
                let actual = plot.value(name, 0).unwrap();
                // Reference current-to-voltage cancellation at small terminal
                // currents is bounded separately from the transfer accuracy.
                assert!(
                    (actual - expected).magnitude()
                        <= 1e-7_f64.mul_add(expected.magnitude(), 5e-12),
                    "case {case} {frequency} {name}: {actual:?} != {expected:?}"
                );
            }
            observations.next();
            count += 1;
        }
    }
    assert!(observations.next().is_none());
    assert_eq!(count, 3000);
    Ok(())
}

#[test]
fn graph_elaboration_is_atomic() -> TestResult {
    let spec = material(&[
        "7e-7", "0.009", "2e-9", "5e-5", "5e-6", "1e-12", "0", "1e-14", "1e-7",
    ])?;
    let mut c = Circuit::with_elaboration_limits(ElaborationLimits {
        devices: 3,
        ..Default::default()
    });
    let plus = c.add_node("plus")?;
    let minus = c.add_node("minus")?;
    let output = c.add_node("out")?;
    let supply = c.add_node("dd")?;
    let ports = AmplifierPorts {
        inputs: InputCandidates {
            primary: [plus, minus],
            secondary: [Some(output), None],
        },
        rails: [supply, NodeId::GROUND],
        output,
        multiplier: None,
        enable: None,
    };
    let initial = c.nodes().len();
    assert!(spec.bind(&mut c, "amp", ports).is_err());
    assert_eq!(c.nodes().len(), initial);
    assert!(c.devices().is_empty());

    let mut c = Circuit::new();
    for name in ["plus", "minus", "out", "dd", "amp#miller"] {
        c.add_node(name)?;
    }
    let initial = c.nodes().len();
    assert!(spec.bind(&mut c, "amp", ports).is_err());
    assert_eq!(c.nodes().len(), initial);
    assert!(c.devices().is_empty());
    spec.bind(&mut c, "other", ports)?;
    let initial = (c.nodes().len(), c.devices().len());
    assert!(spec.bind(&mut c, "other", ports).is_err());
    assert_eq!((c.nodes().len(), c.devices().len()), initial);
    Ok(())
}
