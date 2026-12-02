//! Independent finite winding composite and nonlinear flux qualification.
use std::{fmt::Write as _, path::Path};

use ngspice_rs::analysis::{AnalysisInput, Plot, RunConfig};
use ngspice_rs::devices::{
    Circuit, ControlReference, ControlledKind, ControlledSource, Limit, ModelContext,
    TransientTiming,
    nport::PortTerminals,
    transformer::{
        Regularization,
        composite::{
            MagnetizingBranch, MagnetizingLaw, PhysicalTransformer, PhysicalTransformerParameters,
            SaturatingFlux,
        },
    },
};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{AnalysisKind, Complex, NodeId, Real, SpiceResult};

fn rows(input: &str) -> Vec<Vec<Real>> {
    input
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            line.split_ascii_whitespace()
                .map(|value| value.parse::<Real>().unwrap())
                .collect()
        })
        .collect()
}

fn close(got: Real, expected: Real, absolute: Real, relative: Real) {
    assert!(
        (got - expected).abs() <= relative.mul_add(got.abs().max(expected.abs()), absolute),
        "{got:.17e} != {expected:.17e} (abs {absolute:e}, rel {relative:e})"
    );
}

fn close_complex(got: Complex, expected: Complex, absolute: Real, relative: Real) {
    close(got.re, expected.re, absolute, relative);
    close(got.im, expected.im, absolute, relative);
}

fn coefficients(winding: Regularization) -> PhysicalTransformerParameters {
    PhysicalTransformerParameters {
        winding,
        primary_capacitance: 0.,
        insulation_conductance: 0.,
        series_resistance: 0.,
        series_inductance: 0.,
        series_initial_current: None,
        series_conductance: 0.,
        magnetizing: None,
        magnetizing_conductance: 0.,
    }
}

fn finite(count: usize) -> Regularization {
    Regularization {
        edge_resistance: 1e-9 / Real::from(u32::try_from(count - 1).unwrap()),
        shunt_conductance: 1e-9,
    }
}

fn circuit(body: &str) -> SpiceResult<(Circuit, RunConfig)> {
    let deck = parse_deck_text(
        Path::new("physical-transformer.cir"),
        &format!("physical transformer\n{body}\n.end\n"),
    );
    let netlist = Parser::new().parse_deck(&deck)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let circuit = config.circuit(&netlist)?;
    Ok((circuit, config))
}

fn bind(
    circuit: &mut Circuit,
    transformer: &PhysicalTransformer,
    name: &str,
    nodes: &[(String, String)],
) -> SpiceResult<()> {
    let mut ports = Vec::new();
    for (p, n) in nodes {
        ports.push(PortTerminals {
            positive: circuit.add_node(p)?,
            negative: circuit.add_node(n)?,
        });
    }
    transformer.bind(circuit, name, &ports)?;
    circuit.finalize()
}

fn run(
    circuit: &mut Circuit,
    config: &RunConfig,
    kind: AnalysisKind,
    arguments: &[&str],
    uic: bool,
) -> SpiceResult<Plot> {
    let mut request = AnalysisInput::with_arguments(kind, arguments.iter().copied());
    request.uic = uic;
    config.plan(request)?.run(circuit, &config.context())
}

fn branch_name(name: &str, index: usize) -> String {
    if index == 0 {
        format!("i({name})")
    } else {
        format!("i({name}:winding{index})")
    }
}

#[test]
fn combined_parasitics_match_native_common_mode_and_differential_ac() -> SpiceResult<()> {
    let data = rows(include_str!(
        "fixtures/physical_transformer/combined-ac.tsv"
    ));
    let mut offset = 0;
    for count in [2, 3, 5, 8] {
        let cases = &data[offset..offset + 12 * count];
        offset += 12 * count;
        for group in cases.chunks_exact(count) {
            let material = &group[0];
            let mut parameters = coefficients(finite(count));
            parameters.magnetizing = Some(MagnetizingBranch {
                law: MagnetizingLaw::Linear(material[5]),
                initial_current: None,
            });
            parameters.series_inductance = material[6];
            parameters.series_resistance = material[7];
            parameters.primary_capacitance = material[8];
            parameters.magnetizing_conductance = material[9];
            parameters.insulation_conductance = material[10];
            parameters.series_conductance = material[11];
            let transformer =
                PhysicalTransformer::prepare(group.iter().map(|r| r[4]).collect(), parameters)?;
            let mut deck = String::new();
            let mut nodes = Vec::new();
            for (i, r) in group.iter().enumerate() {
                let negative = Complex::new(r[14], r[15]);
                let differential = Complex::new(r[12], r[13]) - negative;
                let source = |voltage: Complex| {
                    (
                        voltage.re.hypot(voltage.im),
                        voltage.im.atan2(voltage.re).to_degrees(),
                    )
                };
                let (diff_amplitude, diff_phase) = source(differential);
                let (common_amplitude, common_phase) = source(negative);
                writeln!(deck,"Vw{i} p{i} m{i} DC 0 AC {diff_amplitude:.17e} {diff_phase:.17e}\nVcm{i} m{i} 0 DC 0 AC {common_amplitude:.17e} {common_phase:.17e}").unwrap();
                nodes.push((format!("p{i}"), format!("m{i}")));
            }
            let (mut circuit, config) = circuit(&deck)?;
            bind(&mut circuit, &transformer, "atra", &nodes)?;
            let frequency = format!("{:.17e}", material[3]);
            let plot = run(
                &mut circuit,
                &config,
                AnalysisKind::Ac,
                &["lin", "1", &frequency, &frequency],
                false,
            )?;
            for (i, r) in group.iter().enumerate() {
                let expected = Complex::new(r[16], r[17]);
                close_complex(
                    plot.value(&branch_name("atra", i), 0).unwrap(),
                    expected,
                    3e-11,
                    2e-10,
                );
                close_complex(
                    -plot.value(&format!("i(vw{i})"), 0).unwrap(),
                    expected,
                    3e-11,
                    2e-10,
                );
                close_complex(
                    -plot.value(&format!("i(vcm{i})"), 0).unwrap(),
                    Complex::new(r[18], r[19]),
                    3e-11,
                    2e-10,
                );
            }
        }
    }
    assert_eq!(offset, data.len());
    Ok(())
}

#[test]
fn saturation_ac_matches_native_bias_differential() -> SpiceResult<()> {
    let data = rows(include_str!(
        "fixtures/physical_transformer/saturation-ac.tsv"
    ));
    for r in data {
        let mut p = coefficients(finite(2));
        p.magnetizing = Some(MagnetizingBranch {
            law: MagnetizingLaw::Saturating(SaturatingFlux::new(r[0], r[1], r[2])?),
            initial_current: None,
        });
        let transformer = PhysicalTransformer::prepare(vec![1., -2.], p)?;
        let (mut c, config) = circuit(&format!("Idrive 0 p DC {:.17e} AC 1\nRref s 0 1e30", r[3]))?;
        bind(
            &mut c,
            &transformer,
            "atra",
            &[("p".into(), "0".into()), ("s".into(), "0".into())],
        )?;
        let frequency = format!("{:.17e}", r[4]);
        let plot = run(
            &mut c,
            &config,
            AnalysisKind::Ac,
            &["lin", "1", &frequency, &frequency],
            false,
        )?;
        close_complex(
            plot.value("v(p)", 0).unwrap(),
            Complex::new(r[5], r[6]),
            1e-9,
            3e-8,
        );
        close_complex(
            plot.value("v(s)", 0).unwrap(),
            Complex::new(r[7], r[8]),
            2e-9,
            3e-8,
        );
    }
    Ok(())
}

#[test]
fn saturated_flux_conserves_storage_under_voltage_ramps_and_reversal() -> SpiceResult<()> {
    let data = rows(include_str!(
        "fixtures/physical_transformer/flux-transient.tsv"
    ));
    for group in data.chunk_by(|a, b| a[0].to_bits() == b[0].to_bits()) {
        let material = &group[0];
        let law = SaturatingFlux::new(material[1], material[2], material[3])?;
        let mut parameters = coefficients(finite(2));
        parameters.magnetizing = Some(MagnetizingBranch {
            law: MagnetizingLaw::Saturating(law),
            initial_current: Some(0.),
        });
        let transformer = PhysicalTransformer::prepare(vec![1., -2.], parameters)?;
        // DC-zero voltage source and inductor are parallel ideal shorts,
        // so choose a prescribed initial magnetic current rather than
        // asking a singular OP to determine it.
        let (mut circuit, config) = circuit(
            "Vdrive p 0 PWL(0 0 100u 1 1.1m 1 1.3m -1 2.3m -1 2.4m 0 3m 0)\nRref s 0 1e30\n.options reltol=1e-8 abstol=1e-11 vntol=1e-9",
        )?;
        bind(
            &mut circuit,
            &transformer,
            "atra",
            &[("p".into(), "0".into()), ("s".into(), "0".into())],
        )?;
        let plot = run(
            &mut circuit,
            &config,
            AnalysisKind::Transient,
            &["0.5u", "3m", "0", "0.5u"],
            true,
        )?;
        let times = plot.column("time").unwrap();
        let values = plot.column("i(atra#magnetizing_l)").unwrap();
        let knots = [
            (0., 0.),
            (100e-6, 1.),
            (1.1e-3, 1.),
            (1.3e-3, -1.),
            (2.3e-3, -1.),
            (2.4e-3, 0.),
            (3e-3, 0.),
        ];
        for (time, current) in times.iter().zip(values.iter()) {
            let time = time.re;
            let mut target = 0.;
            for pair in knots.windows(2) {
                let (start, start_voltage) = pair[0];
                let (end, end_voltage) = pair[1];
                let dt = (time.min(end) - start).max(0.);
                target = dt.mul_add(
                    start_voltage + 0.5 * (end_voltage - start_voltage) * dt / (end - start),
                    target,
                );
            }
            close(law.evaluate(current.re)?.0, target, 3e-9, 1e-6);
        }
        // Compare native waveform at actual native measurement times. Use
        // monotonic scan; interpolate only the independent solver trajectory.
        let mut next = 1;
        for r in group {
            let t = r[4];
            if t < times[0].re {
                continue;
            }
            while next + 1 < times.len() && times[next].re < t {
                next += 1;
            }
            let ta = times[next - 1].re;
            let tb = times[next].re;
            if t > tb {
                continue;
            }
            let ca = values[next - 1].re;
            let cb = values[next].re;
            let current = ((t - ta) / (tb - ta)).mul_add(cb - ca, ca);
            // Remove the native finite core's open-secondary shunt from
            // the measured total primary terminal current.
            let expected = r[6].mul_add(2e-9, r[5].mul_add(-1e-9, r[7]));
            close(
                law.evaluate(current)?.0,
                law.evaluate(expected)?.0,
                4e-9,
                4e-6,
            );
        }
    }
    Ok(())
}

#[test]
fn saturating_flux_taylor_matches_signed_equation_at_high_order() -> SpiceResult<()> {
    let law = SaturatingFlux::new(0.004, 0.0007, 0.4)?;
    let mut parameters = coefficients(finite(2));
    parameters.magnetizing = Some(MagnetizingBranch {
        law: MagnetizingLaw::Saturating(law),
        initial_current: None,
    });
    let transformer = PhysicalTransformer::prepare(vec![2., -3.], parameters)?;
    let (mut circuit, _) = circuit("R1 p 0 1\nR2 s 0 1")?;
    bind(
        &mut circuit,
        &transformer,
        "atra",
        &[("p".into(), "0".into()), ("s".into(), "0".into())],
    )?;
    let device = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "atra#magnetizing_l")
        .unwrap();
    let row = circuit.branch_rows(device).unwrap().start;
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(
        &ModelContext::default(),
        TransientTiming::new(1e-6, 1e-3, 1e-6)?,
    )?;
    for center in [-3., -0.4, 0., 0.4, 3.] {
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 65];
        state[0].set(row, center)?;
        state[1].set(row, 0.05)?;
        state[2].set(row, -0.01)?;
        for limit in [Limit::Left, Limit::Right] {
            let jet = dae.evaluate_taylor(&state, 0., 1e-6, limit)?;
            for t in [-0.8_f64, 0., 0.8] {
                let current = (-0.01 * t).mul_add(t, 0.05_f64.mul_add(t, center));
                let (flux, differential) = law.evaluate(current)?;
                let charge = jet
                    .charge
                    .iter()
                    .rev()
                    .fold(0., |sum: Real, v| sum.mul_add(t, v.get(row).unwrap()));
                let tangent = jet
                    .capacitance
                    .iter()
                    .rev()
                    .fold(0., |sum: Real, m| sum.mul_add(t, m.get(row, row)));
                close(charge, -flux, 2e-16, 2e-13);
                close(tangent, -differential, 2e-16, 2e-13);
            }
        }
    }
    Ok(())
}

#[test]
fn invalid_composites_fail_atomically() -> SpiceResult<()> {
    let mut c = Circuit::new();
    let p = c.add_node("p")?;
    let s = c.add_node("s")?;
    let ports = [
        PortTerminals {
            positive: p,
            negative: NodeId::GROUND,
        },
        PortTerminals {
            positive: s,
            negative: NodeId::GROUND,
        },
    ];
    let mut settings = coefficients(finite(2));
    settings.series_inductance = -1.;
    assert!(PhysicalTransformer::prepare(vec![1., 2.], settings).is_err());
    assert!(SaturatingFlux::new(1., 2., 1.).is_err());
    settings.series_inductance = f64::MAX;
    for initial in [-2., 2.] {
        settings.series_initial_current = Some(initial);
        assert!(PhysicalTransformer::prepare(vec![1., 2.], settings).is_err());
    }
    settings.series_initial_current = Some(-0.5);
    assert!(PhysicalTransformer::prepare(vec![1., 2.], settings).is_ok());
    settings.series_inductance = 0.;
    settings.series_initial_current = None;
    for initial in [-2., 2.] {
        settings.magnetizing = Some(MagnetizingBranch {
            law: MagnetizingLaw::Linear(f64::MAX),
            initial_current: Some(initial),
        });
        assert!(PhysicalTransformer::prepare(vec![1., 2.], settings).is_err());
    }
    settings.magnetizing = None;
    let transformer = PhysicalTransformer::prepare(vec![1., 2.], settings)?;
    let node_count = c.nodes().len();
    c.add_device(Box::new(ngspice_rs::devices::Resistor::new(
        "atra#core",
        [p, s],
        1.,
    )?))?;
    let count = c.device_count();
    assert!(transformer.bind(&mut c, "atra", &ports).is_err());
    assert_eq!(c.nodes().len(), node_count);
    assert_eq!(c.device_count(), count);
    Ok(())
}

fn lossy_parameters() -> PhysicalTransformerParameters {
    let mut p = coefficients(finite(3));
    p.series_resistance = 0.7;
    p.series_inductance = 0.00017;
    p.series_conductance = 0.05;
    p.primary_capacitance = 1e-6;
    p.insulation_conductance = 0.1;
    p.magnetizing_conductance = 1. / 120.;
    p.magnetizing = Some(MagnetizingBranch {
        law: MagnetizingLaw::Linear(0.001),
        initial_current: None,
    });
    p
}

#[test]
fn composite_noise_obeys_fluctuation_dissipation() -> SpiceResult<()> {
    for temperature in [-20., 27., 100.] {
        let transformer =
            PhysicalTransformer::prepare(vec![10000., -20000., 5000.], lossy_parameters())?;
        let ports = [
            ("p".into(), "0".into()),
            ("s".into(), "0".into()),
            ("t".into(), "0".into()),
        ];
        let loads = format!("Rs s 0 3\nRt t 0 5\n.temp {temperature}");
        let (mut c, config) = circuit(&format!("Vdrive p 0 AC 1\n{loads}"))?;
        bind(&mut c, &transformer, "atra", &ports)?;
        let request = AnalysisInput::with_arguments(
            AnalysisKind::Noise,
            ["v(s)", "vdrive", "lin", "3", "100", "10000"],
        );
        let plots = config.plan(request)?.run_plots(&mut c, &config.context())?;
        let (mut c, config) = circuit(&format!("Vdrive p 0 0\nItest 0 s AC 1\n{loads}"))?;
        bind(&mut c, &transformer, "atra", &ports)?;
        let impedance = run(
            &mut c,
            &config,
            AnalysisKind::Ac,
            &["lin", "3", "100", "10000"],
            false,
        )?;
        for index in 0..3 {
            let resistance = impedance.value("v(s)", index).unwrap().re;
            assert!(resistance > 0.);
            let expected =
                4. * ngspice_rs::devices::noise::BOLTZMANN * (temperature + 273.15) * resistance;
            let amplitude = plots[0].value("onoise_spectrum", index).unwrap().re;
            close(amplitude.powi(2), expected, 1e-29, 1e-8);
        }
    }
    Ok(())
}

#[test]
fn hierarchical_occurrences_observe_external_winding_currents() -> SpiceResult<()> {
    let (mut c, config) = circuit(
        "V1 p1 0 AC 1\nV2 s1 0 AC 2\nV3 t1 0 AC 3\nV4 p2 0 AC 4\nV5 s2 0 AC 5\nV6 t2 0 AC 6",
    )?;
    let p = lossy_parameters();
    let first = PhysicalTransformer::prepare(vec![10000., -20000., 5000.], p)?;
    let mut changed = p;
    changed.insulation_conductance *= 2.;
    changed.primary_capacitance *= 3.;
    let second = PhysicalTransformer::prepare(vec![10000., 5000., -20000.], changed)?;
    for (instance, recipe) in [(1, &first), (2, &second)] {
        let name = format!("x{instance}::atra");
        let ports = ["p", "s", "t"].map(|prefix| (format!("{prefix}{instance}"), "0".into()));
        bind(&mut c, recipe, &name, &ports)?;
        for winding in 0..3 {
            let reference = if winding == 0 {
                name.clone()
            } else {
                format!("{name}:winding{winding}")
            };
            let output = c.add_node(&format!("obs{instance}_{winding}"))?;
            c.add_device(Box::new(ControlledSource::current_controlled(
                format!("h{instance}_{winding}"),
                ControlledKind::Ccvs,
                [output, NodeId::GROUND],
                ControlReference {
                    name: reference,
                    location: None,
                },
                1.,
            )?))?;
        }
    }
    c.finalize()?;
    let plot = run(
        &mut c,
        &config,
        AnalysisKind::Ac,
        &["lin", "1", "2000", "2000"],
        false,
    )?;
    for instance in 1..=2 {
        for winding in 0..3 {
            let external = -plot
                .value(&format!("i(v{})", (instance - 1) * 3 + winding + 1), 0)
                .unwrap();
            let branch = plot
                .value(&branch_name(&format!("x{instance}::atra"), winding), 0)
                .unwrap();
            let observed = plot
                .value(&format!("v(obs{instance}_{winding})"), 0)
                .unwrap();
            close_complex(branch, external, 1e-11, 1e-9);
            close_complex(observed, external, 1e-11, 1e-9);
        }
    }
    Ok(())
}

#[test]
fn active_magnetizing_shunt_preserves_signed_current_but_rejects_thermal_psd() -> SpiceResult<()> {
    let ports = [("p".into(), "0".into()), ("s".into(), "0".into())];
    let mut parameters = coefficients(finite(2));
    parameters.magnetizing_conductance = -0.25;
    let transformer = PhysicalTransformer::prepare(vec![1., -2.], parameters)?;
    let (mut circuit, config) = circuit("Vdrive p 0 AC 1\nRload s 0 10")?;
    bind(&mut circuit, &transformer, "atra", &ports)?;
    let plot = run(
        &mut circuit,
        &config,
        AnalysisKind::Ac,
        &["lin", "1", "100", "100"],
        false,
    )?;
    close(plot.value("i(atra)", 0).unwrap().re, 0.15, 1e-8, 1e-8);
    let request = AnalysisInput::with_arguments(
        AnalysisKind::Noise,
        ["v(s)", "vdrive", "lin", "1", "100", "100"],
    );
    let result = config
        .plan(request)?
        .run_plots(&mut circuit, &config.context());
    assert!(result.is_err_and(|error| error.to_string().contains("undefined thermal noise")));
    Ok(())
}
