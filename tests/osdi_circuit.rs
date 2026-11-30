//! End-to-end OSDI solver qualification using an independent RC model.
use anyhow::{Context, Result};
use model_prepare_osdi::binding::{Assignment, Scalar, Scope, Value};
use ngspice_rs::{
    analysis::{AnalysisInput, Plot, RunConfig},
    devices::{
        Circuit,
        osdi::{AdmittedModule, NativeDevice, NativeRuntime, SimulationParameters},
        prepared_model::InstanceTemperature,
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, NodeId},
};
use sha2::{Digest, Sha256};
use std::{
    cell::RefCell,
    fs,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

fn run(
    config: &RunConfig,
    circuit: &mut Circuit,
    kind: AnalysisKind,
    arguments: &[&str],
) -> Result<Vec<Plot>> {
    Ok(config
        .plan(AnalysisInput::with_arguments(
            kind,
            arguments.iter().copied(),
        ))?
        .run_plots(circuit, &config.context())?)
}
fn close(actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{actual:.17e} != {expected:.17e}"
    );
}
#[test]
#[ignore = "requires explicitly compiled native host and stateful ABI fixtures"]
fn batched_native_rc_circuit() -> Result<()> {
    let directory =
        PathBuf::from(std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?);
    for minor in [3, 4] {
        let bytes: Arc<[u8]> =
            fs::read(directory.join(format!("runtime-fixtures/stateful-0{minor}.osdi")))?.into();
        let digest = Sha256::digest(&bytes).into();
        let module = Arc::new(AdmittedModule::admit(bytes, digest)?);
        let model_binding =
            Arc::new(module.bind_model(module.schema().bind(0, Scope::Model, vec![])?)?);
        let parameters = SimulationParameters {
            gmin: 1e-12,
            gdev: 1e-12,
            nominal_temperature: 27.,
            simulator_version: 46.,
            source_scale: 1.,
            epsilon: 1e-28,
            relative_tolerance: 1e-3,
            voltage_tolerance: 1e-6,
            current_tolerance: 1e-12,
        };
        let mut runtime = NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
        let model = runtime.setup_model(Arc::clone(&model_binding), parameters)?;
        let runtime = Rc::new(RefCell::new(runtime));
        let deck = Parser::new().parse_deck(&parse_deck_text(
            Path::new("rc.cir"),
            "native RC witness\nv1 in 0 DC 1 AC 1\nr1 in out 1k noisy=0\n.end\n",
        ))?;
        let config = RunConfig::from_netlist(&deck)?;
        let mut circuit = config.circuit(&deck)?;
        let out = circuit.add_node("out")?;
        for (index, collapse) in [1, 0].into_iter().enumerate() {
            let binding = Arc::new(model_binding.bind_instance(
                module.schema().bind(
                    0,
                    Scope::Instance,
                    vec![Assignment {
                        name: "collapse".into(),
                        value: Value::Scalar(Scalar::Integer(collapse)),
                    }],
                )?,
                2,
            )?);
            let instance = runtime
                .borrow_mut()
                .setup_instance(&model, binding, 300.15, parameters)?;
            NativeDevice::bind(
                &mut circuit,
                &runtime,
                instance,
                &format!("n{index}"),
                Some("rc"),
                &[out, NodeId::GROUND],
                InstanceTemperature::circuit(27.),
            )?;
        }
        let op = run(&config, &mut circuit, AnalysisKind::OperatingPoint, &[])?;
        close(
            op[0].value("v(out)", 0).context("output bias")?.re,
            0.4,
            1e-9,
            1e-12,
        );
        let ac = run(
            &config,
            &mut circuit,
            AnalysisKind::Ac,
            &["lin", "1", "1Meg", "1Meg"],
        )?;
        let value = ac[0].value("v(out)", 0).context("output AC voltage")?;
        let a = 2.5_f64;
        let b = std::f64::consts::TAU * 1e6 * 1e3 * 1.5e-9;
        let denominator = a.mul_add(a, b * b);
        close(value.re, a / denominator, 1e-9, 1e-12);
        close(value.im, -b / denominator, 1e-9, 1e-12);
        let noise = run(
            &config,
            &mut circuit,
            AnalysisKind::Noise,
            &["v(out)", "v1", "lin", "1", "1Meg", "1Meg"],
        )?;
        let spectrum = noise[0]
            .value("onoise_spectrum", 0)
            .context("output noise")?
            .re;
        // The collapsed branch contributes the full conductance and the
        // uncollapsed branch's one generator contributes a quarter of its
        // density at the output (two equal series admittances).
        let density = 4. * 1.380649e-23 * 300.15 * 1.25e-3 * 1e6 / denominator;
        close(spectrum, density.sqrt(), 1e-9, 1e-18);
        let tran = run(
            &config,
            &mut circuit,
            AnalysisKind::Transient,
            &["100n", "2u", "0", "100n"],
        )?;
        for i in 0..tran[0].point_count() {
            close(
                tran[0].value("v(out)", i).context("transient output")?.re,
                0.4,
                1e-7,
                1e-10,
            );
        }
        check_independent_runs(&circuit)?;
    }
    Ok(())
}

fn check_independent_runs(circuit: &Circuit) -> Result<()> {
    use ngspice_rs::{
        analysis::bias::solve_dc,
        devices::{ModelContext, noise::NoisePlan},
    };
    let cold = ModelContext::new(27., 27.).with_frequency(1e6);
    let warm = ModelContext::new(97., 27.).with_frequency(1e6);
    let bias = solve_dc(circuit, &cold, &Default::default(), &[], None, None)?;
    let state = bias.trial.snapshot()?;
    let a = circuit.prepare_run();
    let b = circuit.prepare_run();
    let mut first = NoisePlan::bind(&a, &cold, &bias.values, Some(&state))?;
    let second = NoisePlan::bind(&b, &warm, &bias.values, Some(&state))?;
    let snapshot = |plan: &NoisePlan<'_>| {
        plan.instances()
            .flat_map(|(_, sources)| sources.iter().cloned())
            .collect::<Vec<_>>()
    };
    let original = snapshot(&first);
    let warmed = snapshot(&second);
    assert_eq!(original.len(), 2);
    assert_ne!(
        original, warmed,
        "native temperature-specific noise must change"
    );
    first.refresh(&a, &cold, &bias.values, Some(&state))?;
    assert_eq!(snapshot(&first), original);
    first.refresh(&a, &warm, &bias.values, Some(&state))?;
    assert_eq!(snapshot(&first), warmed);
    first.refresh(&a, &cold, &bias.values, Some(&state))?;
    assert_eq!(snapshot(&first), original);
    assert_eq!(snapshot(&second), warmed);
    Ok(())
}

// These are the public VA-Models benchmark cards used by the producer's
// independent C-ngspice runs. The test only reads their literal scalar
// assignments; production callers provide typed, explicitly bound values.
#[derive(Clone, Copy)]
struct ReferenceCase {
    artifact: &'static str,
    card: &'static str,
    model: &'static str,
    instance: &'static [(&'static str, &'static str)],
    varied_instance: &'static [(&'static str, &'static str)],
    terminals: usize,
    load: &'static str,
}

const REFERENCE_CASES: &[ReferenceCase] = &[
    ReferenceCase {
        artifact: "psp103",
        card: "psp103/Modelcards/psp103_nmos-2.mod",
        model: "nch",
        instance: &[
            ("l", "0.1u"),
            ("w", "10u"),
            ("absource", "1p"),
            ("lssource", "1u"),
            ("lgsource", "1u"),
            ("abdrain", "1p"),
            ("lsdrain", "1u"),
            ("lgdrain", "1u"),
        ],
        varied_instance: &[
            ("l", "0.2u"),
            ("w", "5u"),
            ("absource", "1p"),
            ("lssource", "1u"),
            ("lgsource", "1u"),
            ("abdrain", "1p"),
            ("lsdrain", "1u"),
            ("lgdrain", "1u"),
        ],
        terminals: 4,
        load: "Vdd vdd 0 1.5\nRload vdd out 200 noisy=0",
    },
    ReferenceCase {
        artifact: "bsimcmg",
        card: "bsimcmg/Modelcards/modelcard.nmos",
        model: "nmos",
        instance: &[
            ("TFIN", "15n"),
            ("L", "30n"),
            ("NFIN", "10"),
            ("NRS", "1"),
            ("NRD", "1"),
            ("FPITCH", "40n"),
        ],
        varied_instance: &[
            ("TFIN", "15n"),
            ("L", "60n"),
            ("NFIN", "5"),
            ("NRS", "1"),
            ("NRD", "1"),
            ("FPITCH", "40n"),
        ],
        terminals: 5,
        load: "Vdd vdd 0 1.5\nRload vdd out 200 noisy=0",
    },
    ReferenceCase {
        artifact: "bsimbulk",
        card: "bsimbulk/Modelcards/model.l",
        model: "nmos",
        instance: &[("W", "100u"), ("L", "10u")],
        varied_instance: &[("W", "50u"), ("L", "20u")],
        terminals: 4,
        load: "Vdd vdd 0 1.5\nRload vdd out 620 noisy=0",
    },
    ReferenceCase {
        artifact: "diode_cmc",
        card: "",
        model: "diode",
        instance: &[("AB", "100p")],
        varied_instance: &[("AB", "50p")],
        terminals: 2,
        load: "Rload in out 1k",
    },
];

fn assignment(
    descriptor: &model_prepare_osdi::schema::Device,
    name: &str,
    text: &str,
) -> Result<Assignment> {
    use model_prepare_osdi::schema::ValueType;
    let parameter = descriptor
        .parameters
        .iter()
        .find(|parameter| {
            parameter
                .names
                .iter()
                .any(|alias| alias.eq_ignore_ascii_case(name))
        })
        .with_context(|| format!("unknown reference parameter {name}"))?;
    let value = match parameter.value_type {
        ValueType::Real => Scalar::Real(
            ngspice_rs::primitives::parse_spice_number(text)
                .with_context(|| format!("invalid reference real {name}={text}"))?,
        ),
        ValueType::Integer => Scalar::Integer(text.parse()?),
        ValueType::String => Scalar::String(text.to_owned()),
    };
    Ok(Assignment {
        name: name.to_owned(),
        value: Value::Scalar(value),
    })
}

fn reference_model(
    directory: &Path,
    case: &ReferenceCase,
    temperature: f64,
) -> Result<(RunConfig, Circuit)> {
    let bytes: Arc<[u8]> =
        fs::read(directory.join(format!("api-prepared/{}.osdi", case.artifact)))?.into();
    let digest = Sha256::digest(&bytes).into();
    let module = Arc::new(AdmittedModule::admit(bytes, digest)?);
    let descriptor = &module.schema().devices()[0];
    let card = if case.card.is_empty() {
        ".model diode DIODE_CMC\n+IDSATRBOT=1u\n+RSBOT=10\n+CORECOVERY=1\n+TAU=200n\n+WI=5u"
            .to_owned()
    } else {
        fs::read_to_string(directory.join("va-models/examples").join(case.card))?
    };
    let mut assignments = Vec::new();
    let mut selected = false;
    let mut found = false;
    for line in card.lines().map(str::trim_start) {
        let mut words = line.split_whitespace();
        if words
            .next()
            .is_some_and(|word| word.eq_ignore_ascii_case(".model"))
        {
            selected = words
                .next()
                .is_some_and(|name| name.eq_ignore_ascii_case(case.model));
            if selected {
                anyhow::ensure!(!found, "duplicate reference model {}", case.model);
                found = true;
            }
        }
        let Some(line) = line.strip_prefix('+').filter(|_| selected) else {
            continue;
        };
        let (name, value) = line
            .split_once('=')
            .context("expected literal reference model-card assignment")?;
        let (name, value) = (name.trim(), value.trim());
        // C registers these as instance-only parameters. The public model
        // cards contain their default values (DTA/XL), or values overridden
        // by the explicit reference instance (TFIN/FPITCH). Do not relax
        // the production scope checks or drop arbitrary unknown parameters.
        if matches!(
            (case.artifact, name, value),
            ("psp103", "DTA", "0")
                | ("bsimcmg", "XL", "0")
                | ("bsimcmg", "FPITCH", "4.00E-08")
                | ("bsimcmg", "TFIN", "1.40E-08")
        ) {
            continue;
        }
        assignments.push(assignment(descriptor, name, value)?);
    }
    anyhow::ensure!(found, "missing reference model {}", case.model);
    let model_binding =
        Arc::new(module.bind_model(module.schema().bind(0, Scope::Model, assignments)?)?);
    let instance_values = case
        .instance
        .iter()
        .map(|(name, value)| assignment(descriptor, name, value))
        .collect::<Result<Vec<_>>>()?;
    let binding = Arc::new(model_binding.bind_instance(
        module.schema().bind(0, Scope::Instance, instance_values)?,
        case.terminals,
    )?);
    let parameters = SimulationParameters {
        gmin: 1e-12,
        gdev: 1e-12,
        nominal_temperature: 27.,
        simulator_version: 47.,
        source_scale: 1.,
        epsilon: 1e-28,
        relative_tolerance: 1e-3,
        voltage_tolerance: 1e-6,
        current_tolerance: 1e-12,
    };
    let mut runtime = NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
    let model = runtime.setup_model(model_binding, parameters)?;
    let instance = runtime.setup_instance(&model, binding, temperature + 273.15, parameters)?;
    let runtime = Rc::new(RefCell::new(runtime));
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("reference.cir"),
        &format!(
            "OSDI reference\nVin in 0 DC 0.8 AC 1 PULSE(0.8 1 10n 1n 1n 40n 100n)\n{}\n.end\n",
            case.load
        ),
    ))?;
    let config = RunConfig::from_netlist(&deck)?;
    let mut circuit = config.circuit(&deck)?;
    let out = circuit.add_node("out")?;
    let input = circuit.add_node("in")?;
    let mut terminals = vec![NodeId::GROUND; case.terminals];
    terminals[0] = out;
    if case.terminals > 2 {
        terminals[1] = input;
    }
    NativeDevice::bind(
        &mut circuit,
        &runtime,
        instance,
        "n1",
        Some(case.artifact),
        &terminals,
        InstanceTemperature::circuit(temperature),
    )?;
    Ok((config, circuit))
}

fn reference_rows(directory: &Path, case: &ReferenceCase, analysis: &str) -> Result<Vec<Vec<f64>>> {
    let path = if analysis == "temp" {
        directory
            .join("fresh-reference")
            .join(case.artifact)
            .join("temp.dat")
    } else {
        directory
            .join("numeric-reference")
            .join(case.artifact)
            .join("api")
            .join(format!("{analysis}.dat"))
    };
    read_rows(&path)
}

fn read_rows(path: &Path) -> Result<Vec<Vec<f64>>> {
    fs::read_to_string(path)?
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|value| Ok(value.parse()?))
                .collect()
        })
        .collect()
}

fn run_reference(
    directory: &Path,
    case: &ReferenceCase,
    temperature: f64,
    kind: AnalysisKind,
    arguments: &[&str],
) -> Result<Vec<Plot>> {
    let (config, mut circuit) = reference_model(directory, case, temperature)?;
    let mut context = config.context();
    context.temperature = temperature;
    Ok(config
        .plan(AnalysisInput::with_arguments(
            kind,
            arguments.iter().copied(),
        ))?
        .run_plots(&mut circuit, &context)?)
}

fn interpolate_at(plot: &Plot, time: f64) -> Result<f64> {
    let times = plot.column("time").context("missing transient time")?;
    let voltages = plot.column("v(out)").context("missing transient output")?;
    let mut previous = None;
    for (at, value) in times.iter().zip(voltages.iter()) {
        if at.re >= time {
            return Ok(previous.map_or(value.re, |(before, voltage): (f64, f64)| {
                if at.re == before {
                    value.re
                } else {
                    ((time - before) / (at.re - before)).mul_add(value.re - voltage, voltage)
                }
            }));
        }
        previous = Some((at.re, value.re));
    }
    let (at, value) = previous.context("missing transient samples")?;
    anyhow::ensure!(
        (time - at).abs() <= 1e-18,
        "reference beyond final transient point"
    );
    Ok(value)
}

#[test]
#[ignore = "requires independently compiled public models and native-ngspice producer reference data"]
fn compact_model_reference_circuits() -> Result<()> {
    let directory =
        PathBuf::from(std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?);
    for case in REFERENCE_CASES {
        eprintln!(
            "{}: OP/DC/derivative/temperature/AC/transient/noise",
            case.artifact
        );
        let op = run_reference(&directory, case, 27., AnalysisKind::OperatingPoint, &[])?;
        let expected = reference_rows(&directory, case, "op")?;
        close(
            op[0].value("v(out)", 0).context("OP output")?.re,
            expected[0][1],
            1e-5,
            1e-7,
        );
        for (reference, args) in [
            ("dc", ["Vin", "0.1", "1.1", "0.05"]),
            ("derivative", ["Vin", "0.79999", "0.80001", "0.00001"]),
        ] {
            let rows = reference_rows(&directory, case, reference)?;
            let plots = run_reference(&directory, case, 27., AnalysisKind::DcSweep, &args)?;
            assert_eq!(plots[0].point_count(), rows.len());
            for (index, row) in rows.iter().enumerate() {
                close(
                    plots[0].value("v(out)", index).context("DC output")?.re,
                    row[1],
                    1e-5,
                    1e-7,
                );
            }
            if reference == "derivative" {
                let v = plots[0].column("v(out)").context("derivative voltage")?;
                let derivative = (v[2].re - v[0].re) / 2e-5;
                close(derivative, (rows[2][1] - rows[0][1]) / 2e-5, 3e-4, 1e-6);
            }
        }
        // A single elaboration must be valid after every physical context
        // change, including returning to its original temperature.
        let (config, mut circuit) = reference_model(&directory, case, 27.)?;
        let temp_plan = config.plan(AnalysisInput::with_arguments(
            AnalysisKind::OperatingPoint,
            std::iter::empty::<&str>(),
        ))?;
        let temperatures = reference_rows(&directory, case, "temp")?;
        for (temperature, expected) in temperatures
            .iter()
            .map(|row| (row[0], row[1]))
            .chain(std::iter::once((27., expected[0][1])))
        {
            let mut context = config.context();
            context.temperature = temperature;
            let op = temp_plan.run_plots(&mut circuit, &context)?;
            close(
                op[0].value("v(out)", 0).context("temperature output")?.re,
                expected,
                1e-5,
                1e-7,
            );
        }
        let rows = reference_rows(&directory, case, "ac")?;
        let ac = run_reference(
            &directory,
            case,
            27.,
            AnalysisKind::Ac,
            &["lin", "7", "10", "100Meg"],
        )?;
        assert_eq!(ac[0].point_count(), rows.len());
        for (index, row) in rows.iter().enumerate() {
            let v = ac[0].value("v(out)", index).context("AC output")?;
            close(v.re, row[1], 3e-4, 1e-9);
            close(v.im, row[2], 3e-4, 1e-9);
        }
        let rows = reference_rows(&directory, case, "tran")?;
        let tran = run_reference(
            &directory,
            case,
            27.,
            AnalysisKind::Transient,
            &["1n", "100n", "0", "1n"],
        )?;
        for row in rows {
            close(interpolate_at(&tran[0], row[0])?, row[1], 2e-3, 1e-6);
        }
        let rows = reference_rows(&directory, case, "noise")?;
        let noise = run_reference(
            &directory,
            case,
            27.,
            AnalysisKind::Noise,
            &["v(out)", "Vin", "dec", "3", "10", "10Meg"],
        )?;
        assert_eq!(noise[0].point_count(), rows.len());
        for (index, row) in rows.iter().enumerate() {
            for (name, expected) in [("onoise_spectrum", row[1]), ("inoise_spectrum", row[2])] {
                close(
                    noise[0].value(name, index).context("noise output")?.re,
                    expected,
                    3e-4,
                    1e-15,
                );
            }
        }
    }
    Ok(())
}

#[test]
#[ignore = "requires independent native-ngspice varied-geometry reference circuits"]
fn compact_model_varied_geometry() -> Result<()> {
    let directory =
        PathBuf::from(std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?);
    for baseline in REFERENCE_CASES {
        let case = ReferenceCase {
            instance: baseline.varied_instance,
            ..*baseline
        };
        let root = directory.join("geometry-reference").join(case.artifact);
        eprintln!("{}: varied geometry", case.artifact);
        let op = run_reference(&directory, &case, 27., AnalysisKind::OperatingPoint, &[])?;
        let rows = read_rows(&root.join("op.dat"))?;
        close(
            op[0].value("v(out)", 0).context("geometry OP")?.re,
            rows[0][1],
            1e-5,
            1e-7,
        );
        for (reference, args) in [
            ("dc", ["Vin", "0.1", "1.1", "0.05"]),
            ("derivative", ["Vin", "0.79999", "0.80001", "0.00001"]),
        ] {
            let rows = read_rows(&root.join(format!("{reference}.dat")))?;
            let plots = run_reference(&directory, &case, 27., AnalysisKind::DcSweep, &args)?;
            assert_eq!(plots[0].point_count(), rows.len());
            for (index, row) in rows.iter().enumerate() {
                close(
                    plots[0].value("v(out)", index).context("geometry DC")?.re,
                    row[1],
                    1e-5,
                    1e-7,
                );
            }
            if reference == "derivative" {
                let v = plots[0].column("v(out)").context("geometry derivative")?;
                close(
                    (v[2].re - v[0].re) / 2e-5,
                    (rows[2][1] - rows[0][1]) / 2e-5,
                    3e-4,
                    1e-6,
                );
            }
        }
        let rows = read_rows(&root.join("ac.dat"))?;
        let ac = run_reference(
            &directory,
            &case,
            27.,
            AnalysisKind::Ac,
            &["lin", "7", "10", "100Meg"],
        )?;
        assert_eq!(ac[0].point_count(), rows.len());
        for (index, row) in rows.iter().enumerate() {
            let v = ac[0].value("v(out)", index).context("geometry AC")?;
            close(v.re, row[1], 3e-4, 1e-9);
            close(v.im, row[2], 3e-4, 1e-9);
        }
        let rows = read_rows(&root.join("tran.dat"))?;
        let tran = run_reference(
            &directory,
            &case,
            27.,
            AnalysisKind::Transient,
            &["1n", "100n", "0", "1n"],
        )?;
        for row in rows {
            close(interpolate_at(&tran[0], row[0])?, row[1], 2e-3, 1e-6);
        }
    }
    Ok(())
}
