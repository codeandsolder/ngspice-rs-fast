//! Opt-in native callback conformance with explicitly compiled artifacts.
//! The fixture is independent of the simulator's callback implementation.

use std::{
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};

use anyhow::Context as _;
use model_prepare_osdi::binding::{Assignment, Scalar, Scope, Value};
use ngspice_rs::{
    devices::osdi::{
        AdmittedModule, Evaluation, EvaluationContext, NativeAnalysis, NativeLimiting,
        NativeRuntime, SimulationParameters,
    },
    primitives::{NodeId, NodeTable},
};
use sha2::{Digest, Sha256};

fn simulation() -> SimulationParameters {
    SimulationParameters {
        gmin: 1e-12,
        gdev: 1e-12,
        nominal_temperature: 27.,
        simulator_version: 46.,
        source_scale: 1.,
        epsilon: 1e-28,
        relative_tolerance: 1e-3,
        voltage_tolerance: 1e-6,
        current_tolerance: 1e-12,
    }
}

fn context(analysis: NativeAnalysis) -> EvaluationContext {
    EvaluationContext {
        analysis,
        limiting: NativeLimiting::Exact,
        simulation: simulation(),
    }
}

fn artifact(path: &Path) -> anyhow::Result<Arc<AdmittedModule>> {
    let bytes: Arc<[u8]> = fs::read(path)?.into();
    // Independently compiled test fixtures, not a production trust policy.
    let digest = Sha256::digest(&bytes).into();
    Ok(Arc::new(AdmittedModule::admit(bytes, digest)?))
}

fn reference_directory() -> anyhow::Result<PathBuf> {
    Ok(PathBuf::from(
        std::env::var_os("OSDI_REFERENCE_DIR").context("set OSDI_REFERENCE_DIR")?,
    ))
}

fn scalar(name: &str, value: Scalar) -> Assignment {
    Assignment {
        name: name.to_owned(),
        value: Value::Scalar(value),
    }
}

fn array(name: &str, values: Vec<Scalar>) -> Assignment {
    Assignment {
        name: name.to_owned(),
        value: Value::Array(values),
    }
}

fn close(actual: f64, expected: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= absolute + 1e-12 * expected.abs(),
        "actual={actual:.17e}, expected={expected:.17e}, tolerance={absolute:.17e}"
    );
}

#[test]
#[ignore = "requires explicitly compiled native host and stateful ABI fixtures"]
fn stateful_callbacks_bind_and_evaluate_independent_trials() -> anyhow::Result<()> {
    let directory = reference_directory()?;
    for minor in [3, 4] {
        let module = artifact(&directory.join(format!("runtime-fixtures/stateful-0{minor}.osdi")))?;
        let model_binding = Arc::new(module.bind_model(module.schema().bind(
            0,
            Scope::Model,
            vec![
                array(
                    "coefficients",
                    vec![Scalar::Real(0.002), Scalar::Real(0.5e-9)],
                ),
                array(
                    "labels",
                    vec![
                        Scalar::String("double".to_owned()),
                        Scalar::String("on".to_owned()),
                    ],
                ),
            ],
        )?)?);
        let mut host = NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
        let model = host.setup_model(Arc::clone(&model_binding), simulation())?;
        let mut table = NodeTable::new();
        let p = table.intern("p")?;
        let mut instances = Vec::new();
        let mut topologies = Vec::new();
        for (index, collapse) in [1, 0].into_iter().enumerate() {
            let binding = Arc::new(model_binding.bind_instance(
                module.schema().bind(
                    0,
                    Scope::Instance,
                    vec![
                        scalar("scale", Scalar::Real(3.)),
                        scalar("collapse", Scalar::Integer(collapse)),
                    ],
                )?,
                2,
            )?);
            let mut instance = host.setup_instance(&model, binding, 320., simulation())?;
            assert_eq!(instance.collapsed(), [collapse != 0]);
            let topology = table.transaction(|nodes| {
                host.bind_instance(
                    &mut instance,
                    nodes,
                    &format!("n{index}"),
                    &[p, NodeId::GROUND],
                )
            })?;
            assert_eq!(
                topology.callback_rows().len(),
                if collapse == 1 { 2 } else { 3 }
            );
            instances.push(instance);
            topologies.push(topology);
        }
        let (first, rest) = instances.split_at_mut(1);
        let a = &mut first[0];
        let b = &mut rest[0];
        let state = [2., 2.];
        let mut lanes = [
            Evaluation {
                instance: a,
                solution: &[0., 0.8],
                state: &state,
                context: context(NativeAnalysis::Dc),
            },
            Evaluation {
                instance: b,
                solution: &[0., 0.8, 0.2],
                state: &state,
                context: context(NativeAnalysis::Dc),
            },
        ];
        for _ in 0..2 {
            host.evaluate(&mut lanes)?;
            let a = lanes[0]
                .instance
                .output()
                .context("missing collapsed output")?;
            let b = lanes[1]
                .instance
                .output()
                .context("missing uncollapsed output")?;
            close(a.conductance[0], 0.012, 1e-18);
            close(a.capacitance[0], 1.5e-9, 1e-24);
            close(a.residual[1], 0.012 * 0.8, 1e-18);
            close(b.residual[1], 0.012 * 0.6, 1e-18);
            close(b.residual[2], 0.012 * (0.2 - 0.6), 1e-18);
            close(a.charge[0], 1.5e-9 * 0.8, 1e-24);
            close(a.state[0], 0.8, 1e-14);
            close(a.state[1], 3.8, 1e-14);
            close(b.state[1], 3.6, 1e-14);
            close(a.bound_step, 2e-6, 1e-20);
            assert!(!a.limited && !b.limited);
        }
        lanes[0].context.limiting = NativeLimiting::Initialize;
        lanes[1].context = context(NativeAnalysis::Transient {
            time: 1e-9,
            alpha: 1e9,
            initial: false,
        });
        host.evaluate(&mut lanes)?;
        let a = lanes[0]
            .instance
            .output()
            .context("missing limited output")?;
        assert!(a.limited);
        close(a.state[1], 3.1, 1e-14);
        close(a.residual[1], 0.0012, 1e-18);
        let b = lanes[1]
            .instance
            .output()
            .context("missing transient output")?;
        close(b.rhs[1], 0.9, 1e-14);
        close(b.rhs[2], -0.6, 1e-14);

        lanes[0].context = context(NativeAnalysis::Noise { frequency: 1000. });
        host.evaluate(&mut lanes)?;
        let a = lanes[0].instance.output().context("missing noise output")?;
        close(a.noise[0], 4. * 1.380649e-23 * 320. * 0.012, 1e-36);
        close(a.state[1], 3.8, 1e-14);

        // Independent candidate sessions cannot consume another run's model.
        let mut independent =
            NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
        let foreign = Arc::new(
            model_binding.bind_instance(module.schema().bind(0, Scope::Instance, vec![])?, 2)?,
        );
        assert!(
            independent
                .setup_instance(&model, Arc::clone(&foreign), 320., simulation())
                .is_err()
        );
        let local = independent.setup_model(model_binding, simulation())?;
        let mut instance = independent.setup_instance(&local, foreign, 320., simulation())?;
        let mut nodes = NodeTable::new();
        let p = nodes.intern("p")?;
        nodes.transaction(|nodes| {
            independent.bind_instance(&mut instance, nodes, "candidate", &[p, NodeId::GROUND])
        })?;
        independent.evaluate(&mut [Evaluation {
            instance: &mut instance,
            solution: &[0., 0.8],
            state: &[0., 0.],
            context: context(NativeAnalysis::Dc),
        }])?;
        let output = instance.output().context("missing candidate output")?;
        close(output.conductance[0], 0.004, 1e-18);
        close(output.state[1], 1.8, 1e-14);
    }
    Ok(())
}

#[test]
#[ignore = "requires explicitly prepared real compact-model artifacts and native host"]
fn real_artifact_affine_callback_contract() -> anyhow::Result<()> {
    let directory = reference_directory()?;
    for name in ["bsimbulk", "bsimcmg", "diode_cmc", "psp103", "resistor"] {
        let module = artifact(&directory.join(format!("api-prepared/{name}.osdi")))?;
        let descriptor = &module.schema().devices()[0];
        let terminals = descriptor
            .nodes
            .iter()
            .take_while(|node| node.binding == model_prepare_osdi::schema::NodeBinding::Terminal)
            .count();
        let model_binding =
            Arc::new(module.bind_model(module.schema().bind(0, Scope::Model, vec![])?)?);
        let binding = Arc::new(
            model_binding
                .bind_instance(module.schema().bind(0, Scope::Instance, vec![])?, terminals)?,
        );
        let mut host = NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
        let model = host.setup_model(model_binding, simulation())?;
        let mut instance = host.setup_instance(&model, binding, 300.15, simulation())?;
        let mut table = NodeTable::new();
        let terminal_ids = (0..terminals)
            .map(|i| table.intern(&format!("t{i}")))
            .collect::<Result<Vec<_>, _>>()?;
        let topology = table
            .transaction(|nodes| host.bind_instance(&mut instance, nodes, name, &terminal_ids))?;
        let solution = (0..topology.callback_rows().len())
            .map(|i| 0.023 * f64::from(u32::try_from(i).unwrap_or_default()))
            .collect::<Vec<_>>();
        let state = vec![0.; topology.state().callback_count()];
        host.evaluate(&mut [Evaluation {
            instance: &mut instance,
            solution: &solution,
            state: &state,
            context: context(NativeAnalysis::Dc),
        }])?;
        let dc = instance.output().context("missing DC output")?;
        let rhs = dc.rhs.clone();
        let mut reconstructed = dc.residual.iter().map(|value| -value).collect::<Vec<_>>();
        for (entry, &value) in descriptor.jacobian.iter().zip(&dc.conductance) {
            let row = topology.callback_indices()[entry.row as usize] as usize;
            let col = topology.callback_indices()[entry.column as usize] as usize;
            reconstructed[row] += value * solution[col];
        }
        for (&actual, &expected) in rhs.iter().skip(1).zip(reconstructed.iter().skip(1)) {
            close(actual, expected, 1e-16);
        }
        let alpha = 1e9;
        let mut expected = rhs;
        for (entry, &value) in descriptor.jacobian.iter().zip(&dc.capacitance) {
            let row = topology.callback_indices()[entry.row as usize] as usize;
            let col = topology.callback_indices()[entry.column as usize] as usize;
            expected[row] += alpha * value * solution[col];
        }
        host.evaluate(&mut [Evaluation {
            instance: &mut instance,
            solution: &solution,
            state: &state,
            context: context(NativeAnalysis::Transient {
                time: 0.,
                alpha,
                initial: false,
            }),
        }])?;
        let tran = instance.output().context("missing transient output")?;
        for (&actual, &expected) in tran.rhs.iter().skip(1).zip(expected.iter().skip(1)) {
            close(actual, expected, 1e-16);
        }
        eprintln!(
            "{name}: {} compact coordinates, {} Jacobian entries, {} callback states",
            solution.len(),
            descriptor.jacobian.len(),
            state.len()
        );
    }
    Ok(())
}

/// Compare identical callback work with scalar and batched transport.
/// All inputs and result arenas are allocated outside the timed interval.
#[test]
#[ignore = "opt-in native transport throughput measurement"]
fn batched_native_callback_throughput() -> anyhow::Result<()> {
    use std::{hint::black_box, time::Instant};

    const LANES: usize = 256;
    const POINTS: u32 = 32;
    let directory = reference_directory()?;
    for name in ["resistor", "psp103", "bsimcmg", "bsimbulk", "diode_cmc"] {
        let module = artifact(&directory.join(format!("api-prepared/{name}.osdi")))?;
        let descriptor = &module.schema().devices()[0];
        let terminals = descriptor
            .nodes
            .iter()
            .take_while(|node| node.binding == model_prepare_osdi::schema::NodeBinding::Terminal)
            .count();
        let model_binding =
            Arc::new(module.bind_model(module.schema().bind(0, Scope::Model, vec![])?)?);
        let binding = Arc::new(
            model_binding
                .bind_instance(module.schema().bind(0, Scope::Instance, vec![])?, terminals)?,
        );
        let mut host = NativeRuntime::start(Arc::clone(&module), &directory.join("osdi-host"))?;
        let model = host.setup_model(model_binding, simulation())?;
        let mut table = NodeTable::new();
        let terminal_ids = (0..terminals)
            .map(|i| table.intern(&format!("t{i}")))
            .collect::<Result<Vec<_>, _>>()?;
        let mut instances = Vec::with_capacity(LANES);
        let mut solutions = Vec::with_capacity(LANES);
        let mut states = Vec::with_capacity(LANES);
        for lane in 0..LANES {
            let mut instance =
                host.setup_instance(&model, Arc::clone(&binding), 300.15, simulation())?;
            let topology = table.transaction(|nodes| {
                host.bind_instance(&mut instance, nodes, &format!("n{lane}"), &terminal_ids)
            })?;
            let bias = 0.015 + f64::from(u32::try_from(lane)?) * 1e-5;
            solutions.push(
                (0..topology.callback_rows().len())
                    .map(|index| Ok(bias * f64::from(u32::try_from(index)?)))
                    .collect::<anyhow::Result<Vec<_>>>()?,
            );
            states.push(vec![0.; topology.state().callback_count()]);
            instances.push(instance);
        }
        let mut lanes = instances
            .iter_mut()
            .zip(&solutions)
            .zip(&states)
            .map(|((instance, solution), state)| Evaluation {
                instance,
                solution,
                state,
                context: context(NativeAnalysis::Dc),
            })
            .collect::<Vec<_>>();
        let output_bits = |lanes: &[Evaluation<'_>]| -> anyhow::Result<Vec<u64>> {
            let mut values = Vec::new();
            for lane in lanes {
                let output = lane.instance.output().context("missing benchmark output")?;
                values.extend([u64::from(output.limited), output.bound_step.to_bits()]);
                values.extend(
                    output
                        .conductance
                        .iter()
                        .chain(&output.capacitance)
                        .chain(&output.rhs)
                        .chain(&output.residual)
                        .chain(&output.charge)
                        .chain(&output.state)
                        .chain(&output.noise)
                        .map(|value| value.to_bits()),
                );
            }
            Ok(values)
        };
        host.evaluate(&mut lanes)?;
        let expected = output_bits(&lanes)?;
        let start = Instant::now();
        for _ in 0..POINTS {
            for lane in &mut lanes {
                host.evaluate(std::slice::from_mut(lane))?;
            }
            black_box(&lanes);
        }
        let scalar = start.elapsed();
        assert_eq!(output_bits(&lanes)?, expected);
        let start = Instant::now();
        for _ in 0..POINTS {
            host.evaluate(&mut lanes)?;
            black_box(&lanes);
        }
        let batch = start.elapsed();
        assert_eq!(output_bits(&lanes)?, expected);
        eprintln!(
            "{name}: {LANES} lanes x {POINTS} points, scalar {scalar:?}, batch {batch:?}, {:.2}x",
            scalar.as_secs_f64() / batch.as_secs_f64()
        );
    }
    Ok(())
}
