//! End-to-end OSDI solver qualification using an independent RC model.
use anyhow::{Context, Result};
use model_prepare_osdi::binding::{Assignment, Scalar, Scope, Value};
use ngspice_rs::{
    analysis::{AnalysisInput, Plot, RunConfig},
    devices::{
        Circuit,
        osdi::{AdmittedModule, NativeDevice, NativeRuntime, SimulationParameters},
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, NodeId},
};
use sha2::{Digest, Sha256};
use std::{
    cell::RefCell,
    fs,
    path::{Path, PathBuf},
    process::Command,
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
        let mut runtime = NativeRuntime::start(
            Arc::clone(&module),
            &mut Command::new(directory.join("osdi-host")),
        )?;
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
                27.,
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
    }
    Ok(())
}
