use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Kernel,
    Parameter, Point,
    residual::{Incidence, Layout},
    trial::TrialCapabilities,
};

use super::{InstanceTemperature, PreparedDevice};
use crate::devices::{
    Circuit, ModelContext,
    circuit::{CandidateNumericOverride, preparation_metrics},
};
use crate::primitives::{NodeId, Real};

#[derive(Debug)]
struct CountingConductance(Arc<AtomicUsize>);

impl Kernel for CountingConductance {
    type Prepared = Real;

    fn prepare(
        &self,
        values: &[Real],
        _: model_kernel_api::TemperatureContext,
    ) -> model_kernel_api::Result<Real> {
        self.0.fetch_add(1, Ordering::Relaxed);
        match values {
            [g] if g.is_finite() && *g > 0. => Ok(*g),
            _ => Err(model_kernel_api::Error::Domain("conductance".into())),
        }
    }

    fn evaluate(
        &self,
        g: &Real,
        coordinates: &[Real],
        out: &mut Point<'_>,
    ) -> model_kernel_api::Result<()> {
        let [p, n] = coordinates else {
            return Err(model_kernel_api::Error::Shape("coordinates"));
        };
        let current = g * (p - n);
        out.residual.electrical();
        out.residual.set(0, current)?;
        out.current.copy_from_slice(&[current, -current]);
        out.conductance.copy_from_slice(&[*g, -*g, -*g, *g]);
        out.charge.fill(0.);
        out.capacitance.fill(0.);
        Ok(())
    }
}

pub(super) fn counted_circuit() -> (Circuit, Arc<AtomicUsize>) {
    let count = Arc::new(AtomicUsize::new(0));
    let equations: Vec<_> = ["p", "n"]
        .into_iter()
        .map(|name| Equation {
            name: name.into(),
            kind: EquationKind::Electrical,
            binding: Binding::Terminal,
        })
        .collect();
    let residual = Layout::new(&equations, vec![Incidence::branch(0, 1)]).unwrap();
    let artifact = Artifact::new(
        Descriptor {
            family: "candidate_conductance".into(),
            fingerprint: [1; 16],
            abi: ABI_VERSION,
            equations,
            residual,
            parameters: vec![Parameter {
                name: "g".into(),
                default: 1e-3,
                changes_topology: false,
            }],
            charge: Capability::Zero,
            noise: Capability::Zero,
            trial: TrialCapabilities::ENGINE,
            taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
        },
        CountingConductance(Arc::clone(&count)),
    )
    .unwrap();
    let mut circuit = Circuit::new();
    for index in 0..129 {
        let node = circuit.add_node(&format!("n{index}")).unwrap();
        circuit
            .add_device(Box::new(
                PreparedDevice::new(
                    &artifact,
                    format!("m{index}"),
                    vec![node, NodeId::GROUND],
                    &[1e-3],
                    InstanceTemperature::circuit(27.),
                )
                .unwrap(),
            ))
            .unwrap();
    }
    circuit.finalize().unwrap();
    (circuit, count)
}

#[test]
fn optimizer_commit_leases_validation_preparation_and_preserves_failed_candidate() {
    let (mut circuit, count) = counted_circuit();
    let context = ModelContext::default();
    let first = circuit.bind_instance_target("m3", "g").unwrap();
    let second = circuit.bind_instance_target("m80", "g").unwrap();
    circuit.prepare_run().validate_context(&context).unwrap();
    assert_eq!(count.load(Ordering::Relaxed), 129);
    let valid = CandidateNumericOverride::Instance(first.at(2e-3).unwrap());
    circuit
        .commit_candidate_overrides(&context, vec![valid])
        .unwrap();
    assert_eq!(count.load(Ordering::Relaxed), 130);
    circuit.clear_candidate_analysis_state();
    let _ = preparation_metrics::take();
    circuit.prepare_run().validate_dc_inputs(&context).unwrap();
    assert_eq!(preparation_metrics::take().contexts, 0);
    assert_eq!(count.load(Ordering::Relaxed), 130);

    let invalid = CandidateNumericOverride::Instance(second.at(-1.).unwrap());
    let other = CandidateNumericOverride::Instance(first.at(3e-3).unwrap());
    assert!(
        circuit
            .commit_candidate_overrides(&context, vec![other, invalid])
            .is_err()
    );
    let after_failure = count.load(Ordering::Relaxed);
    let run = circuit.prepare_run();
    run.validate_dc_inputs(&context).unwrap();
    assert_eq!(count.load(Ordering::Relaxed), after_failure);
    drop(run);

    circuit
        .commit_candidate_overrides(&context, vec![other])
        .unwrap();
    assert_eq!(count.load(Ordering::Relaxed), after_failure + 1);
    circuit.prepare_run().validate_dc_inputs(&context).unwrap();
    assert_eq!(count.load(Ordering::Relaxed), after_failure + 1);
}

#[test]
fn preparation_key_tracks_each_declared_dependency() {
    use crate::devices::models::PreparationDependencies as Inputs;
    use crate::primitives::AnalysisKind;
    let original = ModelContext::default();
    macro_rules! case {
        ($dependency:ident, $($field:ident).+, $value:expr) => {{
            let mut context = original;
            context.$($field).+ = $value;
            (Inputs::$dependency, context)
        }};
    }
    let cases = [
        case!(ANALYSIS, analysis_kind, Some(AnalysisKind::Transient)),
        case!(ANALYSIS, bias_analysis, Some(AnalysisKind::OperatingPoint)),
        case!(TEMPERATURE, temperature, 40.),
        case!(NOMINAL_TEMPERATURE, nominal_temperature, 40.),
        case!(GMIN, gmin, 1e-8),
        case!(CONFIGURED_GMIN, configured_gmin, 1e-8),
        case!(GEOMETRY, geometry_scale, 2.),
        case!(RELTOL, reltol, 1e-4),
        case!(FREQUENCY, frequency, 1e6),
        case!(FREQUENCY, frequency, -0.),
        case!(PIVOT, pivot.absolute, 1e-11),
        case!(PIVOT, pivot.relative, 1e-2),
        case!(SOURCE_FACTOR, source_factor, 0.5),
        case!(NOISE, spice3_noise, true),
        case!(NOISE, noise_analysis, true),
        case!(SHUNTS, shunts.resistance, Some(1e6)),
        case!(SHUNTS, shunts.capacitance, 1e-12),
    ];
    let masks = [
        Inputs::ANALYSIS,
        Inputs::TEMPERATURE,
        Inputs::NOMINAL_TEMPERATURE,
        Inputs::GMIN,
        Inputs::CONFIGURED_GMIN,
        Inputs::GEOMETRY,
        Inputs::RELTOL,
        Inputs::FREQUENCY,
        Inputs::PIVOT,
        Inputs::SOURCE_FACTOR,
        Inputs::NOISE,
        Inputs::SHUNTS,
    ];
    assert!(original.same_preparation(&original, Inputs::ALL));
    for (dependency, case) in cases {
        assert!(!original.same_preparation(&case, Inputs::ALL));
        assert!(!case.same_preparation(&original, Inputs::ALL));
        assert!(original.same_preparation(&case, Inputs::NONE));
        for mask in masks {
            assert_eq!(original.same_preparation(&case, mask), mask != dependency);
        }
        assert_eq!(
            original.same_preparation(&case, Inputs::THERMAL),
            dependency != Inputs::TEMPERATURE && dependency != Inputs::NOMINAL_TEMPERATURE
        );
    }
}

#[test]
fn active_prepared_view_rejects_context_transaction_before_preparing() {
    let (circuit, count) = counted_circuit();
    let run = circuit.prepare_run();
    let context = ModelContext::default();
    let held = run.point(&context).unwrap();
    let changed = context
        .with_instance_override(
            circuit
                .bind_instance_target("m3", "g")
                .unwrap()
                .at(2e-3)
                .unwrap(),
        )
        .unwrap();
    assert!(run.validate_context(&changed).is_err());
    assert_eq!(count.load(Ordering::Relaxed), 129);
    drop(held);
    run.validate_context(&changed).unwrap();
    assert_eq!(count.load(Ordering::Relaxed), 130);
}

#[test]
fn numeric_load_context_transitions_reuse_the_prepared_recipes() {
    let (circuit, count) = counted_circuit();
    let run = circuit.prepare_run();
    let base = ModelContext::default();
    run.validate_context(&base).unwrap();
    let _ = preparation_metrics::take();
    let first = std::ptr::from_ref::<dyn crate::devices::Device>(
        run.point(&base).unwrap().device(&circuit, 3),
    );
    for context in [
        base.with_frequency(1e6),
        base.with_source_factor(0.25),
        base.with_gmin(1e-8),
        base.with_reltol(1e-4),
        ModelContext::new(27., 40.),
        base,
    ] {
        run.validate_context(&context).unwrap();
        let current = run.point(&context).unwrap();
        assert!(std::ptr::eq(first, current.device(&circuit, 3)));
    }
    assert_eq!(preparation_metrics::take().contexts, 0);
    assert_eq!(count.load(Ordering::Relaxed), 129);
    // A load-only change must still pass the full context validator.
    assert!(run.validate_context(&base.with_frequency(-1.)).is_err());
    run.validate_context(&base).unwrap();
    assert_eq!(preparation_metrics::take().contexts, 0);
    assert_eq!(count.load(Ordering::Relaxed), 129);
    // A changed physical ambient must invalidate every affected lane.
    run.validate_context(&ModelContext::new(50., 27.)).unwrap();
    assert_eq!(preparation_metrics::take().contexts, 1);
    assert_eq!(count.load(Ordering::Relaxed), 258);
}

#[test]
fn single_lane_change_preserves_other_views_and_skips_unaffected_tiles() {
    let (circuit, count) = counted_circuit();
    let run = circuit.prepare_run();
    let context = ModelContext::default();
    let initial = run.point(&context).unwrap();
    let addresses: Vec<_> = (0..129)
        .map(|index| {
            std::ptr::from_ref::<dyn crate::devices::Device>(initial.device(&circuit, index))
        })
        .collect();
    drop(initial);
    let first = circuit.bind_instance_target("m3", "g").unwrap();
    let other = circuit.bind_instance_target("m80", "g").unwrap();
    let changed = context
        .with_instance_override(first.at(2e-3).unwrap())
        .unwrap();
    let _ = preparation_metrics::take();
    let point = run.point(&changed).unwrap();
    for (index, address) in addresses.iter().enumerate() {
        assert_eq!(
            std::ptr::eq(*address, point.device(&circuit, index)),
            index != 3
        );
    }
    drop(point);
    let counts = preparation_metrics::take();
    assert_eq!(counts.recipe_views, 1);
    assert_eq!(counts.rebound_groups, 1);
    assert_eq!(counts.changed_lanes, 1);
    assert_eq!(count.load(Ordering::Relaxed), 130);

    // Stage a valid replacement in the first tile and an invalid one in
    // the second. Even the first tile must keep its old recipe and view.
    let before = run.point(&changed).unwrap();
    let first_view = std::ptr::from_ref::<dyn crate::devices::Device>(before.device(&circuit, 3));
    drop(before);
    let rejected = context
        .with_instance_override(first.at(3e-3).unwrap())
        .unwrap()
        .with_instance_override(other.at(-1.).unwrap())
        .unwrap();
    assert!(run.point(&rejected).is_err());
    let after = run.point(&changed).unwrap();
    assert!(std::ptr::eq(first_view, after.device(&circuit, 3)));
    for (index, address) in addresses
        .iter()
        .enumerate()
        .filter(|(index, _)| *index != 3)
    {
        assert!(std::ptr::eq(*address, after.device(&circuit, index)));
    }
}

#[test]
fn dense_candidate_grouping_preserves_unchanged_lanes_and_rejects_duplicate_sites() {
    let (mut circuit, count) = counted_circuit();
    let context = ModelContext::default();
    let targets: Vec<_> = (0..129)
        .map(|index| {
            circuit
                .bind_instance_target(&format!("m{index}"), "g")
                .unwrap()
        })
        .collect();
    let candidate = |changed: bool| {
        // A permutation crossing all physical tiles: the order supplied by
        // the candidate is not the order of the finalized device ordinals.
        (0..129)
            .map(|index| {
                let index = index * 64 % 129;
                CandidateNumericOverride::Instance(
                    targets[index]
                        .at(if changed && index == 3 { 2e-3 } else { 1e-3 })
                        .unwrap(),
                )
            })
            .collect()
    };
    let _ = preparation_metrics::take();
    circuit
        .commit_candidate_overrides(&context, candidate(false))
        .unwrap();
    assert_eq!(preparation_metrics::take().recipe_copies, 129);
    assert_eq!(count.load(Ordering::Relaxed), 129);
    let addresses: Vec<_> = {
        let run = circuit.prepare_run();
        let point = run.point(&context).unwrap();
        (0..129)
            .map(|index| {
                std::ptr::from_ref::<dyn crate::devices::Device>(point.device(&circuit, index))
            })
            .collect()
    };
    let _ = preparation_metrics::take();
    circuit
        .commit_candidate_overrides(&context, candidate(true))
        .unwrap();
    let metrics = preparation_metrics::take();
    assert_eq!(metrics.setters, 1);
    assert_eq!(metrics.recipe_copies, 1);
    assert_eq!(metrics.recipe_views, 1);
    assert_eq!(metrics.changed_lanes, 1);
    assert_eq!(metrics.rebound_groups, 1);
    assert_eq!(count.load(Ordering::Relaxed), 130);
    let changed = {
        let run = circuit.prepare_run();
        let point = run.point(&context).unwrap();
        for (index, address) in addresses.iter().enumerate() {
            assert_eq!(
                std::ptr::eq(*address, point.device(&circuit, index)),
                index != 3
            );
        }
        std::ptr::from_ref::<dyn crate::devices::Device>(point.device(&circuit, 3))
    };
    let mut invalid = candidate(false);
    invalid.push(CandidateNumericOverride::Instance(
        targets[80].at(4e-3).unwrap(),
    ));
    assert!(
        circuit
            .commit_candidate_overrides(&context, invalid)
            .unwrap_err()
            .to_string()
            .contains("duplicate instance")
    );
    let run = circuit.prepare_run();
    let point = run.point(&context).unwrap();
    assert!(std::ptr::eq(changed, point.device(&circuit, 3)));
    assert_eq!(count.load(Ordering::Relaxed), 130);
}

#[test]
fn native_candidate_groups_retain_only_exactly_unchanged_recipes() {
    use crate::devices::Resistor;
    let mut circuit = Circuit::new();
    let node = circuit.add_node("n").unwrap();
    for index in 0..3 {
        circuit
            .add_device(Box::new(
                Resistor::new(format!("r{index}"), [node, NodeId::GROUND], 1000.).unwrap(),
            ))
            .unwrap();
    }
    circuit.finalize().unwrap();
    let context = ModelContext::default();
    let targets: Vec<_> = (0..3)
        .map(|index| circuit.bind_resistor_target(&format!("r{index}")).unwrap())
        .collect();
    let target = |index: usize, resistance: Real| {
        CandidateNumericOverride::Resistor(targets[index].at_resistance(resistance).unwrap())
    };
    circuit
        .commit_candidate_overrides(&context, vec![target(2, 200.), target(0, 100.)])
        .unwrap();
    let address = {
        let run = circuit.prepare_run();
        let point = run.point(&context).unwrap();
        std::ptr::from_ref::<dyn crate::devices::Device>(point.device(&circuit, 2))
    };
    let _ = preparation_metrics::take();
    // Remove one site, add a different one, and keep the last group intact.
    let warm = context.with_source_factor(0.5);
    circuit
        .commit_candidate_overrides(&warm, vec![target(1, 150.), target(2, 200.)])
        .unwrap();
    assert_eq!(preparation_metrics::take().setters, 1);
    let run = circuit.prepare_run();
    let point = run.point(&warm).unwrap();
    assert!(std::ptr::eq(address, point.device(&circuit, 2)));
    for (index, expected) in [(0, 1000.), (1, 150.), (2, 200.)] {
        assert_eq!(
            point
                .device(&circuit, index)
                .resistor_metadata()
                .unwrap()
                .supplied,
            expected
        );
    }
}

#[test]
fn two_fixed_override_slots_invalidate_independent_device_recipes() {
    use crate::devices::Resistor;
    use crate::devices::models::PreparationDependencies as Inputs;
    let mut circuit = Circuit::new();
    let node = circuit.add_node("n").unwrap();
    for index in 0..2 {
        circuit
            .add_device(Box::new(
                Resistor::new(format!("r{index}"), [node, NodeId::GROUND], 1000.).unwrap(),
            ))
            .unwrap();
    }
    circuit.finalize().unwrap();
    let context = ModelContext::default();
    let a = circuit.bind_resistor_target("r0").unwrap();
    let b = circuit.bind_resistor_target("r1").unwrap();
    let initial = context
        .with_resistor_override(a.at_resistance(100.).unwrap())
        .unwrap()
        .with_resistor_override(b.at_resistance(200.).unwrap())
        .unwrap();
    let changed = context
        .with_resistor_override(a.at_resistance(150.).unwrap())
        .unwrap()
        .with_resistor_override(b.at_resistance(200.).unwrap())
        .unwrap();
    assert!(initial.same_preparation(&changed, Inputs::THERMAL));
    assert!(!initial.same_preparation(&changed, Inputs::OVERRIDE_SLOTS));
    assert!(!initial.same_preparation(&changed, Inputs::ALL));
    let run = circuit.prepare_run();
    let address = {
        let point = run.point(&initial).unwrap();
        std::ptr::from_ref::<dyn crate::devices::Device>(point.device(&circuit, 1))
    };
    let _ = preparation_metrics::take();
    let point = run.point(&changed).unwrap();
    assert_eq!(preparation_metrics::take().setters, 1);
    assert!(std::ptr::eq(address, point.device(&circuit, 1)));
    assert_eq!(
        point
            .device(&circuit, 0)
            .resistor_metadata()
            .unwrap()
            .supplied,
        150.
    );
}

#[test]
fn unrelated_candidate_retains_context_only_storage_preparation() {
    use crate::netlist::{Parser, source::parse_deck_text};
    let deck = parse_deck_text(
        std::path::Path::new("context-reuse.cir"),
        "native context reuse\nc1 n 0 cm 1u\nr1 n 0 1k\n.model cm pspice_cap(vc1=0.25 tc1=0.01)\n.end\n",
    );
    let netlist = Parser::new().parse_deck(&deck).unwrap();
    let circuit = Circuit::from_netlist(&netlist).unwrap();
    let ordinal = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "c1")
        .unwrap();
    let resistor = circuit.bind_resistor_target("r1").unwrap();
    let run = circuit.prepare_run();
    let warm = ModelContext::new(45., 27.);
    let address = {
        let point = run.point(&warm).unwrap();
        let device = point.device(&circuit, ordinal);
        assert!(!std::ptr::eq(circuit.devices()[ordinal].as_ref(), device));
        std::ptr::from_ref::<dyn crate::devices::Device>(device)
    };
    let changed = warm
        .with_resistor_override(resistor.at_resistance(250.).unwrap())
        .unwrap();
    {
        let point = run.point(&changed).unwrap();
        assert!(std::ptr::eq(address, point.device(&circuit, ordinal)));
    }
    let hotter = ModelContext::new(60., 27.)
        .with_resistor_override(resistor.at_resistance(250.).unwrap())
        .unwrap();
    let point = run.point(&hotter).unwrap();
    assert!(!std::ptr::eq(address, point.device(&circuit, ordinal)));
}

#[test]
#[ignore = "requires explicitly compiled native host and stateful ABI fixture"]
fn native_osdi_sessions_follow_exact_setup_dependencies() -> anyhow::Result<()> {
    use crate::devices::osdi::{AdmittedModule, NativeDevice, NativeRuntime, SimulationParameters};
    use model_prepare_osdi::binding::Scope;
    use sha2::{Digest, Sha256};
    use std::{cell::RefCell, path::PathBuf, rc::Rc};
    let directory = PathBuf::from(
        std::env::var_os("OSDI_REFERENCE_DIR")
            .ok_or_else(|| anyhow::anyhow!("set OSDI_REFERENCE_DIR"))?,
    );
    let bytes: Arc<[u8]> =
        std::fs::read(directory.join("runtime-fixtures/stateful-03.osdi"))?.into();
    let module = Arc::new(AdmittedModule::admit(
        Arc::clone(&bytes),
        Sha256::digest(&bytes).into(),
    )?);
    let binding = Arc::new(module.bind_model(module.schema().bind(0, Scope::Model, vec![])?)?);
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
    let model = runtime.setup_model(Arc::clone(&binding), parameters)?;
    let runtime = Rc::new(RefCell::new(runtime));
    let mut circuit = Circuit::new();
    let node = circuit.add_node("n")?;
    let binding =
        Arc::new(binding.bind_instance(module.schema().bind(0, Scope::Instance, vec![])?, 2)?);
    let instance = runtime
        .borrow_mut()
        .setup_instance(&model, binding, 300.15, parameters)?;
    NativeDevice::bind(
        &mut circuit,
        &runtime,
        instance,
        "n1",
        Some("rc"),
        &[node, NodeId::GROUND],
        InstanceTemperature::circuit(27.),
    )?;
    circuit.add_device(Box::new(crate::devices::Resistor::new(
        "r1",
        [node, NodeId::GROUND],
        1000.,
    )?))?;
    circuit.finalize()?;
    verify_native_osdi_setup_dependencies(&circuit)
}

fn verify_native_osdi_setup_dependencies(circuit: &Circuit) -> anyhow::Result<()> {
    let ordinal = circuit
        .devices()
        .iter()
        .position(|device| device.name() == "n1")
        .ok_or_else(|| anyhow::anyhow!("missing native device"))?;
    let run = circuit.prepare_run();
    let initial = ModelContext::new(27., 27.);
    let address = |context: &ModelContext| -> anyhow::Result<*const dyn crate::devices::Device> {
        let point = run.point(context)?;
        Ok(std::ptr::from_ref::<dyn crate::devices::Device>(
            point.device(circuit, ordinal),
        ))
    };
    let original = address(&initial)?;
    let target = circuit.bind_resistor_target("r1")?;
    let mut changed = initial
        .with_frequency(1e6)
        .with_source_factor(0.5)
        .with_resistor_override(target.at_resistance(250.)?)?;
    changed.gmin = 1e-9;
    assert!(std::ptr::eq(original, address(&changed)?));
    for next in [
        ModelContext {
            configured_gmin: 1e-8,
            ..changed
        },
        ModelContext {
            reltol: 2e-3,
            configured_gmin: 1e-8,
            ..changed
        },
        ModelContext {
            temperature: 47.,
            reltol: 2e-3,
            configured_gmin: 1e-8,
            ..changed
        },
        ModelContext {
            temperature: 47.,
            nominal_temperature: 37.,
            reltol: 2e-3,
            configured_gmin: 1e-8,
            ..changed
        },
    ] {
        let before = address(&changed)?;
        assert!(!std::ptr::eq(before, address(&next)?));
        changed = next;
    }
    let second = circuit.prepare_run();
    assert!(!std::ptr::eq(
        address(&changed)?,
        second.point(&changed)?.device(circuit, ordinal)
    ));
    Ok(())
}
