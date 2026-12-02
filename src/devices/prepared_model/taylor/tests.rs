use std::sync::Arc;

use model_kernel_api::{
    Artifact, Binding, Capability, EquationKind, Kernel,
    taylor::{TaylorBuffer, TaylorInput, TaylorPoint},
};

use super::PreparedDevice;
use crate::{
    devices::{
        Circuit, Limit, ModelContext, TransientTiming, physical_dae::PhysicalDaeTaylor,
        prepared_model::InstanceTemperature,
    },
    maths::Vector,
    primitives::{NodeId, Real, SpiceResult},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(actual: Real, expected: Real) {
    assert!(
        (actual - expected).abs() <= 2e-13_f64.mul_add(actual.abs().max(expected.abs()), 1e-25),
        "{actual:.17e} != {expected:.17e}",
    );
}

fn coefficients(name: &str, sign: Real) -> [Real; 3] {
    match name {
        "anode" => [0.35, 0.02, -0.003],
        "anode_prime" => [0.31, 0.017, 0.002],
        "cathode" | "source" => [0., 0., 0.],
        "drain" => [2. * sign, 0.02 * sign, 0.001],
        "gate" => [5.1 * sign, 0.03 * sign, -0.002],
        "drain_prime" => [1.9 * sign, 0.017 * sign, 0.002],
        "gate_prime" => [5. * sign, 0.025 * sign, -0.001],
        "source_prime" => [0.1 * sign, 0.003, -0.002],
        "body_prime" => [0.02 * sign, 0.007, 0.001],
        "junction" => [340. - 300.15, 0.7, -0.1],
        "case" => [320. - 300.15, 0.3, 0.05],
        "recovery" => [1e-8, 2e-10, -1e-11],
        _ => panic!("unexpected physical coordinate {name}"),
    }
}

struct VerificationCircuit {
    circuit: Circuit,
    rows: Vec<Vec<Option<usize>>>,
    history_ranges: Vec<std::ops::Range<usize>>,
}

fn verification_circuit<K: Kernel>(
    artifact: &Arc<Artifact<K>>,
    nominal: &[Real],
) -> Result<VerificationCircuit, Box<dyn std::error::Error>> {
    let descriptor = artifact.descriptor();
    let mut circuit = Circuit::new();
    let mut bindings = Vec::new();
    for lane in 0..3 {
        let mut terminals = Vec::new();
        for equation in &descriptor.equations {
            if equation.binding == Binding::Terminal {
                let node = if matches!(equation.name.as_str(), "cathode" | "source") {
                    NodeId::GROUND
                } else if lane == 2 && equation.name == "gate" {
                    // Short two external pins: their local derivatives and
                    // residuals must accumulate at a shared global coordinate.
                    terminals[0]
                } else {
                    circuit.add_node(&format!("n{lane}_{}", equation.name))?
                };
                terminals.push(node);
            }
        }
        let name = format!("x{lane}");
        PreparedDevice::bind(
            &mut circuit,
            artifact,
            &name,
            &terminals,
            nominal,
            InstanceTemperature::circuit(27.),
        )?;
        let nodes = circuit.device(&name).unwrap().terminals().to_vec();
        bindings.push(nodes);
    }
    circuit.finalize()?;
    let rows: Vec<Vec<Option<usize>>> = bindings
        .iter()
        .map(|nodes| {
            nodes
                .iter()
                .map(|&node| circuit.unknowns().node_row(node))
                .collect()
        })
        .collect();
    let history_ranges: Vec<_> = (0..3)
        .map(|lane| circuit.state_rows(lane).unwrap())
        .collect();
    Ok(VerificationCircuit {
        circuit,
        rows,
        history_ranges,
    })
}

fn orientation(side: Limit, degree: usize) -> Real {
    if side == Limit::Left && degree % 2 == 1 {
        -1.
    } else {
        1.
    }
}

struct LaneOracle<'a> {
    rows: &'a [Option<usize>],
    history_start: usize,
    charge: Capability,
    side: Limit,
}

struct ExpectedTaylor {
    residual: Vec<Vec<Real>>,
    charge: Vec<Vec<Real>>,
    conductance: Vec<Vec<Vec<Real>>>,
    capacitance: Vec<Vec<Vec<Real>>>,
}

impl ExpectedTaylor {
    fn new(n: usize, order: usize) -> Self {
        let residual = vec![vec![0.; n]; order + 1];
        let conductance = vec![vec![vec![0.; n]; n]; order + 1];
        Self {
            charge: residual.clone(),
            residual,
            capacitance: conductance.clone(),
            conductance,
        }
    }

    fn accumulate(
        &mut self,
        actual: &PhysicalDaeTaylor,
        point: &TaylorPoint<'_>,
        lane: LaneOracle<'_>,
    ) {
        let LaneOracle {
            rows: lane_rows,
            history_start,
            charge,
            side,
        } = lane;
        let width = lane_rows.len();
        let order = self.residual.len() - 1;
        let n = self.residual[0].len();
        let orientation = |degree| orientation(side, degree);
        for (i, &row) in lane_rows.iter().enumerate() {
            let slot = history_start + 2 * i;
            if charge == Capability::Computed {
                let local = actual.storage.get(&slot).unwrap();
                assert_eq!(local.values.len(), order + 1);
                for degree in 0..=order {
                    close(
                        local.values[degree],
                        point.charge[degree * width + i] * orientation(degree),
                    );
                    for column in 0..n {
                        let expected = lane_rows
                            .iter()
                            .enumerate()
                            .filter(|(_, r)| **r == Some(column))
                            .map(|(j, _)| point.capacitance[(degree * width + i) * width + j])
                            .sum::<Real>()
                            * orientation(degree);
                        let value = local
                            .gradients
                            .iter()
                            .find(|(col, _)| *col == column)
                            .map_or(0., |(_, values)| values[degree]);
                        close(value, expected);
                    }
                }
            }
            if let Some(row) = row {
                for degree in 0..=order {
                    // Orientation is exactly +1 or -1: multiplication is exact for every finite coefficient.
                    let o = orientation(degree);
                    self.residual[degree][row] =
                        point.current[degree * width + i].mul_add(o, self.residual[degree][row]);
                    self.charge[degree][row] =
                        point.charge[degree * width + i].mul_add(o, self.charge[degree][row]);
                    for (j, &column) in lane_rows.iter().enumerate() {
                        if let Some(column) = column {
                            let k = (degree * width + i) * width + j;
                            self.conductance[degree][row][column] = point.conductance[k]
                                .mul_add(o, self.conductance[degree][row][column]);
                            self.capacitance[degree][row][column] = point.capacitance[k]
                                .mul_add(o, self.capacitance[degree][row][column]);
                        }
                    }
                }
            }
        }
    }

    fn compare(&self, actual: &PhysicalDaeTaylor) {
        let order = self.residual.len() - 1;
        let n = self.residual[0].len();
        for degree in 0..=order {
            for row in 0..n {
                close(
                    actual.residual[degree].as_slice()[row],
                    self.residual[degree][row],
                );
                close(
                    actual.charge[degree].as_slice()[row],
                    self.charge[degree][row],
                );
                for column in 0..n {
                    close(
                        actual.conductance[degree].get(row, column),
                        self.conductance[degree][row][column],
                    );
                    close(
                        actual.capacitance[degree].get(row, column),
                        self.capacitance[degree][row][column],
                    );
                }
            }
        }
    }
}

fn verify<K: Kernel>(
    artifact: &Arc<Artifact<K>>,
    edited_parameter: &str,
    sign: Real,
) -> TestResult {
    let descriptor = artifact.descriptor();
    let width = descriptor.equations.len();
    let nominal: Vec<_> = descriptor.parameters.iter().map(|p| p.default).collect();
    let changed_slot = descriptor
        .parameters
        .iter()
        .position(|p| p.name == edited_parameter)
        .unwrap();
    let mut changed_values = nominal.clone();
    changed_values[changed_slot] *= 1.7;
    let VerificationCircuit {
        circuit,
        rows,
        history_ranges,
    } = verification_circuit(artifact, &nominal)?;
    let n = circuit.unknown_count();
    let nominal_context = ModelContext::default();
    let changed = nominal_context.with_instance_override(
        circuit
            .bind_instance_target("x1", edited_parameter)?
            .at(changed_values[changed_slot])?,
    )?;
    let run = circuit.prepare_run();
    for (model, override_lane) in [
        (&nominal_context, false),
        (&changed, true),
        (&nominal_context, false),
    ] {
        let dae = run.prepare_physical_dae(model, TransientTiming::new(1e-6, 1e-3, 1e-6)?)?;
        for order in [1, 4, 64, 1] {
            let mut state = vec![Vector::zeros(n); order + 1];
            for lane_rows in &rows {
                for (i, eq) in descriptor.equations.iter().enumerate() {
                    if let Some(row) = lane_rows[i] {
                        let values = coefficients(&eq.name, sign);
                        for (vector, value) in state.iter_mut().zip(values) {
                            vector.set(row, value)?;
                        }
                    }
                }
            }
            for side in [Limit::Right, Limit::Left] {
                let actual = dae.evaluate_taylor_with_guards(&state, 0., 1e-6, side)?;
                let mut expected = ExpectedTaylor::new(n, order);
                for (lane, lane_rows) in rows.iter().enumerate() {
                    let values = if override_lane && lane == 1 {
                        &changed_values
                    } else {
                        &nominal
                    };
                    let instance = artifact.prepare(
                        values,
                        model_kernel_api::TemperatureContext::uniform(300.15),
                    )?;
                    let mut input = vec![0.; width * (order + 1)];
                    let orientation = |degree: usize| orientation(side, degree);
                    for (degree, vector) in state.iter().enumerate() {
                        for (i, _) in descriptor.equations.iter().enumerate() {
                            input[degree * width + i] = lane_rows[i]
                                .map_or(0., |r| vector.as_slice()[r])
                                * orientation(degree);
                        }
                    }
                    let mut buffer = TaylorBuffer::new(width, order)?;
                    artifact.evaluate_taylor(
                        &instance,
                        TaylorInput {
                            order,
                            coefficients: &input,
                        },
                        &mut buffer.point(),
                    )?;
                    let point = buffer.point();
                    let range = &history_ranges[lane];
                    expected.accumulate(
                        &actual,
                        &point,
                        LaneOracle {
                            rows: lane_rows,
                            history_start: range.start,
                            charge: descriptor.charge,
                            side,
                        },
                    );
                    if descriptor.trial != model_kernel_api::trial::TrialCapabilities::ENGINE {
                        let offset = range.start + 2 * width;
                        for (i, &value) in input[..width].iter().enumerate() {
                            assert!(actual.candidate_states.contains(&(offset + i, value)));
                        }
                        assert!(actual.candidate_states.contains(&(offset + width, 1.)));
                    }
                }
                expected.compare(&actual);
                assert_eq!(actual.storage.len(), 3 * width);
            }
        }
    }
    Ok(())
}

#[test]
fn diode_prepared_taylor_uses_exact_candidate_and_independent_storage() -> TestResult {
    use model_kernel_diode::{Instance, artifact::artifact, compile_simetrix};
    let model = compile_simetrix([("is", 1e-12), ("rs", 2.), ("cjo", 1e-9), ("tt", 2e-8)])?;
    let artifact = artifact(model, Instance::default(), [0x81; 16])?;
    verify(&artifact, "area", 1.)
}

#[test]
fn vdmos_prepared_taylor_preserves_aliased_electrothermal_recovery_and_candidate_history()
-> TestResult {
    use model_kernel_vdmos::{Polarity, artifact::artifact, compile_ngspice};
    for polarity in [Polarity::N, Polarity::P] {
        let sign = polarity.sign();
        for thermal in [false, true] {
            let model = compile_ngspice(
                polarity,
                [
                    ("vto", 3. * sign),
                    ("kp", 2.),
                    ("rd", 0.04),
                    ("rs", 0.02),
                    ("rg", 2.),
                    ("rb", 0.015),
                    ("tt", 80e-9),
                    ("vp", 0.2),
                    ("cgs", 1e-9),
                    ("cgdmin", 2e-11),
                    ("cgdmax", 8e-10),
                    ("cjo", 1e-10),
                    ("rthjc", 1.),
                    ("rthca", 3.),
                    ("cthj", 1e-3),
                ],
            )?;
            let artifact = artifact(Arc::new(model), thermal, [0x82; 16])?;
            verify(&artifact, "multiplier", sign)?;
        }
    }
    Ok(())
}

#[test]
fn unsupported_prepared_taylor_is_not_replaced_by_scalar_evaluation() -> SpiceResult<()> {
    // A BSIM3 or polynomial artifact can support ordinary loads without
    // advertising physical germs. The caller must receive the explicit error.
    use crate::devices::prepared_model::ownership_tests::counted_circuit;
    let (circuit, _) = counted_circuit();
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(
        &ModelContext::default(),
        TransientTiming::new(1e-6, 1e-3, 1e-6)?,
    )?;
    let state = vec![Vector::zeros(circuit.unknown_count()); 2];
    let result = dae.evaluate_taylor(&state, 0., 1e-6, Limit::Right);
    assert!(matches!(
        result,
        Err(crate::primitives::SpiceError::Unsupported { .. })
    ));
    Ok(())
}

#[test]
fn producer_guards_use_intrinsic_germ_and_exact_one_sided_selection() -> TestResult {
    use model_kernel_diode::{Instance, artifact::artifact, compile_simetrix};
    for resistance in [0., 0.5] {
        let model = compile_simetrix([
            ("is", 1e-12),
            ("ikf", 1e-3),
            ("cjo", 20e-12),
            ("vj", 0.8),
            ("m", 0.4),
            ("fc", 0.5),
            ("rs", resistance),
        ])?;
        let artifact = artifact(model, Instance::default(), [0x83; 16])?;
        let values = artifact
            .descriptor()
            .parameters
            .iter()
            .map(|p| p.default)
            .collect::<Vec<_>>();
        let mut circuit = Circuit::new();
        let anode = circuit.add_node("a")?;
        PreparedDevice::bind(
            &mut circuit,
            &artifact,
            "x1",
            &[anode, NodeId::GROUND],
            &values,
            InstanceTemperature::circuit(27.),
        )?;
        let local = circuit.device("x1").unwrap().terminals().to_vec();
        circuit.finalize()?;
        let inner = circuit
            .unknowns()
            .node_row(*local.last().unwrap())
            .filter(|_| resistance != 0.)
            .unwrap_or_else(|| circuit.unknowns().node_row(anode).unwrap());
        let outer = circuit.unknowns().node_row(anode).unwrap();
        let run = circuit.prepare_run();
        let dae = run.prepare_physical_dae(
            &ModelContext::default(),
            TransientTiming::new(1e-6, 1e-3, 1e-6)?,
        )?;
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 4];
        state[0].set(outer, 2.)?;
        state[1].set(outer, -0.5)?;
        for boundary in [0., 0.4] {
            state[0].set(inner, boundary)?;
            for slope in [-0.03, 0., 0.03] {
                state[1].set(inner, slope)?;
                let left = dae
                    .evaluate_taylor_with_guards(&state, 0., 1e-6, Limit::Left)?
                    .guards
                    .unwrap();
                let right = dae
                    .evaluate_taylor_with_guards(&state, 0., 1e-6, Limit::Right)?
                    .guards
                    .unwrap();
                assert!(!right.is_empty());
                assert_eq!(left.same_regions(&right), slope == 0.);
                assert_eq!(left.changed_device(&right), (slope != 0.).then_some(0));
            }
        }
        // Only the intrinsic ramp reaches a constitutive surface in the
        // horizon; the external series voltage is deliberately unrelated.
        state[0].set(inner, 0.3)?;
        state[1].set(inner, 0.2)?;
        let trace = dae
            .evaluate_taylor_with_guards(&state, 0., 1e-6, Limit::Right)?
            .guards
            .unwrap();
        close(trace.predicted_offset(1e-6, 1e-6)?.unwrap(), 0.5e-6);
    }
    Ok(())
}

fn germ_only_artifact() -> Result<
    (
        Arc<Artifact<impl Kernel<Prepared = Real>>>,
        Arc<std::sync::atomic::AtomicUsize>,
    ),
    Box<dyn std::error::Error>,
> {
    use model_kernel_api::{
        ABI_VERSION, Descriptor, Equation, Error, Parameter, Point,
        taylor::{TaylorCapability, TaylorPoint},
        trial::{TrialCapabilities, TrialPolicy},
    };
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[derive(Debug)]
    struct GermOnly(Arc<AtomicUsize>);

    impl Kernel for GermOnly {
        type Prepared = Real;

        fn prepare(
            &self,
            values: &[Real],
            _: model_kernel_api::TemperatureContext,
        ) -> model_kernel_api::Result<Real> {
            self.0.fetch_add(1, Ordering::Relaxed);
            if let [c] = values
                && *c > 0.
            {
                Ok(*c)
            } else {
                Err(Error::Domain("invalid capacitance".into()))
            }
        }

        fn evaluate(
            &self,
            _: &Real,
            _: &[Real],
            _: &mut Point<'_>,
        ) -> model_kernel_api::Result<()> {
            Err(Error::Unsupported("unexpected scalar evaluation"))
        }

        fn evaluate_taylor(
            &self,
            c: &Real,
            input: TaylorInput<'_>,
            out: &mut TaylorPoint<'_>,
        ) -> model_kernel_api::Result<()> {
            out.current.fill(0.);
            out.conductance.fill(0.);
            let (coefficients, remainder) = input.coefficients.as_chunks::<2>();
            assert_eq!(remainder, &[]);
            for (degree, coefficients) in coefficients.iter().enumerate() {
                let charge = c * (coefficients[0] - coefficients[1]);
                out.charge[2 * degree..2 * degree + 2].copy_from_slice(&[charge, -charge]);
                out.capacitance[4 * degree..4 * degree + 4].copy_from_slice(&if degree == 0 {
                    [*c, -*c, -*c, *c]
                } else {
                    [0.; 4]
                });
            }
            Ok(())
        }
    }

    let count = Arc::new(AtomicUsize::new(0));
    let equations: Vec<_> = ["p", "n"]
        .into_iter()
        .map(|name| Equation {
            name: name.into(),
            kind: EquationKind::Electrical,
            binding: Binding::Terminal,
        })
        .collect();
    let residual = model_kernel_api::residual::Layout::new(&equations, Vec::new())?;
    let artifact = Artifact::new(
        Descriptor {
            family: "germ_only".into(),
            fingerprint: [0x84; 16],
            abi: ABI_VERSION,
            equations,
            residual,
            parameters: vec![Parameter {
                name: "c".into(),
                default: 1e-6,
                changes_topology: false,
            }],
            charge: Capability::Computed,
            noise: Capability::Zero,
            trial: TrialCapabilities {
                limiting: TrialPolicy::Kernel,
                ..TrialCapabilities::ENGINE
            },
            taylor: TaylorCapability::Computed { max_order: 4 },
        },
        GermOnly(Arc::clone(&count)),
    )?;
    Ok((artifact, count))
}

#[test]
fn fully_covered_germ_never_reprepares_or_scalar_loads_the_candidate() -> TestResult {
    use crate::devices::{AnalysisMode, Forcing, LoadRequest};
    use std::sync::atomic::Ordering;
    let (artifact, count) = germ_only_artifact()?;
    let mut circuit = Circuit::new();
    for index in 0..2 {
        let p = circuit.add_node(&format!("p{index}"))?;
        PreparedDevice::bind(
            &mut circuit,
            &artifact,
            &format!("x{index}"),
            &[p, NodeId::GROUND],
            &[1e-6],
            InstanceTemperature::circuit(27.),
        )?;
    }
    circuit.finalize()?;
    let model = ModelContext::default();
    let timing = TransientTiming::new(1e-6, 1e-3, 1e-6)?;
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(&model, timing)?;
    let history = circuit.state_history()?;
    let accepted = history.accepted(1).map(<[Real]>::to_vec);
    let initial_prepares = count.load(Ordering::Relaxed);
    let state = [
        Vector::from_slice(&[1., 2.]),
        Vector::from_slice(&[0.2, 0.3]),
    ];
    for _ in 0..3 {
        let point = dae.evaluate_taylor_with_guards(&state, 0., 1e-6, Limit::Right)?;
        let mut canonical = point.candidate_states;
        for (slot, charge) in point.storage {
            canonical.extend([
                (slot, charge.values[0]),
                (slot + 1, charge.values[1] / 1e-6),
            ]);
        }
        assert_eq!(canonical.len(), circuit.state_len());
        let trial = run.physical_candidate_state(
            &LoadRequest {
                mode: AnalysisMode::Instantaneous { time: 0. },
                solution: &state[0],
                model_context: &model,
                integration: None,
                history: &history,
                forcing: Some(Forcing {
                    limit: Limit::Right,
                    timing,
                }),
            },
            &canonical,
            point.terminal_currents,
        )?;
        for (slot, value) in canonical {
            assert_eq!(trial.values()[slot], value);
        }
        assert_eq!(history.accepted(1), accepted.as_deref());
        assert_eq!(count.load(Ordering::Relaxed), initial_prepares);
    }
    Ok(())
}

const THERMAL_STEP: Real = Real::from_bits(950_u64 << 52);
const THERMAL_CAPACITY: Real = Real::from_bits(1006_u64 << 52);

/// A physical thermal germ below one ULP of absolute temperature must retain
/// both its zeroth coefficient and its higher-order heat/storage terms.
#[test]
fn sub_ulp_thermal_taylor_preserves_heat_and_storage_in_scalar_and_tiles() -> TestResult {
    use model_kernel_vdmos::{Polarity, artifact::artifact, compile_ngspice};
    let model = compile_ngspice(
        Polarity::N,
        [("rthjc", 2.), ("rthca", 4.), ("cthj", THERMAL_CAPACITY)],
    )?;
    let artifact = artifact(Arc::new(model), true, [0x85; 16])?;
    for temperature in [-23.15, 27., 226.85] {
        let context = ModelContext {
            temperature,
            ..Default::default()
        };
        for lanes in [1, 2] {
            verify_sub_ulp_thermal_germ(&artifact, &context, lanes)?;
        }
    }
    Ok(())
}

fn verify_sub_ulp_thermal_germ<K: Kernel>(
    artifact: &Arc<Artifact<K>>,
    context: &ModelContext,
    lanes: usize,
) -> TestResult {
    use crate::devices::prepared_model::AmbientTemperature;
    let mut circuit = Circuit::new();
    let mut thermal = Vec::new();
    for lane in 0..lanes {
        let junction = circuit.add_node(&format!("j{lane}"))?;
        let case = circuit.add_node(&format!("c{lane}"))?;
        let terminals = artifact
            .descriptor()
            .equations
            .iter()
            .filter(|equation| equation.binding == Binding::Terminal)
            .map(|equation| match equation.name.as_str() {
                "junction" => junction,
                "case" => case,
                _ => NodeId::GROUND,
            })
            .collect::<Vec<_>>();
        let mut values = artifact
            .descriptor()
            .parameters
            .iter()
            .map(|parameter| parameter.default)
            .collect::<Vec<_>>();
        let multiplier = artifact
            .descriptor()
            .parameters
            .iter()
            .position(|parameter| parameter.name == "multiplier")
            .ok_or("missing multiplier")?;
        values[multiplier] = 2.;
        PreparedDevice::bind(
            &mut circuit,
            artifact,
            &format!("xt{lane}"),
            &terminals,
            &values,
            InstanceTemperature {
                circuit_celsius: context.temperature,
                ambient: AmbientTemperature::DeltaKelvin(-THERMAL_STEP),
            },
        )?;
        thermal.push([junction, case]);
    }
    circuit.finalize()?;
    let n = circuit.unknown_count();
    let mut state = vec![Vector::zeros(n); 3];
    let rises = [
        [3. * THERMAL_STEP, THERMAL_STEP],
        [2. * THERMAL_STEP, -THERMAL_STEP],
        [-THERMAL_STEP, THERMAL_STEP],
    ];
    let mut rows = Vec::new();
    for [junction, case] in thermal {
        let [j, c] = [junction, case].map(|node| circuit.unknowns().node_row(node).unwrap());
        for (vector, [junction, case]) in state.iter_mut().zip(rises) {
            vector.set(j, junction)?;
            vector.set(c, case)?;
        }
        rows.push([j, c]);
    }
    let reference = context.temperature + 273.15;
    let thermal_rise = 3. * THERMAL_STEP;
    assert_eq!((reference + thermal_rise).to_bits(), reference.to_bits());
    let run = circuit.prepare_run();
    let dae = run.prepare_physical_dae(context, TransientTiming::new(1e-6, 1e-3, 1e-6)?)?;
    for side in [Limit::Right, Limit::Left] {
        let actual = dae.evaluate_taylor_with_guards(&state, 0., 1e-6, side)?;
        for [j, c] in &rows {
            for (degree, [junction, case]) in rises.into_iter().enumerate() {
                let ambient = if degree == 0 { -THERMAL_STEP } else { 0. };
                let flow = junction - case;
                let values = [
                    (actual.residual[degree].as_slice()[*j], flow),
                    (
                        actual.residual[degree].as_slice()[*c],
                        (case - ambient) / 2. - flow,
                    ),
                    (
                        actual.charge[degree].as_slice()[*j],
                        2. * THERMAL_CAPACITY * junction,
                    ),
                ];
                for (value, expected) in values {
                    assert!(
                        (value - expected).abs() <= 1e-14 * expected.abs(),
                        "degree {degree}: {value:e} != {expected:e}"
                    );
                }
            }
        }
    }
    Ok(())
}
