//! Independent gated SR conflict and asynchronous retention witnesses.
use super::super::source_logic::AsyncPolicy;
use super::*;
use crate::analysis::digital::guarded::GuardedEngine;
use crate::analysis::digital::{Engine, Limits, NetId, Network, SourceId};
use crate::primitives::Real;

fn bind() -> SpiceResult<(Network, [SourceId; 5], [NetId; 2])> {
    let mut network = Network::default();
    let ports = std::array::from_fn::<_, 5, _>(|_| network.add_net());
    let [set, reset, gate, preset, clear] = ports;
    let sources = [
        network.add_source(set)?,
        network.add_source(reset)?,
        network.add_source(gate)?,
        network.add_source(preset)?,
        network.add_source(clear)?,
    ];
    let outputs = [network.add_net(), network.add_net()];
    let operation = Operation::from_value(
        27.,
        5,
        Some(AsyncPolicy {
            preset: Logic::Zero,
            clear: Logic::Zero,
            both: Logic::One,
            both_retained: Logic::Unknown,
        }),
        None,
    )?;
    for (index, (initial, inputs)) in [
        (Logic::Zero, ports),
        (Logic::One, [reset, set, gate, clear, preset]),
    ]
    .into_iter()
    .enumerate()
    {
        let kernel = LogicKernel {
            operation,
            inputs: 5,
            initial,
            delays: Delays::new(2., 3.)?,
            causal: CausalPaths {
                gate: Some(Delays::new(4., 5.)?),
                preset: Some(Delays::new(6., 7.)?),
                clear: Some(Delays::new(6., 7.)?),
            },
            mode: DelayMode::Inertial,
            pulse: None,
            strength: DriveStrengths::uniform(Strength::STRONG),
            invert: Vec::new(),
            timing: None,
        };
        network.add_model(kernel, &inputs, &[outputs[index]])?;
    }
    Ok((network, sources, outputs))
}

fn drive(text: &str) -> SpiceResult<Drive> {
    Ok(Drive::strong(match text {
        "0" => Logic::Zero,
        "1" => Logic::One,
        "X" => Logic::Unknown,
        "R" => Logic::Rising,
        "F" => Logic::Falling,
        _ => return Err(SpiceError::circuit("invalid SR witness logic")),
    }))
}

struct Sample {
    time: Real,
    inputs: [Drive; 5],
    outputs: [Drive; 2],
}

fn samples(csv: &str) -> SpiceResult<Vec<Sample>> {
    csv.lines()
        .skip(1)
        .map(|row| {
            let fields: Vec<_> = row.split(',').collect();
            let [time, set, reset, gate, preset, clear, q, qb] = fields.as_slice() else {
                return Err(SpiceError::circuit("invalid SR witness row"));
            };
            Ok(Sample {
                time: time
                    .parse()
                    .map_err(|_| SpiceError::circuit("invalid SR witness time"))?,
                inputs: [
                    drive(set)?,
                    drive(reset)?,
                    drive(gate)?,
                    drive(preset)?,
                    drive(clear)?,
                ],
                outputs: [drive(q)?, drive(qb)?],
            })
        })
        .collect()
}

#[test]
fn gated_sr_conflicts_match_independent_pspice_samples() -> SpiceResult<()> {
    for csv in [
        include_str!("../../../../tests/fixtures/native-logic/gated_sr.csv"),
        include_str!("../../../../tests/fixtures/native-logic/gated_sr_conflicts.csv"),
    ] {
        let (network, sources, outputs) = bind()?;
        let mut scalar = Engine::new(network, Limits::default())?;
        let (network, guarded_sources, guarded_outputs) = bind()?;
        let mut guarded = GuardedEngine::new(network, Limits::default())?;
        let mut st = scalar.trial();
        let mut gt = guarded.trial();
        let mut previous = None;
        for sample in samples(csv)? {
            for (port, &value) in sample.inputs.iter().enumerate() {
                if previous.is_none_or(|old: [Drive; 5]| old[port] != value) {
                    st.schedule(sources[port], sample.time, value)?;
                    gt.schedule(guarded_sources[port], sample.time, value)?;
                }
            }
            st.advance_to(sample.time)?;
            gt.advance_to(sample.time)?;
            for ((output, guarded_output), expected) in
                outputs.into_iter().zip(guarded_outputs).zip(sample.outputs)
            {
                assert_eq!(
                    st.value(output),
                    Some(expected),
                    "scalar port {output:?} at {}",
                    sample.time
                );
                assert!(
                    gt.value(guarded_output)?
                        .branches()
                        .all(|(_, value)| *value == expected),
                    "guarded port {guarded_output:?} at {}",
                    sample.time
                );
            }
            previous = Some(sample.inputs);
        }
        st.commit()?;
        gt.commit()?;
    }
    Ok(())
}
