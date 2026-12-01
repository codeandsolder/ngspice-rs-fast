//! Independent gated SR conflict and asynchronous retention witnesses.
use super::super::source_logic::AsyncPolicy;
use super::*;
use crate::analysis::digital::guarded::GuardedEngine;
use crate::analysis::digital::{Engine, Limits, NetId, Network, SourceId};
use crate::primitives::Real;

fn bind<const N: usize>(
    operation: Operation,
    causal: CausalPaths,
    swapped: [usize; N],
) -> SpiceResult<(Network, [SourceId; N], [NetId; 2])> {
    let mut network = Network::default();
    let ports = std::array::from_fn::<_, N, _>(|_| network.add_net());
    let sources = ports
        .map(|port| network.add_source(port))
        .into_iter()
        .collect::<SpiceResult<Vec<_>>>()?
        .try_into()
        .map_err(|_| SpiceError::circuit("invalid sequential witness ports"))?;
    let outputs = [network.add_net(), network.add_net()];
    for (index, (initial, inputs)) in [
        (Logic::Zero, ports),
        (Logic::One, swapped.map(|index| ports[index])),
    ]
    .into_iter()
    .enumerate()
    {
        let kernel = LogicKernel {
            operation,
            inputs: N,
            initial,
            delays: Delays::new(2., 3.)?,
            causal,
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

const ASYNC: AsyncPolicy = AsyncPolicy {
    preset: Logic::Zero,
    clear: Logic::Zero,
    both: Logic::One,
    both_retained: Logic::Unknown,
};

fn latch() -> SpiceResult<(Network, [SourceId; 5], [NetId; 2])> {
    bind(
        Operation::from_value(27., 5, Some(ASYNC), None, None, None)?,
        CausalPaths {
            gate: Some(Delays::new(4., 5.)?),
            preset: Some(Delays::new(6., 7.)?),
            clear: Some(Delays::new(6., 7.)?),
        },
        [1, 0, 2, 4, 3],
    )
}

fn jk() -> SpiceResult<(Network, [SourceId; 7], [NetId; 2])> {
    use super::super::source_logic::EdgeEnablePolicy;
    bind(
        Operation::from_value(
            18.,
            7,
            Some(ASYNC),
            Some(EdgeEnablePolicy::new([Logic::One; 2])),
            None,
            None,
        )?,
        CausalPaths {
            gate: None,
            preset: Some(Delays::new(4., 5.)?),
            clear: Some(Delays::new(4., 5.)?),
        },
        [1, 0, 2, 3, 4, 6, 5],
    )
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

struct Sample<const N: usize> {
    time: Real,
    inputs: [Drive; N],
    outputs: [Drive; 2],
}

fn samples<const N: usize>(csv: &str) -> SpiceResult<Vec<Sample<N>>> {
    csv.lines()
        .skip(1)
        .map(|row| {
            let fields: Vec<_> = row.split(',').collect();
            if fields.len() != N + 3 {
                return Err(SpiceError::circuit("invalid sequential witness row"));
            }
            let inputs = fields[1..N + 1]
                .iter()
                .map(|value| drive(value))
                .collect::<SpiceResult<Vec<_>>>()?
                .try_into()
                .map_err(|_| SpiceError::circuit("invalid sequential witness input count"))?;
            Ok(Sample {
                time: fields[0]
                    .parse()
                    .map_err(|_| SpiceError::circuit("invalid sequential witness time"))?,
                inputs,
                outputs: [drive(fields[N + 1])?, drive(fields[N + 2])?],
            })
        })
        .collect()
}

fn compare<const N: usize>(
    csv: &str,
    build: impl Fn() -> SpiceResult<(Network, [SourceId; N], [NetId; 2])>,
) -> SpiceResult<()> {
    let (network, sources, outputs) = build()?;
    let mut scalar = Engine::new(network, Limits::default())?;
    let (network, guarded_sources, guarded_outputs) = build()?;
    let mut guarded = GuardedEngine::new(network, Limits::default())?;
    let mut st = scalar.trial();
    let mut gt = guarded.trial();
    let mut previous = None;
    for sample in samples::<N>(csv)? {
        for (port, &value) in sample.inputs.iter().enumerate() {
            if previous.is_none_or(|old: [Drive; N]| old[port] != value) {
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
    gt.commit()
}

#[test]
fn gated_sr_conflicts_match_independent_pspice_samples() -> SpiceResult<()> {
    for csv in [
        include_str!("../../../../tests/fixtures/native-logic/gated_sr.csv"),
        include_str!("../../../../tests/fixtures/native-logic/gated_sr_conflicts.csv"),
    ] {
        compare(csv, latch)?;
    }
    Ok(())
}

#[test]
fn dual_jk_conflicts_match_independent_pspice_samples() -> SpiceResult<()> {
    compare(
        include_str!("../../../../tests/fixtures/native-logic/dual_jk_conflicts.csv"),
        jk,
    )
}
