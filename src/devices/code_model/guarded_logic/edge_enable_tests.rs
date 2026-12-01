//! Independent dual-edge enable witnesses in both execution domains.
use super::super::sequential_timing::TimingSpec;
use super::super::source_logic::{AsyncPolicy, EdgeEnablePolicy};
use super::*;
use crate::analysis::digital::guarded::GuardedEngine;
use crate::analysis::digital::timing::Bounds;
use crate::analysis::digital::{Engine, Limits, NetId, Network, SourceId};
use crate::primitives::Real;

fn bind(data_checks: bool) -> SpiceResult<(Network, [SourceId; 6], NetId)> {
    let mut network = Network::default();
    let ports = std::array::from_fn::<_, 6, _>(|_| network.add_net());
    let sources = ports
        .map(|port| network.add_source(port))
        .into_iter()
        .collect::<SpiceResult<Vec<_>>>()?
        .try_into()
        .map_err(|_| SpiceError::circuit("invalid enable witness ports"))?;
    let output = network.add_net();
    let operation = Operation::from_value(
        19.,
        6,
        Some(AsyncPolicy {
            preset: Logic::Zero,
            clear: Logic::Zero,
            both: Logic::Unknown,
            both_retained: Logic::Unknown,
        }),
        Some(EdgeEnablePolicy::new([Logic::One; 2])),
        None,
        None,
    )?;
    let mut timing = TimingSpec::default();
    timing.set_vector("timing_enable_setup", vec![2.; 2])?;
    timing.set_vector("timing_enable_hold", vec![2.; 2])?;
    if data_checks {
        timing.set_vector("timing_setup", vec![2.])?;
        timing.set_vector("timing_hold", vec![2.])?;
    }
    timing.set_policies(vec![2.; 5])?;
    network.add_model(
        LogicKernel {
            operation,
            inputs: 6,
            initial: Logic::Zero,
            delays: Delays::new(1., 1.)?,
            causal: CausalPaths::default(),
            mode: DelayMode::Transport,
            pulse: None,
            strength: DriveStrengths::uniform(Strength::STRONG),
            invert: Vec::new(),
            timing: timing.bind(operation, 6)?,
        },
        &ports,
        &[output],
    )?;
    Ok((network, sources, output))
}

fn number(text: &str) -> SpiceResult<Real> {
    text.parse()
        .map_err(|_| SpiceError::circuit("invalid enable witness number"))
}

fn drive(text: &str) -> SpiceResult<Drive> {
    Ok(Drive::strong(match text {
        "0" => Logic::Zero,
        "1" => Logic::One,
        _ => return Err(SpiceError::circuit("invalid enable witness logic")),
    }))
}

struct Sample {
    time: Real,
    inputs: [Drive; 6],
    q: Drive,
}

fn samples(csv: &str) -> SpiceResult<Vec<Sample>> {
    csv.lines()
        .skip(1)
        .map(|row| {
            let fields = row.split(',').collect::<Vec<_>>();
            let [time, d, clk, pos, neg, pre, clr, q, unchecked] = fields.as_slice() else {
                return Err(SpiceError::circuit("invalid enable witness row"));
            };
            assert_eq!(q, unchecked);
            Ok(Sample {
                time: number(time)?,
                inputs: [
                    drive(d)?,
                    drive(clk)?,
                    drive(pos)?,
                    drive(neg)?,
                    drive(pre)?,
                    drive(clr)?,
                ],
                q: drive(q)?,
            })
        })
        .collect()
}

#[derive(Debug)]
struct ExpectedCheck {
    kind: &'static str,
    time: Real,
    input: usize,
    minimum: Real,
    elapsed: Real,
}

fn checks(csv: &str) -> SpiceResult<Vec<ExpectedCheck>> {
    csv.lines()
        .skip(1)
        .map(|row| {
            let fields = row.split(',').collect::<Vec<_>>();
            let [kind, time, input, minimum, elapsed] = fields.as_slice() else {
                return Err(SpiceError::circuit("invalid enable diagnostic row"));
            };
            Ok(ExpectedCheck {
                kind: match *kind {
                    "setup" => "clock enable setup",
                    "hold" => "clock enable hold",
                    _ => return Err(SpiceError::circuit("invalid enable diagnostic kind")),
                },
                time: number(time)?,
                input: input
                    .parse()
                    .map_err(|_| SpiceError::circuit("invalid enable diagnostic port"))?,
                minimum: number(minimum)?,
                elapsed: number(elapsed)?,
            })
        })
        .collect()
}

fn compare(samples: &[Sample], checks: &[ExpectedCheck], data_checks: bool) -> SpiceResult<()> {
    let (network, sources, q) = bind(data_checks)?;
    let mut scalar = Engine::new(network, Limits::default())?;
    let (network, guarded_sources, guarded_q) = bind(data_checks)?;
    let mut guarded = GuardedEngine::new(network, Limits::default())?;
    let mut st = scalar.trial();
    let mut gt = guarded.trial();
    let mut previous = None;
    for sample in samples {
        for (port, &value) in sample.inputs.iter().enumerate() {
            if previous.is_none_or(|old: [Drive; 6]| old[port] != value) {
                st.schedule(sources[port], sample.time, value)?;
                gt.schedule(guarded_sources[port], sample.time, value)?;
            }
        }
        st.advance_to(sample.time)?;
        gt.advance_to(sample.time)?;
        assert_eq!(st.value(q), Some(sample.q), "scalar at {}", sample.time);
        assert!(
            gt.value(guarded_q)?
                .branches()
                .all(|(_, value)| *value == sample.q),
            "guarded at {}",
            sample.time
        );
        previous = Some(sample.inputs);
    }
    let scalar_checks = st.diagnostics();
    assert_eq!(scalar_checks.len(), checks.len());
    for (record, expected) in scalar_checks.iter().zip(checks) {
        let d = record
            .timing()
            .ok_or_else(|| SpiceError::circuit("missing timing check"))?;
        assert_eq!(
            (d.kind, d.input, d.minimum, d.elapsed, d.fatal),
            (
                expected.kind,
                expected.input,
                expected.minimum,
                expected.elapsed,
                false
            )
        );
    }
    for (_, records) in gt.diagnostics()?.branches() {
        assert_eq!(records.len(), checks.len());
        for (record, expected) in records.iter().zip(checks) {
            let d = &record.violation;
            assert_eq!(
                (d.kind, d.input, d.minimum, d.fatal),
                (expected.kind, expected.input, expected.minimum, false)
            );
            assert_eq!(d.time.bounds(), Bounds::new(expected.time, expected.time)?);
            assert_eq!(
                d.time.relative_to(&d.previous, 100_000)?,
                Bounds::new(expected.elapsed, expected.elapsed)?
            );
        }
    }
    st.commit()?;
    gt.commit()
}

#[test]
fn independent_edge_enable_vendor_witnesses() -> SpiceResult<()> {
    for (rows, diagnostics, data_checks) in [
        (
            include_str!("../../../../tests/fixtures/native-logic/dual_edge_enables.csv"),
            include_str!(
                "../../../../tests/fixtures/native-logic/dual_edge_enables-diagnostics.csv"
            ),
            false,
        ),
        (
            include_str!("../../../../tests/fixtures/native-logic/dual_edge_disabled.csv"),
            include_str!(
                "../../../../tests/fixtures/native-logic/dual_edge_disabled-diagnostics.csv"
            ),
            true,
        ),
    ] {
        compare(&samples(rows)?, &checks(diagnostics)?, data_checks)?;
    }
    Ok(())
}
