//! End-to-end native guarded sequential timing witnesses.

use super::super::sequential_timing::TimingSpec;
use super::super::source_logic::AsyncPolicy;
use super::*;
use crate::analysis::digital::guarded::GuardedEngine;
use crate::analysis::digital::timing::{Bounds, Certainty, DelayWindow, Guarded};
use crate::analysis::digital::{Limits, Network};
use crate::primitives::Real;
use std::collections::BTreeMap;

fn assert_possible(value: &Guarded<Drive>, expected: &[Drive]) {
    assert!(
        value.branches().all(|(_, drive)| expected.contains(drive)),
        "{value:?}"
    );
    for expected in expected {
        assert!(value.branches().any(|(_, drive)| drive == expected));
    }
}
fn clock_model(setup: Real, hold: Real, policy: Real, op: Real) -> SpiceResult<GuardedLogic> {
    let operation = Operation::from_value(op, 2, None, None, None, None)?;
    let mut timing = TimingSpec::default();
    timing.set_vector("timing_setup", vec![setup])?;
    timing.set_vector("timing_hold", vec![hold])?;
    timing.set_policies(vec![policy; 5])?;
    let kernel = LogicKernel {
        operation,
        inputs: 2,
        initial: Logic::Zero,
        delays: Delays::ZERO,
        causal: CausalPaths::default(),
        mode: DelayMode::Transport,
        pulse: None,
        strength: DriveStrengths::uniform(Strength::STRONG),
        invert: vec![false; 2],
        timing: timing.bind(operation, 2)?,
    };
    Ok(GuardedLogic::from_kernel(
        kernel,
        WindowDelays::binary(DelayWindow::new(1., 2.)?, DelayWindow::new(1., 2.)?),
        &WindowPaths::default(),
    ))
}

#[test]
fn correlated_setup_classification_and_capture_are_transactional() -> SpiceResult<()> {
    for (setup, policy, expected, certainty) in [
        (10., 2., Logic::One, None),
        (11., 2., Logic::One, Some(Certainty::PossibleViolation)),
        (11., 1., Logic::Unknown, Some(Certainty::PossibleViolation)),
        (51., 2., Logic::One, Some(Certainty::DefiniteViolation)),
    ] {
        let mut network = Network::default();
        let d = network.add_net();
        let c = network.add_net();
        let q = network.add_net();
        let data = network.add_source(d)?;
        let clock = network.add_source(c)?;
        network.add_model(clock_model(setup, 0., policy, 11.)?, &[d, c], &[q])?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(15., 30.)?, Origin::shared(0))?;
        let data_at = root.after(DelayWindow::new(10., 30.)?, Origin::shared(1))?;
        let clock_at = root.after(DelayWindow::new(40., 60.)?, Origin::shared(2))?;
        let mut init = engine.trial();
        init.schedule(data, 0., low)?;
        init.schedule(clock, 0., low)?;
        init.schedule_window(data, &data_at, high)?;
        init.schedule_window(clock, &clock_at, high)?;
        init.advance_to(20.)?;
        init.commit()?;
        for commit in [false, true] {
            let mut trial = engine.trial();
            trial.advance_to(100.)?;
            let expected = Drive::strong(expected);
            if policy == 1. {
                assert_possible(&trial.value(q)?, &[high, expected]);
            } else {
                assert_possible(&trial.value(q)?, &[expected]);
            }
            let diagnostics = trial.diagnostics()?;
            let mut violated = false;
            let mut clean = false;
            for (_, ds) in diagnostics.branches() {
                if ds.is_empty() {
                    clean = true;
                } else {
                    violated = true;
                    assert_eq!(ds.len(), 1);
                    let timing = &ds[0].violation;
                    assert_eq!(timing.kind, "setup");
                    assert_eq!(
                        timing.time.relative_to(&timing.previous, 100_000)?,
                        Bounds::new(10., 50.)?
                    );
                }
            }
            assert_eq!(
                (violated, clean),
                match certainty {
                    None => (false, true),
                    Some(Certainty::PossibleViolation) => (true, true),
                    Some(Certainty::DefiniteViolation) => (true, false),
                    Some(Certainty::Satisfied) => unreachable!(),
                }
            );
            let waveform = trial.waveform(q)?;
            assert!(waveform.traces().branches().all(|(_, trace)| {
                trace.requests().last().is_some_and(|request| {
                    request.arrival().window().bounds()
                        == Bounds::new(56., 92.).expect("valid bounds")
                })
            }));
            if commit {
                trial.commit()?;
            }
        }
    }
    Ok(())
}

#[test]
fn later_data_edge_inside_hold_aperture_revises_requested_capture() -> SpiceResult<()> {
    let mut network = Network::default();
    let d = network.add_net();
    let c = network.add_net();
    let q = network.add_net();
    let data = network.add_source(d)?;
    let clock = network.add_source(c)?;
    network.add_model(clock_model(0., 3., 1., 11.)?, &[d, c], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let mut trial = engine.trial();
    trial.schedule(data, 0., high)?;
    trial.schedule(clock, 0., low)?;
    trial.schedule(clock, 10., high)?;
    trial.schedule(data, 12., low)?;
    trial.advance_to(20.)?;
    assert_possible(&trial.value(q)?, &[Drive::strong(Logic::Unknown)]);
    let diagnostics = trial.diagnostics()?;
    for (_, ds) in diagnostics.branches() {
        assert_eq!(ds.len(), 1);
        let d = &ds[0].violation;
        assert_eq!(d.kind, "hold");
        assert_eq!(
            d.time.relative_to(&d.previous, 100_000)?,
            Bounds::new(2., 2.)?
        );
    }
    trial.commit()
}

#[test]
fn bounded_clock_completion_is_not_an_additional_dual_edge_toggle() -> SpiceResult<()> {
    let mut network = Network::default();
    let t = network.add_net();
    let c = network.add_net();
    let q = network.add_net();
    let toggle = network.add_source(t)?;
    let clock = network.add_source(c)?;
    network.add_model(clock_model(0., 0., 2., 20.)?, &[t, c], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let mut trial = engine.trial();
    trial.schedule(toggle, 0., high)?;
    trial.schedule(clock, 0., low)?;
    let root = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 20.)?, Origin::shared(0))?;
    let fall = root.after(DelayWindow::new(2., 2.)?, Origin::shared(1))?;
    trial.schedule_window(clock, &root, high)?;
    trial.schedule_window(clock, &fall, low)?;
    trial.advance_to(40.)?;
    assert_possible(&trial.value(q)?, &[low]);
    assert!(trial.waveform(q)?.traces().branches().all(|(_, trace)| {
        trace
            .requests()
            .iter()
            .map(|r| r.arrival().to())
            .collect::<Vec<_>>()
            == [low, high, low]
    }));
    trial.commit()
}
#[test]
fn capture_excludes_jointly_impossible_visible_data_pulse() -> SpiceResult<()> {
    let mut network = Network::default();
    let d = network.add_net();
    let c = network.add_net();
    let q = network.add_net();
    let data = network.add_source(d)?;
    let clock = network.add_source(c)?;
    network.add_model(clock_model(0., 0., 2., 11.)?, &[d, c], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    // The pulse is visible only when A <= C < B. At C=20,
    // A=10+20u and B=15+10u make this conjunction impossible.
    // Marginal timing bounds nevertheless admit both endpoints.
    let u = Origin::shared(0);
    let root = TimingWindow::exact(0.)?;
    let rise = root.after(DelayWindow::new(10., 30.)?, u)?;
    let fall = root.after(DelayWindow::new(15., 25.)?, u)?;
    let mut trial = engine.trial();
    trial.schedule(data, 0., low)?;
    trial.schedule(clock, 0., low)?;
    trial.schedule_window(data, &rise, high)?;
    trial.schedule_window(data, &fall, low)?;
    trial.schedule(clock, 20., high)?;
    trial.advance_to(40.)?;
    assert_possible(&trial.value(q)?, &[low]);
    trial.commit()
}

#[test]
fn capture_combines_data_ports_under_one_origin_assignment() -> SpiceResult<()> {
    let mut network = Network::default();
    let s = network.add_net();
    let r = network.add_net();
    let c = network.add_net();
    let q = network.add_net();
    let set = network.add_source(s)?;
    let reset = network.add_source(r)?;
    let clock = network.add_source(c)?;
    let kernel = LogicKernel {
        operation: Operation::from_value(7., 3, None, None, None, None)?,
        inputs: 3,
        initial: Logic::Zero,
        delays: Delays::ZERO,
        causal: CausalPaths::default(),
        mode: DelayMode::Transport,
        pulse: None,
        strength: DriveStrengths::uniform(Strength::STRONG),
        invert: vec![false; 3],
        timing: None,
    };
    let model = GuardedLogic::from_kernel(
        kernel,
        WindowDelays::exact(Delays::ZERO),
        &WindowPaths::default(),
    );
    network.add_model(model, &[s, r, c], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let both = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 30.)?, Origin::shared(0))?;
    let mut trial = engine.trial();
    for source in [set, reset, clock] {
        trial.schedule(source, 0., low)?;
    }
    trial.schedule_window(set, &both, high)?;
    trial.schedule_window(reset, &both, high)?;
    trial.schedule(clock, 20., high)?;
    trial.advance_to(40.)?;
    // SR hold-on-equal sees either (0,0) or (1,1), never (1,0).
    assert_possible(&trial.value(q)?, &[low]);
    trial.commit()
}
fn latch_model(op: Real, setup: Real, hold: Real, policy: Real) -> SpiceResult<GuardedLogic> {
    let operation = Operation::from_value(op, 2, None, None, None, None)?;
    let mut timing = TimingSpec::default();
    timing.set_vector("timing_setup", vec![setup])?;
    timing.set_vector("timing_hold", vec![hold])?;
    timing.set_policies(vec![policy; 5])?;
    let kernel = LogicKernel {
        operation,
        inputs: 2,
        initial: Logic::Zero,
        delays: Delays::ZERO,
        causal: CausalPaths::default(),
        mode: DelayMode::Transport,
        pulse: None,
        strength: DriveStrengths::uniform(Strength::STRONG),
        invert: vec![false; 2],
        timing: timing.bind(operation, 2)?,
    };
    Ok(GuardedLogic::from_kernel(
        kernel,
        WindowDelays::binary(DelayWindow::new(1., 2.)?, DelayWindow::new(1., 2.)?),
        &WindowPaths {
            gate: Some(WindowDelays::binary(
                DelayWindow::new(3., 4.)?,
                DelayWindow::new(3., 4.)?,
            )),
            ..WindowPaths::default()
        },
    ))
}

#[test]
fn correlated_transparent_latch_has_distinct_opening_and_data_paths() -> SpiceResult<()> {
    for (op, inactive, active) in [
        (15., Logic::Zero, Logic::One),
        (16., Logic::One, Logic::Zero),
    ] {
        let mut network = Network::default();
        let d = network.add_net();
        let g = network.add_net();
        let q = network.add_net();
        let data = network.add_source(d)?;
        let gate = network.add_source(g)?;
        network.add_model(latch_model(op, 0., 0., 2.)?, &[d, g], &[q])?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let inactive = Drive::strong(inactive);
        let active = Drive::strong(active);
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(10., 30.)?, Origin::shared(0))?;
        let opening = root.after(DelayWindow::new(5., 5.)?, Origin::shared(1))?;
        let falling = root.after(DelayWindow::new(10., 10.)?, Origin::shared(2))?;
        let closing = root.after(DelayWindow::new(14., 14.)?, Origin::shared(3))?;
        let rising = root.after(DelayWindow::new(17., 17.)?, Origin::shared(4))?;
        let mut trial = engine.trial();
        trial.schedule(data, 0., high)?;
        trial.schedule(gate, 0., inactive)?;
        trial.schedule_window(gate, &opening, active)?;
        trial.schedule_window(data, &falling, low)?;
        trial.schedule_window(gate, &closing, inactive)?;
        trial.schedule_window(data, &rising, high)?;
        trial.advance_to(19.)?;
        assert_possible(&trial.value(q)?, &[low, high]);
        trial.advance_to(25.)?;
        assert_possible(&trial.value(q)?, &[low, high]);
        trial.advance_to(40.)?;
        assert_possible(&trial.value(q)?, &[low, high]);
        trial.advance_to(50.)?;
        assert_possible(&trial.value(q)?, &[low]);
        let waveform = trial.waveform(q)?;
        for (_, trace) in waveform.traces().branches() {
            let events = trace.requests();
            assert_eq!(events.len(), 3);
            assert_eq!(
                events[1].arrival().window().bounds(),
                Bounds::new(18., 39.)?
            );
            assert_eq!(
                events[2].arrival().window().bounds(),
                Bounds::new(21., 42.)?
            );
            assert_eq!(
                events[2]
                    .arrival()
                    .window()
                    .relative_to(events[1].arrival().window(), 100_000)?,
                Bounds::new(2., 4.)?
            );
        }
        trial.commit()?;
    }
    Ok(())
}

#[test]
fn correlated_closing_aperture_is_checked_without_absolute_interval_flattening() -> SpiceResult<()>
{
    for (policy, expected) in [(1., Logic::Unknown), (2., Logic::One)] {
        let mut network = Network::default();
        let d = network.add_net();
        let g = network.add_net();
        let q = network.add_net();
        let data = network.add_source(d)?;
        let gate = network.add_source(g)?;
        network.add_model(latch_model(15., 4., 4., policy)?, &[d, g], &[q])?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let root =
            TimingWindow::exact(0.)?.after(DelayWindow::new(10., 30.)?, Origin::shared(0))?;
        let data_at = root.clone();
        let close = root.after(DelayWindow::new(3., 3.)?, Origin::shared(1))?;
        let after = root.after(DelayWindow::new(6., 6.)?, Origin::shared(2))?;
        let mut trial = engine.trial();
        trial.schedule(data, 0., low)?;
        trial.schedule(gate, 0., high)?;
        trial.schedule_window(data, &data_at, high)?;
        trial.schedule_window(gate, &close, low)?;
        trial.schedule_window(data, &after, low)?;
        trial.advance_to(50.)?;
        assert_possible(&trial.value(q)?, &[Drive::strong(expected)]);
        let diagnostics = trial.diagnostics()?;
        for (_, ds) in diagnostics.branches() {
            assert_eq!(ds.len(), 2);
            for (d, kind) in ds.iter().zip(["setup", "hold"]) {
                assert_eq!(d.violation.kind, kind);
                assert_eq!(
                    d.violation
                        .time
                        .relative_to(&d.violation.previous, 100_000)?,
                    Bounds::new(3., 3.)?
                );
            }
        }
        trial.commit()?;
    }
    Ok(())
}

#[test]
fn strength_only_events_preserve_clock_width_origin() -> SpiceResult<()> {
    let operation = Operation::from_value(15., 2, None, None, None, None)?;
    let mut spec = TimingSpec::default();
    spec.set_vector("timing_clock_min", vec![0., 6.])?;
    spec.set_policies(vec![2.; 5])?;
    let mut latch = latch_model(15., 0., 0., 2.)?;
    latch.kernel.timing = spec.bind(operation, 2)?;
    let mut network = Network::default();
    let d = network.add_net();
    let g = network.add_net();
    let q = network.add_net();
    let data = network.add_source(d)?;
    let gate = network.add_source(g)?;
    network.add_model(latch, &[d, g], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let mut trial = engine.trial();
    trial.schedule(data, 0., low)?;
    trial.schedule(gate, 0., low)?;
    trial.schedule(gate, 10., high)?;
    trial.schedule(
        gate,
        12.,
        Drive {
            logic: Logic::One,
            strength: Strength::RESISTIVE,
        },
    )?;
    trial.schedule(data, 14., high)?;
    trial.schedule(gate, 15., low)?;
    trial.advance_to(30.)?;
    let diagnostics = trial.diagnostics()?;
    for (_, ds) in diagnostics.branches() {
        assert_eq!(ds.len(), 1);
        let d = &ds[0].violation;
        assert_eq!(d.kind, "clock/gate pulse width");
        assert_eq!(
            d.time.relative_to(&d.previous, 100_000)?,
            Bounds::new(5., 5.)?
        );
    }
    trial.commit()
}
#[test]
fn asynchronous_assertion_masks_independent_overlapping_latch_events() -> SpiceResult<()> {
    let mut network = Network::default();
    let d = network.add_net();
    let g = network.add_net();
    let p = network.add_net();
    let c = network.add_net();
    let q = network.add_net();
    let data = network.add_source(d)?;
    let gate = network.add_source(g)?;
    let preset = network.add_source(p)?;
    let clear = network.add_source(c)?;
    let mut latch = latch_model(15., 0., 0., 2.)?;
    latch.kernel.operation = Operation::from_value(
        15.,
        4,
        Some(AsyncPolicy {
            preset: Logic::One,
            clear: Logic::One,
            both: Logic::Unknown,
            both_retained: Logic::Unknown,
        }),
        None,
        None,
        None,
    )?;
    latch.kernel.inputs = 4;
    latch.kernel.invert = vec![false; 4];
    latch.kernel.timing = None;
    network.add_model(latch, &[d, g, p, c], &[q])?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let a = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 30.)?, Origin::shared(0))?;
    let b = TimingWindow::exact(0.)?.after(DelayWindow::new(15., 25.)?, Origin::shared(1))?;
    let mut trial = engine.trial();
    trial.schedule(data, 0., low)?;
    trial.schedule(gate, 0., low)?;
    trial.schedule(preset, 0., high)?;
    trial.schedule(clear, 0., low)?;
    trial.schedule_window(data, &a, high)?;
    trial.schedule_window(gate, &b, high)?;
    trial.schedule(preset, 40., low)?;
    trial.schedule(data, 50., low)?;
    trial.advance_to(39.)?;
    assert_possible(&trial.value(q)?, &[high]);
    trial.advance_to(45.)?;
    assert_possible(&trial.value(q)?, &[high]);
    trial.advance_to(53.)?;
    assert_possible(&trial.value(q)?, &[low]);
    trial.commit()
}
#[test]
fn asynchronous_mask_correlates_capture_checks_with_control_release() -> SpiceResult<()> {
    for width in [false, true] {
        for release in [15., 12.] {
            let mut network = Network::default();
            let ports: [_; 4] = std::array::from_fn(|_| network.add_net());
            let q = network.add_net();
            let [data, clock, preset, clear] = ports;
            let [d, c, p, r] = [
                network.add_source(data)?,
                network.add_source(clock)?,
                network.add_source(preset)?,
                network.add_source(clear)?,
            ];
            let operation = Operation::from_value(
                11.,
                4,
                Some(AsyncPolicy {
                    preset: Logic::One,
                    clear: Logic::One,
                    both: Logic::Unknown,
                    both_retained: Logic::Unknown,
                }),
                None,
                None,
                None,
            )?;
            let mut spec = TimingSpec::default();
            if width {
                spec.set_vector("timing_clock_min", vec![5., 0.])?;
            } else {
                spec.set_vector("timing_setup", vec![5.])?;
            }
            spec.set_policies(vec![1.; 5])?;
            let kernel = LogicKernel {
                operation,
                inputs: 4,
                initial: Logic::Zero,
                delays: Delays::ZERO,
                causal: CausalPaths::default(),
                mode: DelayMode::Transport,
                pulse: None,
                strength: DriveStrengths::uniform(Strength::STRONG),
                invert: Vec::new(),
                timing: spec.bind(operation, 4)?,
            };
            network.add_model(
                GuardedLogic::from_kernel(
                    kernel,
                    WindowDelays::exact(Delays::ZERO),
                    &WindowPaths::default(),
                ),
                &ports,
                &[q],
            )?;
            let mut engine = GuardedEngine::new(network, Limits::default())?;
            let low = Drive::strong(Logic::Zero);
            let high = Drive::strong(Logic::One);
            let unknown = Drive::strong(Logic::Unknown);
            let origin = Origin::shared(0);
            let mut trial = engine.trial();
            for (source, drive) in [
                (d, low),
                (c, if width { high } else { low }),
                (p, low),
                (r, high),
            ] {
                trial.schedule(source, 0., drive)?;
            }
            let event = TimingWindow::exact(10.)?.after(DelayWindow::new(0., 10.)?, origin)?;
            trial.schedule_window(
                if width { c } else { d },
                &event,
                if width { low } else { high },
            )?;
            trial.schedule_window(
                r,
                &TimingWindow::exact(release)?.after(DelayWindow::new(0., 10.)?, origin)?,
                low,
            )?;
            trial.schedule(c, 20., high)?;
            trial.advance_to(40.)?;
            let origins = BTreeMap::from([(origin, 0.7)]);
            let diagnostics = trial.diagnostics()?;
            let ds = diagnostics.realize(&origins, 100_000)?;
            assert_eq!(ds.len(), usize::from(width || release == 12.));
            if let Some(d) = ds.first() {
                assert_eq!(
                    d.violation.kind,
                    if width {
                        "clock/gate pulse width"
                    } else {
                        "setup"
                    }
                );
            }
            assert_eq!(
                *trial.value(q)?.realize(&origins, 100_000)?,
                if release == 12. { unknown } else { low }
            );
            trial.commit()?;
        }
    }
    Ok(())
}
