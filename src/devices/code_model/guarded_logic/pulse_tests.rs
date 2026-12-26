//! Cross-domain witnesses for the explicit pulse qualification law.

use super::super::pulse::PulseFilter;
use super::*;
use crate::analysis::digital::guarded::GuardedEngine;
use crate::analysis::digital::timing::DelayWindow;
use crate::analysis::digital::{Change, Engine, Limits, NetId, Network, SourceId};
use crate::devices::code_model::Gate;
use crate::primitives::Real;
use std::collections::BTreeMap;

fn pulse_network(
    minimum: Real,
    delays: Delays,
    windows: Option<WindowDelays>,
) -> SpiceResult<(Network, SourceId, [NetId; 2])> {
    let mut network = Network::default();
    let input = network.add_net();
    let output = network.add_net();
    let inverse = network.add_net();
    let source = network.add_source(input)?;
    let kernel = LogicKernel {
        operation: Operation::gate(GateKind::Buffer),
        inputs: 1,
        initial: Logic::Zero,
        delays,
        causal: CausalPaths::default(),
        mode: DelayMode::Inertial,
        pulse: Some(PulseFilter::new(minimum)?),
        strength: DriveStrengths::uniform(Strength::STRONG),
        invert: vec![false],
        timing: None,
    };
    if let Some(windows) = windows {
        network.add_model(
            GuardedLogic::from_kernel(kernel, windows, &WindowPaths::default()),
            &[input],
            &[output],
        )?;
    } else {
        network.add_model(kernel, &[input], &[output])?;
    }
    network.add_model(
        Gate::new(GateKind::Inverter, 1, Delays::ZERO, DelayMode::Transport)?,
        &[output],
        &[inverse],
    )?;
    Ok((network, source, [output, inverse]))
}

fn scalar_at(changes: &[Change], net: NetId, time: Real) -> Drive {
    changes
        .iter()
        .rev()
        .find(|change| change.net == net && change.time <= time)
        .map_or_else(Drive::default, |change| change.drive)
}

fn compare_exact(minimum: Real, delays: Delays, stimuli: &[(Real, Drive)]) -> SpiceResult<()> {
    let (network, source, nets) = pulse_network(minimum, delays, None)?;
    let mut scalar = Engine::new(network, Limits::default())?;
    let mut exact = scalar.trial();
    for &(time, drive) in stimuli {
        exact.schedule(source, time, drive)?;
    }
    exact.advance_to(80.)?;
    let (network, source, symbolic_nets) = pulse_network(minimum, delays, None)?;
    let mut guarded = GuardedEngine::new(network, Limits::default())?;
    let mut trial = guarded.trial();
    for &(time, drive) in stimuli {
        trial.schedule(source, time, drive)?;
    }
    trial.advance_to(80.)?;
    for (net, symbolic_net) in nets.into_iter().zip(symbolic_nets) {
        let waveform = trial.waveform(symbolic_net)?;
        let projection = waveform.project(1_000_000)?;
        for tick in 0..=160_u32 {
            let time = Real::from(tick) * 0.5;
            assert_eq!(
                projection.possible_at(time)?,
                &[scalar_at(exact.changes(), net, time)],
                "minimum={minimum} delays={delays:?} stimuli={stimuli:?} t={time}"
            );
        }
    }
    trial.commit()
}

#[test]
fn pulse_qualification_matches_exact_native_kernel_for_widths_and_supersession() -> SpiceResult<()>
{
    for base in [Logic::Zero, Logic::One] {
        let base_drive = Drive::strong(base);
        let opposite = Drive::strong(base.invert());
        for (rise, fall) in [(0., 0.), (4., 4.), (10., 2.), (2., 10.)] {
            let delays = Delays::new(rise, fall)?;
            for width in [0., 1.5, 2., 4., 10., 11.] {
                compare_exact(
                    2.,
                    delays,
                    &[(0., base_drive), (10., opposite), (10. + width, base_drive)],
                )?;
            }
            compare_exact(
                2.,
                delays,
                &[
                    (0., base_drive),
                    (10., opposite),
                    (12., base_drive),
                    (13., opposite),
                    (14., base_drive),
                    (21., opposite),
                    (24., base_drive),
                    (30., opposite),
                    (50., base_drive),
                ],
            )?;
        }
    }
    Ok(())
}

#[test]
fn correlated_pulse_qualification_matches_each_exact_width_including_equality() -> SpiceResult<()> {
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let delay = Delays::new(4., 4.)?;
    let (network, source, nets) = pulse_network(2., delay, None)?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let origin = Origin::shared(77);
    let rise = TimingWindow::exact(0.)?.after(DelayWindow::new(10., 20.)?, origin)?;
    let fall = TimingWindow::exact(0.)?.after(DelayWindow::new(11., 25.)?, origin)?;
    let mut trial = engine.trial();
    trial.schedule(source, 0., low)?;
    trial.schedule_window(source, &rise, high)?;
    trial.schedule_window(source, &fall, low)?;
    trial.advance_to(40.)?;
    let waves = nets
        .map(|net| trial.waveform(net))
        .into_iter()
        .collect::<SpiceResult<Vec<_>>>()?;
    for fraction in [0., 0.25, 0.5, 0.75, 1.] {
        let (network, source, exact_nets) = pulse_network(2., delay, None)?;
        let mut exact = Engine::new(network, Limits::default())?;
        let mut exact = exact.trial();
        exact.schedule(source, 0., low)?;
        exact.schedule(source, 10_f64.mul_add(fraction, 10.), high)?;
        exact.schedule(source, 14_f64.mul_add(fraction, 11.), low)?;
        exact.advance_to(40.)?;
        let assignment = BTreeMap::from([(origin, fraction)]);
        for (wave, net) in waves.iter().zip(exact_nets) {
            for tick in 0..=80_u32 {
                let t = Real::from(tick) * 0.5;
                assert_eq!(
                    wave.realize_at(&assignment, t, 100_000)?,
                    scalar_at(exact.changes(), net, t),
                    "fraction={fraction} t={t}"
                );
            }
        }
    }
    trial.commit()
}

#[test]
fn bounded_deadline_partitions_qualification_and_return_supersession() -> SpiceResult<()> {
    let low = Drive::strong(Logic::Zero);
    let high = Drive::strong(Logic::One);
    let rise = Drive::strong(Logic::Rising);
    let windows = WindowDelays::binary(DelayWindow::new(2., 6.)?, DelayWindow::new(1., 4.)?);
    let (network, source, [q, _]) = pulse_network(2., Delays::ZERO, Some(windows))?;
    let mut engine = GuardedEngine::new(network, Limits::default())?;
    let mut init = engine.trial();
    init.schedule(source, 0., low)?;
    init.schedule(source, 10., high)?;
    init.schedule(source, 13., low)?;
    init.advance_to(11.)?;
    init.commit()?;
    {
        let mut rejected = engine.trial();
        rejected.advance_to(14.)?;
        let value = rejected.value(q)?;
        for drive in [low, high, rise] {
            assert!(value.branches().any(|(_, actual)| *actual == drive));
        }
    }
    assert!(engine.value(q)?.branches().all(|(_, drive)| *drive == low));
    let mut trial = engine.trial();
    trial.advance_to(17.)?;
    let projection = trial.waveform(q)?.project(1_000_000)?;
    assert_eq!(projection.possible_at(14.)?, &[low, high, rise]);
    assert_eq!(projection.possible_at(17.)?, &[low]);
    trial.commit()
}

struct VendorSample {
    time: Real,
    stimulus: Drive,
    observed: [Drive; 4],
}

fn vendor_drive(value: &str) -> SpiceResult<Drive> {
    let logic = match value {
        "0" => Logic::Zero,
        "1" => Logic::One,
        "R" => Logic::Rising,
        "F" => Logic::Falling,
        "X" => Logic::Unknown,
        _ => return Err(SpiceError::circuit("invalid vendor pulse sample")),
    };
    Ok(Drive::strong(logic))
}

fn vendor_samples() -> SpiceResult<Vec<VendorSample>> {
    include_str!("../../../../tests/fixtures/native-logic/pulse-qualification.csv")
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<_> = line.split(',').collect();
            let [time, stimulus, buffer, inverse, zero, asymmetric] = fields.as_slice() else {
                return Err(SpiceError::circuit("invalid vendor pulse row"));
            };
            Ok(VendorSample {
                time: time
                    .parse()
                    .map_err(|_| SpiceError::circuit("invalid vendor sample time"))?,
                stimulus: vendor_drive(stimulus)?,
                observed: [
                    vendor_drive(buffer)?,
                    vendor_drive(inverse)?,
                    vendor_drive(zero)?,
                    vendor_drive(asymmetric)?,
                ],
            })
        })
        .collect()
}

#[test]
fn pulse_qualification_matches_independent_pspice_samples() -> SpiceResult<()> {
    // All times are expressed in ns in this native network. Scaling
    // the whole timing law avoids a binary64 conversion at equality.
    let samples = vendor_samples()?;
    assert_eq!(samples.len(), 221);
    for (minimum, delays, columns) in [
        (2., Delays::new(4., 4.)?, [Some(0), Some(1)]),
        (0., Delays::new(4., 4.)?, [Some(2), None]),
        (2., Delays::new(4., 1.)?, [Some(3), None]),
    ] {
        let (network, source, nets) =
            pulse_network(minimum, delays, Some(WindowDelays::exact(delays)))?;
        let mut engine = GuardedEngine::new(network, Limits::default())?;
        let mut trial = engine.trial();
        let mut previous = None;
        for sample in &samples {
            if previous != Some(sample.stimulus) {
                trial.schedule(source, sample.time, sample.stimulus)?;
                previous = Some(sample.stimulus);
            }
        }
        trial.advance_to(110.)?;
        for (net, column) in nets.into_iter().zip(columns) {
            if let Some(column) = column {
                let projection = trial.waveform(net)?.project(1_000_000)?;
                for sample in &samples {
                    assert_eq!(
                        projection.possible_at(sample.time)?,
                        &[sample.observed[column]],
                        "vendor column {column} at {} ns",
                        sample.time
                    );
                }
            }
        }
        trial.commit()?;
    }
    Ok(())
}
