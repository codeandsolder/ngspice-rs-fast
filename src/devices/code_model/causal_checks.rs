//! Shared timing constraints for arrival-aware sequential primitives.
use super::causal_history::{COMPARISON_BUDGET, InputEdge, PortHistory, sample_joint};
use super::sequential_timing::{CheckKind, TimingContract, ViolationPolicy};
use super::source_logic::AsyncPolicy;
use super::{Logic, ModelDiagnostic};
use crate::analysis::digital::timing::{
    ApertureResult, Bounds, Certainty, ConstraintResult, Guarded,
};
use crate::primitives::SpiceResult;

pub(super) fn capture_enabled(
    timing: &TimingContract,
    ports: &[PortHistory],
    edge: &InputEdge,
) -> SpiceResult<bool> {
    Ok(capture_condition(timing, ports, edge)?
        .branches()
        .any(|(_, active)| *active))
}

fn capture_condition(
    timing: &TimingContract,
    ports: &[PortHistory],
    edge: &InputEdge,
) -> SpiceResult<Guarded<bool>> {
    timing.asynchronous.map_or_else(
        || Ok(Guarded::unconditional(true)),
        |policy| control_condition(policy, &ports[timing.clock + 1..], edge),
    )
}

/// An asynchronous mask permits synchronous capture only if both
/// controls can be inactive in the *same* timing realization.
pub(super) fn controls_may_be_inactive(
    policy: AsyncPolicy,
    ports: &[PortHistory],
    edge: &InputEdge,
) -> SpiceResult<bool> {
    Ok(control_condition(policy, ports, edge)?
        .branches()
        .any(|(_, active)| *active))
}

fn control_condition(
    policy: AsyncPolicy,
    ports: &[PortHistory],
    edge: &InputEdge,
) -> SpiceResult<Guarded<bool>> {
    sample_joint(ports, edge)?
        .try_map(|values| Ok(values[0].logic != policy.preset && values[1].logic != policy.clear))
}

pub(super) fn aperture(
    timing: &TimingContract,
    ports: &[PortHistory],
    capture: &InputEdge,
    data: &InputEdge,
    index: usize,
    diagnostics: &mut Vec<ModelDiagnostic>,
) -> SpiceResult<bool> {
    let enabled = capture_condition(timing, ports, capture)?;
    aperture_with_condition(timing, capture, data, index, diagnostics, &enabled)
}

fn aperture_with_condition(
    timing: &TimingContract,
    capture: &InputEdge,
    data: &InputEdge,
    index: usize,
    diagnostics: &mut Vec<ModelDiagnostic>,
    enabled: &Guarded<bool>,
) -> SpiceResult<bool> {
    if !data.logic_changed() || (timing.setup[index] == 0. && timing.hold[index] == 0.) {
        return Ok(false);
    }
    let result = ApertureResult::check_when_enabled(
        &capture.window,
        &data.window,
        timing.setup[index],
        timing.hold[index],
        data.precedes_at_equality(capture),
        enabled,
        COMPARISON_BUDGET,
    )?;
    let bounds = result.capture_minus_data;
    let mut violated = false;
    for (kind, certainty, minimum, elapsed) in [
        (CheckKind::Setup, result.setup, timing.setup[index], bounds),
        (
            CheckKind::Hold,
            result.hold,
            timing.hold[index],
            Bounds::new(-bounds.maximum(), -bounds.minimum())?,
        ),
    ] {
        violated |= report(
            timing.policies.get(kind),
            kind,
            index,
            ConstraintResult {
                separation: elapsed,
                minimum,
                certainty,
            },
            diagnostics,
        );
    }
    Ok(violated)
}

pub(super) fn check_widths(
    timing: &TimingContract,
    ports: &[PortHistory],
    diagnostics: &mut Vec<ModelDiagnostic>,
    changes: &[Option<InputEdge>],
) -> SpiceResult<bool> {
    let clock = timing.clock;
    let mut poisoned = false;
    for (index, edge) in changes.iter().enumerate().skip(clock) {
        let Some(edge) = edge.as_ref().filter(|edge| edge.logic_changed()) else {
            continue;
        };
        let (kind, minimum) = if index == clock {
            (
                CheckKind::ClockWidth,
                match edge.from.logic {
                    Logic::Zero => timing.clock_min[0],
                    Logic::One => timing.clock_min[1],
                    _ => 0.,
                },
            )
        } else if let Some(policy) = timing.asynchronous {
            let active = if index == clock + 1 {
                policy.preset
            } else {
                policy.clear
            };
            (
                CheckKind::AsyncWidth,
                if edge.from.logic == active && edge.to.logic != active {
                    timing.async_min[index - clock - 1]
                } else {
                    0.
                },
            )
        } else {
            continue;
        };
        if minimum == 0. {
            continue;
        }
        if let Some(previous) = ports[index]
            .edges()
            .iter()
            .rev()
            .filter(|edge| edge.logic_changed())
            .nth(1)
        {
            let result = ConstraintResult::minimum(
                &edge.window,
                &previous.window,
                minimum,
                COMPARISON_BUDGET,
            )?;
            let unknown = report(timing.policies.get(kind), kind, index, result, diagnostics);
            if unknown {
                poisoned |= if index == clock {
                    let enabled = capture_condition(timing, ports, edge)?;
                    ConstraintResult::minimum_when_enabled(
                        &edge.window,
                        &previous.window,
                        minimum,
                        &enabled,
                        COMPARISON_BUDGET,
                    )?
                    .certainty
                        != Certainty::Satisfied
                } else {
                    true
                };
            }
        }
    }
    Ok(poisoned)
}

pub(super) fn check_capture(
    timing: &TimingContract,
    ports: &[PortHistory],
    diagnostics: &mut Vec<ModelDiagnostic>,
    capture: &InputEdge,
) -> SpiceResult<bool> {
    let enabled = capture_condition(timing, ports, capture)?;
    if !enabled.branches().any(|(_, active)| *active) {
        return Ok(false);
    }
    let mut poisoned = false;
    for (index, port) in ports.iter().enumerate().take(timing.clock) {
        for edge in port.edges() {
            poisoned |=
                aperture_with_condition(timing, capture, edge, index, diagnostics, &enabled)?;
        }
    }
    if let Some(policy) = timing.asynchronous {
        for (offset, active) in [policy.preset, policy.clear].into_iter().enumerate() {
            let index = timing.clock + 1 + offset;
            let minimum = timing.recovery[offset];
            if minimum == 0. {
                continue;
            }
            for edge in ports[index].edges() {
                if edge.from.logic != active || edge.to.logic == active {
                    continue;
                }
                // Recovery is the setup aperture of an asynchronous release.
                let result = ApertureResult::check_when_enabled(
                    &capture.window,
                    &edge.window,
                    minimum,
                    0.,
                    edge.precedes_at_equality(capture),
                    &enabled,
                    COMPARISON_BUDGET,
                )?;
                let bounds = result.capture_minus_data;
                let certainty = result.setup;
                poisoned |= report(
                    timing.policies.get(CheckKind::Recovery),
                    CheckKind::Recovery,
                    index,
                    ConstraintResult {
                        separation: bounds,
                        minimum,
                        certainty,
                    },
                    diagnostics,
                );
            }
        }
    }
    Ok(poisoned)
}

fn report(
    policy: ViolationPolicy,
    kind: CheckKind,
    input: usize,
    result: ConstraintResult,
    diagnostics: &mut Vec<ModelDiagnostic>,
) -> bool {
    if result.certainty == Certainty::Satisfied {
        return false;
    }
    diagnostics.push(ModelDiagnostic {
        fatal: matches!(policy, ViolationPolicy::Error),
        kind: kind.label(),
        input,
        elapsed: result.separation.minimum(),
        maximum_elapsed: result.separation.maximum(),
        minimum: result.minimum,
        certainty: result.certainty,
    });
    matches!(policy, ViolationPolicy::Unknown)
}

#[cfg(test)]
mod tests {
    use super::super::sequential_timing::ViolationPolicies;
    use super::super::source_logic::Edge;
    use super::super::{Drive, EventContext};
    use super::*;
    use crate::analysis::digital::timing::{
        Arrival, DelayWindow, Origin, TimedInput, TimingWindow,
    };

    #[test]
    fn asynchronous_mask_excludes_infeasible_setup_violation() -> SpiceResult<()> {
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let timing = TimingContract {
            inputs: 4,
            clock: 1,
            edge: Edge::Rising,
            asynchronous: Some(AsyncPolicy {
                preset: Logic::One,
                clear: Logic::One,
                both: Logic::Unknown,
            }),
            setup: vec![5.],
            hold: vec![0.],
            clock_min: [0.; 2],
            async_min: [0.; 2],
            recovery: [0.; 2],
            policies: ViolationPolicies::uniform(ViolationPolicy::Error),
        };
        let context = |time| EventContext {
            time,
            delta: 0,
            initial: time == 0.,
        };
        let origin = Origin::shared(0);
        let capture = InputEdge {
            from: low,
            to: high,
            window: TimingWindow::exact(20.)?,
            announced: context(20.),
        };
        for (release, expected) in [(15., None), (12., Some(Certainty::PossibleViolation))] {
            let mut ports = [low, low, low, high].map(|drive| {
                PortHistory::new(&TimedInput {
                    drive,
                    arrival: None,
                })
            });
            let data = TimingWindow::exact(10.)?.after(DelayWindow::new(0., 10.)?, origin)?;
            let clear = TimingWindow::exact(release)?.after(DelayWindow::new(0., 10.)?, origin)?;
            ports[0].observe(
                context(10.),
                &TimedInput {
                    drive: low,
                    arrival: Some(Arrival::new(low, high, data)?),
                },
            )?;
            ports[3].observe(
                context(release),
                &TimedInput {
                    drive: high,
                    arrival: Some(Arrival::new(high, low, clear)?),
                },
            )?;
            let mut diagnostics = Vec::new();
            assert!(!check_capture(&timing, &ports, &mut diagnostics, &capture)?);
            assert_eq!(diagnostics.len(), usize::from(expected.is_some()));
            assert_eq!(diagnostics.first().map(|d| d.certainty), expected);
        }
        Ok(())
    }

    #[test]
    fn pulse_width_diagnostic_and_capture_poison_have_distinct_guards() -> SpiceResult<()> {
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let timing = TimingContract {
            inputs: 4,
            clock: 1,
            edge: Edge::Rising,
            asynchronous: Some(AsyncPolicy {
                preset: Logic::One,
                clear: Logic::One,
                both: Logic::Unknown,
            }),
            setup: vec![0.],
            hold: vec![0.],
            clock_min: [5., 0.],
            async_min: [0.; 2],
            recovery: [0.; 2],
            policies: ViolationPolicies::uniform(ViolationPolicy::Unknown),
        };
        let context = |time| EventContext {
            time,
            delta: 0,
            initial: time == 0.,
        };
        let origin = Origin::shared(0);
        for (release, expected) in [(15., false), (12., true)] {
            let mut ports = [low, high, low, high].map(|drive| {
                PortHistory::new(&TimedInput {
                    drive,
                    arrival: None,
                })
            });
            let previous = TimingWindow::exact(10.)?.after(DelayWindow::new(0., 10.)?, origin)?;
            let clear = TimingWindow::exact(release)?.after(DelayWindow::new(0., 10.)?, origin)?;
            ports[1].observe(
                context(10.),
                &TimedInput {
                    drive: high,
                    arrival: Some(Arrival::new(high, low, previous)?),
                },
            )?;
            ports[3].observe(
                context(release),
                &TimedInput {
                    drive: high,
                    arrival: Some(Arrival::new(high, low, clear)?),
                },
            )?;
            let capture = ports[1].observe(
                context(20.),
                &TimedInput {
                    drive: high,
                    arrival: Some(Arrival::new(low, high, TimingWindow::exact(20.)?)?),
                },
            )?;
            let mut diagnostics = Vec::new();
            assert_eq!(
                check_widths(
                    &timing,
                    &ports,
                    &mut diagnostics,
                    &[None, capture, None, None]
                )?,
                expected
            );
            assert_eq!(diagnostics.len(), 1);
            assert_eq!(diagnostics[0].certainty, Certainty::PossibleViolation);
        }
        Ok(())
    }
}
