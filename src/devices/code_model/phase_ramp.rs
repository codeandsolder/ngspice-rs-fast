//! Shared normalized output slew. Propagation and receiver policy belong to
//! the caller; a ramp is a value, so tentative changes cannot modify history.
use crate::primitives::{Real, SpiceError, SpiceResult};

/// Anchor and requested rail of a full-slope, unit-interval transition.
#[derive(Clone, Copy, Debug)]
pub(super) struct PhaseRamp {
    pub(super) anchor_time: Real,
    pub(super) anchor_phase: Real,
    pub(super) target: bool,
}

impl PhaseRamp {
    pub(super) const fn settled(time: Real, target: bool) -> Self {
        Self {
            anchor_time: time,
            anchor_phase: if target { 1. } else { 0. },
            target,
        }
    }

    pub(super) const fn target_phase(self) -> Real {
        if self.target { 1. } else { 0. }
    }

    #[expect(
        clippy::float_cmp,
        reason = "an exact rail is the discrete settled state"
    )]
    pub(super) const fn settled_at_anchor(self) -> bool {
        self.anchor_phase == self.target_phase()
    }

    /// Durations are the validated full-scale falling and rising times.
    pub(super) fn end(self, durations: [Real; 2]) -> SpiceResult<Real> {
        let distance = (self.target_phase() - self.anchor_phase).abs();
        future(
            self.anchor_time,
            distance * durations[usize::from(self.target)],
        )
    }

    pub(super) fn value(self, durations: [Real; 2], time: Real) -> SpiceResult<Real> {
        let duration = durations[usize::from(self.target)];
        if duration == 0. || time >= self.end(durations)? {
            return Ok(self.target_phase());
        }
        let delta = (time - self.anchor_time).max(0.) / duration;
        let phase = if self.target {
            self.anchor_phase + delta
        } else {
            self.anchor_phase - delta
        };
        Ok(phase.clamp(0., 1.))
    }

    /// Reverse or start a ramp from the instantaneous phase, maintaining
    /// the directional full-scale slope instead of restarting a full-time
    /// interpolation over the remaining distance.
    pub(super) fn retarget(
        self,
        durations: [Real; 2],
        time: Real,
        target: bool,
    ) -> SpiceResult<Self> {
        let next = if durations[usize::from(target)] == 0. {
            Self::settled(time, target)
        } else {
            Self {
                anchor_time: time,
                anchor_phase: self.value(durations, time)?,
                target,
            }
        };
        next.end(durations)?;
        Ok(next)
    }
}

/// Validated directional timing supplied by the device. Receiver equality
/// and propagation-deadline equality are independent policies.
#[derive(Clone, Copy, Debug)]
pub(super) struct PhaseTiming {
    pub(super) durations: [Real; 2],
    pub(super) delays: [Real; 2],
    pub(super) commit_equal_deadline: bool,
}

impl PhaseTiming {
    fn deadline_before(self, deadline: Real, edge: Real) -> bool {
        if self.commit_equal_deadline {
            deadline <= edge
        } else {
            certainly_before(deadline, edge)
        }
    }
}

/// A pending request and its accepted output ramp. The receiver supplies
/// localized changes; this state owns inertial cancellation and slew.
#[derive(Clone, Copy, Debug)]
pub(super) struct PhaseMotion {
    pub(super) ramp: PhaseRamp,
    pub(super) requested: bool,
    pub(super) deadline: Option<Real>,
}

impl PhaseMotion {
    pub(super) const fn settled(time: Real, target: bool) -> Self {
        Self {
            ramp: PhaseRamp::settled(time, target),
            requested: target,
            deadline: None,
        }
    }

    fn moving_at(self, timing: PhaseTiming, time: Real) -> SpiceResult<bool> {
        Ok(timing.durations[usize::from(self.ramp.target)] > 0.
            && !self.ramp.settled_at_anchor()
            && !certainly_before(self.ramp.end(timing.durations)?, time))
    }

    fn start_ramp(&mut self, timing: PhaseTiming, time: Real, target: bool) -> SpiceResult<()> {
        self.ramp = self.ramp.retarget(timing.durations, time, target)?;
        self.deadline = None;
        Ok(())
    }

    /// Advance from accepted history through one localized receiver edge,
    /// if present, and every intervening propagation deadline.
    pub(super) fn advance(
        self,
        timing: PhaseTiming,
        time: Real,
        change: Option<(Real, bool)>,
    ) -> SpiceResult<Self> {
        let mut next = self;
        if let Some((edge, request)) = change {
            if let Some(deadline) = next
                .deadline
                .filter(|&deadline| timing.deadline_before(deadline, edge))
            {
                next.start_ramp(timing, deadline, next.requested)?;
            }
            next.requested = request;
            if request == next.ramp.target {
                next.deadline = None;
            } else if next.moving_at(timing, edge)? {
                next.start_ramp(timing, edge, request)?;
            } else {
                let delay = timing.delays[usize::from(request)];
                if delay == 0. {
                    next.start_ramp(timing, edge, request)?;
                } else {
                    next.deadline = Some(future(edge, delay)?);
                }
            }
        }
        if let Some(deadline) = next.deadline.filter(|&deadline| deadline <= time) {
            next.start_ramp(timing, deadline, next.requested)?;
        }
        Ok(next)
    }

    pub(super) fn value(self, timing: PhaseTiming, time: Real) -> SpiceResult<Real> {
        self.ramp.value(timing.durations, time)
    }

    pub(super) fn next_boundary(
        self,
        timing: PhaseTiming,
        time: Real,
    ) -> SpiceResult<Option<Real>> {
        let end = self.ramp.end(timing.durations)?;
        Ok(self
            .deadline
            .into_iter()
            .chain([end])
            .filter(|&event| event > time)
            .reduce(Real::min))
    }
}

// Independently rounded crossing and ramp boundary coordinates may differ
// by one representable timestamp. This is not a physical separation, and
// neither the user crossing tolerance nor breakpoint merge distance belongs
// in this decision.
fn certainly_before(boundary: Real, crossing: Real) -> bool {
    boundary.next_up() < crossing
}

pub(super) fn future(time: Real, interval: Real) -> SpiceResult<Real> {
    let end = time + interval;
    if end.is_finite() && (interval == 0. || end > time) {
        Ok(end)
    } else {
        Err(SpiceError::circuit(
            "event time is outside representable range",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn asymmetric_interrupted_ramps_preserve_directional_slopes() -> SpiceResult<()> {
        let durations = [2e-6, 1e-6];
        let rising = PhaseRamp::settled(0., false).retarget(durations, 1.005e-6, true)?;
        let falling = rising.retarget(durations, 1.405e-6, false)?;
        let reversed = falling.retarget(durations, 1.705e-6, true)?;
        assert!((falling.anchor_phase - 0.4).abs() < 1e-14);
        assert!((reversed.anchor_phase - 0.25).abs() < 1e-14);
        assert!((falling.end(durations)? - 2.205e-6).abs() < 1e-20);
        assert!((reversed.end(durations)? - 2.455e-6).abs() < 1e-20);
        assert!((reversed.value(durations, 2.205e-6)? - 0.75).abs() < 1e-14);
        assert_eq!(reversed.value(durations, 3e-6)?.to_bits(), 1_f64.to_bits());
        // Retargeting an accepted value never mutates the original trial base.
        assert!((rising.value(durations, 1.705e-6)? - 0.7).abs() < 1e-14);
        Ok(())
    }

    fn reference_phase(case: &str, time: Real) -> SpiceResult<Real> {
        let (name, port) = case
            .rsplit_once('-')
            .ok_or_else(|| SpiceError::circuit("invalid gate reference name"))?;
        let (delays, edges): ([Real; 2], &[(Real, bool)]) = match name {
            "interrupt" => (
                [0.; 2],
                &[
                    (1.005e-6, true),
                    (1.405e-6, false),
                    (1.705e-6, true),
                    (4.005e-6, false),
                ],
            ),
            "delay" => (
                [0.8e-6, 0.5e-6],
                &[
                    (1.005e-6, true),
                    (1.205e-6, false),
                    (3.005e-6, true),
                    (5.005e-6, false),
                ],
            ),
            "asymmetric" => ([0.8e-6, 0.5e-6], &[(1.005e-6, true), (3.005e-6, false)]),
            "power" if time < 1.5e-6 => {
                return Ok(if port == "bar" { 0. } else { 1. });
            }
            "power" if time >= 4.5e-6 => ([0.; 2], &[(4.5e-6, true)]),
            _ => return Err(SpiceError::circuit("invalid live gate reference sample")),
        };
        let timing = PhaseTiming {
            durations: [2e-6, 1e-6],
            delays,
            commit_equal_deadline: false,
        };
        let mut motion = PhaseMotion::settled(0., false);
        // These are receiver edges from the authored input stimulus,
        // not observed output event times.
        for &(edge, requested) in edges {
            if edge > time {
                break;
            }
            motion = motion.advance(timing, edge, Some((edge, requested)))?;
        }
        let phase = motion.advance(timing, time, None)?.value(timing, time)?;
        Ok(if port == "bar" { 1. - phase } else { phase })
    }

    #[test]
    fn inertial_and_interrupted_gate_phases_match_independent_reference() -> SpiceResult<()> {
        for row in include_str!("../../../tests/fixtures/native-phase-motion/gate-samples.csv")
            .lines()
            .skip(1)
        {
            let fields: Vec<_> = row.split(',').collect();
            let time = fields[1].parse::<Real>().unwrap();
            let expected = fields[2].parse::<Real>().unwrap();
            let actual = reference_phase(fields[0], time)?;
            // Reference timestamp uncertainty is at most 1 ps;
            // maximum directional phase slope is 1e6 per second.
            assert!((actual - expected).abs() <= 1e-6, "{row}: {actual:e}");
        }
        Ok(())
    }

    #[test]
    fn instantaneous_direction_and_unrepresentable_deadline() -> SpiceResult<()> {
        let durations = [0., 2.];
        let rising = PhaseRamp::settled(0., false).retarget(durations, 1., true)?;
        assert_eq!(rising.value(durations, 2.)?.to_bits(), 0.5_f64.to_bits());
        let falling = rising.retarget(durations, 2., false)?;
        assert!(falling.settled_at_anchor());
        assert_eq!(falling.end(durations)?.to_bits(), 2_f64.to_bits());
        assert_eq!(falling.value(durations, 2.)?.to_bits(), 0_f64.to_bits());
        assert!(
            PhaseRamp::settled(1e300, false)
                .retarget(durations, 1e300, true)
                .is_err()
        );
        Ok(())
    }
}
