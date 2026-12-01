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
