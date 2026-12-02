//! Transactional receiver sampling and one shared complementary output phase.
use super::super::phase_ramp::{PhaseMotion, PhaseRamp, PhaseTiming};
use super::super::{Drive, GateKind, Logic, crossing_time};
use crate::primitives::{Real, SpiceError, SpiceResult};

pub(super) const MAX_INPUTS: usize = 64;
const HEADER: usize = 8;
pub(super) const MAX_SLOTS: usize = HEADER + MAX_INPUTS;

#[derive(Clone, Copy, Debug)]
pub(super) struct Sample {
    pub(super) time: Real,
    pub(super) power: Real,
    pub(super) inputs: [Real; MAX_INPUTS],
}

impl Sample {
    fn powered(&self) -> bool {
        self.power >= 0.
    }

    fn bits(&self, count: usize) -> [Drive; MAX_INPUTS] {
        let mut bits = [Drive::strong(Logic::Zero); MAX_INPUTS];
        for (drive, margin) in bits[..count].iter_mut().zip(self.inputs.iter().copied()) {
            drive.logic = if margin > 0. { Logic::One } else { Logic::Zero };
        }
        bits
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct State {
    pub(super) sample: Sample,
    pub(super) motion: PhaseMotion,
    pub(super) jump: Option<Real>,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Candidate {
    pub(super) state: State,
    pub(super) retry: Option<Real>,
}

#[derive(Clone, Copy)]
struct Edge {
    time: Real,
    // Index MAX_INPUTS is the supply receiver.
    index: usize,
    high: bool,
    retry: Option<Real>,
}

impl State {
    pub(super) const fn slots(count: usize) -> usize {
        HEADER + count
    }

    pub(super) fn initial(
        sample: &Sample,
        kind: GateKind,
        count: usize,
        initial: Option<bool>,
    ) -> Self {
        let requested =
            initial.unwrap_or_else(|| kind.evaluate(&sample.bits(count)[..count]) == Logic::One);
        Self {
            sample: *sample,
            motion: PhaseMotion::settled(sample.time, sample.powered() && requested),
            jump: None,
        }
    }

    pub(super) fn decode(values: &[Real], count: usize) -> SpiceResult<Self> {
        let values = values
            .get(..Self::slots(count))
            .ok_or_else(|| SpiceError::circuit("missing rail gate state"))?;
        let [
            time,
            power,
            anchor_time,
            anchor_phase,
            target,
            request,
            deadline,
            jump,
            ..,
        ] = *values
        else {
            return Err(SpiceError::circuit("invalid rail gate state dimension"));
        };
        if !values.iter().all(|value| value.is_finite())
            || time < 0.
            || anchor_time < 0.
            || anchor_time > time
            || !(0. ..=1.).contains(&anchor_phase)
            || !matches!(target, 0. | 1.)
            || !matches!(request, 0. | 1.)
            || !(matches!(deadline, -1.) || deadline > time)
            || !(matches!(jump, -1.) || (0. ..=time).contains(&jump))
        {
            return Err(SpiceError::circuit("invalid rail gate accepted state"));
        }
        let mut inputs = [0.; MAX_INPUTS];
        inputs[..count].copy_from_slice(&values[HEADER..]);
        Ok(Self {
            sample: Sample {
                time,
                power,
                inputs,
            },
            motion: PhaseMotion {
                ramp: PhaseRamp {
                    anchor_time,
                    anchor_phase,
                    target: matches!(target, 1.),
                },
                requested: matches!(request, 1.),
                deadline: (deadline >= 0.).then_some(deadline),
            },
            jump: (jump >= 0.).then_some(jump),
        })
    }

    pub(super) fn encode(&self, count: usize, values: &mut [Real]) {
        values[..HEADER].copy_from_slice(&[
            self.sample.time,
            self.sample.power,
            self.motion.ramp.anchor_time,
            self.motion.ramp.anchor_phase,
            Real::from(u8::from(self.motion.ramp.target)),
            Real::from(u8::from(self.motion.requested)),
            self.motion.deadline.unwrap_or(-1.),
            self.jump.unwrap_or(-1.),
        ]);
        values[HEADER..Self::slots(count)].copy_from_slice(&self.sample.inputs[..count]);
    }

    pub(super) fn phase(&self, timing: PhaseTiming, time: Real) -> SpiceResult<Option<Real>> {
        if self.sample.powered() {
            Ok(Some(self.motion.value(timing, time)?))
        } else {
            Ok(None)
        }
    }

    pub(super) fn next_boundary(&self, timing: PhaseTiming) -> SpiceResult<Option<Real>> {
        if self.sample.powered() {
            self.motion.next_boundary(timing, self.sample.time)
        } else {
            Ok(None)
        }
    }

    fn edges(
        &self,
        sample: &Sample,
        count: usize,
        tolerance: Real,
        edges: &mut [Edge; MAX_INPUTS + 1],
    ) -> usize {
        let mut len = 0;
        let mut add = |index, old, new, was_high, high| {
            if was_high != high {
                let time = crossing_time((self.sample.time, old), (sample.time, new), 0.)
                    .unwrap_or(sample.time);
                let start = self.sample.time;
                let retry = if time > start {
                    Some(time)
                } else if old.abs() > 0. && sample.time - start > tolerance {
                    let middle = start.midpoint(sample.time);
                    (middle > start && middle < sample.time).then_some(middle)
                } else {
                    None
                };
                edges[len] = Edge {
                    time,
                    index,
                    high,
                    retry,
                };
                len += 1;
            }
        };
        add(
            MAX_INPUTS,
            self.sample.power,
            sample.power,
            self.sample.powered(),
            sample.powered(),
        );
        for index in 0..count {
            let old = self.sample.inputs[index];
            let new = sample.inputs[index];
            add(index, old, new, old > 0., new > 0.);
        }
        edges[..len].sort_unstable_by(|a, b| a.time.total_cmp(&b.time));
        len
    }

    pub(super) fn advance(
        &self,
        sample: &Sample,
        timing: PhaseTiming,
        kind: GateKind,
        count: usize,
        tolerance: Real,
    ) -> SpiceResult<Candidate> {
        if sample.time < self.sample.time {
            return Err(SpiceError::circuit(
                "rail gate candidate precedes accepted history",
            ));
        }
        let mut evolution = Evolution {
            motion: self.motion,
            powered: self.sample.powered(),
            bits: self.sample.bits(count),
            timing,
            kind,
            count,
            start: self.sample.time,
            end: sample.time,
            retry: None,
            jump: None,
        };
        // Explicit initialization is a bias override, not a held logic input.
        evolution.apply_request(self.sample.time)?;
        let mut edges = [Edge {
            time: 0.,
            index: 0,
            high: false,
            retry: None,
        }; MAX_INPUTS + 1];
        let len = self.edges(sample, count, tolerance, &mut edges);
        let mut groups = edges[..len].chunk_by(|a, b| a.time.to_bits() == b.time.to_bits());
        for group in &mut groups {
            evolution.apply_edges(group)?;
        }
        evolution.advance_motion(sample.time, None)?;
        Ok(Candidate {
            state: Self {
                sample: *sample,
                motion: evolution.motion,
                jump: evolution.jump,
            },
            retry: evolution.retry,
        })
    }
}

struct Evolution {
    motion: PhaseMotion,
    powered: bool,
    bits: [Drive; MAX_INPUTS],
    timing: PhaseTiming,
    kind: GateKind,
    count: usize,
    start: Real,
    end: Real,
    retry: Option<Real>,
    jump: Option<Real>,
}

impl Evolution {
    fn record_boundary(&mut self, time: Real) {
        if time > self.start && time < self.end {
            self.retry = Some(self.retry.map_or(time, |old| old.min(time)));
        }
    }

    fn record_jump(&mut self, time: Real) {
        self.record_boundary(time);
        self.jump = Some(self.jump.map_or(time, |old| old.min(time)));
    }

    fn advance_motion(&mut self, time: Real, change: Option<(Real, bool)>) -> SpiceResult<()> {
        if !self.powered {
            return Ok(());
        }
        let old = self.motion;
        if let Some(boundary) = old.next_boundary(self.timing, self.start)?
            && boundary <= time
        {
            self.record_boundary(boundary);
        }
        self.motion = old.advance(self.timing, time, change)?;
        let ramp = self.motion.ramp;
        if ramp.anchor_time >= self.start
            && ramp.target != old.ramp.target
            && self.timing.durations[usize::from(ramp.target)] == 0.
        {
            self.record_jump(ramp.anchor_time);
        }
        Ok(())
    }

    fn apply_request(&mut self, time: Real) -> SpiceResult<()> {
        let request = self.kind.evaluate(&self.bits[..self.count]) == Logic::One;
        let change = (request != self.motion.requested).then_some((time, request));
        self.advance_motion(time, change)
    }

    fn apply_edges(&mut self, edges: &[Edge]) -> SpiceResult<()> {
        let time = edges[0].time;
        for edge in edges {
            if let Some(retry) = edge.retry {
                self.record_boundary(retry);
            }
        }
        let was_powered = self.powered;
        for edge in edges {
            if edge.index == MAX_INPUTS {
                self.powered = edge.high;
            } else {
                self.bits[edge.index].logic = if edge.high { Logic::One } else { Logic::Zero };
            }
        }
        if was_powered != self.powered {
            self.record_jump(time);
            self.motion = PhaseMotion::settled(time, false);
        }
        self.apply_request(time)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TIMING: PhaseTiming = PhaseTiming {
        durations: [2., 1.],
        delays: [0., 0.],
        commit_equal_deadline: false,
    };

    fn sample(time: Real, power: Real, first: Real, second: Real) -> Sample {
        let mut inputs = [0.; MAX_INPUTS];
        inputs[..2].copy_from_slice(&[first, second]);
        Sample {
            time,
            power,
            inputs,
        }
    }

    #[test]
    fn all_receiver_crossings_are_retained_even_when_endpoint_logic_matches() -> SpiceResult<()> {
        let old = State::initial(&sample(0., 1., 1., -3.), GateKind::And, 2, None);
        // The second input rises at t=3, the first falls at t=4. An
        // endpoint-only AND test would miss the whole intervening pulse.
        let candidate = old.advance(&sample(6., 1., -0.5, 3.), TIMING, GateKind::And, 2, 0.)?;
        assert_eq!(candidate.retry, Some(3.));
        assert_eq!(
            candidate.state.motion.ramp.anchor_time.to_bits(),
            4_f64.to_bits()
        );
        assert_eq!(
            candidate.state.motion.ramp.anchor_phase.to_bits(),
            1_f64.to_bits()
        );
        assert_eq!(candidate.state.phase(TIMING, 6.)?, Some(0.));
        // Re-evaluating the original state with another trial does not
        // inherit the rejected pulse.
        let other = old.advance(&sample(6., 1., 1., -3.), TIMING, GateKind::And, 2, 0.)?;
        assert_eq!(other.retry, None);
        assert_eq!(other.state.phase(TIMING, 6.)?, Some(0.));
        assert_eq!(old.phase(TIMING, 0.)?, Some(0.));
        Ok(())
    }

    #[test]
    fn simultaneous_edges_are_atomic_and_undervoltage_resets_motion() -> SpiceResult<()> {
        let old = State::initial(&sample(0., 1., 1., -1.), GateKind::ExactlyOne, 2, None);
        let exchanged = old.advance(
            &sample(2., 1., -1., 1.),
            TIMING,
            GateKind::ExactlyOne,
            2,
            0.,
        )?;
        assert_eq!(exchanged.retry, Some(1.));
        assert_eq!(exchanged.state.phase(TIMING, 2.)?, Some(1.));
        assert_eq!(exchanged.state.jump, None);
        let off = exchanged.state.advance(
            &sample(4., -1., -1., 1.),
            TIMING,
            GateKind::ExactlyOne,
            2,
            0.,
        )?;
        assert_eq!(off.retry, Some(3.));
        assert_eq!(off.state.jump, Some(3.));
        assert_eq!(off.state.phase(TIMING, 4.)?, None);
        let on = off.state.advance(
            &sample(6., 1., -1., 1.),
            TIMING,
            GateKind::ExactlyOne,
            2,
            0.,
        )?;
        assert_eq!(on.state.jump, Some(5.));
        assert_eq!(on.state.phase(TIMING, 5.5)?, Some(0.5));
        assert_eq!(on.state.phase(TIMING, 6.)?, Some(1.));
        let mut values = [0.; MAX_SLOTS + 4];
        values[State::slots(2)..].fill(42.);
        on.state.encode(2, &mut values);
        assert!(
            values[State::slots(2)..]
                .iter()
                .all(|v| v.to_bits() == 42_f64.to_bits())
        );
        let restored = State::decode(&values, 2)?;
        assert_eq!(restored.phase(TIMING, 5.5)?, Some(0.5));
        assert_eq!(restored.jump, Some(5.));
        Ok(())
    }
}
