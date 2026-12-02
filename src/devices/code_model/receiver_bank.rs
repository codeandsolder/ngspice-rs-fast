//! Strict differential receivers shared by physical mixed-signal devices.
use crate::devices::traits::{ConvergenceContext, TransientEventContext};
use crate::devices::{AnalysisMode, StampContext};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("receiver bank: {message}"))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Word {
    Disconnected,
    Driven(u64),
}

/// First input is power; remaining inputs are data, least significant first.
pub(super) struct ReceiverBank<'a> {
    pub(super) inputs: &'a [[NodeId; 2]],
    pub(super) initial_power: Option<bool>,
    pub(super) initial_bits: Option<&'a [Real]>,
    pub(super) tolerance: Real,
}

impl ReceiverBank<'_> {
    pub(super) const fn state_count(&self) -> usize {
        self.inputs.len() + 1
    }

    fn samples<'a>(
        &self,
        storage: &'a mut [Real; 66],
        time: Real,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<&'a [Real]> {
        let samples = &mut storage[..self.state_count()];
        samples[0] = time;
        for (sample, [p, n]) in samples[1..].iter_mut().zip(self.inputs) {
            *sample = voltage(*p) - voltage(*n);
        }
        if time < 0. || samples.iter().any(|sample| !sample.is_finite()) {
            return Err(invalid("nonfinite receiver sample or invalid time"));
        }
        Ok(samples)
    }

    fn word(&self, samples: &[Real], initial: bool) -> SpiceResult<Word> {
        if samples.len() != self.state_count() {
            return Err(invalid("invalid receiver state dimension"));
        }
        let power = if initial {
            self.initial_power.unwrap_or(samples[1] > 0.)
        } else {
            samples[1] > 0.
        };
        if !power {
            return Ok(Word::Disconnected);
        }
        let bits = if initial {
            self.initial_bits.unwrap_or_else(|| &samples[2..])
        } else {
            &samples[2..]
        };
        Ok(Word::Driven(
            bits.iter().enumerate().fold(0, |word, (bit, &sample)| {
                word | (u64::from(sample > 0.) << bit)
            }),
        ))
    }

    fn at_word(&self, samples: &[Real]) -> SpiceResult<Word> {
        self.word(samples, samples.first() == Some(&0.))
    }

    pub(super) fn crossing(&self, old: &[Real], new: &[Real]) -> SpiceResult<Option<Real>> {
        let old_word = self.at_word(old)?;
        let new_word = self.at_word(new)?;
        let (start, end) = (old[0], new[0]);
        if end <= start {
            return Ok((old_word != new_word).then_some(end));
        }
        // The explicit initial state holds only for bias; its first release
        // is an event at time zero, not an interpolated receiver crossing.
        if start == 0. && self.word(old, false)? != old_word {
            return Ok(Some(start));
        }
        if old_word == new_word {
            return Ok(None);
        }
        // A powered ladder can change its code before a later power-off.
        // While disconnected, only the power input can affect the law.
        let count = if old_word == Word::Disconnected {
            2
        } else {
            old.len()
        };
        Ok((1..count)
            .filter(|&i| (old[i] > 0.) != (new[i] > 0.))
            .map(|i| super::crossing_time((start, old[i]), (end, new[i]), 0.).unwrap_or(end))
            .reduce(Real::min))
    }

    fn step_word(&self, old: Option<&[Real]>, samples: &[Real]) -> SpiceResult<Word> {
        if let Some(old) = old
            && self.crossing(old, samples)?.is_some_and(|at| at > old[0])
        {
            // Integrate the left law until the localized physical jump.
            self.at_word(old)
        } else {
            self.at_word(samples)
        }
    }

    pub(super) fn frozen(
        &self,
        states: Option<&[Real]>,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<Word> {
        if let Some(states) = states {
            self.at_word(states)
        } else {
            self.at_word(self.samples(&mut [0.; 66], 0., voltage)?)
        }
    }
    pub(super) fn stamp_word(&self, context: &mut StampContext<'_>) -> SpiceResult<Word> {
        let time = match context.mode {
            AnalysisMode::OperatingPoint | AnalysisMode::DcSweep => 0.,
            AnalysisMode::Transient { time, .. } | AnalysisMode::Instantaneous { time } => time,
            AnalysisMode::Ac { .. } => return Err(invalid("AC requires frozen bias")),
        };
        let mut storage = [0.; 66];
        let samples = self.samples(&mut storage, time, |node| context.node_voltage(node))?;
        let mut history = [0.; 66];
        let old = if context.integration.is_some() && time > 0. {
            let history = &mut history[..self.state_count()];
            for (slot, value) in history.iter_mut().enumerate() {
                *value = context
                    .states
                    .accepted(1, slot)
                    .ok_or_else(|| invalid("missing accepted receiver state"))?;
            }
            Some(&*history)
        } else {
            None
        };
        let word = self.step_word(old, samples)?;
        if !context.states.is_empty() {
            context.states.write_prefix(samples)?;
        }
        Ok(word)
    }

    fn old<'a>(context: &'a ConvergenceContext<'_>) -> SpiceResult<Option<&'a [Real]>> {
        if context.integration.is_some() && context.time > 0. {
            Ok(Some(
                context
                    .history
                    .accepted(1)
                    .and_then(|state| state.get(context.state_range.clone()))
                    .ok_or_else(|| invalid("missing accepted receiver state"))?,
            ))
        } else {
            Ok(None)
        }
    }

    pub(super) fn converged_word(&self, context: &ConvergenceContext<'_>) -> SpiceResult<Word> {
        let mut storage = [0.; 66];
        let actual = self.samples(&mut storage, context.time, |node| context.voltage(node))?;
        self.step_word(Self::old(context)?, actual)
    }

    pub(super) fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        Ok(self.converged_word(context)? != self.step_word(Self::old(context)?, context.states)?)
    }

    pub(super) fn refine_trial(
        &self,
        context: &TransientEventContext<'_>,
        trial: &mut [Real],
    ) -> SpiceResult<Option<Real>> {
        let mut storage = [0.; 66];
        let samples = self.samples(&mut storage, context.time, |node| context.voltage(node))?;
        let start = context.accepted[0];
        let event = self.crossing(context.accepted, samples)?;
        trial.copy_from_slice(samples);
        // Once the bracket is within the specified time tolerance, commit
        // the converged right state; never interpolate the physical solution.
        if context.time - start <= self.tolerance {
            return Ok(None);
        }
        if let Some(at) = event {
            if at > start && at < context.time {
                return Ok(Some(at));
            }
            if at <= start && self.word(context.accepted, false)? != self.at_word(samples)? {
                let midpoint = start.midpoint(context.time);
                return Ok((midpoint > start && midpoint < context.time).then_some(midpoint));
            }
        }
        Ok(None)
    }
}
