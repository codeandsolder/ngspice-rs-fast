//! Branch-local pulse qualification. A pending candidate is distinct from
//! a scheduled, explicitly directional pulse symbol.

use super::{Event, EventDelta, SymbolicQueue, TimingWindow};
use crate::analysis::digital::timing::{TimingGuard, TimingRelation};
use crate::devices::code_model::{Drive, pulse_ambiguity};
use crate::primitives::{Real, SpiceError, SpiceResult};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Delivery {
    Deadline,
    Ambiguity,
}

#[derive(Clone, Debug)]
pub(super) struct Candidate {
    pub(super) from: Drive,
    pub(super) to: Drive,
    pub(super) since: TimingWindow,
    pub(super) due: TimingWindow,
}

#[derive(Clone, Debug, Default)]
pub(super) struct Runtime {
    pending: Option<Candidate>,
    tail: Option<(u64, Drive)>,
}

impl Runtime {
    pub(super) const fn idle(&self) -> bool {
        self.pending.is_none() && self.tail.is_none()
    }

    pub(super) fn tail(&self, delivered: Drive) -> Drive {
        self.tail.map_or(delivered, |(_, drive)| drive)
    }

    pub(super) fn predicate(
        &self,
        now: &TimingWindow,
        minimum: Real,
    ) -> SpiceResult<Option<TimingGuard>> {
        let Some(pending) = &self.pending else {
            return Ok(None);
        };
        // A nonzero excursion is mandatory even at a zero rejection
        // threshold. The guard compares physical separation, not a
        // rounded absolute deadline.
        Ok(Some(
            TimingGuard::separation(
                now.clone(),
                pending.since.clone(),
                TimingRelation::After,
                0.,
            )?
            .and(TimingGuard::separation(
                now.clone(),
                pending.since.clone(),
                TimingRelation::NoEarlier,
                minimum,
            )?),
        ))
    }

    pub(super) fn reverse(
        &mut self,
        driver: usize,
        now: &TimingWindow,
        delta: usize,
        qualified: bool,
        queue: &mut SymbolicQueue<Event>,
    ) -> SpiceResult<()> {
        let pending = self.pending.take().ok_or_else(|| {
            SpiceError::circuit("pulse reversal lacks pending qualification candidate")
        })?;
        queue.cancel(|event| {
            matches!(event, Event::Pulse {
            driver: prior, kind: Delivery::Deadline, ..
        } if *prior == driver)
        });
        if qualified {
            let target = pulse_ambiguity(pending.from, pending.to);
            let sequence = queue.post(
                pending.due,
                EventDelta::Propagated {
                    cause: now.clone(),
                    parent_delta: delta,
                },
                Event::Pulse {
                    driver,
                    target,
                    kind: Delivery::Ambiguity,
                },
            )?;
            self.tail = Some((sequence, target));
        }
        Ok(())
    }

    pub(super) fn start(
        &mut self,
        driver: usize,
        candidate: Candidate,
        delta: usize,
        queue: &mut SymbolicQueue<Event>,
    ) -> SpiceResult<()> {
        if self.pending.is_some() {
            return Err(SpiceError::circuit(
                "unresolved pulse qualification candidate",
            ));
        }
        queue.post(
            candidate.due.clone(),
            EventDelta::Propagated {
                cause: candidate.since.clone(),
                parent_delta: delta,
            },
            Event::Pulse {
                driver,
                target: candidate.to,
                kind: Delivery::Deadline,
            },
        )?;
        self.pending = Some(candidate);
        Ok(())
    }

    pub(super) fn deliver(&mut self, kind: Delivery, sequence: u64) -> SpiceResult<()> {
        match kind {
            Delivery::Deadline => {
                if self.pending.take().is_none() {
                    return Err(SpiceError::circuit("missing pulse qualification candidate"));
                }
                // The candidate is now a newly qualified transport
                // request. Any older scheduled ambiguity cannot survive
                // its delivery, even if its own deadline is later.
                self.tail = None;
            }
            Delivery::Ambiguity => {
                if self.tail.is_some_and(|(posted, _)| posted == sequence) {
                    self.tail = None;
                }
            }
        }
        Ok(())
    }
}
