//! Transactional, time-ordered binary physical transitions.
use crate::primitives::{Real, SpiceResult};
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(in crate::devices) struct BinaryEvent {
    pub(in crate::devices) time: Real,
    pub(in crate::devices) target: bool,
}

/// Variable-length immutable-on-share event history. Only a disposable
/// candidate is mutated, and only accepted publication advances the queue.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BinaryEventQueue(Option<Arc<VecDeque<BinaryEvent>>>);

impl BinaryEventQueue {
    pub(in crate::devices) fn first(&self) -> Option<BinaryEvent> {
        self.0.as_deref()?.front().copied()
    }

    pub(in crate::devices) fn schedule(&mut self, time: Real, target: bool) -> SpiceResult<()> {
        if !time.is_finite() || time < 0. {
            return Err(super::state_error("invalid pending binary event time"));
        }
        let events = Arc::make_mut(self.0.get_or_insert_with(Arc::default));
        // Equal deadlines are ordered by the original receiver edge order.
        // Direction-dependent delays can otherwise reorder output edges.
        let index = events.partition_point(|event| event.time <= time);
        events.insert(index, BinaryEvent { time, target });
        Ok(())
    }

    pub(in crate::devices) fn pop_due(&mut self, time: Real) -> Option<BinaryEvent> {
        if self.first()?.time > time {
            return None;
        }
        let events = Arc::make_mut(self.0.as_mut()?);
        let event = events.pop_front();
        if events.is_empty() {
            self.0 = None;
        }
        event
    }

    fn shares_storage(&self, other: &Self) -> bool {
        match (&self.0, &other.0) {
            (None, None) => true,
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        }
    }
}

/// Sparse lookup by the first slot of a nonempty finalized device window.
/// No allocation or clone of queue contents for analog-only or unchanged
/// event histories, including ordinary Newton iterations.
#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct PendingEvents(Option<Arc<BTreeMap<usize, BinaryEventQueue>>>);

impl PendingEvents {
    pub(super) const fn empty() -> Self {
        Self(None)
    }

    pub(super) fn get(&self, offset: usize) -> BinaryEventQueue {
        self.0
            .as_deref()
            .and_then(|queues| queues.get(&offset))
            .cloned()
            .unwrap_or_default()
    }

    pub(super) fn set(&mut self, offset: usize, queue: BinaryEventQueue) {
        if self.get(offset).shares_storage(&queue) {
            return;
        }
        if queue.first().is_none() {
            if let Some(queues) = &mut self.0 {
                let queues = Arc::make_mut(queues);
                queues.remove(&offset);
                if queues.is_empty() {
                    self.0 = None;
                }
            }
        } else {
            Arc::make_mut(self.0.get_or_insert_with(Arc::default)).insert(offset, queue);
        }
    }
}
