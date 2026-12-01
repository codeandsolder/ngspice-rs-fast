//! Typed causal arrivals at the event queue boundary.

use super::TimingWindow;
use crate::devices::code_model::{Drive, Logic};
use crate::primitives::{SpiceError, SpiceResult};

/// One guaranteed transition whose physical time is bounded by an
/// expression, evaluated jointly with every other causal arrival.
#[derive(Clone, Debug)]
pub struct Arrival {
    window: TimingWindow,
    from: Drive,
    to: Drive,
}

impl Arrival {
    /// Construct a transition between stable drives.
    ///
    /// # Errors
    /// An endpoint is itself a directional phase, or the drives agree.
    pub fn new(from: Drive, to: Drive, window: TimingWindow) -> SpiceResult<Self> {
        if from == to
            || [from, to]
                .iter()
                .any(|d| matches!(d.logic, Logic::Rising | Logic::Falling))
        {
            return Err(SpiceError::circuit("invalid causal transition endpoints"));
        }
        Ok(Self { window, from, to })
    }

    /// The pre-transition drive.
    #[must_use = "the endpoint describes the drive before the arrival"]
    pub const fn from(&self) -> Drive {
        self.from
    }

    /// The post-transition drive.
    #[must_use = "the endpoint describes the drive after the arrival"]
    pub const fn to(&self) -> Drive {
        self.to
    }

    /// The complete causal arrival expression.
    #[must_use = "the expression retains shared uncertainty origins"]
    pub const fn window(&self) -> &TimingWindow {
        &self.window
    }
}
