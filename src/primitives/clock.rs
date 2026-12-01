//! Canonical binary64 projection of an integer physical-clock lattice.

use super::{Real, SpiceError, SpiceResult};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ClockGrid {
    frequency: Real,
}

impl ClockGrid {
    // Below 2^52, adjacent integer clock ticks remain distinguishable
    // when projected onto binary64 time.
    pub(crate) const TICK_LIMIT: Real = 4_503_599_627_370_496.;

    pub(crate) fn new(frequency: Real) -> SpiceResult<Self> {
        if !frequency.is_finite() || frequency <= 0. || !frequency.recip().is_finite() {
            return Err(SpiceError::circuit("invalid physical clock frequency"));
        }
        Ok(Self { frequency })
    }

    pub(crate) const fn frequency(self) -> Real {
        self.frequency
    }

    fn valid_tick(tick: Real) -> bool {
        (0. ..Self::TICK_LIMIT).contains(&tick) && tick.trunc().to_bits() == tick.to_bits()
    }

    pub(crate) fn time(self, tick: Real) -> SpiceResult<Real> {
        let time = tick / self.frequency;
        if !Self::valid_tick(tick) || !time.is_finite() {
            return Err(SpiceError::circuit(
                "physical clock tick outside representable range",
            ));
        }
        Ok(time)
    }

    /// Recognize only an exact canonical lattice point. No tolerance
    /// coalesces off-grid events with a nearby physical clock tick.
    fn tick(self, time: Real) -> Option<Real> {
        if time == 0. {
            return Some(0.);
        }
        let estimate = (time * self.frequency).round_ties_even();
        [estimate, estimate - 1., estimate + 1.]
            .into_iter()
            .find(|&tick| {
                Self::valid_tick(tick) && (tick / self.frequency).to_bits() == time.to_bits()
            })
    }

    pub(crate) fn validate_duration(self, duration: Real) -> SpiceResult<()> {
        self.tick(duration).map(|_| ()).ok_or_else(|| {
            SpiceError::circuit("quantized propagation interval outside representable clock range")
        })
    }

    /// A sampled event plus an integer number of ticks is another
    /// canonical sample. Continuous off-grid event origins retain their
    /// physical time rather than being rounded onto the lattice.
    pub(crate) fn deadline(self, at: Real, duration: Real) -> SpiceResult<Real> {
        let ticks = self.tick(duration).ok_or_else(|| {
            SpiceError::circuit("quantized propagation interval outside representable clock range")
        })?;
        let deadline = self
            .tick(at)
            .map_or_else(|| Ok(at + duration), |tick| self.time(tick + ticks))?;
        checked_deadline(at, duration, deadline)
    }

    /// Advance a continuous physical duration from a clocked event. Integral
    /// durations retain their canonical lattice identity; other durations are
    /// not quantized, and the sum is rounded only after adding to the exact
    /// clock coordinate.
    pub(crate) fn continuous_deadline(self, at: Real, duration: Real) -> SpiceResult<Real> {
        let deadline = match (self.tick(at), self.tick(duration)) {
            (Some(tick), Some(ticks)) => self.time(tick + ticks)?,
            (Some(tick), None) => super::rounded_product_ratio(
                [(tick, 1., false), (duration, self.frequency, false)],
                [(self.frequency, false)],
            ),
            (None, _) => at + duration,
        };
        checked_deadline(at, duration, deadline)
    }
}

pub(crate) fn checked_deadline(at: Real, duration: Real, deadline: Real) -> SpiceResult<Real> {
    if !deadline.is_finite() || (duration > 0. && deadline <= at) {
        return Err(SpiceError::circuit(
            "propagation deadline outside representable time range",
        ));
    }
    Ok(deadline)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn continuous_slew_preserves_integral_and_fractional_clock_durations() -> SpiceResult<()> {
        let grid = ClockGrid::new(1e9)?;
        let at = grid.time(15.)?;
        assert_eq!(
            grid.continuous_deadline(at, 1e-9)?.to_bits(),
            grid.time(16.)?.to_bits()
        );
        assert_eq!(
            grid.continuous_deadline(at, 0.125e-9)?.to_bits(),
            (15.125e-9_f64).to_bits()
        );
        let off_grid = at.next_up();
        assert_eq!(
            grid.continuous_deadline(off_grid, 1e-9)?.to_bits(),
            (off_grid + 1e-9).to_bits()
        );
        Ok(())
    }

    #[test]
    fn exact_clock_paths_reconverge_without_snapping_continuous_events() -> SpiceResult<()> {
        for frequency in [1e9, 7.3e6, 3e9] {
            let grid = ClockGrid::new(frequency)?;
            for start in [1., 14., 15., 37., 10_000.] {
                let at = grid.time(start)?;
                for (a, b) in [(1., 4.), (3., 7.), (123., 127.)] {
                    let first = grid.deadline(at, grid.time(a)?)?;
                    let second = grid.deadline(first, grid.time(b)?)?;
                    assert_eq!(second.to_bits(), grid.time(start + a + b)?.to_bits());
                    assert_eq!(
                        second.to_bits(),
                        grid.deadline(at, grid.time(a + b)?)?.to_bits()
                    );
                }
            }
            let at = grid.time(37.)?.next_up();
            let duration = grid.time(2.)?;
            assert_eq!(
                grid.deadline(at, duration)?.to_bits(),
                (at + duration).to_bits()
            );
            assert!(
                grid.deadline(grid.time(ClockGrid::TICK_LIMIT - 1.)?, duration)
                    .is_err()
            );
        }
        Ok(())
    }
}
