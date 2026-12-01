//! Directional exact and bounded propagation laws.

use super::{Delays, Drive, Logic, PropagationLoad, Strength};
use crate::analysis::digital::timing::DelayWindow;
use crate::primitives::SpiceResult;

/// Directional inclusive propagation intervals.
#[derive(Clone, Copy, Debug)]
pub struct WindowDelays(WindowDelayLaw);

#[derive(Clone, Copy, Debug)]
enum WindowDelayLaw {
    Exact(Delays),
    Bounded {
        rise: DelayWindow,
        fall: DelayWindow,
        impedance: Option<[DelayWindow; 4]>,
    },
}

impl WindowDelays {
    /// Binary rise and fall intervals.
    #[must_use = "the intervals define the propagation law"]
    pub const fn binary(rise: DelayWindow, fall: DelayWindow) -> Self {
        Self(WindowDelayLaw::Bounded {
            rise,
            fall,
            impedance: None,
        })
    }

    /// LH, HL, LZ, HZ, ZL, ZH intervals.
    #[must_use = "the intervals define the directional propagation law"]
    pub const fn paths(paths: [DelayWindow; 6]) -> Self {
        let [rise, fall, lz, hz, zl, zh] = paths;
        Self(WindowDelayLaw::Bounded {
            rise,
            fall,
            impedance: Some([lz, hz, zl, zh]),
        })
    }

    /// Transport an upstream arrival using the declared scalar propagation
    /// law, including its exact unknown-state and impedance selection.
    pub(super) const fn exact(delays: Delays) -> Self {
        Self(WindowDelayLaw::Exact(delays))
    }

    fn envelope(a: DelayWindow, b: DelayWindow) -> SpiceResult<DelayWindow> {
        DelayWindow::new(
            a.bounds().minimum().min(b.bounds().minimum()),
            a.bounds().maximum().max(b.bounds().maximum()),
        )?
        .with_grid(a.grid().filter(|grid| Some(*grid) == b.grid()))
    }

    pub(super) fn transition(self, from: Drive, to: Drive) -> SpiceResult<DelayWindow> {
        let (rise, fall, impedance) = match self.0 {
            WindowDelayLaw::Exact(delays) => {
                let d = delays.transition(from, to);
                return DelayWindow::new(d, d)?.with_grid(delays.grid());
            }
            WindowDelayLaw::Bounded {
                rise,
                fall,
                impedance,
            } => (rise, fall, impedance),
        };
        if let Some([lz, hz, zl, zh]) = impedance {
            match (
                from.strength == Strength::HIGH_IMPEDANCE,
                to.strength == Strength::HIGH_IMPEDANCE,
            ) {
                (true, true) => return DelayWindow::new(0., 0.),
                (false, true) => {
                    return match from.logic {
                        Logic::Zero => Ok(lz),
                        Logic::One => Ok(hz),
                        _ => Self::envelope(lz, hz),
                    };
                }
                (true, false) => {
                    return match to.logic {
                        Logic::Zero => Ok(zl),
                        Logic::One => Ok(zh),
                        _ => Self::envelope(zl, zh),
                    };
                }
                _ => {}
            }
        }
        match to.logic {
            Logic::One => Ok(rise),
            Logic::Zero => Ok(fall),
            _ => match from.logic {
                Logic::Zero => Ok(rise),
                Logic::One => Ok(fall),
                _ => Self::envelope(rise, fall),
            },
        }
    }

    pub(super) fn with_load(self, load: PropagationLoad) -> SpiceResult<Self> {
        let (rise, fall, impedance) = match self.0 {
            WindowDelayLaw::Exact(delays) => return Ok(Self::exact(delays.with_load(load)?)),
            WindowDelayLaw::Bounded {
                rise,
                fall,
                impedance,
            } => (rise, fall, impedance),
        };
        let add = |window: DelayWindow, target: usize| {
            let b = window.bounds();
            let endpoint = |value| load.endpoint(value, target);
            DelayWindow::new(endpoint(b.minimum()), endpoint(b.maximum()))?.with_grid(load.grid()?)
        };
        let rise = add(rise, 1)?;
        let fall = add(fall, 0)?;
        let impedance = impedance
            .map(|[lz, hz, zl, zh]| -> SpiceResult<_> {
                Ok([add(lz, 2)?, add(hz, 2)?, add(zl, 0)?, add(zh, 1)?])
            })
            .transpose()?;
        Ok(Self(WindowDelayLaw::Bounded {
            rise,
            fall,
            impedance,
        }))
    }
}

/// Per-cause propagation intervals. Omitted paths inherit the primary
/// table or the corresponding explicitly declared exact path.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct WindowPaths {
    pub(super) gate: Option<WindowDelays>,
    pub(super) preset: Option<WindowDelays>,
    pub(super) clear: Option<WindowDelays>,
}

impl WindowPaths {
    pub(super) const fn any(self) -> bool {
        self.gate.is_some() || self.preset.is_some() || self.clear.is_some()
    }

    pub(super) fn with_load(self, load: PropagationLoad) -> SpiceResult<Self> {
        let apply = |path: Option<WindowDelays>| path.map(|d| d.with_load(load)).transpose();
        Ok(Self {
            gate: apply(self.gate)?,
            preset: apply(self.preset)?,
            clear: apply(self.clear)?,
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_quantizes_nominal_and_loading_independently_for_each_path() -> SpiceResult<()> {
        let load = PropagationLoad {
            extra: [0.51, 0.49, 1.5],
            frequency: Some(1.),
        };
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let z = Drive::default();
        let scalar = Delays::paths([0.5, 1.5, 2.5, 3.5, 4.5, 5.5])?.with_load(load)?;
        let exact =
            WindowDelays::exact(Delays::paths([0.5, 1.5, 2.5, 3.5, 4.5, 5.5])?).with_load(load)?;
        let expected = [
            (low, high, 0.),
            (high, low, 3.),
            (low, z, 4.),
            (high, z, 6.),
            (z, low, 5.),
            (z, high, 6.),
        ];
        for (from, to, delay) in expected {
            assert_eq!(scalar.transition(from, to), delay);
            let bounds = exact.transition(from, to)?.bounds();
            assert_eq!((bounds.minimum(), bounds.maximum()), (delay, delay));
        }
        let bounded =
            WindowDelays::binary(DelayWindow::new(0.49, 0.51)?, DelayWindow::new(1.49, 1.51)?)
                .with_load(PropagationLoad {
                    extra: [0.51; 3],
                    frequency: Some(1.),
                })?;
        let rise = bounded.transition(low, high)?.bounds();
        let fall = bounded.transition(high, low)?.bounds();
        assert_eq!((rise.minimum(), rise.maximum()), (0., 2.));
        assert_eq!((fall.minimum(), fall.maximum()), (2., 3.));
        Ok(())
    }

    #[test]
    fn exact_window_paths_preserve_scalar_selection_for_every_drive_pair() -> SpiceResult<()> {
        // In particular, actual X->Z and Z->X select the later scalar
        // impedance path, not a new bounded interval.
        let drives = [
            Drive::strong(Logic::Zero),
            Drive::strong(Logic::One),
            Drive::strong(Logic::Unknown),
            Drive::strong(Logic::Rising),
            Drive::strong(Logic::Falling),
            Drive::default(),
        ];
        for scalar in [
            Delays::new(1., 2.)?,
            Delays::paths([1., 2., 3., 4., 5., 6.])?,
        ] {
            let loaded = scalar.with_load(PropagationLoad {
                extra: [0.25, 0.5, 0.75],
                frequency: None,
            })?;
            let windows = WindowDelays::exact(scalar).with_load(PropagationLoad {
                extra: [0.25, 0.5, 0.75],
                frequency: None,
            })?;
            for from in drives {
                for to in drives {
                    let bounds = windows.transition(from, to)?.bounds();
                    let expected = loaded.transition(from, to);
                    assert_eq!((bounds.minimum(), bounds.maximum()), (expected, expected));
                }
            }
        }
        Ok(())
    }
}
