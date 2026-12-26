//! Electrical realization of a digital drive. A grouped electrical table
//! is explicit, never an implicit strength-to-resistance conversion.

use super::{ConductanceConfig, Drive, Logic, OutputRamp, RampLaw, Strength};
use crate::primitives::{ClockGrid, Real, SpiceError, SpiceResult, checked_deadline};
use std::sync::Arc;

const RANKS: usize = Strength::STRONG.rank() as usize;
const LEVELS: usize = 5;

#[derive(Clone, Debug)]
pub(super) enum DriveTable {
    Grouped {
        values: [Real; 7],
        phases: Option<[Real; 4]>,
    },
    Ranked(Arc<[Real]>),
    States {
        values: [Option<Real>; 6],
        initial: Option<usize>,
    },
}

const fn state_index(drive: Drive) -> usize {
    if drive.strength.rank() == 0 {
        LEVELS
    } else {
        drive.logic.index()
    }
}

impl DriveTable {
    fn target(&self, drive: Drive) -> SpiceResult<Real> {
        let rank = usize::from(drive.strength.rank());
        let logic = drive.logic;
        match self {
            Self::States { values, .. } => values[state_index(drive)].ok_or_else(|| {
                SpiceError::circuit(format!("unmodeled electrical drive state {drive:?}"))
            }),
            Self::Ranked(values) => Ok(values[if rank == 0 {
                0
            } else {
                1 + (rank - 1) * LEVELS + logic.index()
            }]),
            Self::Grouped { values, phases } => {
                if rank == 0 {
                    return Ok(values[6]);
                }
                let resistive = drive.strength != Strength::STRONG;
                if matches!(logic, Logic::Rising | Logic::Falling) {
                    let phases = phases.ok_or_else(|| SpiceError::circuit(
                        "directional timing ambiguity requires explicit R/F conductance entries"
                    ))?;
                    return Ok(
                        phases[usize::from(resistive) * 2 + usize::from(logic == Logic::Falling)]
                    );
                }
                Ok(values[usize::from(resistive) * 3 + logic.index()])
            }
        }
    }

    fn finite_resistances(&self) -> bool {
        let valid = |g: &Real| *g > 0. && g.recip().is_finite() && g.recip() > 0.;
        match self {
            Self::Grouped { values, phases } => {
                values.iter().all(valid) && phases.as_ref().is_none_or(|p| p.iter().all(valid))
            }
            Self::Ranked(values) => values.iter().all(valid),
            Self::States { values, .. } => values.iter().flatten().all(valid),
        }
    }

    fn initial_guess(&self, drive: Drive) -> SpiceResult<Real> {
        if let Self::States { values, initial } = self {
            // Before digital bias settlement the net may not have a
            // modeled state. This is only a numerical starting guess;
            // the converged time-zero drive is validated separately.
            return initial
                .and_then(|index| values[index])
                .or_else(|| values[state_index(drive)])
                .or_else(|| values.iter().flatten().copied().next())
                .ok_or_else(|| SpiceError::circuit("empty electrical state table"));
        }
        self.target(drive)
    }
}

/// Explicit interpolation in resistance or in its logarithm.
#[derive(Clone, Copy, Debug)]
pub(super) enum ResistanceLaw {
    NormalizedExponential { shape: Real },
    Geometric,
}

impl ResistanceLaw {
    pub(super) fn value(self, from: Real, to: Real, u: Real) -> Real {
        match self {
            Self::NormalizedExponential { shape } => resistance_value(from, to, u, shape),
            Self::Geometric => geometric_value(from, to, u),
        }
    }
}

/// Destination-specific duration and explicitly selected interpolation law.
/// Both are supplied by the source binding.
#[derive(Clone, Copy, Debug)]
pub(super) struct ResistanceSlew {
    duration: [Real; 6],
    law: ResistanceLaw,
    clock: Option<ClockGrid>,
}

impl ResistanceSlew {
    pub(super) fn new(
        duration: [Real; 6],
        law: ResistanceLaw,
        clock: Option<ClockGrid>,
    ) -> SpiceResult<Self> {
        if duration.iter().any(|d| !d.is_finite() || *d < 0.)
            || matches!(law, ResistanceLaw::NormalizedExponential { shape } if !shape.is_finite() || shape <= 0.)
        {
            return Err(SpiceError::circuit(
                "invalid resistance slew duration or exponential shape",
            ));
        }
        Ok(Self {
            duration,
            law,
            clock,
        })
    }

    fn duration(self, drive: Drive) -> Real {
        self.duration[if drive.strength == Strength::HIGH_IMPEDANCE {
            LEVELS
        } else {
            drive.logic.index()
        }]
    }
}

impl ConductanceConfig {
    pub(super) fn new(
        values: &[Real],
        ranked: bool,
        slew: Option<ResistanceSlew>,
    ) -> SpiceResult<Self> {
        if values.iter().any(|value| !value.is_finite() || *value < 0.) {
            return Err(SpiceError::circuit("invalid digital output conductance"));
        }
        let table = if ranked {
            if values.len() != 1 + RANKS * LEVELS {
                return Err(SpiceError::circuit(format!(
                    "ranked conductance table requires {} entries",
                    1 + RANKS * LEVELS
                )));
            }
            DriveTable::Ranked(values.into())
        } else {
            let (values, phases) = match values {
                base if base.len() == 7 => (
                    base.try_into()
                        .map_err(|_| SpiceError::circuit("invalid base conductance table"))?,
                    None,
                ),
                [base @ .., strong_rise, strong_fall, weak_rise, weak_fall] if base.len() == 7 => (
                    base.try_into()
                        .map_err(|_| SpiceError::circuit("invalid base conductance table"))?,
                    Some([*strong_rise, *strong_fall, *weak_rise, *weak_fall]),
                ),
                _ => {
                    return Err(SpiceError::circuit(
                        "logic conductance table requires seven or eleven entries",
                    ));
                }
            };
            DriveTable::Grouped { values, phases }
        };
        Self::from_table(table, slew)
    }

    pub(super) fn new_states(
        entries: &[(usize, Real)],
        initial: Option<usize>,
        slew: Option<ResistanceSlew>,
    ) -> SpiceResult<Self> {
        let mut values = [None; 6];
        for &(state, value) in entries {
            let slot = values
                .get_mut(state)
                .ok_or_else(|| SpiceError::circuit("invalid electrical state index"))?;
            if !value.is_finite() || value < 0. || slot.replace(value).is_some() {
                return Err(SpiceError::circuit(
                    "invalid or duplicate electrical state conductance",
                ));
            }
        }
        if entries.is_empty()
            || initial.is_some_and(|state| values.get(state).is_none_or(Option::is_none))
        {
            return Err(SpiceError::circuit(
                "empty table or unmodeled initial electrical state",
            ));
        }
        Self::from_table(DriveTable::States { values, initial }, slew)
    }

    fn from_table(table: DriveTable, slew: Option<ResistanceSlew>) -> SpiceResult<Self> {
        if slew.is_some_and(|s| s.duration.iter().any(|&d| d > 0.)) && !table.finite_resistances() {
            return Err(SpiceError::circuit(
                "resistance slew requires finite positive resistance at every declared state",
            ));
        }
        Ok(Self {
            table,
            inverted: false,
            slew,
        })
    }

    pub(super) const fn with_inversion(mut self, inverted: bool) -> Self {
        self.inverted = inverted;
        self
    }

    const fn physical_drive(&self, drive: Drive) -> Drive {
        if self.inverted {
            Drive {
                logic: drive.logic.invert(),
                ..drive
            }
        } else {
            drive
        }
    }

    pub(super) fn target(&self, drive: Drive) -> SpiceResult<Real> {
        self.table.target(self.physical_drive(drive))
    }

    pub(super) fn initial_guess(&self, drive: Drive) -> SpiceResult<Real> {
        self.table.initial_guess(self.physical_drive(drive))
    }

    pub(super) fn initial_output(
        &self,
        drive: Drive,
        previous: OutputRamp,
    ) -> SpiceResult<OutputRamp> {
        let drive = self.physical_drive(drive);
        match &self.table {
            DriveTable::States {
                values,
                initial: Some(index),
            } => {
                let target = values[*index]
                    .ok_or_else(|| SpiceError::circuit("unmodeled initial electrical state"))?;
                Ok(OutputRamp {
                    held_state: Some(state_index(drive)),
                    ..OutputRamp::initial(target)
                })
            }
            DriveTable::States {
                values,
                initial: None,
            } => Ok(values[state_index(drive)].map_or(previous, OutputRamp::initial)),
            _ => self.table.target(drive).map(OutputRamp::initial),
        }
    }

    pub(super) fn validate_initial(&self, drive: Drive) -> SpiceResult<()> {
        if matches!(self.table, DriveTable::States { initial: None, .. }) {
            self.target(drive)?;
        }
        Ok(())
    }

    pub(super) fn retarget(
        &self,
        mut ramp: OutputRamp,
        time: Real,
        drive: Drive,
    ) -> SpiceResult<OutputRamp> {
        let drive = self.physical_drive(drive);
        if ramp.held_state == Some(state_index(drive)) {
            return Ok(ramp);
        }
        ramp.held_state = None;
        let target = self.table.target(drive)?;
        if ramp.target.to_bits() == target.to_bits() {
            return Ok(ramp);
        }
        let Some(slew) = self.slew else {
            return Ok(OutputRamp::initial(target));
        };
        let duration = slew.duration(drive);
        if duration == 0. {
            return Ok(OutputRamp::initial(target));
        }
        let end = slew.clock.map_or_else(
            || checked_deadline(time, duration, time + duration),
            |clock| clock.continuous_deadline(time, duration),
        )?;
        let from = ramp.value(time);
        Ok(OutputRamp {
            start: time,
            end,
            from,
            target,
            law: RampLaw::Resistance(slew.law),
            held_state: None,
        })
    }
}

/// Normalize an exponential change in resistance over the declared
/// interval. Use both weights directly to avoid subtracting nearly
/// equal resistances near either endpoint.
fn resistance_value(from: Real, to: Real, u: Real, shape: Real) -> Real {
    let relative_exp = |x: Real| if x == 0. { 1. } else { -(-x).exp_m1() / x };
    let x = shape * u;
    let y = shape * (1. - u);
    let normalization = relative_exp(shape);
    let r0 = from.recip();
    let r1 = to.recip();
    let w1 = (u * relative_exp(x)) / normalization;
    let w0_unscaled = ((1. - u) * relative_exp(y)) / normalization;
    let decay = (-x).exp();
    // A subnormal decay may lose a material contribution when the
    // starting resistance is very large. Evaluate that product in
    // the logarithmic domain only when necessary.
    let first = if decay < Real::MIN_POSITIVE && w0_unscaled > 0. {
        (r0.ln() + w0_unscaled.ln() - x).exp()
    } else {
        r0 * (w0_unscaled * decay)
    };
    let r = r1.mul_add(w1, first);
    r.clamp(r0.min(r1), r0.max(r1)).recip()
}

/// A constant logarithmic resistance slope is also a constant logarithmic
/// conductance slope with the opposite sign. Avoid forming an overflowing
/// endpoint ratio, including when a transition spans the full finite range.
fn geometric_value(from: Real, to: Real, u: Real) -> Real {
    let ratio = to / from;
    let value = if ratio.is_normal() {
        from * (u * ratio.ln()).exp()
    } else {
        u.mul_add(to.ln(), (1. - u) * from.ln()).exp()
    };
    value.clamp(from.min(to), from.max(to))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn state_table_preserves_absence_and_bias_override_until_label_changes() -> SpiceResult<()> {
        let states = [(0, 0.1), (1, 0.001), (2, 0.01)];
        let low = Drive::strong(Logic::Zero);
        let high = Drive::strong(Logic::One);
        let unknown = Drive::strong(Logic::Unknown);
        let weak_low = Drive {
            logic: Logic::Zero,
            strength: Strength::from_rank(17)?,
        };
        let absent = Drive::strong(Logic::Falling);
        let config = ConductanceConfig::new_states(&states, None, None)?;
        assert_eq!(config.target(low)?, 0.1);
        assert_eq!(config.target(weak_low)?, 0.1);
        assert!(config.target(absent).is_err());
        assert!(config.target(Drive::default()).is_err());
        assert_eq!(config.initial_guess(Drive::default())?, 0.1);
        assert!(config.validate_initial(Drive::default()).is_err());
        let guess = OutputRamp::initial(config.initial_guess(Drive::default())?);
        assert!(config.initial_output(absent, guess)?.same_request(guess));
        let config = ConductanceConfig::new_states(&states, Some(1), None)?;
        let guess = OutputRamp::initial(config.initial_guess(Drive::default())?);
        let initial = config.initial_output(low, guess)?;
        assert_eq!(initial.value(0.), 0.001);
        assert!(
            config
                .retarget(initial, 1., weak_low)?
                .same_request(initial)
        );
        let release = config.retarget(initial, 2., high)?;
        assert_eq!(release.value(2.), 0.001);
        assert!(!release.same_request(initial));
        assert_eq!(config.retarget(release, 3., low)?.value(3.), 0.1);
        assert_eq!(config.retarget(release, 3., unknown)?.value(3.), 0.01);
        assert!(config.retarget(release, 3., absent).is_err());
        assert!(ConductanceConfig::new_states(&states, Some(5), None).is_err());
        assert!(ConductanceConfig::new_states(&[(0, 0.1), (0, 0.2)], None, None).is_err());
        Ok(())
    }

    #[test]
    fn exact_rank_table_preserves_all_levels_and_disconnection() -> SpiceResult<()> {
        let values: Vec<Real> = (0..=RANKS * LEVELS)
            .map(|i| Real::from(u32::try_from(i).unwrap()) * 1e-6)
            .collect();
        let config = ConductanceConfig::new(&values, true, None)?;
        for rank in 0..=Strength::STRONG.rank() {
            for logic in [
                Logic::Zero,
                Logic::One,
                Logic::Unknown,
                Logic::Rising,
                Logic::Falling,
            ] {
                let drive = Drive {
                    logic,
                    strength: Strength::from_rank(rank)?,
                };
                let expected = if rank == 0 {
                    0
                } else {
                    1 + (usize::from(rank) - 1) * LEVELS + logic.index()
                };
                assert_eq!(config.target(drive)?, values[expected]);
                assert_eq!(
                    config.clone().with_inversion(true).target(drive)?,
                    config.target(Drive {
                        logic: logic.invert(),
                        ..drive
                    })?
                );
            }
        }
        Ok(())
    }

    #[test]
    fn resistance_ramp_retargets_from_current_value() -> SpiceResult<()> {
        let slew = ResistanceSlew::new(
            [2., 4., 3., 1., 1., 0.],
            ResistanceLaw::NormalizedExponential { shape: 2. },
            None,
        )?;
        let config = ConductanceConfig::new(
            &[0.01, 0.001, 0.002, 0.01, 0.001, 0.002, 0.0001],
            false,
            Some(slew),
        )?;
        let ramp = config.retarget(OutputRamp::initial(0.01), 10., Drive::strong(Logic::One))?;
        assert_eq!(ramp.value(10.), 0.01);
        assert_eq!(ramp.value(14.), 0.001);
        let middle = ramp.value(12.);
        let expected = (100. + 900. * (-(-1_f64).exp_m1()) / (-(-2_f64).exp_m1())).recip();
        assert!((middle / expected - 1.).abs() < 1e-14);
        let reverse = config.retarget(ramp, 12., Drive::strong(Logic::Zero))?;
        assert_eq!(reverse.value(12.), middle);
        assert_eq!(reverse.value(14.), 0.01);
        assert_eq!(reverse.next_break(12.), Some(14.));
        assert!(ConductanceConfig::new(&[0., 1., 1., 1., 1., 1., 1.], false, Some(slew)).is_err());
        Ok(())
    }

    #[test]
    fn geometric_slew_retargets_from_current_value() -> SpiceResult<()> {
        let slew = ResistanceSlew::new([4.; 6], ResistanceLaw::Geometric, None)?;
        let config = ConductanceConfig::new(
            &[0.1, 0.001, 0.01, 0.1, 0.001, 0.01, 0.0001],
            false,
            Some(slew),
        )?;
        let ramp = config.retarget(OutputRamp::initial(0.1), 10., Drive::strong(Logic::One))?;
        assert_eq!(ramp.value(10.), 0.1);
        assert_eq!(ramp.value(14.), 0.001);
        assert!((ramp.value(11.) - 0.1 / 10_f64.sqrt()).abs() < 1e-14);
        let middle = ramp.value(12.);
        assert!((middle - 0.01).abs() < 1e-14);
        let reverse = config.retarget(ramp, 12., Drive::strong(Logic::Zero))?;
        assert_eq!(reverse.value(12.), middle);
        assert!(0.01_f64.mul_add(-10_f64.sqrt(), reverse.value(14.)).abs() < 1e-14);
        assert_eq!(reverse.value(16.), 0.1);
        assert_eq!(reverse.next_break(12.), Some(16.));
        assert!(ConductanceConfig::new(&[0., 1., 1., 1., 1., 1., 1.], false, Some(slew)).is_err());
        Ok(())
    }

    #[test]
    fn geometric_slew_handles_extreme_endpoint_ratios() {
        for (from, to) in [(1e-300, 1e300), (1e300, 1e-300)] {
            let middle = geometric_value(from, to, 0.5);
            assert!((middle - 1.).abs() < 1e-12);
            for u in [0.01, 0.1, 0.9, 0.99] {
                let value = geometric_value(from, to, u);
                assert!(value.is_finite() && (1e-300..=1e300).contains(&value));
            }
        }
    }

    #[test]
    fn resistance_interpolation_stays_finite_across_extreme_shapes() {
        for shape in [Real::MIN_POSITIVE, 1e-10, 1., 100., 1e3, 1e300] {
            for u in [0.01, 0.1, 0.5, 0.9, 0.99] {
                let value = resistance_value(1e-200, 1e200, u, shape);
                assert!(
                    value.is_finite() && (1e-200..=1e200).contains(&value),
                    "{shape} {u} {value}"
                );
            }
        }
    }
}
