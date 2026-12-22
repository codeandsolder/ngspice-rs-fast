//! Newton junction/FET voltage limiting shared by the nonlinear devices.
//!
//! C references: `src/spicelib/devices/devsup.c` (`DEVpnjlim`, `DEVfetlim`,
//! `DEVlimvds`), the "limit nonlinear branch voltages" blocks and the
//! `MODEINITJCT` start voltages of `dio/dioload.c`, `bjt/bjtload.c` and
//! `mos1/mos1load.c`, and the critical voltages of `diotemp.c`, `bjttemp.c`
//! and `mos1temp.c` (`vt * log(vt / (sqrt(2) * Is))`).
//!
//! # The device hook
//!
//! A device that limits its controlling voltages does so in its ordinary
//! [`crate::devices::Device::stamp`] through a [`Limiter`] built from its
//! [`DeviceState`]:
//!
//! 1. [`Limiter::new`] reads the load's mode ([`Linearization`]): exact
//!    outside a device-limited Newton solve, C's `MODEINITJCT` start voltages
//!    in the first DC operating-point load ([`crate::devices::IterationPhase::Junction`]),
//!    otherwise limiting relative to the previous load's values.
//! 2. [`Limiter::previous`] returns the value the device stored in a state slot
//!    during the previous load of the same solve (C `CKTstate0`), or, in the
//!    predictor phase of a transient timepoint or warm-started `.dc` point, the
//!    last *accepted* value (C copies `CKTstate1` into `CKTstate0` there).
//! 3. [`Limiter::pn_junction`], [`Limiter::fet_gate`] and
//!    [`Limiter::drain_source`] apply `DEVpnjlim`, `DEVfetlim` and
//!    `DEVlimvds`; the device then evaluates (and linearises) its equations at
//!    the limited voltages, exactly as C does.
//! 4. [`Limiter::finish`] stores the voltages for the next load and, when any
//!    voltage was limited (or this is the `MODEINITJCT` load), marks the load
//!    nonconvergent (C `CKTnoncon++`), so the Newton driver never declares
//!    convergence on a load that was not evaluated at the iterate itself.
//!
//! Two C initialization rules ride on the same hook:
//!
//! * `off` instances ([`Limiter::holds_off`]): in the `MODEINITJCT` load and
//!   in every `MODEINITFIX` load of a DC operating point the junction
//!   voltages are zero (`dioload.c`, `bjtload.c`, `mos1load.c`); a held
//!   `MODEINITFIX` load is exempt from the convergence test, as in C.
//! * The `uic` initial load ([`Linearization::InitialConditions`],
//!   `MODETRANOP | MODEUIC | MODEINITJCT`): the device evaluates at its
//!   instance initial-condition voltages instead of any start voltage.
//!
//! The last rule of the numbered list is how limiting stays compatible with the port's
//! physical-residual convergence test: a converged iterate is always reloaded
//! with limiting inactive, i.e. exactly at the returned solution.
use crate::devices::{DeviceState, IterationPhase};
use crate::primitives::{Real, SpiceResult};

/// `sqrt(2)` (C `CONSTroot2`).
const ROOT2: Real = std::f64::consts::SQRT_2;

/// The critical junction voltage `vt * ln(vt / (sqrt(2) * is))` above which
/// [`pnjlim`] limits forward steps (C `DIOtVcrit`, `BJTtVcrit`,
/// `MOS1sourceVcrit`/`MOS1drainVcrit`).
#[must_use = "the returned junction threshold determines when forward-voltage limiting activates"]
pub fn critical_voltage(vt: Real, saturation_current: Real) -> Real {
    let ratio = (vt / ROOT2) / saturation_current;
    let logarithm = if ratio.is_normal() {
        ratio.ln()
    } else {
        // The logarithm can be finite even when the ratio overflows or
        // underflows, particularly for subnormal saturation currents.
        vt.ln() - saturation_current.ln() - ROOT2.ln()
    };
    vt * logarithm
}

/// A [`pnjlim`] result: the voltage to evaluate and C's `icheck` flag.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limited {
    /// The (possibly limited) junction voltage.
    pub value: Real,
    /// C's `icheck`: the step was limited.
    pub limited: bool,
}

/// `DEVpnjlim`: logarithmic limiting of a forward PN-junction step beyond
/// `vcrit`, and Gillespie's limit on large negative steps.
#[must_use = "the returned limited voltage and convergence flag must replace the raw junction trial"]
pub fn pnjlim(vnew: Real, vold: Real, vt: Real, vcrit: Real) -> Limited {
    if vnew > vcrit && (vnew - vold).abs() > vt + vt {
        let value = if vold > 0. {
            let arg = (vnew - vold) / vt;
            if arg > 0. {
                vt.mul_add(2. + (arg - 2.).ln(), vold)
            } else {
                (-vt).mul_add(2. + (2. - arg).ln(), vold)
            }
        } else {
            vt * (vnew / vt).ln()
        };
        return Limited {
            value,
            limited: true,
        };
    }
    if vnew < 0. {
        let floor = if vold > 0. {
            -vold - 1.
        } else {
            2_f64.mul_add(vold, -1.)
        };
        if vnew < floor {
            return Limited {
                value: floor,
                limited: true,
            };
        }
    }
    Limited {
        value: vnew,
        limited: false,
    }
}

/// `DEVfetlim`: limits the per-iteration change of a FET gate voltage
/// relative to the threshold `vto` (Gillespie's `vtstlo`).
#[must_use = "the returned gate voltage bounds the iteration step relative to threshold"]
pub fn fetlim(vnew: Real, vold: Real, vto: Real) -> Real {
    let vtsthi = 2_f64.mul_add((vold - vto).abs(), 2.);
    let vtstlo = (vold - vto).abs() + 1.;
    let vtox = vto + 3.5;
    let delv = vnew - vold;
    if vold >= vto {
        if vold >= vtox {
            if delv <= 0. {
                // Going off.
                if vnew >= vtox {
                    if -delv > vtstlo {
                        return vold - vtstlo;
                    }
                    vnew
                } else {
                    vnew.max(vto + 2.)
                }
            } else if delv >= vtsthi {
                // Staying on.
                vold + vtsthi
            } else {
                vnew
            }
        } else if delv <= 0. {
            // Middle region, decreasing.
            vnew.max(vto - 0.5)
        } else {
            // Middle region, increasing.
            vnew.min(vto + 4.)
        }
    } else if delv <= 0. {
        // Off.
        if -delv > vtsthi { vold - vtsthi } else { vnew }
    } else {
        let vtemp = vto + 0.5;
        if vnew <= vtemp {
            if delv > vtstlo { vold + vtstlo } else { vnew }
        } else {
            vtemp
        }
    }
}

/// `DEVlimvds`: limits the per-iteration change of a FET drain-source voltage.
#[must_use = "the returned drain-source voltage bounds the iteration step"]
pub fn limvds(vnew: Real, vold: Real) -> Real {
    if vold >= 3.5 {
        if vnew > vold {
            vnew.min(3_f64.mul_add(vold, 2.))
        } else if vnew < 3.5 {
            vnew.max(2.)
        } else {
            vnew
        }
    } else if vnew > vold {
        vnew.min(4.)
    } else {
        vnew.max(-0.5)
    }
}

/// Which voltages a limiting device linearises around in one load.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Linearization {
    /// Exactly the supplied solution: loads outside a device-limited Newton
    /// solve (output reloads, AC bias, the legacy global-damping policy).
    Exact,
    /// The first load of a DC operating point (C `MODEINITJCT`): the device's
    /// start voltages (`tVcrit` for forward junctions, zero for an `off`
    /// instance), independent of the seed. The load is always nonconvergent.
    Initial,
    /// C's `uic` initial load (`MODETRANOP | MODEUIC | MODEINITJCT`, the one
    /// load `NIiter` performs before returning without a solve): the device's
    /// instance initial conditions, each defaulted from the node values of
    /// the supplied solution (`diogetic.c`, `bjtgetic.c`, `mos1ic.c`). Chosen
    /// by [`crate::devices::TrialState::with_initial_conditions`] whatever the device
    /// limiting; never nonconvergent.
    InitialConditions,
    /// The first load of the first transient timepoint (C `MODEINITTRAN`):
    /// the device's junction voltages of `CKTstate1` (the operating point),
    /// unlimited. As with `MODEINITJCT`, C's `Check` stays set, so the load
    /// is nonconvergent.
    InitialTransient,
    /// Every other Newton load: the solution's voltages (in `MODEINITPRED`
    /// the device's `DEVpred` extrapolation), limited relative to
    /// [`Limiter::previous`].
    Limited,
}

impl Linearization {
    /// Shared classification for junction and FET startup paths. Individual
    /// families still choose their own start voltages and Check semantics.
    pub(super) fn classify(states: &DeviceState<'_>) -> Self {
        if states.initial_conditions() {
            Self::InitialConditions
        } else if !states.device_limiting() {
            Self::Exact
        } else if states.phase() == IterationPhase::Junction {
            Self::Initial
        } else if states.phase() == IterationPhase::Predict && states.initial_transient() {
            Self::InitialTransient
        } else {
            Self::Limited
        }
    }
}

/// The reference vector for a limited load: prediction reads accepted
/// history, while every subsequent iteration reads the previous trial.
pub(super) fn previous_finite(states: &DeviceState<'_>, slot: usize) -> Option<Real> {
    match states.phase() {
        IterationPhase::Predict => states.accepted(1, slot),
        _ => states.iterate(slot),
    }
    .filter(|value| value.is_finite())
}

/// Fetch all the required reference quantities without allocation. An
/// incomplete reference vector must not be mixed with fresh voltages.
pub(super) fn previous_values<const N: usize>(
    states: &DeviceState<'_>,
    slots: [usize; N],
) -> Option<[Real; N]> {
    let mut values = [0.; N];
    for (out, slot) in values.iter_mut().zip(slots) {
        *out = previous_finite(states, slot)?;
    }
    Some(values)
}

/// Predictor values retain `DEVpred`'s arithmetic and missing-history
/// behavior, while families choose their own fallback.
pub(super) fn predicted_values<const N: usize>(
    states: &DeviceState<'_>,
    slots: [usize; N],
    ratio: Real,
) -> Option<[Real; N]> {
    let mut values = [0.; N];
    for (out, slot) in values.iter_mut().zip(slots) {
        *out = states.predicted(slot, ratio)?;
    }
    Some(values)
}

/// One device's limiting bookkeeping for one load; see the module docs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limiter {
    mode: Linearization,
    nonconvergent: bool,
    /// A held `off` instance in `MODEINITFIX`: exempt from the convergence
    /// test (C skips its `CKTnoncon` check).
    exempt: bool,
}

impl Limiter {
    /// The limiting mode of the load `states` belongs to.
    #[must_use = "the constructed limiter carries this load's linearization mode and accumulated convergence state"]
    pub fn new(states: &DeviceState<'_>) -> Self {
        let mode = Linearization::classify(states);
        Self {
            mode,
            nonconvergent: matches!(
                mode,
                Linearization::Initial | Linearization::InitialTransient
            ),
            exempt: false,
        }
    }

    /// C's device convergence test (`DIOconvTest`, `BJTconvTest`,
    /// `MOS1convTest`, which `NIconvTest` runs under `NEWCONV`) for a load
    /// held by [`Self::holds_off`] in `MODEINITFIX`: C skips the load's own
    /// `CKTnoncon` check there but still compares, for each terminal
    /// current, the value `held` at the zero junction voltages with its
    /// linear prediction `predicted` at the iterate's voltages. A difference
    /// above `reltol * max(|predicted|, |held|) + abstol` keeps the load
    /// nonconvergent, so `MODEINITFIX` cannot end while an `off` device's
    /// iterate voltages are far from zero (C's direct operating-point
    /// iteration then fails and continuation takes over). Without solve
    /// tolerances ([`DeviceState::convergence_tolerances`]) nothing is
    /// tested.
    pub fn test_held(&mut self, states: &DeviceState<'_>, currents: &[(Real, Real)]) {
        if !self.exempt {
            return;
        }
        let Some((reltol, abstol)) = states.convergence_tolerances() else {
            return;
        };
        if currents.iter().any(|(held, predicted)| {
            (predicted - held).abs() > reltol.mul_add(predicted.abs().max(held.abs()), abstol)
        }) {
            self.exempt = false;
            self.nonconvergent = true;
        }
    }

    /// C's `off` instance rule: `true` when an `off` device must evaluate
    /// all of its junction voltages at zero in this load, i.e. the
    /// `MODEINITJCT` load ([`Linearization::Initial`], still nonconvergent)
    /// and every `MODEINITFIX` load of a device-limited DC solve
    /// ([`IterationPhase::Fix`]), which C exempts from the convergence test
    /// (`if (!(MODEINITFIX) || !off)` around `CKTnoncon++`). Never in the
    /// `uic` initial load, exact loads or later phases.
    pub fn holds_off(&mut self, states: &DeviceState<'_>, off: bool) -> bool {
        if !off {
            return false;
        }
        match self.mode {
            Linearization::Initial => true,
            Linearization::Limited if states.phase() == IterationPhase::Fix => {
                self.exempt = true;
                true
            }
            _ => false,
        }
    }

    /// The mode chosen by [`Self::new`].
    #[must_use = "the returned linearization mode determines whether limiting or initialization applies"]
    pub const fn mode(self) -> Linearization {
        self.mode
    }

    /// The reference value of a limited voltage stored in `slot` (device
    /// relative): the previous load's value in this solve, or in
    /// [`IterationPhase::Predict`] the latest accepted value. `None` (no
    /// limiting) without such a value or outside [`Linearization::Limited`].
    #[must_use = "the returned option determines whether a valid reference voltage exists for limiting"]
    pub fn previous(self, states: &DeviceState<'_>, slot: usize) -> Option<Real> {
        if self.mode != Linearization::Limited {
            return None;
        }
        previous_finite(states, slot)
    }

    /// `DEVpnjlim` of `raw` against `previous` (no limiting without one);
    /// a limited step makes the load nonconvergent.
    pub fn pn_junction(
        &mut self,
        raw: Real,
        previous: Option<Real>,
        vt: Real,
        vcrit: Real,
    ) -> Real {
        let Some(old) = previous else {
            return raw;
        };
        let limited = pnjlim(raw, old, vt, vcrit);
        self.nonconvergent |= limited.limited;
        limited.value
    }

    /// Whether the load is nonconvergent so far.
    #[must_use = "the result indicates whether this load must prevent Newton convergence"]
    pub const fn is_nonconvergent(self) -> bool {
        self.nonconvergent
    }

    /// Store each `(slot, voltage)` for the next load and report a
    /// nonconvergent load (C `CKTnoncon++`).
    ///
    /// # Errors
    /// An out-of-range slot or nonfinite voltage.
    pub fn finish(self, states: &mut DeviceState<'_>, record: &[(usize, Real)]) -> SpiceResult<()> {
        for (slot, value) in record {
            states.set(*slot, *value)?;
        }
        if self.nonconvergent && !self.exempt {
            states.report_nonconvergence()?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::devices::StateHistory;

    const VT: Real = crate::devices::nonlinear::thermal::K_OVER_Q * 300.15;

    #[test]
    fn critical_voltage_retains_finite_logarithm_of_extreme_ratios() {
        let minimum = Real::from_bits(1);
        let minimum_log_magnitude = 1074. * std::f64::consts::LN_2;
        let expected = VT * (VT.ln() + minimum_log_magnitude - ROOT2.ln());
        assert!((critical_voltage(VT, minimum) - expected).abs() < 8. * Real::EPSILON * expected);
        let expected = minimum * (minimum.ln() - Real::MAX.ln() - ROOT2.ln());
        assert_eq!(
            critical_voltage(minimum, Real::MAX).to_bits(),
            expected.to_bits()
        );
    }

    #[test]
    fn pnjlim_follows_devsup() {
        let vcrit = critical_voltage(VT, 1e-14);
        let expected = VT * (VT / (ROOT2 * 1e-14)).ln();
        assert!((vcrit - expected).abs() < 1e-15);
        // Small steps and steps below vcrit pass unchanged.
        assert_eq!(
            pnjlim(0.6, 0.59, VT, vcrit),
            Limited {
                value: 0.6,
                limited: false
            }
        );
        assert_eq!(
            pnjlim(0.5, 0.0, VT, vcrit),
            Limited {
                value: 0.5,
                limited: false
            }
        );
        // Forward step from a positive voltage: vold + vt (2 + ln(arg - 2)).
        let step = pnjlim(5., 0.6, VT, vcrit);
        let arg: Real = (5. - 0.6) / VT;
        assert!(step.limited);
        let delta = VT * (2. + (arg - 2.).ln());
        assert!((step.value - (0.6 + delta)).abs() < 1e-15);
        // From a non-positive voltage: vt ln(vnew / vt).
        let step = pnjlim(5., -1., VT, vcrit);
        let expected = VT * (5. / VT).ln();
        assert!((step.value - expected).abs() < 1e-15);
        // Downward step above vcrit (arg <= 0).
        let step = pnjlim(0.9, 2., VT, vcrit);
        let arg: Real = (0.9 - 2.) / VT;
        let delta = VT * (2. + (2. - arg).ln());
        assert!((step.value - (2. - delta)).abs() < 1e-15);
        // Gillespie's negative limits.
        assert_eq!(
            pnjlim(-10., 0.5, VT, vcrit),
            Limited {
                value: -1.5,
                limited: true
            }
        );
        assert_eq!(
            pnjlim(-10., -1., VT, vcrit),
            Limited {
                value: -3.,
                limited: true
            }
        );
        assert_eq!(
            pnjlim(-2., -1., VT, vcrit),
            Limited {
                value: -2.,
                limited: false
            }
        );
    }

    #[test]
    fn fetlim_and_limvds_follow_devsup() {
        let vto = 1.;
        // Off, rising past vto + 0.5: clamped there.
        assert_eq!(fetlim(5., 0., vto), 1.5);
        // Off, rising within vto + 0.5: unchanged (a rise beyond vtstlo
        // would end above vto + 1, so Gillespie's vtstlo never binds here).
        assert_eq!(fetlim(1.4, -3., vto), 1.4);
        // Off, falling by more than vtsthi = 2|vold - vto| + 2.
        assert_eq!(fetlim(-10., 0., vto), -4.);
        // Middle region: bounded by vto - 0.5 and vto + 4.
        assert_eq!(fetlim(-5., 2., vto), 0.5);
        assert_eq!(fetlim(10., 2., vto), 5.);
        // Strongly on, going off below vtox: at least vto + 2.
        assert_eq!(fetlim(0., 5., vto), 3.);
        // Strongly on, going off but staying above vtox: unchanged.
        assert_eq!(fetlim(4.6, 10., vto), 4.6);
        assert_eq!(fetlim(4.6, 6., vto), 4.6);
        // Strongly on, rising by more than vtsthi = 2|10 - 1| + 2 = 20.
        assert_eq!(fetlim(40., 10., vto), 30.);
        assert_eq!(limvds(10., 0.), 4.);
        assert_eq!(limvds(-10., 0.), -0.5);
        assert_eq!(limvds(20., 4.), 14.);
        assert_eq!(limvds(0., 4.), 2.);
        assert_eq!(limvds(3.6, 4.), 3.6);
    }

    #[test]
    fn bsim3_shared_fet_limits_cover_each_branch_and_neighbour() {
        let vto = 1.;
        let above = (vto + 3.5_f64).next_up();
        let below = (vto + 3.5_f64).next_down();
        assert_eq!(fetlim(0., below, vto).to_bits(), 0.5_f64.to_bits());
        assert_eq!(fetlim(0., vto + 3.5, vto).to_bits(), 3.0_f64.to_bits());
        assert_eq!(fetlim(0., above, vto).to_bits(), 3.0_f64.to_bits());

        assert_eq!(fetlim(-5., vto, vto), 0.5);
        let threshold_distance = 2. * (vto.next_down() - vto).abs();
        assert_eq!(
            fetlim(-5., vto.next_down(), vto),
            vto.next_down() - (threshold_distance + 2.)
        );
        for old in [vto - 2., vto, vto + 3.5, vto + 9.] {
            assert_eq!(fetlim(old, old, vto).to_bits(), old.to_bits());
            let hi = 2_f64.mul_add((old - vto).abs(), 2.);
            if old >= vto + 3.5 {
                let cap = old + hi;
                assert_eq!(fetlim(cap.next_up(), old, vto).to_bits(), cap.to_bits());
                // Crossing below vtox follows the fixed on-region
                // lower bound rather than the descending-step cap.
                let below_vtox = (vto + 3.5).next_down();
                assert_eq!(
                    fetlim(below_vtox, old, vto).to_bits(),
                    below_vtox.max(vto + 2.).to_bits()
                );
            }
        }

        // Including finite high-magnitude inputs, where threshold arithmetic
        // must not silently overflow an otherwise representable result.
        assert!(fetlim(-1e150, 1e150, 0.).is_finite());
        assert_eq!(limvds(-1., 3.5_f64.next_down()), -0.5);
        assert_eq!(limvds(-1., 3.5), 2.);
        assert_eq!(limvds(-1., 3.5_f64.next_up()), 2.);
        assert_eq!(limvds(3.5, 3.5), 3.5);
        assert_eq!(limvds(3.5_f64.next_up(), 3.5), 3.5_f64.next_up());
    }

    #[test]
    fn bsim3_shared_junction_limit_has_exact_boundary_flags() {
        let vcrit = critical_voltage(VT, 1e-14);
        for boundary in [vcrit.next_down(), vcrit] {
            let step = pnjlim(boundary, 0., VT, vcrit);
            assert_eq!(step.value.to_bits(), boundary.to_bits());
            assert!(!step.limited);
        }
        let step = pnjlim(vcrit.next_up(), 0., VT, vcrit);
        assert!(step.limited);
        assert!(step.value.is_finite());
        assert!(step.value < vcrit);

        for (old, floor) in [(0.5, -1.5), (-1., -3.)] {
            let at = pnjlim(floor, old, VT, vcrit);
            assert!(!at.limited);
            assert_eq!(at.value.to_bits(), floor.to_bits());
            let below = pnjlim(floor.next_down(), old, VT, vcrit);
            assert!(below.limited);
            assert_eq!(below.value.to_bits(), floor.to_bits());
            let above = pnjlim(floor.next_up(), old, VT, vcrit);
            assert!(!above.limited);
            assert_eq!(above.value.to_bits(), floor.next_up().to_bits());
        }
        let downward = pnjlim(vcrit.next_up(), 2., VT, vcrit);
        assert!(downward.limited);
        assert!(downward.value.is_finite());
        assert_eq!(pnjlim(-1e100, -1e100, VT, vcrit).value, -1e100);
    }

    #[test]
    fn off_holds_and_uic_loads_follow_c() {
        let history = StateHistory::new(1);
        // MODEINITJCT: an off device is held and stays nonconvergent.
        let mut jct = history.trial_in(IterationPhase::Junction, None).unwrap();
        let mut states = history.device(&mut jct, 0..1).unwrap();
        let mut limiter = Limiter::new(&states);
        assert!(!limiter.holds_off(&states, false));
        assert!(limiter.holds_off(&states, true));
        limiter.finish(&mut states, &[(0, 0.)]).unwrap();
        assert!(jct.is_nonconvergent());
        // MODEINITFIX: held and exempt unless C's convergence test fails.
        for (predicted, nonconvergent) in [(1e-13, false), (5e-12, true)] {
            let mut fix = history
                .trial_in(IterationPhase::Fix, Some(&jct))
                .unwrap()
                .with_convergence_tolerances(1e-3, 1e-12);
            let mut states = history.device(&mut fix, 0..1).unwrap();
            let mut limiter = Limiter::new(&states);
            // A limited step would flag the load, the hold clears it.
            let _ = limiter.pn_junction(5., Some(0.), VT, critical_voltage(VT, 1e-14));
            assert!(limiter.holds_off(&states, true));
            limiter.test_held(&states, &[(0., predicted)]);
            limiter.finish(&mut states, &[(0, 0.)]).unwrap();
            assert_eq!(fix.is_nonconvergent(), nonconvergent, "{predicted}");
        }
        // MODEINITFLOAT never holds.
        let mut float = history.trial_in(IterationPhase::Float, Some(&jct)).unwrap();
        let states = history.device(&mut float, 0..1).unwrap();
        assert!(!Limiter::new(&states).holds_off(&states, true));
        // The uic initial load: its own mode, never held, never flagged, even
        // without device limiting.
        let mut uic = history.trial().with_initial_conditions(true);
        let mut states = history.device(&mut uic, 0..1).unwrap();
        let mut limiter = Limiter::new(&states);
        assert_eq!(limiter.mode(), Linearization::InitialConditions);
        assert!(!limiter.holds_off(&states, true));
        limiter.finish(&mut states, &[(0, 0.4)]).unwrap();
        assert!(!uic.is_nonconvergent());
    }

    #[test]
    fn reference_vectors_distinguish_predictor_history_and_previous_iterate() {
        let mut history = StateHistory::new(2);
        for values in [[1., 2.], [3., 4.]] {
            let mut trial = history.trial();
            let mut states = history.device(&mut trial, 0..2).unwrap();
            for (slot, value) in values.into_iter().enumerate() {
                states.set(slot, value).unwrap();
            }
            history.commit(trial).unwrap();
        }
        let mut previous = history.trial();
        history
            .device(&mut previous, 0..2)
            .unwrap()
            .set(0, 7.)
            .unwrap();
        // Slot 1 is unwritten (NaN): the entire finite reference is absent.
        let mut float = history
            .trial_in(IterationPhase::Float, Some(&previous))
            .unwrap();
        let states = history.device(&mut float, 0..2).unwrap();
        assert_eq!(previous_values(&states, [0]), Some([7.]));
        assert_eq!(previous_values(&states, [0, 1]), None);
        assert_eq!(Limiter::new(&states).previous(&states, 1), None);
        let mut predict = history
            .trial_in(IterationPhase::Predict, Some(&previous))
            .unwrap();
        let states = history.device(&mut predict, 0..2).unwrap();
        assert_eq!(previous_values(&states, [1, 0]), Some([4., 3.]));
        assert_eq!(previous_values(&states, [0, 2]), None);
        assert_eq!(predicted_values(&states, [0, 1], 0.5), Some([4., 5.]));
        assert_eq!(predicted_values(&states, [2], 0.5), None);
        assert_eq!(Linearization::classify(&states), Linearization::Limited);
        let mut initial = history
            .trial_in(IterationPhase::Predict, None)
            .unwrap()
            .with_initial_transient(true);
        let states = history.device(&mut initial, 0..2).unwrap();
        assert_eq!(
            Linearization::classify(&states),
            Linearization::InitialTransient
        );
        assert_eq!(Limiter::new(&states).previous(&states, 0), None);
    }

    #[test]
    fn limiter_modes_follow_the_trial() {
        let history = StateHistory::new(1);
        let mut exact = history.trial();
        let states = history.device(&mut exact, 0..1).unwrap();
        let limiter = Limiter::new(&states);
        assert_eq!(limiter.mode(), Linearization::Exact);
        assert_eq!(limiter.previous(&states, 0), None);

        let mut first = history.trial_in(IterationPhase::Junction, None).unwrap();
        let mut states = history.device(&mut first, 0..1).unwrap();
        let limiter = Limiter::new(&states);
        assert_eq!(limiter.mode(), Linearization::Initial);
        limiter.finish(&mut states, &[(0, 0.7)]).unwrap();
        assert!(first.is_nonconvergent());

        let mut second = history.trial_in(IterationPhase::Fix, Some(&first)).unwrap();
        let mut states = history.device(&mut second, 0..1).unwrap();
        let mut limiter = Limiter::new(&states);
        assert_eq!(limiter.previous(&states, 0), Some(0.7));
        let vcrit = critical_voltage(VT, 1e-14);
        assert_eq!(limiter.pn_junction(0.71, Some(0.7), VT, vcrit), 0.71);
        assert!(!limiter.is_nonconvergent());
        limiter.finish(&mut states, &[(0, 0.71)]).unwrap();
        assert!(!second.is_nonconvergent());

        let legacy = history
            .trial_in(IterationPhase::Float, Some(&second))
            .unwrap()
            .with_device_limiting(false);
        assert!(!legacy.device_limiting());
    }
}
