//! Timed conductance state evolution. The solver owns accepted and tentative
//! history: every transition is a pure calculation from the preceding point.
use crate::devices::state::BinaryEventQueue;
use crate::primitives::{Real, SpiceError, SpiceResult};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("timed conductance switch: {message}"))
}

/// Validated directional timing and electrical law, shared by model instances.
#[derive(Clone, Copy, Debug)]
pub(super) struct Material {
    conductance: [Real; 2],
    log_conductance: [Real; 2],
    transition: Transition,
    delay: [Real; 2],
    threshold: [Real; 2],
    rising_boundary: RisingBoundary,
    threshold_policy: ThresholdPolicy,
    tolerance: Real,
    initial: bool,
}

/// Physical transition law, distinct from propagation delay. Instantaneous
/// inertial changes commit at the deadline, including an exactly coincident
/// reversal; shorter requests cancel. Smooth transitions retain their own
/// established finite-ramp reversal policy.
#[derive(Clone, Copy, Debug)]
pub(super) enum Transition {
    Smooth([Real; 2]),
    InstantInertial,
    /// Retain every receiver transition, including pulses shorter than TD.
    InstantTransport,
    /// Source specifies a jump but its nonzero-delay cancellation law has
    /// not been qualified. Exact zero delay requires no such policy.
    InstantNoDelay,
}

/// Source-selected comparison at the rising threshold. Falling transitions
/// remain strict; the generic finite-slew law retains its original default.
#[derive(Clone, Copy, Debug, Default)]
pub(super) enum RisingBoundary {
    #[default]
    Strict,
    Inclusive,
}

/// Receiver comparison semantics are independent of propagation scheduling.
#[derive(Clone, Copy, Debug, Default)]
pub(super) enum ThresholdPolicy {
    #[default]
    Schmitt,
    /// Inclusive upper-threshold bias, inclusive rising/strict falling at
    /// zero delay, armed threshold crossings for positive transport delay.
    UpperBiasCrossing,
}

/// Cold parameters, in off/on or falling/rising order.
#[derive(Clone, Copy, Debug)]
pub(super) struct Parameters {
    pub(super) resistance: [Real; 2],
    pub(super) transition: Transition,
    pub(super) delay: [Real; 2],
    pub(super) center: Real,
    pub(super) hysteresis: Real,
    pub(super) rising_boundary: RisingBoundary,
    pub(super) threshold_policy: ThresholdPolicy,
    pub(super) tolerance: Real,
    pub(super) initial: bool,
}

impl Default for Parameters {
    fn default() -> Self {
        Self {
            resistance: [1e12, 1.],
            transition: Transition::Smooth([1e-9; 2]),
            delay: [0.; 2],
            center: 0.5,
            hysteresis: 1.,
            rising_boundary: RisingBoundary::Strict,
            threshold_policy: ThresholdPolicy::Schmitt,
            tolerance: 10e-12,
            initial: false,
        }
    }
}

impl Parameters {
    pub(super) fn validate(self) -> SpiceResult<()> {
        if matches!(self.transition, Transition::InstantNoDelay)
            && self.delay.into_iter().any(|delay| delay != 0.)
        {
            return Err(invalid(
                "nonzero instantaneous delay requires a qualified cancellation policy",
            ));
        }
        if matches!(self.threshold_policy, ThresholdPolicy::UpperBiasCrossing)
            && !matches!(self.transition, Transition::InstantTransport)
        {
            return Err(invalid(
                "armed threshold crossing requires instantaneous transport",
            ));
        }
        let conductance = self.resistance.map(Real::recip);
        let threshold = [self.center - self.hysteresis, self.center + self.hysteresis];
        if self
            .resistance
            .into_iter()
            .chain(conductance)
            .any(|value| !value.is_finite() || value <= 0.)
            || matches!(self.transition, Transition::Smooth(duration) if duration.into_iter().any(|value| !value.is_finite() || value <= 0.))
            || self
                .delay
                .into_iter()
                .any(|value| !value.is_finite() || value < 0.)
            || !self.hysteresis.is_finite()
            || threshold.into_iter().any(|value| !value.is_finite())
            || !self.tolerance.is_finite()
            || self.tolerance < 1e-15
        {
            return Err(invalid(
                "invalid resistance, threshold, delay, duration or crossing tolerance",
            ));
        }
        Ok(())
    }
}

impl Material {
    pub(super) fn compile(p: Parameters) -> SpiceResult<Self> {
        p.validate()?;
        if p.hysteresis < 0. {
            return Err(invalid(
                "negative hysteresis requires the signed voltage threshold policy",
            ));
        }
        let conductance = p.resistance.map(Real::recip);
        let threshold = [p.center - p.hysteresis, p.center + p.hysteresis];
        Ok(Self {
            conductance,
            log_conductance: p.resistance.map(|resistance| -resistance.ln()),
            transition: p.transition,
            delay: p.delay,
            threshold,
            rising_boundary: p.rising_boundary,
            threshold_policy: p.threshold_policy,
            tolerance: p.tolerance,
            initial: p.initial,
        })
    }

    pub(super) const fn instantaneous(self) -> bool {
        matches!(
            self.transition,
            Transition::InstantInertial | Transition::InstantTransport | Transition::InstantNoDelay
        )
    }

    pub(super) const fn transport(self) -> bool {
        matches!(self.transition, Transition::InstantTransport)
    }

    fn receive(self, control: Real, previous: bool) -> bool {
        if previous {
            control >= self.threshold[0]
        } else if matches!(self.threshold_policy, ThresholdPolicy::UpperBiasCrossing) {
            control >= self.threshold[1]
        } else {
            match self.rising_boundary {
                RisingBoundary::Strict => control > self.threshold[1],
                RisingBoundary::Inclusive => control >= self.threshold[1],
            }
        }
    }

    #[expect(
        clippy::float_cmp,
        reason = "equality marks an actual threshold contact, not a voltage tolerance"
    )]
    fn receiver(self, old: State, time: Real, control: Real) -> (bool, ThresholdContact) {
        if !matches!(self.threshold_policy, ThresholdPolicy::UpperBiasCrossing)
            || self.delay == [0.; 2]
        {
            return (self.receive(control, old.requested), ThresholdContact::None);
        }
        let boundary = self.threshold[usize::from(!old.requested)];
        let rising = old.control < boundary && control >= boundary;
        let falling = old.control > boundary && control <= boundary;
        // Landing on a falling crossing and immediately continuing along
        // that same crossing must not create another edge merely because the
        // integrator landed exactly on the root. A genuine finite equality
        // dwell rearms the threshold, as does a new arrival from below.
        let departing =
            old.control == boundary && control < boundary && old.contact == ThresholdContact::None;
        let requested = old.requested ^ (rising || falling || departing);
        let falling_contact = control == boundary
            && (falling
                || (old.contact == ThresholdContact::Falling
                    && old.control == boundary
                    && time == old.time));
        (requested, ThresholdContact::from_falling(falling_contact))
    }

    pub(super) fn equilibrium(self, control: Real) -> SpiceResult<State> {
        self.equilibrium_from(control, None)
    }

    /// The reference is fixed for the entire bias solve. A Newton iterate
    /// that briefly leaves the band must not create physical hysteresis.
    pub(super) fn equilibrium_from(
        self,
        control: Real,
        reference: Option<bool>,
    ) -> SpiceResult<State> {
        if !control.is_finite() {
            return Err(invalid("nonfinite control value"));
        }
        let bias_reference = reference.unwrap_or(self.initial);
        let bit = if matches!(self.threshold_policy, ThresholdPolicy::UpperBiasCrossing) {
            control >= self.threshold[1]
        } else {
            self.receive(control, bias_reference)
        };
        Ok(State {
            time: 0.,
            control,
            anchor_time: 0.,
            anchor_phase: Real::from(u8::from(bit)),
            target: bit,
            requested: bit,
            deadline: None,
            bias_reference,
            contact: ThresholdContact::None,
        })
    }

    pub(super) fn conductance(self, phase: Real) -> Real {
        if phase <= 0. {
            self.conductance[0]
        } else if phase >= 1. {
            self.conductance[1]
        } else {
            let blend = phase * phase * (-2_f64).mul_add(phase, 3.);
            // Convex combination in log space. Clamp only rounding overshoot
            // against the actual physical rails (never a conductance floor).
            let [off, on] = self.log_conductance;
            let [g0, g1] = self.conductance;
            (1. - blend)
                .mul_add(off, blend * on)
                .exp()
                .clamp(g0.min(g1), g0.max(g1))
        }
    }

    /// Interpolated crossing from a converged candidate, never a Newton
    /// iterate's mutable history. Scaled differences also handle opposite
    /// finite voltages whose direct subtraction would overflow.
    #[expect(
        clippy::suboptimal_flops,
        reason = "crossing interpolation uses separately rounded time coordinates to match the reference event ordering"
    )]
    fn crossing(self, old: State, time: Real, control: Real, request: bool) -> Real {
        let threshold = self.threshold[usize::from(request)];
        let magnitude = old.control.abs().max(control.abs()).max(threshold.abs());
        let delta = control - old.control;
        let fraction = if delta.is_finite() && delta != 0. {
            (threshold - old.control) / delta
        } else if magnitude > 0. {
            (threshold / magnitude - old.control / magnitude)
                / (control / magnitude - old.control / magnitude)
        } else {
            1.
        };
        (old.time + fraction.clamp(0., 1.) * (time - old.time)).clamp(old.time, time)
    }

    #[expect(
        clippy::float_cmp,
        reason = "an already accepted exact threshold point does not require midpoint refinement"
    )]
    pub(super) fn retry_at(self, old: State, candidate: State) -> Option<Real> {
        let time = candidate.time;
        if time <= old.time {
            return None;
        }
        // If a threshold-equality point was already accepted, the crossing
        // may be at old.time. Its newly discovered propagation deadline can
        // nevertheless fall strictly inside this trial. Land on that exact
        // boundary instead of integrating over an unannounced discontinuity.
        let transition = (self.instantaneous()
            && candidate.target != old.target
            && candidate.anchor_time > old.time
            && candidate.anchor_time < time)
            .then_some(candidate.anchor_time);
        let pending = self
            .transport()
            .then_some(old.deadline)
            .flatten()
            .filter(|&deadline| deadline > old.time && deadline < time);
        let transition = transition.into_iter().chain(pending).reduce(Real::min);
        if candidate.requested == old.requested {
            return transition;
        }
        let crossing = self.crossing(old, time, candidate.control, candidate.requested);
        let scheduled = self
            .transport()
            .then(|| crossing + self.delay[usize::from(candidate.requested)])
            .filter(|&deadline| deadline > old.time && deadline < time);
        // Try the exact estimated crossing before falling back to bracket
        // refinement. Once the remaining bracket is within tolerance, the
        // physical ramp anchor still uses the interpolated crossing.
        let retry = if crossing > old.time && crossing < time {
            Some(crossing)
        } else if crossing <= old.time
            && time - old.time > self.tolerance
            && old.control != self.threshold[usize::from(candidate.requested)]
        {
            let mid = old.time.midpoint(time);
            (mid > old.time && mid < time).then_some(mid)
        } else {
            None
        };
        retry
            .into_iter()
            .chain(transition)
            .chain(scheduled)
            .reduce(Real::min)
    }

    pub(super) fn advance(
        self,
        old: State,
        time: Real,
        control: Real,
        events: &mut BinaryEventQueue,
    ) -> SpiceResult<State> {
        if !time.is_finite() || time < old.time || !control.is_finite() {
            return Err(invalid("invalid candidate time or control"));
        }
        if self.transport() {
            return self.advance_transport(old, time, control, events);
        }
        if events.first().is_some() {
            return Err(invalid(
                "pending transport events on a non-transport switch",
            ));
        }
        let mut next = old;
        let request = self.receive(control, old.requested);
        if request != old.requested {
            let edge = self.crossing(old, time, control, request);
            if let Some(deadline) = next.deadline.filter(|&deadline| {
                if self.instantaneous() {
                    deadline <= edge
                } else {
                    certainly_before(deadline, edge)
                }
            }) {
                next.start_ramp(self, deadline, next.requested)?;
            }
            next.requested = request;
            if request == next.target {
                next.deadline = None;
            } else if next.moving_at(self, edge)? {
                next.start_ramp(self, edge, request)?;
            } else {
                let delay = self.delay[usize::from(request)];
                if delay == 0. {
                    next.start_ramp(self, edge, request)?;
                } else {
                    next.deadline = Some(future(edge, delay)?);
                }
            }
        }
        if let Some(deadline) = next.deadline.filter(|&deadline| deadline <= time) {
            next.start_ramp(self, deadline, next.requested)?;
        }
        next.time = time;
        next.control = control;
        Ok(next)
    }
    fn advance_transport(
        self,
        old: State,
        time: Real,
        control: Real,
        events: &mut BinaryEventQueue,
    ) -> SpiceResult<State> {
        if events.first().map(|event| event.time) != old.deadline {
            return Err(invalid("transport queue does not match accepted deadline"));
        }
        let mut next = old;
        let (request, contact) = self.receiver(old, time, control);
        next.contact = contact;
        if request != old.requested {
            let edge = self.crossing(old, time, control, request);
            let deadline = future(edge, self.delay[usize::from(request)])?;
            events.schedule(deadline, request)?;
            next.requested = request;
        }
        while let Some(event) = events.pop_due(time) {
            if event.target != next.target {
                next.start_ramp(self, event.time, event.target)?;
            }
        }
        next.deadline = events.first().map(|event| event.time);
        next.time = time;
        next.control = control;
        Ok(next)
    }
}

// A computed crossing and a computed boundary are rounded independently.
// An adjacent representable timestamp is not sufficient evidence that the
// physical crossing followed the boundary. Do not use TIMETOL or the source
// breakpoint merge distance for this ordering decision: those may be much
// larger than the physical separation. Known exact event scheduling is not
// coalesced by this comparison.
fn certainly_before(boundary: Real, crossing: Real) -> bool {
    boundary.next_up() < crossing
}

fn future(time: Real, interval: Real) -> SpiceResult<Real> {
    let end = time + interval;
    if end.is_finite() && (interval == 0. || end > time) {
        Ok(end)
    } else {
        Err(invalid("event time is outside representable range"))
    }
}

/// Whether the armed threshold has already counted a falling contact.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ThresholdContact {
    None,
    Falling,
}

impl ThresholdContact {
    const fn from_falling(falling: bool) -> Self {
        if falling { Self::Falling } else { Self::None }
    }
}

/// Accepted state; serializable to ordinary finite device slots.
#[derive(Clone, Copy, Debug)]
pub(super) struct State {
    time: Real,
    control: Real,
    anchor_time: Real,
    anchor_phase: Real,
    target: bool,
    requested: bool,
    deadline: Option<Real>,
    /// Fixed reference for a zero-time bias solve, never a tentative state.
    pub(super) bias_reference: bool,
    /// Suppress repeated detection of one falling root on the next step.
    contact: ThresholdContact,
}

impl State {
    pub(super) const SLOTS: usize = 9;
    pub(super) const TARGET_SLOT: usize = 4;
    pub(super) const BIAS_REFERENCE_SLOT: usize = 7;

    pub(super) fn decode_bit(value: Option<Real>) -> SpiceResult<Option<bool>> {
        match value {
            None => Ok(None),
            Some(0.) => Ok(Some(false)),
            Some(1.) => Ok(Some(true)),
            Some(_) => Err(invalid("invalid stored switch bit")),
        }
    }

    fn target_phase(self) -> Real {
        Real::from(u8::from(self.target))
    }

    fn ramp_end(self, material: Material) -> SpiceResult<Real> {
        match material.transition {
            Transition::InstantInertial
            | Transition::InstantTransport
            | Transition::InstantNoDelay => Ok(self.anchor_time),
            Transition::Smooth(duration) => {
                let distance = (self.target_phase() - self.anchor_phase).abs();
                future(
                    self.anchor_time,
                    distance * duration[usize::from(self.target)],
                )
            }
        }
    }

    pub(super) fn phase(self, material: Material, time: Real) -> SpiceResult<Real> {
        let Transition::Smooth(duration) = material.transition else {
            return Ok(self.target_phase());
        };
        if time >= self.ramp_end(material)? {
            return Ok(self.target_phase());
        }
        let delta = (time - self.anchor_time).max(0.) / duration[usize::from(self.target)];
        let phase = if self.target {
            self.anchor_phase + delta
        } else {
            self.anchor_phase - delta
        };
        Ok(phase.clamp(0., 1.))
    }

    #[expect(
        clippy::float_cmp,
        reason = "phase rail identity is exact and determines whether the ramp has started"
    )]
    fn moving_at(self, material: Material, time: Real) -> SpiceResult<bool> {
        Ok(!material.instantaneous()
            && self.anchor_phase != self.target_phase()
            && !certainly_before(self.ramp_end(material)?, time))
    }

    fn start_ramp(&mut self, material: Material, time: Real, target: bool) -> SpiceResult<()> {
        self.anchor_phase = self.phase(material, time)?;
        self.anchor_time = time;
        self.target = target;
        if material.instantaneous() {
            self.anchor_phase = self.target_phase();
        }
        self.deadline = None;
        self.ramp_end(material)?;
        Ok(())
    }

    pub(super) fn next_boundary(self, material: Material) -> SpiceResult<Option<Real>> {
        let end = self.ramp_end(material)?;
        Ok(self
            .deadline
            .into_iter()
            .chain([end])
            .filter(|&event| event > self.time)
            .reduce(Real::min))
    }

    pub(super) const fn discrete(self) -> (bool, bool, bool, bool) {
        (
            self.target,
            self.requested,
            self.deadline.is_some(),
            matches!(self.contact, ThresholdContact::Falling),
        )
    }

    pub(super) fn values(self) -> [Real; Self::SLOTS] {
        [
            self.time,
            self.control,
            self.anchor_time,
            self.anchor_phase,
            self.target_phase(),
            Real::from(u8::from(self.requested)),
            self.deadline.unwrap_or(-1.),
            Real::from(u8::from(self.bias_reference)),
            Real::from(u8::from(matches!(self.contact, ThresholdContact::Falling))),
        ]
    }

    pub(super) fn from_values(values: &[Real]) -> SpiceResult<Self> {
        let &[
            time,
            control,
            anchor_time,
            anchor_phase,
            target,
            request,
            deadline,
            bias_reference,
            falling_contact,
        ] = values
        else {
            return Err(invalid("invalid state dimension"));
        };
        if !values.iter().all(|value| value.is_finite())
            || time < 0.
            || anchor_time < 0.
            || anchor_time > time
            || !(0. ..=1.).contains(&anchor_phase)
        {
            return Err(invalid("invalid accepted switch state"));
        }
        // The serialized rails and absent-deadline sentinel are discrete
        // encodings, not approximate voltage or time comparisons.
        let bit = |value| match value {
            0. => Ok(false),
            1. => Ok(true),
            _ => Err(invalid("invalid accepted switch state")),
        };
        let deadline = match deadline {
            -1. => None,
            d if d > time => Some(d),
            _ => return Err(invalid("invalid accepted switch state")),
        };
        Ok(Self {
            time,
            control,
            anchor_time,
            anchor_phase,
            target: bit(target)?,
            requested: bit(request)?,
            deadline,
            bias_reference: bit(bias_reference)?,
            contact: ThresholdContact::from_falling(bit(falling_contact)?),
        })
    }

    pub(super) fn at_conductance(self, material: Material) -> SpiceResult<Real> {
        Ok(material.conductance(self.phase(material, self.time)?))
    }

    pub(super) fn discontinuity(self, material: Material, accepted: Self) -> Option<Real> {
        (material.instantaneous() && self.target != accepted.target).then_some(self.anchor_time)
    }

    pub(super) fn step_conductance(
        self,
        material: Material,
        accepted: Option<Self>,
    ) -> SpiceResult<Real> {
        // A step ending at a jump integrates the *left* branch law. The
        // discrete candidate still commits the new state at the deadline,
        // ready for the subsequent interval. Applying the new conductance
        // across the preceding integration interval would inject fictitious
        // charge into capacitive loads (or fictitious flux into inductors).
        if let Some(old) = accepted
            && self.discontinuity(material, old) == Some(self.time)
            && self.time > old.time
        {
            old.at_conductance(material)
        } else {
            self.at_conductance(material)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn serialized_switch_state_requires_exact_discrete_encodings() -> SpiceResult<()> {
        let baseline = [2., 0., 1., 0.5, 1., -0., -1., 0., 1.];
        let state = State::from_values(&baseline)?;
        assert!(state.target);
        assert!(!state.requested);
        assert!(state.deadline.is_none());
        for slot in [4, 5, 7, 8] {
            for invalid in [
                0_f64.next_up(),
                1_f64.next_down(),
                1_f64.next_up(),
                -1.,
                Real::NAN,
            ] {
                let mut values = baseline;
                values[slot] = invalid;
                assert!(State::from_values(&values).is_err());
            }
        }
        for invalid in [
            (-1_f64).next_down(),
            (-1_f64).next_up(),
            0.,
            2.,
            Real::INFINITY,
        ] {
            let mut values = baseline;
            values[6] = invalid;
            assert!(State::from_values(&values).is_err());
        }
        let mut values = baseline;
        values[6] = 2_f64.next_up();
        assert_eq!(State::from_values(&values)?.deadline, Some(values[6]));
        Ok(())
    }

    fn model() -> SpiceResult<Material> {
        Material::compile(Parameters {
            resistance: [1e6, 1.],
            transition: Transition::Smooth([4., 2.]),
            delay: [3., 2.],
            center: 0.,
            hysteresis: 0.,
            ..Parameters::default()
        })
    }

    #[test]
    fn exact_equal_width_and_reversal_at_endpoint() -> SpiceResult<()> {
        let m = model()?;
        let initial = m.equilibrium(-1.)?;
        let pending = m.advance(initial, 2., 1., &mut BinaryEventQueue::default())?; // crossing at 1; deadline 3.
        assert_eq!(pending.next_boundary(m)?, Some(3.));
        let equal = m.advance(pending, 4., -1., &mut BinaryEventQueue::default())?; // crossing at 3 cancels.
        assert_eq!(equal.at_conductance(m)?, 1e-6);
        assert!(equal.next_boundary(m)?.is_none());
        let pending = m.advance(equal, 6., 1., &mut BinaryEventQueue::default())?; // edge 5, deadline 7
        let moving = m.advance(pending, 8., 1., &mut BinaryEventQueue::default())?;
        assert_eq!(moving.phase(m, 8.)?, 0.5);
        assert!((moving.at_conductance(m)? - 1e-3).abs() < 1e-15);
        assert_eq!(moving.next_boundary(m)?, Some(9.));
        let reversal = m.advance(moving, 10., -1., &mut BinaryEventQueue::default())?; // edge at endpoint 9.
        assert_eq!(reversal.phase(m, 10.)?, 0.75);
        assert_eq!(reversal.next_boundary(m)?, Some(13.));
        let complete = m.advance(reversal, 13., -1., &mut BinaryEventQueue::default())?;
        assert_eq!(complete.at_conductance(m)?, 1e-6);
        assert_eq!(
            State::from_values(&reversal.values())?.values(),
            reversal.values()
        );
        Ok(())
    }

    #[test]
    fn reversal_in_flight_and_rollback_are_pure() -> SpiceResult<()> {
        let m = model()?;
        let initial = m.equilibrium(-1.)?;
        let pending = m.advance(initial, 2., 1., &mut BinaryEventQueue::default())?;
        let moving = m.advance(pending, 3.5, 1., &mut BinaryEventQueue::default())?;
        let reversed = m.advance(moving, 4.5, -1., &mut BinaryEventQueue::default())?; // edge 4, phase .5
        assert_eq!(reversed.phase(m, 4.5)?, 0.375);
        assert_eq!(reversed.next_boundary(m)?, Some(6.));
        let retry = m.advance(moving, 4.5, 1., &mut BinaryEventQueue::default())?;
        assert_eq!(retry.phase(m, 4.5)?, 0.75);
        assert_eq!(retry.next_boundary(m)?, Some(5.));
        Ok(())
    }

    #[test]
    fn transport_retains_long_bursts_and_candidate_isolation() -> SpiceResult<()> {
        let material = Material::compile(Parameters {
            transition: Transition::InstantTransport,
            delay: [1024.; 2],
            center: 0.,
            hysteresis: 0.,
            ..Parameters::default()
        })?;
        let mut state = material.equilibrium(-1.)?;
        let mut events = BinaryEventQueue::default();
        for i in 1..=512 {
            let time = Real::from(i);
            let control = if i % 2 == 1 { 1. } else { -1. };
            let mut rejected = events.clone();
            let candidate = material.advance(state, time, control, &mut rejected)?;
            assert_eq!(candidate.next_boundary(material)?, Some(1024.5));
            assert!(!candidate.target);
            assert_eq!(events.first().map(|event| event.time), state.deadline);
            state = material.advance(state, time, control, &mut events)?;
            assert_eq!(state.values(), candidate.values());
            assert_eq!(events, rejected);
        }
        for i in 1..=512 {
            let deadline = 1023.5 + Real::from(i);
            assert_eq!(state.next_boundary(material)?, Some(deadline));
            let old = state;
            state = material.advance(state, deadline, -1., &mut events)?;
            assert_eq!(state.target, i % 2 == 1);
            assert_eq!(state.discontinuity(material, old), Some(deadline));
            assert_eq!(
                state.step_conductance(material, Some(old))?,
                old.at_conductance(material)?
            );
        }
        assert!(events.first().is_none());
        assert!(state.next_boundary(material)?.is_none());
        Ok(())
    }

    #[test]
    fn transport_orders_coincident_and_directional_deadlines() -> SpiceResult<()> {
        let mut events = BinaryEventQueue::default();
        for (off_delay, expected) in [(1., false), (0., true)] {
            let material = Material::compile(Parameters {
                transition: Transition::InstantTransport,
                delay: [off_delay, 2.],
                center: 0.,
                hysteresis: 0.,
                ..Parameters::default()
            })?;
            let initial = material.equilibrium(-1.)?;
            let rise = material.advance(initial, 1., 1., &mut events)?;
            let fall = material.advance(rise, 2., -1., &mut events)?;
            assert_eq!(fall.next_boundary(material)?, Some(2.5));
            let final_state = material.advance(fall, 2.5, -1., &mut events)?;
            assert_eq!(final_state.target, expected);
            assert!(events.first().is_none());
        }
        Ok(())
    }

    #[test]
    fn extreme_rails_and_invalid_parameters() -> SpiceResult<()> {
        let m = Material::compile(Parameters {
            resistance: [1e300, 1e-300],
            ..Parameters::default()
        })?;
        assert_eq!(m.conductance(0.), 1e300_f64.recip());
        assert_eq!(m.conductance(1.), 1e-300_f64.recip());
        assert!((m.conductance(0.5) - 1.).abs() < 1e-12);
        assert!(
            Material::compile(Parameters {
                resistance: [0., 1.],
                ..Parameters::default()
            })
            .is_err()
        );
        assert!(
            Material::compile(Parameters {
                delay: [-1., 0.],
                ..Parameters::default()
            })
            .is_err()
        );
        assert!(
            Material::compile(Parameters {
                transition: Transition::Smooth([0., 1.]),
                ..Parameters::default()
            })
            .is_err()
        );
        assert!(
            Material::compile(Parameters {
                tolerance: 0.,
                ..Parameters::default()
            })
            .is_err()
        );
        Ok(())
    }

    fn waveform(name: &str) -> Vec<(Real, Real)> {
        name.strip_prefix('w').map_or_else(
            || {
                if name == "reverse" {
                    vec![
                        (0., 5.),
                        (1e-6, 5.),
                        (1.01e-6, 0.),
                        (1.35e-6, 0.),
                        (1.36e-6, 5.),
                        (6e-6, 5.),
                    ]
                } else {
                    vec![
                        (0., 0.),
                        (1e-6, 0.),
                        (1.01e-6, 5.),
                        (1.2e-6, 5.),
                        (1.21e-6, 0.),
                        (3e-6, 0.),
                        (3.01e-6, 5.),
                        (4e-6, 5.),
                        (4.01e-6, 0.),
                        (6e-6, 0.),
                    ]
                }
            },
            |width| {
                let end = (1000. + width.parse::<Real>().unwrap()) * 1e-9;
                vec![
                    (0., 0.),
                    (1e-6, 0.),
                    (1.01e-6, 5.),
                    (end, 5.),
                    (end + 10e-9, 0.),
                    (6e-6, 0.),
                ]
            },
        )
    }

    fn trace_point(
        material: Material,
        points: &[(Real, Real)],
        sample: Real,
        max_step: Real,
    ) -> SpiceResult<Real> {
        let mut state = material.equilibrium(points[0].1)?;
        for pair in points.windows(2) {
            let [(t0, v0), (t1, v1)] = pair else {
                return Err(invalid("invalid waveform segment"));
            };
            let end = sample.min(*t1);
            loop {
                if state.time >= end {
                    break;
                }
                let mut time = end.min(state.time + max_step);
                if let Some(boundary) = state.next_boundary(material)? {
                    time = time.min(boundary);
                }
                // Retry a crossing at the estimated timestamp, but permit
                // no zero-length step or unrepresentable subdivision.
                let next = loop {
                    let voltage = v0 + (v1 - v0) * (time - t0) / (t1 - t0);
                    let candidate =
                        material.advance(state, time, voltage, &mut BinaryEventQueue::default())?;
                    match material.retry_at(state, candidate) {
                        Some(crossing) if crossing > state.time && crossing.next_up() < time => {
                            time = crossing;
                        }
                        _ => break candidate,
                    }
                };
                if next.time.partial_cmp(&state.time) != Some(std::cmp::Ordering::Greater) {
                    return Err(invalid("trace sample did not advance"));
                }
                state = next;
            }
            if state.time.partial_cmp(&sample) == Some(std::cmp::Ordering::Equal) {
                break;
            }
        }
        state.at_conductance(material)
    }

    #[test]
    fn exact_pulse_geometry_matches_reference_samples() -> SpiceResult<()> {
        // Use the physical source corners, but also subdivide each segment
        // and land on internal boundaries. Reference values were obtained
        // independently from the C runtime rather than this interpolation.
        for row in include_str!("../../../tests/fixtures/native-timed-switch/pulse-samples.csv")
            .lines()
            .skip(1)
        {
            let fields: Vec<_> = row.split(',').collect();
            let name = fields[0];
            let time = fields[1].parse::<Real>().unwrap();
            let expected = fields[2].parse::<Real>().unwrap();
            let tolerance = match name {
                "b0" => 1e-15,
                "b1" => 1e-12,
                "b3" => 100e-12,
                "b4" => 1e-9,
                "b5" => 10e-9,
                "b6" => 100e-9,
                _ => 10e-12,
            };
            let material = Material::compile(Parameters {
                resistance: [1e6, 10.],
                transition: Transition::Smooth([200e-9, 100e-9]),
                delay: [300e-9, 500e-9],
                center: 2.5,
                hysteresis: 0.5,
                tolerance,
                ..Parameters::default()
            })?;
            let points = waveform(name);
            for max_step in [Real::INFINITY, 13e-9, 1e-9, 0.25e-9] {
                let actual = trace_point(material, &points, time, max_step)?;
                let relative = expected.abs() * 0.002;
                assert!(
                    (actual - expected).abs() <= relative + 1e-12,
                    "{name} at {time:e}, step {max_step:e}: {actual:e} vs {expected:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn instantaneous_scheduler_matches_independent_inertial_events() -> SpiceResult<()> {
        // Exact binary-fraction pulse times avoid ambiguous decimal rounding
        // at the equality boundary. Reference is C ngspice's d_source and
        // inertial d_buffer event trace, not the finite-slew code model.
        let material = Material::compile(Parameters {
            resistance: [1e6, 10.],
            transition: Transition::InstantInertial,
            delay: [2_f64.powi(-21), 2_f64.powi(-20)],
            center: 0.,
            hysteresis: 0.,
            ..Parameters::default()
        })?;
        let mut state = material.equilibrium(-1.)?;
        for row in include_str!("../../../tests/fixtures/native-timed-switch/instant-inertial.csv")
            .lines()
            .skip(1)
        {
            let fields: Vec<_> = row.split(',').collect();
            let time = fields[0].parse::<Real>().unwrap();
            let control = if fields[1] == "1" { 1. } else { -1. };
            let expected = fields[2] == "1";
            // Approach the edge with the old receiver value, then present
            // the new event at the same timestamp as the digital oracle.
            let left =
                material.advance(state, time, state.control, &mut BinaryEventQueue::default())?;
            let candidate =
                material.advance(left, time, control, &mut BinaryEventQueue::default())?;
            assert_eq!(candidate.target, expected, "{row}");
            assert_eq!(
                candidate.at_conductance(material)?,
                material.conductance(Real::from(u8::from(expected)))
            );
            assert_eq!(
                State::from_values(&candidate.values())?.values(),
                candidate.values()
            );
            state = candidate;
        }
        Ok(())
    }

    #[test]
    fn instantaneous_threshold_equality_signed_rails_and_deadline_retry() -> SpiceResult<()> {
        let material = Material::compile(Parameters {
            transition: Transition::InstantInertial,
            resistance: [100., 1e-3],
            delay: [0., 2.],
            center: -3.,
            hysteresis: 1.,
            ..Parameters::default()
        })?;
        let initial = material.equilibrium(-5.)?;
        let equality = material.advance(initial, 3., -2., &mut BinaryEventQueue::default())?;
        assert_eq!(equality.discrete(), (false, false, false, false));
        let candidate = material.advance(equality, 7., -1., &mut BinaryEventQueue::default())?;
        assert_eq!(material.retry_at(equality, candidate), Some(5.));
        let landed = material.advance(equality, 5., -1.5, &mut BinaryEventQueue::default())?;
        assert_eq!(landed.at_conductance(material)?, 1e3);
        assert_eq!(landed.step_conductance(material, Some(equality))?, 0.01);
        assert_eq!(landed.discontinuity(material, equality), Some(5.));
        let next = material.advance(landed, 5.5, -1.5, &mut BinaryEventQueue::default())?;
        assert_eq!(next.step_conductance(material, Some(landed))?, 1e3);
        let lower_equality = material.advance(landed, 6., -4., &mut BinaryEventQueue::default())?;
        assert_eq!(lower_equality.at_conductance(material)?, 1e3);
        let off = material.advance(lower_equality, 7., -5., &mut BinaryEventQueue::default())?;
        assert_eq!(off.at_conductance(material)?, 0.01);
        // A rejected recrossing has no effect on a fresh trial of the same
        // accepted state. No artificial ramp endpoint is queued.
        let retry = material.advance(lower_equality, 7., -3., &mut BinaryEventQueue::default())?;
        assert_eq!(retry.at_conductance(material)?, 1e3);
        assert_eq!(retry.next_boundary(material)?, None);
        Ok(())
    }

    #[test]
    fn inclusive_rising_boundary_preserves_falling_equality_and_delays() -> SpiceResult<()> {
        let material = Material::compile(Parameters {
            transition: Transition::InstantInertial,
            rising_boundary: RisingBoundary::Inclusive,
            resistance: [100., 1e-3],
            delay: [0., 2.],
            center: -3.,
            hysteresis: 1.,
            ..Parameters::default()
        })?;
        assert_eq!(material.equilibrium(-2.)?.at_conductance(material)?, 1e3);
        let initial = material.equilibrium(-5.)?;
        let pending = material.advance(initial, 3., -2., &mut BinaryEventQueue::default())?;
        assert_eq!(pending.next_boundary(material)?, Some(5.));
        assert_eq!(pending.at_conductance(material)?, 0.01);
        let landed = material.advance(pending, 5., -2., &mut BinaryEventQueue::default())?;
        assert_eq!(landed.at_conductance(material)?, 1e3);
        let equality = material.advance(landed, 6., -4., &mut BinaryEventQueue::default())?;
        assert_eq!(equality.at_conductance(material)?, 1e3);
        let off = material.advance(equality, 7., -5., &mut BinaryEventQueue::default())?;
        assert_eq!(off.at_conductance(material)?, 0.01);
        let zero = Material::compile(Parameters {
            transition: Transition::InstantInertial,
            rising_boundary: RisingBoundary::Inclusive,
            center: 0.,
            hysteresis: 0.,
            ..Parameters::default()
        })?;
        let at = zero.advance(
            zero.equilibrium(-1.)?,
            1.,
            0.,
            &mut BinaryEventQueue::default(),
        )?;
        assert!(at.target);
        assert!(
            zero.advance(at, 2., 0., &mut BinaryEventQueue::default())?
                .target
        );
        Ok(())
    }

    #[test]
    fn crossing_retry_preserves_original_physical_anchor() -> SpiceResult<()> {
        let m = model()?;
        let initial = m.equilibrium(-1.)?;
        let candidate = m.advance(initial, 2., 1., &mut BinaryEventQueue::default())?;
        assert_eq!(m.retry_at(initial, candidate), Some(1.));
        let equality = m.advance(initial, 1., 0., &mut BinaryEventQueue::default())?;
        assert_eq!(equality.at_conductance(m)?, 1e-6);
        let retry = m.advance(equality, 2., 1., &mut BinaryEventQueue::default())?;
        assert_eq!(retry.next_boundary(m)?, candidate.next_boundary(m)?);
        assert!(m.retry_at(equality, retry).is_none());
        Ok(())
    }
}
