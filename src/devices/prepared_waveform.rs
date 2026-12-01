//! Resolved prepared source forcing with exact external limits.
//!
//! The producer owns symbolic source semantics. This module consumes its
//! validated physical knots without applying native PULSE or PWL defaults.
use std::sync::Arc;

use model_normalize_ngspice::waveform::{
    ExponentialDefaults, Forcing, Knot, PwlProgram, Repeat, ResolvedWaveform, TriggerClock,
    TriggerControl,
};

use crate::devices::functions::{
    Exponential, affine_value, phase_radians, scaled_interval_difference,
};
use crate::devices::pulse::MAX_CYCLE;
use crate::devices::{Limit, WaveformEvent, WaveformEventKind};
use crate::maths::taylor::Jet;
use crate::primitives::{Real, SpiceError, SpiceResult};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("prepared waveform: {message}"))
}

/// Immutable occurrence-bound forcing and its independent DC bias.
#[derive(Debug, Clone, PartialEq)]
pub struct PreparedForcing {
    dc: Real,
    idle_in_pop: bool,
    law: Law,
}

/// Device-local accepted clock state plus the physical output of the last
/// converged load. The numerical history vector is only its storage encoding;
/// the producer remains the owner of the actual transition law.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TriggerHistory {
    pub(crate) clock: TriggerClock,
    pub(crate) output: Real,
}

impl TriggerHistory {
    pub(crate) const SLOTS: usize = 3;

    pub(crate) fn decode(values: &[Real]) -> SpiceResult<Self> {
        let &[enabled, origin, output] = values else {
            return Err(invalid("invalid trigger history dimension"));
        };
        if !origin.is_finite() || !output.is_finite() {
            return Err(invalid("nonfinite trigger history"));
        }
        let clock = match enabled.to_bits() {
            bits if bits == 0_f64.to_bits() && origin.to_bits() == 0_f64.to_bits() => {
                TriggerClock::Disabled
            }
            bits if bits == 1_f64.to_bits() => TriggerClock::Running { origin },
            _ => return Err(invalid("invalid trigger history encoding")),
        };
        Ok(Self { clock, output })
    }

    pub(crate) const fn encode(self) -> [Real; Self::SLOTS] {
        match self.clock {
            TriggerClock::Disabled => [0., 0., self.output],
            TriggerClock::Running { origin } => [1., origin, self.output],
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Law {
    Pwl(SidedPwl),
    StructuredPwl(Arc<PwlProgram>),
    Sine(SignedSine),
    Exp(Exponential),
    DeferredExp(ExponentialDefaults),
    Triggered {
        control: TriggerControl,
        waveform: Box<PreparedForcing>,
    },
}

#[derive(Debug, Clone, PartialEq)]
struct SidedPwl {
    knots: Arc<[Knot]>,
    repeat: Option<Repeat>,
    min_spacing: Real,
}

#[derive(Clone, Copy)]
enum CycleOrHold {
    Cycle(Real),
    Hold(Real),
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct SignedSine {
    offset: Real,
    amplitude: Real,
    frequency: Real,
    delay: Real,
    damping: Real,
    phase: Real,
    hold: bool,
    stop: Option<(Real, Real)>, // (absolute event time, capped elapsed time)
}

impl PreparedForcing {
    /// Consume the shared producer representation, validating its numerical
    /// invariants at the engine boundary before any source is stamped.
    /// # Errors
    /// Invalid ordinates, geometry, period, or sine coefficients.
    #[expect(
        clippy::float_cmp,
        reason = "reject a cutoff that rounds to the exact delay"
    )]
    pub fn new(resolved: ResolvedWaveform) -> SpiceResult<Self> {
        if !resolved.dc.is_finite() {
            return Err(invalid("nonfinite DC bias"));
        }
        if let Forcing::ExponentialDefaults(defaults) = &resolved.forcing {
            defaults
                .dc_value()
                .map_err(|error| invalid(&error.to_string()))?;
        }
        let law = match resolved.forcing {
            Forcing::PiecewiseLinear { knots, repeat } => Law::Pwl(SidedPwl::new(knots, repeat)?),
            Forcing::StructuredPwl(program) => {
                program
                    .value_at(0., true)
                    .map_err(|error| invalid(&error.to_string()))?;
                Law::StructuredPwl(Arc::new(program))
            }
            Forcing::Exponential(exp) => Law::Exp(Exponential::from_prepared(exp)?),
            Forcing::ExponentialDefaults(defaults) => Law::DeferredExp(defaults),
            Forcing::Triggered { control, waveform } => {
                if matches!(*waveform, Forcing::Triggered { .. }) {
                    return Err(invalid("nested trigger clocks"));
                }
                let waveform = Self::new(ResolvedWaveform {
                    forcing: *waveform,
                    dc: resolved.dc,
                    idle_in_pop: resolved.idle_in_pop,
                })?;
                Law::Triggered {
                    control,
                    waveform: Box::new(waveform),
                }
            }
            Forcing::Sine {
                offset,
                amplitude,
                frequency,
                delay,
                damping,
                phase,
                hold_before_delay,
                stop_after,
            } => {
                if ![offset, amplitude, frequency, delay, damping, phase]
                    .iter()
                    .all(|v| v.is_finite())
                {
                    return Err(invalid("invalid sine coefficients"));
                }
                let stop = stop_after
                    .map(|elapsed| {
                        let time = delay + elapsed;
                        if !elapsed.is_finite()
                            || !time.is_finite()
                            || (elapsed != 0. && time == delay)
                        {
                            return Err(invalid("unrepresentable sine cutoff"));
                        }
                        Ok((time, elapsed))
                    })
                    .transpose()?;
                Law::Sine(SignedSine {
                    offset,
                    amplitude,
                    frequency,
                    delay,
                    damping,
                    phase: phase_radians(phase),
                    hold: hold_before_delay,
                    stop,
                })
            }
        };
        Ok(Self {
            dc: resolved.dc,
            idle_in_pop: resolved.idle_in_pop,
            law,
        })
    }

    /// Bind analysis-dependent forcing to the resolved integration ceiling.
    /// The occurrence-owned declaration and DC bias remain unchanged.
    /// # Errors
    /// Invalid or unrepresentable transient defaults.
    pub(crate) fn bind_transient(&self, max_step: Real) -> SpiceResult<Self> {
        match &self.law {
            Law::DeferredExp(defaults) => {
                let exp = defaults
                    .bind_transient(max_step)
                    .map_err(|error| invalid(&error.to_string()))?;
                let bound = Self {
                    law: Law::Exp(Exponential::from_prepared(exp)?),
                    ..self.clone()
                };
                bound.value_at(0., Limit::Right)?;
                Ok(bound)
            }
            Law::Triggered { control, waveform } => Ok(Self {
                law: Law::Triggered {
                    control: control.clone(),
                    waveform: Box::new(waveform.bind_transient(max_step)?),
                },
                ..self.clone()
            }),
            _ => Ok(self.clone()),
        }
    }

    pub(super) fn value_at_timed(
        &self,
        time: Real,
        limit: Limit,
        max_step: Real,
    ) -> SpiceResult<Real> {
        if matches!(self.law, Law::DeferredExp(_)) {
            self.bind_transient(max_step)?.value_at(time, limit)
        } else {
            self.value_at(time, limit)
        }
    }

    /// The producer-owned runtime control, when the waveform has a trigger.
    #[must_use = "the control must be bound in the occurrence's electrical scope"]
    pub const fn trigger_control(&self) -> Option<&TriggerControl> {
        match &self.law {
            Law::Triggered { control, .. } => Some(control),
            _ => None,
        }
    }

    fn clocked_law(&self) -> SpiceResult<&Self> {
        match &self.law {
            Law::Triggered { waveform, .. } => Ok(waveform),
            _ => Err(invalid("clock supplied to an autonomous waveform")),
        }
    }

    /// Physical value for an explicitly selected accepted or tentative clock.
    /// The clock is immutable: callers select the appropriate side at a
    /// control transition and publish a new clock only with accepted history.
    ///
    /// # Errors
    /// Missing trigger, invalid timing, or unrepresentable shifted events.
    pub fn clocked_value(
        &self,
        clock: TriggerClock,
        time: Real,
        limit: Limit,
    ) -> SpiceResult<Real> {
        let waveform = self.clocked_law()?;
        waveform.clock_coordinate(clock, time)?.map_or_else(
            || waveform.value_at(0., Limit::Right),
            |local| waveform.value_at(local, limit),
        )
    }

    /// Analytic time-normalized coefficients with an explicit clock and side.
    /// Disabled forcing is held, not a time-varying germ at local time zero.
    ///
    /// # Errors
    /// Invalid Taylor order, scale, timing, or unrepresentable forcing.
    pub fn clocked_taylor(
        &self,
        clock: TriggerClock,
        time: Real,
        scale: Real,
        order: usize,
        limit: Limit,
    ) -> SpiceResult<Vec<Real>> {
        if order > crate::maths::taylor::MAX_ORDER || !scale.is_finite() || scale <= 0. {
            return Err(invalid("invalid clocked Taylor scale or order"));
        }
        let waveform = self.clocked_law()?;
        let jet = match waveform.clock_coordinate(clock, time)? {
            Some(local) => waveform.jet(local, scale, order, limit)?,
            None => Jet::constant(order, waveform.value_at(0., Limit::Right)?),
        };
        jet.check()?;
        Ok(jet.coefficients().to_vec())
    }

    /// First representable forcing boundary strictly after the accepted time.
    /// A disabled clock contributes no scheduled boundary. Translation checks
    /// adjacent events rather than silently coalescing distinct local knots.
    ///
    /// # Errors
    /// Invalid time window, clock or unrepresentable shifted events.
    pub fn clocked_next_event(
        &self,
        clock: TriggerClock,
        now: Real,
        stop: Real,
    ) -> SpiceResult<Option<Real>> {
        let waveform = self.clocked_law()?;
        if !stop.is_finite() || stop < now {
            return Err(invalid("invalid clocked event window"));
        }
        let Some(local) = clock
            .local_time(now)
            .map_err(|error| invalid(&error.to_string()))?
        else {
            return Ok(None);
        };
        let TriggerClock::Running { origin } = clock else {
            return Err(invalid("inconsistent running clock"));
        };
        let (start, _) = local_window(origin, now, local);
        let last = clock
            .local_time(stop)
            .map_err(|error| invalid(&error.to_string()))?
            .ok_or_else(|| invalid("inconsistent running clock"))?;
        let (_, end) = local_window(origin, stop, last);
        let mut previous = None;
        let mut next = None;
        for event in waveform.breakpoints_in(start, end)? {
            let at = shifted_event(origin, event?.time)?;
            if at > stop {
                break;
            }
            if previous.is_some_and(|prior| at <= prior) {
                return Err(invalid("shifted forcing events are not distinguishable"));
            }
            if next.is_some() {
                break;
            }
            previous = Some(at);
            if at > now {
                next = Some(at);
            }
        }
        Ok(next)
    }

    // Subtraction is not an inverse of rounded addition. Locate the exact
    // local knot corresponding to a rounded absolute event before choosing
    // a sided value or derivative. The window uses adjacent representable
    // absolute times, not an arbitrary time tolerance.
    fn clock_coordinate(&self, clock: TriggerClock, time: Real) -> SpiceResult<Option<Real>> {
        let Some(local) = clock
            .local_time(time)
            .map_err(|error| invalid(&error.to_string()))?
        else {
            return Ok(None);
        };
        let TriggerClock::Running { origin } = clock else {
            return Err(invalid("inconsistent running clock"));
        };
        let (start, end) = local_window(origin, time, local);
        let mut exact = None;
        for event in self.breakpoints_in(start, end)? {
            let knot = event?.time;
            let at = shifted_event(origin, knot)?;
            match at.partial_cmp(&time) {
                Some(std::cmp::Ordering::Less) => (),
                Some(std::cmp::Ordering::Equal) => {
                    if exact.replace(knot).is_some() {
                        return Err(invalid("shifted forcing events are not distinguishable"));
                    }
                }
                Some(std::cmp::Ordering::Greater) => break,
                None => return Err(invalid("invalid shifted forcing event")),
            }
        }
        Ok(Some(exact.unwrap_or(local)))
    }

    /// Source-defined DC bias, not the left-hand transient limit at zero.
    #[must_use = "the returned bias is independent of transient forcing"]
    pub const fn dc(&self) -> Real {
        self.dc
    }

    /// Whether periodic operating-point preparation freezes this source.
    #[must_use = "the result determines whether a periodic analysis freezes the source"]
    pub const fn idle_in_pop(&self) -> bool {
        self.idle_in_pop
    }

    /// Whether affine endpoint interpolation is exact between events.
    #[must_use = "the result selects affine or continuous forcing evaluation"]
    pub const fn is_piecewise_linear(&self) -> bool {
        matches!(self.law, Law::Pwl(_) | Law::StructuredPwl(_))
    }

    /// Evaluate the requested external limit without modifying event state.
    /// # Errors
    /// Nonfinite or unresolvable time or forcing.
    pub fn value_at(&self, time: Real, limit: Limit) -> SpiceResult<Real> {
        if !time.is_finite() {
            return Err(invalid("nonfinite time"));
        }
        let value = match &self.law {
            Law::Pwl(pwl) => pwl.value_at(time, limit)?,
            Law::StructuredPwl(program) => program
                .value_at(time, limit == Limit::Right)
                .map_err(|error| invalid(&error.to_string()))?,
            Law::Sine(sine) => sine.value_at(time, limit),
            Law::Exp(exp) => exp.independent_value_at(time),
            Law::DeferredExp(_) => {
                return Err(invalid("bind transient timing before evaluating forcing"));
            }
            Law::Triggered { .. } => return Err(invalid("triggered forcing requires a clock")),
        };
        if !value.is_finite() {
            return Err(invalid("nonfinite forcing"));
        }
        Ok(value)
    }

    /// Analytic coefficients in increasing absolute time, with the selected
    /// one-sided segment even at discontinuities and repeat boundaries.
    pub(super) fn jet(
        &self,
        time: Real,
        scale: Real,
        order: usize,
        limit: Limit,
    ) -> SpiceResult<Jet> {
        Ok(match &self.law {
            Law::Pwl(pwl) => {
                let (value, slope) = pwl.local_affine(time, scale, limit)?;
                Jet::affine(order, value, slope)
            }
            Law::StructuredPwl(program) => {
                let (previous, next) = program
                    .interval(time, limit == Limit::Right)
                    .map_err(|error| invalid(&error.to_string()))?;
                let value = self.value_at(time, limit)?;
                let slope = match (previous, next) {
                    (Some(a), Some(b)) => {
                        scaled_interval_difference(a.right, b.left, scale, a.time, b.time)
                    }
                    _ => 0.,
                };
                Jet::affine(order, value, slope)
            }
            Law::Sine(sine) => sine
                .jet(time, scale, order, limit)
                .with_value(self.value_at(time, limit)?),
            Law::Exp(exp) => exp
                .independent_jet(time, scale, order, limit)
                .with_value(self.value_at(time, limit)?),
            Law::DeferredExp(_) => {
                return Err(invalid(
                    "bind transient timing before evaluating Taylor coefficients",
                ));
            }
            Law::Triggered { .. } => return Err(invalid("triggered forcing requires a clock")),
        })
    }

    /// Lazy, fallible event sequence in the closed time window. Both source kinds use
    /// exactly the same event times as the external-limit evaluator.
    /// # Errors
    /// Invalid window or unrepresentable periodic geometry.
    pub fn breakpoints_in(&self, start: Real, end: Real) -> SpiceResult<PreparedEvents> {
        if !start.is_finite() || !end.is_finite() || start > end {
            return Err(invalid("invalid event window"));
        }
        let events = match &self.law {
            Law::Pwl(pwl) => Events::Pwl(pwl.events(start, end)?),
            Law::StructuredPwl(program) => Events::Structured(StructuredEvents {
                program: Arc::clone(program),
                next: Some(
                    program
                        .lower_bound(start)
                        .map_err(|error| invalid(&error.to_string()))?,
                ),
                end,
            }),
            Law::Sine(sine) => Events::fixed(sine.events(), start, end),
            Law::Exp(exp) => Events::fixed(exp.delays().map(Some), start, end),
            Law::DeferredExp(_) => {
                return Err(invalid("bind transient timing before enumerating events"));
            }
            Law::Triggered { .. } => return Err(invalid("triggered forcing requires a clock")),
        };
        Ok(PreparedEvents(events))
    }
}

fn local_window(origin: Real, absolute: Real, local: Real) -> (Real, Real) {
    (
        ((absolute.next_down() - origin).next_down())
            .max(0.)
            .min(local),
        ((absolute.next_up() - origin).next_up())
            .min(Real::MAX)
            .max(local),
    )
}

fn shifted_event(origin: Real, local: Real) -> SpiceResult<Real> {
    let absolute = origin + local;
    if !absolute.is_finite() || absolute < origin || (local > 0. && absolute <= origin) {
        return Err(invalid("unrepresentable shifted forcing event"));
    }
    Ok(absolute)
}

impl SignedSine {
    // Select the segment by absolute event time, not by a rounded elapsed
    // subtraction. A negative cap with a startup hold takes effect when the
    // hold releases, potentially jumping directly to the capped endpoint.
    #[expect(
        clippy::float_cmp,
        reason = "exact external limits select the event segment"
    )]
    fn elapsed_at(self, time: Real, limit: Limit) -> (Real, bool) {
        if self.hold && (time < self.delay || (time == self.delay && limit == Limit::Left)) {
            return (0., false);
        }
        if let Some((stop, elapsed)) = self.stop {
            if time > stop || (time == stop && limit == Limit::Right) {
                return (elapsed, false);
            }
            if time == stop {
                return (elapsed, true);
            }
        }
        (time - self.delay, true)
    }

    fn events(self) -> [Option<Real>; 2] {
        [
            self.hold.then_some(self.delay),
            self.stop
                .and_then(|(time, _)| (!self.hold || time > self.delay).then_some(time)),
        ]
    }

    fn angle(self, elapsed: Real) -> Real {
        let cycles = if self.frequency == 0. {
            0.
        } else {
            elapsed * self.frequency % 1.
        };
        cycles.mul_add(std::f64::consts::TAU, self.phase)
    }

    fn decay(self, elapsed: Real) -> Real {
        if self.damping == 0. {
            0.
        } else {
            -self.damping * elapsed
        }
    }

    fn at_elapsed(self, elapsed: Real) -> Real {
        if self.amplitude == 0. {
            return self.offset;
        }
        (self.amplitude * self.decay(elapsed).exp()).mul_add(self.angle(elapsed).sin(), self.offset)
    }

    fn value_at(self, time: Real, limit: Limit) -> Real {
        self.at_elapsed(self.elapsed_at(time, limit).0)
    }

    fn jet(self, time: Real, scale: Real, order: usize, limit: Limit) -> Jet {
        let (elapsed, active) = self.elapsed_at(time, limit);
        if self.amplitude == 0. || !active {
            return Jet::constant(order, self.at_elapsed(elapsed));
        }
        let angular_scale = self.frequency * scale * std::f64::consts::TAU;
        let (sin, _) = Jet::affine(order, self.angle(elapsed), angular_scale).sin_cos();
        let envelope = Jet::affine(order, self.decay(elapsed), -self.damping * scale)
            .exp()
            .scale(self.amplitude);
        envelope.multiply(&sin).offset(self.offset)
    }
}

impl SidedPwl {
    fn new(knots: Vec<Knot>, repeat: Option<Repeat>) -> SpiceResult<Self> {
        if knots.is_empty()
            || !knots
                .iter()
                .all(|k| k.time.is_finite() && k.left.is_finite() && k.right.is_finite())
            || !knots.windows(2).all(|pair| pair[0].time < pair[1].time)
        {
            return Err(invalid("knots must be finite and strictly ordered"));
        }
        let mut min_spacing = knots
            .windows(2)
            .map(|p| p[1].time - p[0].time)
            .fold(Real::INFINITY, Real::min);
        if let Some(r) = repeat {
            if !r.period.is_finite()
                || r.period <= 0.
                || !r.origin.is_finite()
                || knots[0].time.abs().to_bits() != 0
                || knots[knots.len() - 1].time >= r.period
                || r.hold.is_some_and(|v| !v.is_finite())
                || r.limit.is_some_and(|limit| {
                    let time = limit.time;
                    !time.is_finite() || !limit.value.is_finite() || time <= r.origin
                })
            {
                return Err(invalid("invalid repeating knot geometry"));
            }
            min_spacing = min_spacing.min(r.period - knots[knots.len() - 1].time);
        }
        Ok(Self {
            knots: knots.into(),
            repeat,
            min_spacing,
        })
    }

    fn absolute_time(&self, cycle: Real, time: Real) -> Real {
        self.repeat.map_or(time, |r| {
            if time.abs().to_bits() == 0 {
                Self::cycle_start(r, cycle)
            } else {
                r.origin + cycle.mul_add(r.period, time)
            }
        })
    }

    const fn cycle_start(r: Repeat, cycle: Real) -> Real {
        cycle.mul_add(r.period, r.origin)
    }

    // Use the generated absolute boundary, rather than testing rounded local
    // phase for equality. The same representation is used by the iterator.
    fn cycle_at(&self, time: Real, r: Repeat) -> SpiceResult<Real> {
        let mut cycle = ((time - r.origin) / r.period).floor();
        if !cycle.is_finite() || cycle.abs() >= MAX_CYCLE {
            return Err(invalid("unrepresentable cycle index"));
        }
        if time < Self::cycle_start(r, cycle) {
            cycle -= 1.;
        } else if time >= Self::cycle_start(r, cycle + 1.) {
            cycle += 1.;
        }
        let start = Self::cycle_start(r, cycle);
        let end = Self::cycle_start(r, cycle + 1.);
        if cycle.abs() >= MAX_CYCLE || !(start <= time && time < end && end.is_finite()) {
            return Err(invalid("unrepresentable cycle boundaries"));
        }
        if !self.spacing_proven(cycle, cycle, r) {
            // A short query need not reject a representable cycle merely
            // because the inexpensive uniform rounding bound is inconclusive.
            let mut previous = start;
            for knot in self.knots.iter().skip(1) {
                let next = self.absolute_time(cycle, knot.time);
                if !(previous < next && next < end) {
                    return Err(invalid("unrepresentable periodic knot spacing"));
                }
                previous = next;
            }
        }
        Ok(cycle)
    }

    // Both the fused cycle-plus-knot operation and the addition of origin
    // round once. The combined error of two adjacent events is at most two
    // ULPs at an upper bound on the magnitude of either intermediate.
    // Strict separation also excludes rounding-to-even ties. This uniform
    // proof is independent of the number of cycles in the requested window.
    fn spacing_proven(&self, first: Real, last: Real, r: Repeat) -> bool {
        let end = last + 1.;
        let scale = Self::cycle_start(r, first)
            .abs()
            .max(Self::cycle_start(r, end).abs())
            .max((first * r.period).abs())
            .max((end * r.period).abs());
        self.min_spacing > 2. * (scale.next_up() - scale)
    }

    #[expect(
        clippy::float_cmp,
        reason = "hold ends at the exact generated repeat origin"
    )]
    fn cycle_or_hold(&self, time: Real, limit: Limit) -> SpiceResult<CycleOrHold> {
        Ok(match self.repeat {
            Some(r) => {
                if let Some(stop) = r.limit
                    && (time > stop.time || (time == stop.time && limit == Limit::Right))
                {
                    CycleOrHold::Hold(stop.value)
                } else if let Some(hold) = r.hold
                    && (time < r.origin || (time == r.origin && limit == Limit::Left))
                {
                    CycleOrHold::Hold(hold)
                } else {
                    CycleOrHold::Cycle(self.cycle_at(time, r)?)
                }
            }
            None => CycleOrHold::Cycle(0.),
        })
    }

    fn next_endpoint(&self, cycle: Real, upper: usize) -> Option<(Real, Real)> {
        if upper < self.knots.len() {
            Some((self.time_at(cycle, upper), self.knots[upper].left))
        } else {
            self.repeat
                .map(|r| (Self::cycle_start(r, cycle + 1.), self.knots[0].left))
        }
    }

    /// The one-sided derivative uses the same rounded absolute interval
    /// as the scalar evaluator. No difference of rounded waveform samples
    /// is involved.
    fn segment_slope(
        &self,
        cycle: Real,
        upper: usize,
        time: Real,
        scale: Real,
    ) -> SpiceResult<Real> {
        let (t0, v0, t1, v1) = if upper == 0 {
            let Some(r) = self.repeat else {
                return Ok(0.);
            };
            // At a repeat boundary the incoming segment belongs to the
            // previous cycle. Validate that cycle as well as the new one.
            let previous = self.cycle_at(time.next_down(), r)?;
            let last = self.knots.len() - 1;
            (
                self.time_at(previous, last),
                self.knots[last].right,
                self.time_at(cycle, 0),
                self.knots[0].left,
            )
        } else {
            let Some((end, value)) = self.next_endpoint(cycle, upper) else {
                return Ok(0.);
            };
            (
                self.time_at(cycle, upper - 1),
                self.knots[upper - 1].right,
                end,
                value,
            )
        };
        if !(t0.is_finite() && t1.is_finite() && t0 < t1 && (t0..=t1).contains(&time)) {
            return Err(invalid("unrepresentable Taylor interpolation interval"));
        }
        Ok(scaled_interval_difference(v0, v1, scale, t0, t1))
    }

    fn value_at(&self, time: Real, limit: Limit) -> SpiceResult<Real> {
        self.local_affine(time, 0., limit).map(|(value, _)| value)
    }

    #[expect(
        clippy::float_cmp,
        reason = "external limits are selected at exact generated event times"
    )]
    fn local_affine(&self, time: Real, scale: Real, limit: Limit) -> SpiceResult<(Real, Real)> {
        let cycle = match self.cycle_or_hold(time, limit)? {
            CycleOrHold::Cycle(cycle) => cycle,
            CycleOrHold::Hold(hold) => return Ok((hold, 0.)),
        };
        let upper = self
            .knots
            .partition_point(|k| self.absolute_time(cycle, k.time) <= time);
        if upper == 0 {
            return Ok((self.knots[0].left, 0.));
        }
        let i = upper - 1;
        let left = self.knots[i];
        let t0 = self.time_at(cycle, i);
        let (value, segment_upper) = if time == t0 {
            match limit {
                Limit::Left => (left.left, i),
                Limit::Right => (left.right, upper),
            }
        } else {
            (self.interpolate(cycle, upper, time, t0, left.right)?, upper)
        };
        let slope = if scale == 0. {
            0.
        } else {
            self.segment_slope(cycle, segment_upper, time, scale)?
        };
        Ok((value, slope))
    }

    fn interpolate(
        &self,
        cycle: Real,
        upper: usize,
        time: Real,
        t0: Real,
        v0: Real,
    ) -> SpiceResult<Real> {
        let Some((t1, v1)) = self.next_endpoint(cycle, upper) else {
            return Ok(v0);
        };
        if !(t0 < time && time < t1) {
            return Err(invalid("unrepresentable interpolation interval"));
        }
        let span = t1 - t0;
        let fraction = if span.is_finite() {
            (time - t0) / span
        } else {
            t0.mul_add(-0.5, time * 0.5) / t0.mul_add(-0.5, t1 * 0.5)
        };
        Ok(affine_value(v0, v1, fraction))
    }

    fn time_at(&self, cycle: Real, knot: usize) -> Real {
        self.absolute_time(cycle, self.knots[knot].time)
    }

    fn events(&self, start: Real, end: Real) -> SpiceResult<PwlEvents> {
        let cutoff = self.repeat.and_then(|r| r.limit).map(|stop| stop.time);
        let terminal = cutoff.filter(|time| (start..=end).contains(time));
        let end = cutoff.map_or(end, |time| end.min(time));
        let (cycle, done) = match self.repeat {
            Some(_) if cutoff.is_some_and(|time| start >= time) => (0., true),
            Some(r) if r.hold.is_some() && end < r.origin => (0., true),
            Some(r) => {
                let first = if r.hold.is_some() && start < r.origin {
                    0.
                } else {
                    self.cycle_at(start, r)?
                };
                let last = self.cycle_at(end, r)?;
                // Validate only cycles that can actually produce events;
                // a finite repetition permits arbitrarily distant queries.
                if first < last && !self.spacing_proven(first, last, r) {
                    return Err(invalid(
                        "unrepresentable periodic knot spacing over event window",
                    ));
                }
                (first, false)
            }
            None => (0., false),
        };
        let index = self
            .knots
            .partition_point(|k| self.absolute_time(cycle, k.time) < start);
        Ok(PwlEvents {
            pwl: self.clone(),
            cycle,
            index,
            end,
            terminal,
            done,
        })
    }
}

/// Lazy finite-window sequence of exact prepared source events.
#[derive(Debug, Clone)]
pub struct PreparedEvents(Events);

#[derive(Debug, Clone)]
enum Events {
    Pwl(PwlEvents),
    Structured(StructuredEvents),
    Fixed(std::array::IntoIter<Option<Real>, 2>),
}

impl Events {
    fn fixed(mut times: [Option<Real>; 2], start: Real, end: Real) -> Self {
        times.sort_by(|a, b| match (a, b) {
            (Some(a), Some(b)) => a.total_cmp(b),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        });
        if times[0] == times[1] {
            times[1] = None;
        }
        Self::Fixed(
            times
                .map(|time| time.filter(|t| (start..=end).contains(t)))
                .into_iter(),
        )
    }
}

#[derive(Debug, Clone)]
struct PwlEvents {
    pwl: SidedPwl,
    cycle: Real,
    index: usize,
    end: Real,
    terminal: Option<Real>,
    done: bool,
}

impl PwlEvents {
    fn next_time(&mut self) -> Option<Real> {
        if self.done {
            return self.terminal.take();
        }
        if self.index == self.pwl.knots.len() {
            if self.pwl.repeat.is_none() {
                self.done = true;
                return self.terminal.take();
            }
            self.cycle += 1.;
            self.index = 0;
        }
        let time = self.pwl.time_at(self.cycle, self.index);
        if time > self.end || self.terminal.is_some_and(|terminal| time >= terminal) {
            self.done = true;
            return self.terminal.take();
        }
        self.index += 1;
        Some(time)
    }
}

#[derive(Debug, Clone)]
struct StructuredEvents {
    program: Arc<PwlProgram>,
    next: Option<u64>,
    end: Real,
}

impl StructuredEvents {
    fn next_time(&mut self) -> Option<SpiceResult<Real>> {
        let index = self.next.take()?;
        match self.program.knot(index) {
            Ok(Some(knot)) if knot.time <= self.end => {
                // Even at the closed window endpoint, inspect the successor:
                // rounding can collapse two distinct physical knots onto it.
                let Some(next) = index.checked_add(1) else {
                    return Some(Err(invalid("structured event index overflow")));
                };
                self.next = Some(next);
                Some(Ok(knot.time))
            }
            Ok(_) => None,
            Err(error) => Some(Err(invalid(&error.to_string()))),
        }
    }
}

impl Iterator for PreparedEvents {
    type Item = SpiceResult<WaveformEvent>;
    fn next(&mut self) -> Option<Self::Item> {
        let time = match &mut self.0 {
            Events::Pwl(pwl) => Ok(pwl.next_time()?),
            Events::Structured(events) => events.next_time()?,
            Events::Fixed(times) => Ok(times.find_map(|time| time)?),
        };
        Some(time.map(|time| WaveformEvent {
            time,
            kind: WaveformEventKind::PreparedKnot,
        }))
    }
}
