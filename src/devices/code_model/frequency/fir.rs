//! Bounded causal sampled convolution, with accepted-history ownership.
use super::polar::PolarResponse;
use crate::devices::delay::{DelayHistory, WaveformUpdate};
use crate::maths::fft::{Direction, FftPlan};
use crate::primitives::{Complex, Real, SpiceError, SpiceResult, exact_nonnegative_integer};

const MAX_FFT_POINTS: usize = 32768;
const MAX_HISTORY_POINTS: usize = 1 << 20;

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("polar_xfer convolution: {message}"))
}

#[derive(Debug)]
pub(super) struct Fir {
    dt: Real,
    taps: Vec<(Real, Real)>,
    duration: Real,
}

impl Fir {
    pub(super) fn compile(
        response: &PolarResponse,
        delf: Real,
        maxf: Real,
        tol: Real,
    ) -> SpiceResult<Self> {
        if delf <= 0. || maxf <= 0. || !(0. < tol && tol < 1.) {
            return Err(invalid(
                "positive delf/maxf and 0 < causal_tol < 1 required",
            ));
        }
        let count = exact_nonnegative_integer((2. * (maxf / delf)).ceil().max(2.))
            .and_then(usize::checked_next_power_of_two)
            .filter(|&n| n <= MAX_FFT_POINTS)
            .ok_or_else(|| invalid("FFT point limit exceeded"))?;
        let half = count / 2;
        let dt = 0.5 / maxf;
        let half_real = Real::from(u32::try_from(half).map_err(|_| invalid("FFT size"))?);
        if dt <= 0. || !(dt * half_real).is_finite() {
            return Err(invalid("unrepresentable sampling duration"));
        }
        let mut spectrum = vec![Complex::ZERO; count];
        for k in 0..=half {
            let fraction =
                Real::from(u32::try_from(k).map_err(|_| invalid("FFT index"))?) / half_real;
            let value = response.at(maxf * fraction)?;
            spectrum[k] = value;
            if k != 0 && k != half {
                spectrum[count - k] = Complex::new(value.re, -value.im);
            }
        }
        let scale = spectrum
            .iter()
            .map(|z| z.re.abs().max(z.im.abs()))
            .fold(0., Real::max);
        if scale == 0. {
            return Ok(Self {
                dt,
                taps: vec![(0., 0.)],
                duration: 0.,
            });
        }
        for value in &mut spectrum {
            *value = Complex::new(value.re / scale, value.im / scale);
        }
        let mut error = spectrum[half].im.abs();
        spectrum[half].im = 0.;
        let fft = FftPlan::new(count, FftPlan::work_estimate(count, 1)?)?;
        fft.transform(&mut spectrum, &mut fft.scratch()?, Direction::Inverse)?;
        // Negative periodic time, including the ambiguous half-period bin,
        // is not causal. Charge discarded support and imaginary residue to
        // the explicit approximation budget, rather than silently wrapping.
        error += spectrum[half..].iter().map(|z| z.re.abs()).sum::<Real>();
        error += spectrum.iter().map(|z| z.im.abs()).sum::<Real>();
        if error > tol {
            return Err(invalid(
                "noncausal or non-real sampled response exceeds causal_tol",
            ));
        }
        let mut coefficients: Vec<Real> = spectrum[..half].iter().map(|z| z.re).collect();
        // Remove negligible taps under a global L1 bound, reserving room
        // for the DC correction. This also avoids numerical-noise arrivals.
        let cutoff = (tol - error) / (4. * half_real);
        for tap in &mut coefficients[1..] {
            if tap.abs() <= cutoff {
                error += tap.abs();
                *tap = 0.;
            }
        }
        let correction = response.dc() / scale - coefficients.iter().sum::<Real>();
        if error + correction.abs() > tol {
            return Err(invalid(
                "causal truncation and DC correction exceed causal_tol",
            ));
        }
        coefficients[0] += correction;
        let mut taps = Vec::new();
        for (index, coefficient) in coefficients.into_iter().enumerate() {
            if coefficient != 0. || index == 0 {
                let delay =
                    Real::from(u32::try_from(index).map_err(|_| invalid("tap index"))?) * dt;
                let coefficient = coefficient * scale;
                if !coefficient.is_finite() {
                    return Err(invalid("unrepresentable impulse coefficient"));
                }
                taps.push((delay, coefficient));
            }
        }
        let duration = taps.last().map_or(0., |tap| tap.0);
        Ok(Self { dt, taps, duration })
    }

    pub(super) const fn step(&self) -> Real {
        self.dt
    }

    pub(super) fn start(&self, input: Real) -> WaveformUpdate {
        let mut samples = Vec::new();
        if self.duration > 0. {
            samples.push((-self.duration, vec![input]));
        }
        samples.push((0., vec![input]));
        WaveformUpdate {
            reset: Some(samples),
            ..WaveformUpdate::default()
        }
    }

    /// The current trial input is a symbolic coefficient, never stored in
    /// history. Within the current interval use linear interpolation from
    /// the last accepted sample to that unknown (implicit MNA stamp).
    pub(super) fn trial(&self, history: &DelayHistory, time: Real) -> SpiceResult<(Real, Real)> {
        let samples = history.as_waveform()?.samples::<1>()?;
        let times = samples.times();
        let last = times.len() - 1;
        let latest = times[last];
        if time <= latest {
            return Err(invalid("trial time must follow accepted history"));
        }
        let mut direct = 0.;
        let mut known = 0.;
        for &(delay, tap) in &self.taps {
            let target = time - delay;
            if target > latest {
                let fraction = ((target - latest) / (time - latest)).clamp(0., 1.);
                direct = tap.mul_add(fraction, direct);
                known = (tap * (1. - fraction)).mul_add(samples.sample(last)[0], known);
                continue;
            }
            let upper = samples.lower_bound(target);
            let value = if upper == 0 || times[upper] == target {
                samples.sample(upper)[0]
            } else {
                let fraction = (target - times[upper - 1]) / (times[upper] - times[upper - 1]);
                super::polar::interpolate(
                    samples.sample(upper - 1)[0],
                    samples.sample(upper)[0],
                    fraction,
                )
            };
            known = tap.mul_add(value, known);
        }
        if !direct.is_finite() || !known.is_finite() {
            return Err(invalid("nonfinite convolution trial"));
        }
        Ok((direct, known))
    }

    pub(super) fn accept(
        &self,
        history: &DelayHistory,
        time: Real,
        input: Real,
        reltol: Real,
        abstol: Real,
    ) -> SpiceResult<WaveformUpdate> {
        let samples = history.as_waveform()?.samples::<1>()?;
        let times = samples.times();
        let last = times.len() - 1;
        // Keep two preceding knots for slope-change detection as well as
        // the full interpolation bracket for the longest retained delay.
        let drop_front = samples
            .lower_bound(time - self.duration)
            .saturating_sub(1)
            .min(last.saturating_sub(1));
        if times.len() - drop_front >= MAX_HISTORY_POINTS {
            return Err(invalid("accepted history point limit exceeded"));
        }
        let mut update = WaveformUpdate {
            drop_front,
            append: Some((time, vec![input])),
            ..WaveformUpdate::default()
        };
        if last > 0 {
            let previous = samples.sample(last - 1)[0];
            let latest = samples.sample(last)[0];
            let slope = (latest - previous) / (times[last] - times[last - 1]);
            let extrapolated = slope.mul_add(time - times[last], latest);
            if (input - extrapolated).abs()
                > reltol.mul_add(input.abs().max(extrapolated.abs()), abstol)
            {
                for &(delay, _) in &self.taps {
                    let arrival = times[last] + delay;
                    if arrival > time && arrival.is_finite() {
                        update.breakpoints.push(arrival);
                    }
                }
            }
        }
        Ok(update)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trial_is_affine_and_does_not_commit_history() -> SpiceResult<()> {
        let fir = Fir {
            dt: 1.,
            taps: vec![(0., 0.25), (1., 0.5), (2., 0.25)],
            duration: 2.,
        };
        let mut history = DelayHistory::waveform(1);
        history.apply(&crate::devices::delay::DelayUpdate::Waveform(fir.start(2.)))?;
        history.apply(&crate::devices::delay::DelayUpdate::Waveform(
            fir.accept(&history, 1., 4., 1e-6, 1e-12)?,
        ))?;
        let saved = history.clone();
        let (direct, known) = fir.trial(&history, 3.)?;
        // x(3) is a trial unknown; x(2) is halfway between x(1) and x(3).
        assert_eq!((direct, known), (0.5, 2.));
        let (direct, known) = fir.trial(&history, 1.5)?;
        assert_eq!((direct, known), (0.25, 2.));
        assert_eq!(history, saved);
        history.apply(&crate::devices::delay::DelayUpdate::Waveform(
            fir.accept(&history, 1.5, 3., 1e-6, 1e-12)?,
        ))?;
        let (direct, known) = fir.trial(&history, 2.)?;
        assert_eq!((direct, known), (0.25, 2.5));
        history.apply(&crate::devices::delay::DelayUpdate::Waveform(
            fir.start(-1.),
        ))?;
        let (direct, known) = fir.trial(&history, 0.5)?;
        assert_eq!((direct, known), (0.25, -0.75));
        Ok(())
    }
}
