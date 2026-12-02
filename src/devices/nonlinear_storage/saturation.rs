//! Analytic monotonic magnetic flux, sharing nonlinear storage integration.
use super::StoragePoint;
use crate::maths::taylor::Jet;
use crate::primitives::{Real, SpiceError, SpiceResult};

/// Monotonic saturating flux Phi(i)=Lsat*i+(L0-Lsat)*I0*atan(i/I0).
/// The inductance is the derivative of this flux, not Phi(i)/i.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaturatingFlux {
    low_field: Real,
    saturated: Real,
    knee: Real,
}

impl SaturatingFlux {
    /// Prepare a positive, non-increasing differential inductance.
    /// # Errors
    /// Invalid or nonrepresentable inductance or current scale.
    pub fn new(low_field: Real, saturated: Real, knee: Real) -> SpiceResult<Self> {
        if !low_field.is_finite()
            || !saturated.is_finite()
            || saturated <= 0.
            || low_field < saturated
            || !knee.is_finite()
            || knee <= 0.
            || !(1. / knee).is_finite()
        {
            return Err(SpiceError::circuit("invalid saturating magnetic flux law"));
        }
        Ok(Self {
            low_field,
            saturated,
            knee,
        })
    }

    /// Return the signed stored flux (Wb) and differential inductance (H).
    /// # Errors
    /// Nonfinite current or constitutive result.
    pub fn evaluate(self, current: Real) -> SpiceResult<(Real, Real)> {
        let point = self.at(current)?;
        Ok((point.stored, point.differential))
    }

    pub(super) fn at(self, current: Real) -> SpiceResult<StoragePoint> {
        let delta = self.low_field - self.saturated;
        let magnitude = current.abs();
        // Scale before squaring; atan2 preserves the correct limit even if
        // current/knee is too large to represent.
        let (integral, slope) = if magnitude <= self.knee {
            let ratio = current / self.knee;
            let integral = if ratio == 0. {
                current
            } else {
                current * (ratio.atan() / ratio)
            };
            (integral, delta / ratio.mul_add(ratio, 1.))
        } else {
            let ratio = self.knee / magnitude;
            (
                self.knee * current.atan2(self.knee),
                ((delta * ratio) * ratio) / ratio.mul_add(ratio, 1.),
            )
        };
        let point = StoragePoint {
            stored: self.saturated.mul_add(current, delta * integral),
            differential: self.saturated + slope,
        };
        if !point.stored.is_finite() || !point.differential.is_finite() || point.differential <= 0.
        {
            return Err(SpiceError::circuit("nonfinite saturating magnetic flux"));
        }
        Ok(point)
    }

    pub(super) fn taylor(self, current: &Jet) -> SpiceResult<(Jet, Jet)> {
        let center = current.value();
        let point = self.at(center)?;
        let scale = self.knee.max(center.abs());
        let normalized = Jet::from_coefficients(
            current
                .coefficients()
                .iter()
                .map(|value| *value / scale)
                .collect(),
        )?;
        let ratio = self.knee / scale;
        let numerator = ((self.low_field - self.saturated) * ratio) * ratio;
        let denominator = normalized.multiply(&normalized).offset(ratio * ratio);
        let gradient = denominator
            .reciprocal()?
            .scale(numerator)
            .offset(self.saturated);
        let value = current.compose_derivative(point.stored, &gradient);
        value.check()?;
        gradient.check()?;
        Ok((value, gradient))
    }
}
