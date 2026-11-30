//! Explicit prepared polar transfer; never inferred from a dialect flag.
use super::{SourceModel, fir::Fir, numeric_scalar, numeric_vector};
use crate::netlist::ast::ModelCard;
use crate::primitives::{Complex, Real, SpiceError, SpiceResult};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("polar_xfer: {message}"))
}

#[derive(Debug, Clone, Copy)]
enum Endpoint {
    Error,
    Hold,
    Zero,
}

impl Endpoint {
    fn parse(value: Real) -> SpiceResult<Self> {
        match value {
            0. => Ok(Self::Error),
            1. => Ok(Self::Hold),
            2. => Ok(Self::Zero),
            _ => Err(invalid(
                "endpoint policy must be 0 (error), 1 (hold) or 2 (zero)",
            )),
        }
    }
}

#[derive(Debug)]
pub(super) struct PolarResponse {
    rows: Vec<[Real; 3]>,
    dc: Real,
    scale: Real,
    low: Endpoint,
    high: Endpoint,
    pub(super) fir: Option<Fir>,
}

pub(super) fn interpolate(a: Real, b: Real, t: Real) -> Real {
    if a.is_sign_negative() == b.is_sign_negative() {
        t.mul_add(b - a, a)
    } else {
        (1. - t).mul_add(a, t * b)
    }
}

fn log_ratio(high: Real, low: Real) -> Real {
    let relative = (high - low) / low;
    if relative.is_finite() {
        relative.ln_1p()
    } else {
        high.ln() - low.ln()
    }
}

fn gain(db: Real, degrees: Real, scale: Real) -> SpiceResult<Complex> {
    let magnitude = 10_f64.powf(db / 20.);
    if magnitude == 0. || !magnitude.is_finite() {
        return Err(invalid("unrepresentable magnitude"));
    }
    let magnitude = magnitude * scale;
    let (sin, cos) = degrees.rem_euclid(360.).to_radians().sin_cos();
    let value = Complex::new(magnitude * cos, magnitude * sin);
    if !value.is_finite() {
        return Err(invalid("unrepresentable scaled gain"));
    }
    Ok(value)
}

impl PolarResponse {
    pub(super) fn compile(card: &ModelCard) -> SpiceResult<Self> {
        SourceModel::PolarTransfer.validate_parameters(card)?;
        let mut rows = None;
        let mut dc = None;
        let mut low = None;
        let mut high = None;
        let mut scale = 1.;
        let mut delf = None;
        let mut maxf = None;
        let mut causal_tol = None;
        for parameter in &card.parameters {
            match parameter.name.as_str() {
                "table" => rows = Some(numeric_vector(parameter)?),
                "dc_gain" => dc = Some(numeric_scalar(parameter)?),
                "scale" => scale = numeric_scalar(parameter)?,
                "low_policy" => low = Some(Endpoint::parse(numeric_scalar(parameter)?)?),
                "high_policy" => high = Some(Endpoint::parse(numeric_scalar(parameter)?)?),
                "delf" => delf = Some(numeric_scalar(parameter)?),
                "maxf" => maxf = Some(numeric_scalar(parameter)?),
                "causal_tol" => causal_tol = Some(numeric_scalar(parameter)?),
                _ => return Err(invalid("unsupported preparation policy")),
            }
        }
        let values = rows.ok_or_else(|| invalid("table is required"))?;
        let (rows, remainder) = values.as_chunks::<3>();
        if rows.is_empty() || !remainder.is_empty() {
            return Err(invalid("table requires frequency, dB, degree triples"));
        }
        let mut last = 0.;
        for &[frequency, db, degrees] in rows {
            if frequency <= last {
                return Err(invalid(
                    "table frequencies must be positive and strictly increasing",
                ));
            }
            gain(db, degrees, scale)?;
            last = frequency;
        }
        let dc = dc.ok_or_else(|| invalid("explicit dc_gain is required"))? * scale;
        if !dc.is_finite() {
            return Err(invalid("unrepresentable scaled DC gain"));
        }
        let mut response = Self {
            rows: rows.to_vec(),
            dc,
            scale,
            low: low.ok_or_else(|| invalid("explicit low_policy is required"))?,
            high: high.ok_or_else(|| invalid("explicit high_policy is required"))?,
            fir: None,
        };
        response.fir = match (delf, maxf, causal_tol) {
            (None, None, None) => None,
            (Some(delf), Some(maxf), Some(tol)) => Some(Fir::compile(&response, delf, maxf, tol)?),
            _ => {
                return Err(invalid(
                    "convolution requires delf, maxf and causal_tol together",
                ));
            }
        };
        Ok(response)
    }

    pub(super) const fn dc(&self) -> Real {
        self.dc
    }

    fn endpoint(&self, policy: Endpoint, row: [Real; 3]) -> SpiceResult<Complex> {
        match policy {
            Endpoint::Error => Err(invalid("frequency outside prepared table")),
            Endpoint::Hold => gain(row[1], row[2], self.scale),
            Endpoint::Zero => Ok(Complex::ZERO),
        }
    }

    pub(super) fn at(&self, frequency: Real) -> SpiceResult<Complex> {
        if !frequency.is_finite() || frequency < 0. {
            return Err(invalid("invalid analysis frequency"));
        }
        if frequency == 0. {
            return Ok(Complex::real(self.dc));
        }
        let upper = self.rows.partition_point(|row| row[0] <= frequency);
        if upper == 0 {
            return self.endpoint(self.low, self.rows[0]);
        }
        let [lo, db, degrees] = self.rows[upper - 1];
        if frequency == lo {
            return gain(db, degrees, self.scale);
        }
        if upper == self.rows.len() {
            return self.endpoint(self.high, self.rows[upper - 1]);
        }
        let [hi, next_db, next_degrees] = self.rows[upper];
        gain(
            interpolate(db, next_db, log_ratio(frequency, lo) / log_ratio(hi, lo)),
            interpolate(degrees, next_degrees, (frequency - lo) / (hi - lo)),
            self.scale,
        )
    }
}
