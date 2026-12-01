//! Spectral projection of the same prepared electrical input network.
//!
//! Input-referred voltage noise is an equivalent command perturbation; it
//! does not necessarily excite the physical input/rail terminals. Keep its
//! transfer separate from the deterministic circuit's port current stamps.
use super::{PreparedDifferentialInput, invalid};
use crate::devices::code_model::rational::LoadedResponse;
use crate::primitives::{Complex, Real, SpiceResult};

const ONE: Complex = Complex::real(1.);

/// Loading policy for an equivalent differential command perturbation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputSpectralLoading {
    /// Include the actual internal input capacitance matrix and damping.
    Physical,
    /// Retain the intrinsic compensation and buffer poles, but do not load
    /// them with the physical input capacitance matrix.
    Unloaded,
}

fn quotient(numerator: Complex, denominator: Complex) -> SpiceResult<Complex> {
    let result = numerator / denominator;
    if denominator == Complex::ZERO || !result.is_finite() {
        return Err(invalid("singular or nonfinite spectral input response"));
    }
    Ok(result)
}

impl PreparedDifferentialInput {
    /// Transfer from a unit differential command, applied symmetrically
    /// about a fixed common-mode voltage, to the final sense differential.
    /// The physical rail excitations are zero. Signed angular frequency
    /// preserves the conjugate response needed by spectral analyses.
    ///
    /// The same immutable rational state-space coefficients used for MNA
    /// supply the frequency response. Physical loading is eliminated in
    /// common/differential coordinates, without a second dynamic model.
    ///
    /// # Errors
    /// Nonfinite frequency, invalid configured GMIN or a singular or
    /// unrepresentable spectral response.
    pub fn differential_response(
        &self,
        angular_frequency: Real,
        configured_gmin: Real,
        loading: InputSpectralLoading,
    ) -> SpiceResult<Complex> {
        if !angular_frequency.is_finite() || !configured_gmin.is_finite() || configured_gmin < 0. {
            return Err(invalid("invalid spectral frequency or configured GMIN"));
        }
        let physical = loading == InputSpectralLoading::Physical;
        let mut preceding = ONE;
        let mut last = None;
        if let Some(compensation) = &self.compensation {
            let response = compensation.spectral(angular_frequency)?;
            if self.buffer.is_some() {
                preceding = quotient(response.transfer, response.denominator)?;
            } else {
                last = Some(response);
            }
        }
        let mut pole = 0.;
        if let Some(buffer) = &self.buffer {
            last = Some(buffer.transfer.spectral(angular_frequency)?);
            pole = buffer.capacitance;
        }
        let Some(last) = last else {
            // An ideal externally imposed input voltage is not changed by
            // any direct terminal capacitance.
            return Ok(ONE);
        };
        let admittance = |cap: Real| {
            Complex::new(
                (cap * self.damping_scale) * configured_gmin,
                cap * angular_frequency,
            )
        };
        let mut shunts = [Complex::imaginary(pole * angular_frequency); 2];
        let mut coupling = Complex::ZERO;
        if physical {
            for (shunt, rail) in shunts.iter_mut().zip(self.rail_capacitance) {
                for cap in rail {
                    *shunt = *shunt + admittance(cap);
                }
            }
            coupling = admittance(self.differential_capacitance);
        }
        let result = preceding * differential_gain(last, shunts, coupling)?;
        if !result.is_finite() {
            return Err(invalid("nonfinite cascaded spectral input response"));
        }
        Ok(result)
    }
}

// Eliminate the two sense-node equations in common/differential
// coordinates. Keep the rational denominator homogeneous: a pole of the
// *open-circuit* response is not necessarily a pole of the loaded network.
fn differential_gain(
    response: LoadedResponse,
    shunts: [Complex; 2],
    coupling: Complex,
) -> SpiceResult<Complex> {
    let LoadedResponse {
        denominator,
        transfer,
        impedance,
    } = response;
    let [plus, minus] = shunts;
    let twice_coupling = Complex::real(2.) * coupling;
    if plus == minus {
        return quotient(transfer, denominator + impedance * (plus + twice_coupling));
    }
    let average = Complex::new(plus.re.midpoint(minus.re), plus.im.midpoint(minus.im));
    let imbalance = Complex::new(plus.re.midpoint(-minus.re), plus.im.midpoint(-minus.im));
    let common = denominator + impedance * average;
    let differential = common + impedance * twice_coupling;
    let cross = impedance * imbalance;

    // Scale before forming products in the two-by-two determinant. This
    // also avoids needlessly squaring a large common-mode admittance.
    let scale = [common, differential, cross]
        .into_iter()
        .fold(0_f64, |scale, value| {
            scale.max(value.re.abs()).max(value.im.abs())
        });
    if scale == 0. || !scale.is_finite() {
        return Err(invalid("singular or nonfinite spectral loading"));
    }
    let scale = Complex::real(scale);
    let common = common / scale;
    let differential = differential / scale;
    let cross = cross / scale;
    let cross_product = cross * cross;
    let determinant = common * differential - cross_product;
    quotient((transfer / scale) * common, determinant)
}
