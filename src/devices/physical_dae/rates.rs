//! Non-exact differential storage laws. A rate is not a charge potential:
//! the two Jacobians are with respect to the instantaneous state and its
//! physical time derivative, independently. Never infer either from a
//! companion conductance or the derivative of C(x)*v.

use super::{RateSample, TaylorContext, TaylorControl, absolute_gradients};
use crate::maths::taylor::{Jet, differential::Differential};
use crate::maths::{SparseMatrix, Vector};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// The coefficients of R(x, dx/dt, t), and its independent partials.
/// A state germ of order n determines only rate coefficients 0..n-1.
#[derive(Default)]
pub struct RateTaylor {
    /// Rate residual in physical units, not normalized-time units.
    pub residual: Vec<Vector>,
    /// Partial R / partial x, holding dx/dt fixed.
    pub state_jacobian: Vec<SparseMatrix>,
    /// Partial R / partial (dx/dt), holding x fixed.
    pub velocity_jacobian: Vec<SparseMatrix>,
    coefficients: usize,
    residual_spare: super::workspace::VectorDegrees,
    state_spare: super::workspace::MatrixDegrees,
    velocity_spare: super::workspace::MatrixDegrees,
}

impl RateTaylor {
    pub(super) fn reset(&mut self, width: usize, order: usize) -> SpiceResult<()> {
        self.residual_spare
            .reset(&mut self.residual, order, width)?;
        self.state_spare
            .reset(&mut self.state_jacobian, order, width);
        self.velocity_spare
            .reset(&mut self.velocity_jacobian, order, width);
        self.coefficients = 0;
        Ok(())
    }

    fn account(&mut self, count: usize) -> SpiceResult<()> {
        self.coefficients = self
            .coefficients
            .checked_add(count)
            .filter(|&n| n <= 8_388_608)
            .ok_or_else(|| {
                SpiceError::circuit("physical Taylor rate coefficient budget exceeded")
            })?;
        Ok(())
    }

    pub(super) fn validate(&mut self) -> SpiceResult<()> {
        for matrix in self
            .state_jacobian
            .iter_mut()
            .chain(&mut self.velocity_jacobian)
        {
            matrix.fold_duplicates();
            if matrix
                .triplets()
                .iter()
                .any(|entry| !entry.value.is_finite())
            {
                return Err(SpiceError::circuit(
                    "nonfinite physical Taylor rate Jacobian",
                ));
            }
        }
        if self.residual.iter().any(|vector| !vector.is_finite()) {
            return Err(SpiceError::circuit(
                "nonfinite physical Taylor rate residual",
            ));
        }
        Ok(())
    }

    pub(super) fn reverse(&mut self) -> SpiceResult<()> {
        super::negate_odd_vectors(&mut self.residual);
        super::negate_odd_matrices(&mut self.state_jacobian)?;
        super::negate_odd_matrices(&mut self.velocity_jacobian)
    }

    fn add_row(&mut self, row: usize, sign: Real, law: &OneForm) -> SpiceResult<()> {
        let order = self.residual.len();
        self.account(order.saturating_mul(1 + law.state.len() + law.velocity.len()))?;
        for (vector, &coefficient) in self.residual.iter_mut().zip(law.value.coefficients()) {
            vector.add_to(row, sign * coefficient)?;
        }
        for (matrices, terms) in [
            (&mut self.state_jacobian, &law.state),
            (&mut self.velocity_jacobian, &law.velocity),
        ] {
            for (column, partial) in terms {
                for (matrix, &coefficient) in matrices.iter_mut().zip(partial.coefficients()) {
                    matrix.add(row, *column, sign * coefficient)?;
                }
            }
        }
        Ok(())
    }
}

/// One differential branch C(x,t) * d(v)/dt. A sum of these branches
/// represents an arbitrary linear one-form in the state velocities.
struct OneForm {
    value: Jet,
    state: Vec<(usize, Jet)>,
    velocity: Vec<(usize, Jet)>,
}

impl OneForm {
    fn new<const N: usize>(
        coefficient: &Differential<N>,
        controls: &[TaylorControl; N],
        drive: TaylorControl,
        drive_value: &Jet,
        scale: Real,
        physical_scale: Real,
    ) -> SpiceResult<Self> {
        let order = drive_value.order();
        let mut slope = [0.; crate::maths::taylor::MAX_ORDER];
        let mut degree = 1.;
        for (rate, &value) in slope.iter_mut().zip(&drive_value.coefficients()[1..]) {
            *rate = (degree / scale) * value;
            degree += 1.;
        }
        let slope = Jet::from_coefficients(slope[..order].iter().copied())?;
        let coefficient_value =
            Jet::from_coefficients(coefficient.value.coefficients()[..order].iter().copied())?;
        let value = coefficient_value.multiply(&slope).scale(physical_scale);
        value.check()?;
        let mut state = absolute_gradients(coefficient, controls);
        for (_, gradient) in &mut state {
            *gradient = Jet::from_coefficients(gradient.coefficients()[..order].iter().copied())?
                .multiply(&slope)
                .scale(physical_scale);
            gradient.check()?;
        }
        let mut velocity = Vec::new();
        if drive.rows[0] != drive.rows[1] {
            for (row, sign) in drive
                .rows
                .into_iter()
                .zip([drive.polarity, -drive.polarity])
            {
                if let Some(row) = row {
                    let gradient = coefficient_value.clone().scale(sign * physical_scale);
                    gradient.check()?;
                    velocity.push((row, gradient));
                }
            }
        }
        Ok(Self {
            value,
            state,
            velocity,
        })
    }
}

impl TaylorContext<'_> {
    /// Stamp a signed non-exact differential branch. Its value depends on
    /// all controls, while only the declared drive is differentiated in
    /// physical time. The returned rate is in device history units.
    pub(crate) fn rate_branch<const N: usize>(
        &mut self,
        rows: [Option<usize>; 2],
        coefficient: &Differential<N>,
        controls: &[TaylorControl; N],
        drive: TaylorControl,
        physical_scale: Real,
        slot: usize,
    ) -> SpiceResult<()> {
        let order = self.time.order();
        if coefficient.value.order() != order
            || coefficient
                .gradient
                .iter()
                .flatten()
                .any(|g| g.order() != order)
        {
            return Err(SpiceError::circuit("invalid physical Taylor rate order"));
        }
        if order == 0 {
            return Err(SpiceError::circuit(
                "non-exact rate laws require at least one Taylor derivative",
            ));
        }
        let time_scale = self.time.coefficients()[1];
        if !time_scale.is_finite() || time_scale == 0. || !physical_scale.is_finite() {
            return Err(SpiceError::circuit("invalid physical Taylor rate scale"));
        }
        let drive_value = self
            .variable(drive.rows[0])?
            .add(&self.variable(drive.rows[1])?.scale(-1.))
            .scale(drive.polarity);
        let law = OneForm::new(
            coefficient,
            controls,
            drive,
            &drive_value,
            time_scale,
            physical_scale,
        )?;
        let history_rate = coefficient.value.value() * (drive_value.coefficients()[1] / time_scale);
        if !history_rate.is_finite() {
            return Err(SpiceError::circuit(
                "nonfinite physical Taylor history rate",
            ));
        }
        if rows[0] != rows[1] {
            self.observe_branch(rows, &law.value, false);
            let rate = self.output.rate_workspace(self.state[0].len(), order)?;
            for (row, sign) in rows.into_iter().zip([1., -1.]) {
                if let Some(row) = row {
                    rate.add_row(row, sign, &law)?;
                }
            }
        }
        let absolute = self
            .state_rows
            .start
            .checked_add(slot)
            .filter(|&index| index.saturating_add(1) < self.state_rows.end)
            .ok_or_else(|| SpiceError::circuit("invalid physical rate history slot"))?;
        if self
            .output
            .rate_history
            .insert(
                absolute,
                RateSample {
                    drive,
                    rate: history_rate,
                },
            )
            .is_some()
        {
            return Err(SpiceError::circuit("duplicate physical rate history slot"));
        }
        Ok(())
    }
}
