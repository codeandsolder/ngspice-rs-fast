//! Physical bias acceptance from the original device contributions.
//!
//! The folded Jacobian is not a physical current scale. In a high-slope
//! nonlinear device J*x and its affine source can be much larger than the
//! terminal current. Capture contributions at the tentative accepted load,
//! retaining device boundaries until the row is measured.
use super::Triplet;
use crate::maths::Vector;
use crate::primitives::{ExactSum, Real, SpiceError, SpiceResult};

#[derive(Clone, Copy, Debug)]
struct Term {
    row: usize,
    group: usize,
    left: Real,
    right: Real,
}

#[derive(Clone, Copy, Debug)]
struct Direct {
    row: usize,
    residual: Real,
    electrical: bool,
}

/// Absolute tolerance weights in the actual equation's units, independent
/// of the coordinate stored in the same MNA row. A transformed physical
/// equation carries the same transformation on its absolute tolerance.
#[derive(Clone, Copy, Debug)]
pub(crate) struct EquationUnits {
    current: Real,
    voltage: Real,
}

impl EquationUnits {
    pub(crate) const CURRENT: Self = Self::weighted(1., 0.);
    pub(crate) const VOLTAGE: Self = Self::weighted(0., 1.);
    pub(crate) const FAMILY: Self = Self::weighted(0., 0.);

    pub(crate) const fn weighted(current: Real, voltage: Real) -> Self {
        Self { current, voltage }
    }

    fn absolute(self, current: Real, voltage: Real) -> Real {
        self.current.mul_add(current, self.voltage * voltage)
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Row {
    affine_scale: Real,
    has_matrix: bool,
    nonelectrical: bool,
    forced_weight: Option<Real>,
    equation: Option<EquationUnits>,
    equation_scale: Option<Real>,
}

#[derive(Clone, Debug)]
pub(super) struct BiasResidual {
    rows: Vec<Row>,
    terms: Vec<Term>,
    direct: Vec<Direct>,
    correction_jacobian: Vec<Triplet>,
    group: usize,
    matrix_end: usize,
    rhs_end: usize,
}

/// Default physical meaning of a row without an explicit owned equation.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum DefaultRow {
    Kcl,
    Voltage,
    Family,
}

#[derive(Clone, Copy)]
pub(crate) struct Tolerance<F> {
    pub default_row: F,
    pub relative: Real,
    pub current: Real,
    pub voltage: Real,
}

impl Row {
    fn limit(
        self,
        row: usize,
        physical_scale: Real,
        tolerance: &Tolerance<impl Fn(usize) -> DefaultRow>,
    ) -> Real {
        let default = (tolerance.default_row)(row);
        let (absolute, scale) = match (self.forced_weight, self.equation) {
            (Some(weight), _) => (tolerance.voltage * weight, self.affine_scale),
            (None, Some(units)) => (
                units.absolute(tolerance.current, tolerance.voltage),
                self.equation_scale
                    .unwrap_or_else(|| self.affine_scale.max(physical_scale)),
            ),
            (None, None) if self.nonelectrical || default == DefaultRow::Family => {
                // A family-defined residual has no engine-defined electrical absolute tolerance.
                (0., self.affine_scale.max(physical_scale))
            }
            (None, None) if default == DefaultRow::Voltage => {
                (tolerance.voltage, self.affine_scale)
            }
            (None, None) => (tolerance.current, physical_scale),
        };
        tolerance.relative.mul_add(scale, absolute)
    }
}

impl BiasResidual {
    pub(super) fn new(rows: usize) -> SpiceResult<Self> {
        Ok(Self {
            rows: crate::primitives::filled_vec(rows, Row::default(), "bias residual rows")?,
            terms: Vec::new(),
            direct: Vec::new(),
            correction_jacobian: Vec::new(),
            group: 0,
            matrix_end: 0,
            rhs_end: 0,
        })
    }

    pub(super) fn reset(&mut self) {
        self.rows.fill(Row::default());
        self.terms.clear();
        self.direct.clear();
        self.correction_jacobian.clear();
        self.group = 0;
        self.matrix_end = 0;
        self.rhs_end = 0;
    }

    pub(super) fn physical(
        &mut self,
        row: usize,
        residual: Real,
        electrical: bool,
    ) -> SpiceResult<()> {
        self.direct
            .try_reserve(1)
            .map_err(|error| allocation(&error))?;
        self.direct.push(Direct {
            row,
            residual,
            electrical,
        });
        Ok(())
    }

    pub(super) fn equation(
        &mut self,
        row: usize,
        units: EquationUnits,
        scale: Option<Real>,
    ) -> SpiceResult<()> {
        if [units.current, units.voltage]
            .into_iter()
            .chain(scale)
            .any(|value| !value.is_finite() || value < 0.)
        {
            return Err(invalid());
        }
        let info = self.rows.get_mut(row).ok_or_else(invalid)?;
        info.equation = Some(units);
        info.equation_scale = scale;
        Ok(())
    }

    pub(super) fn force(&mut self, row: usize, weight: Real) -> SpiceResult<()> {
        self.rows.get_mut(row).ok_or_else(invalid)?.forced_weight = Some(weight);
        Ok(())
    }

    fn term(&mut self, row: usize, left: Real, right: Real, direct: bool) -> SpiceResult<()> {
        if !left.is_finite() || !right.is_finite() {
            return Err(invalid());
        }
        let info = self.rows.get_mut(row).ok_or_else(invalid)?;
        if !direct {
            info.affine_scale = info.affine_scale.max(left.abs() * right.abs());
        }
        self.terms
            .try_reserve(1)
            .map_err(|error| allocation(&error))?;
        self.terms.push(Term {
            row,
            group: self.group,
            left,
            right,
        });
        Ok(())
    }

    /// Retain the complete contribution of one device, including all its
    /// terminals sharing a global row. Prepared devices supply their exact
    /// physical residual directly, avoiding reconstruction from an affine RHS.
    pub(super) fn capture(
        &mut self,
        matrix: &[Triplet],
        rhs: &[(usize, Real)],
        x: &Vector,
    ) -> SpiceResult<()> {
        let entries = matrix.get(self.matrix_end..).ok_or_else(invalid)?;
        let sources = rhs.get(self.rhs_end..).ok_or_else(invalid)?;
        self.direct.sort_unstable_by_key(|term| term.row);
        for term in entries {
            let value = x.get(term.col).ok_or_else(invalid)?;
            let info = self.rows.get_mut(term.row).ok_or_else(invalid)?;
            info.has_matrix = true;
            info.affine_scale = info.affine_scale.max(term.value.abs() * value.abs());
            if self
                .direct
                .binary_search_by_key(&term.row, |direct| direct.row)
                .is_err()
            {
                self.term(term.row, term.value, value, false)?;
            }
        }
        for &(row, value) in sources {
            let info = self.rows.get_mut(row).ok_or_else(invalid)?;
            info.affine_scale = info.affine_scale.max(value.abs());
            if self
                .direct
                .binary_search_by_key(&row, |direct| direct.row)
                .is_err()
            {
                self.term(row, -value, 1., false)?;
            }
        }
        // Move the scratch allocation out while adding the direct terms.
        let mut direct = std::mem::take(&mut self.direct);
        for term in &direct {
            let info = self.rows.get_mut(term.row).ok_or_else(invalid)?;
            info.nonelectrical |= !term.electrical;
            self.term(term.row, term.residual, 1., true)?;
        }
        direct.clear();
        self.direct = direct;
        self.matrix_end = matrix.len();
        self.rhs_end = rhs.len();
        self.group = self.group.checked_add(1).ok_or_else(invalid)?;
        Ok(())
    }

    /// A forced bias row is a replacement equation, not the original KCL.
    /// Its terms must come from the final edited original stamp ledger.
    pub(super) fn finish(
        &mut self,
        matrix: &[Triplet],
        rhs: &[(usize, Real)],
        x: &Vector,
        corrected: bool,
    ) -> SpiceResult<()> {
        if corrected {
            self.correction_jacobian
                .try_reserve(matrix.len())
                .map_err(|error| allocation(&error))?;
            self.correction_jacobian.extend_from_slice(matrix);
        }
        if !self.rows.iter().any(|row| row.forced_weight.is_some()) {
            return Ok(());
        }
        self.terms
            .retain(|term| self.rows[term.row].forced_weight.is_none());
        for row in &mut self.rows {
            if row.forced_weight.is_some() {
                row.affine_scale = 0.;
                row.has_matrix = false;
            }
        }
        for term in matrix {
            if self.rows[term.row].forced_weight.is_some() {
                self.rows[term.row].has_matrix = true;
                self.term(
                    term.row,
                    term.value,
                    x.get(term.col).ok_or_else(invalid)?,
                    false,
                )?;
            }
        }
        for &(row, value) in rhs {
            if self.rows[row].forced_weight.is_some() {
                self.term(row, -value, 1., false)?;
            }
        }
        Ok(())
    }

    pub(super) fn converged(
        &mut self,
        x: &Vector,
        lost_update: Option<&[Real]>,
        tolerance: &Tolerance<impl Fn(usize) -> DefaultRow>,
    ) -> SpiceResult<bool> {
        self.terms
            .sort_unstable_by_key(|term| (term.row, term.group));
        self.correction_jacobian
            .sort_unstable_by_key(|term| term.row);
        let mut jacobian = self.correction_jacobian.iter().peekable();
        let mut terms = self.terms.iter().peekable();
        for (row, info) in self.rows.iter().enumerate() {
            let mut residual = ExactSum::new();
            let mut physical_scale: Real = 0.;
            while let Some(group) = terms
                .peek()
                .filter(|term| term.row == row)
                .map(|term| term.group)
            {
                let mut device = ExactSum::new();
                while let Some(term) = terms.next_if(|term| term.row == row && term.group == group)
                {
                    residual.add_product(term.left, term.right);
                    device.add_product(term.left, term.right);
                }
                physical_scale = physical_scale.max(device.rounded_sum().abs());
            }
            if !info.has_matrix {
                // Same empty-row assignment as the existing absolute and
                // correction-coordinate solvers: x = b.
                let value = x.get(row).ok_or_else(invalid)?;
                residual.add_product(value, 1.);
                physical_scale = physical_scale.max(value.abs());
            }
            let limit = info.limit(row, physical_scale, tolerance);
            let value = residual.rounded_sum();
            if !value.is_finite() || !limit.is_finite() {
                return Ok(false);
            }
            let needs_correction = value.abs() > limit;
            // The correction-coordinate solve may recover an accurate
            // branch current while its nodal increment rounds to zero.
            // Test the actual lost, signed update against the original
            // Jacobian rather than inflating the physical tolerance by
            // a large affine product or an arbitrary roundoff allowance.
            while let Some(term) = jacobian.next_if(|term| term.row == row) {
                if needs_correction && let Some(update) = lost_update {
                    residual.add_product(term.value, *update.get(term.col).ok_or_else(invalid)?);
                }
            }
            if needs_correction
                && !info.has_matrix
                && let Some(update) = lost_update
            {
                residual.add_product(1., *update.get(row).ok_or_else(invalid)?);
            }
            if needs_correction {
                let corrected = residual.rounded_sum();
                if !corrected.is_finite() || corrected.abs() > limit {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

fn invalid() -> SpiceError {
    SpiceError::Numerical {
        context: "physical bias residual".to_owned(),
        message: "invalid original contribution or capture boundary".to_owned(),
    }
}

fn allocation(error: &std::collections::TryReserveError) -> SpiceError {
    SpiceError::Numerical {
        context: "physical bias residual".to_owned(),
        message: format!("cannot retain contribution: {error}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_current_not_affine_slope_sets_the_kcl_scale() -> SpiceResult<()> {
        let x = Vector::from(vec![10.]);
        let mut check = BiasResidual::new(1)?;
        let matrix = [
            Triplet {
                row: 0,
                col: 0,
                value: 1e15,
            },
            Triplet {
                row: 0,
                col: 0,
                value: 1e-3,
            },
        ];
        let rhs = [(0, 1e16), (0, 0.02)];
        check.physical(0, 0.011, true)?;
        check.capture(&matrix[..1], &rhs[..1], &x)?;
        check.capture(&matrix, &rhs, &x)?;
        // 11 mA - 10 mA is a real 1 mA error, even with 1e16
        // affine cancellation in the first device.
        let tol = Tolerance {
            default_row: |_| DefaultRow::Kcl,
            relative: 1e-3,
            current: 1e-12,
            voltage: 1e-6,
        };
        assert!(!check.converged(&x, None, &tol)?);
        Ok(())
    }

    #[test]
    fn exact_cancellation_and_forced_rows_use_the_final_equations() -> SpiceResult<()> {
        let x = Vector::from(vec![10.]);
        let mut check = BiasResidual::new(1)?;
        let original = [Triplet {
            row: 0,
            col: 0,
            value: 1.,
        }];
        check.physical(0, 1e20, true)?;
        check.capture(&original, &[], &x)?;
        check.physical(0, -1e20, true)?;
        check.capture(&original, &[], &x)?;
        let tol = Tolerance {
            default_row: |_| DefaultRow::Kcl,
            relative: 1e-3,
            current: 1e-12,
            voltage: 1e-6,
        };
        assert!(check.converged(&x, None, &tol)?);
        check.force(0, 1e10)?;
        let matrix = [Triplet {
            row: 0,
            col: 0,
            value: 1e10,
        }];
        check.finish(&matrix, &[(0, 1e11)], &x, false)?;
        assert!(check.converged(&x, None, &tol)?);
        check.finish(&matrix, &[(0, 9e10)], &x, false)?;
        assert!(!check.converged(&x, None, &tol)?);
        Ok(())
    }
    #[test]
    fn lost_coordinate_correction_preserves_physical_tolerance() -> SpiceResult<()> {
        let x = Vector::from(vec![1000.]);
        let mut check = BiasResidual::new(1)?;
        let matrix = [Triplet {
            row: 0,
            col: 0,
            value: 1e12,
        }];
        let rhs = [(0, 1e15)];
        check.physical(0, 0.02, true)?;
        check.capture(&matrix, &rhs, &x)?;
        check.finish(&matrix, &rhs, &x, true)?;
        let tol = Tolerance {
            default_row: |_| DefaultRow::Kcl,
            relative: 1e-3,
            current: 1e-12,
            voltage: 1e-6,
        };
        assert!(!check.converged(&x, None, &tol)?);
        assert!(check.converged(&x, Some(&[-2e-14]), &tol)?);
        assert!(!check.converged(&x, Some(&[2e-14]), &tol)?);
        Ok(())
    }
    #[test]
    fn current_equation_uses_amperes_not_branch_coordinate_voltage_tolerance() -> SpiceResult<()> {
        let x = Vector::from(vec![1e-4]);
        let mut check = BiasResidual::new(1)?;
        let matrix = [Triplet {
            row: 0,
            col: 0,
            value: 1.,
        }];
        let rhs = [(0, 9.95e-5)];
        check.equation(0, EquationUnits::CURRENT, None)?;
        check.capture(&matrix, &rhs, &x)?;
        let tol = Tolerance {
            default_row: |_| DefaultRow::Voltage,
            relative: 1e-3,
            current: 1e-12,
            voltage: 1e-6,
        };
        assert!(!check.converged(&x, None, &tol)?);
        check.equation(0, EquationUnits::VOLTAGE, None)?;
        assert!(check.converged(&x, None, &tol)?);
        Ok(())
    }

    #[test]
    fn explicit_physical_scale_is_independent_of_affine_tangent() -> SpiceResult<()> {
        let x = Vector::from(vec![10.]);
        let mut check = BiasResidual::new(1)?;
        let matrix = [Triplet {
            row: 0,
            col: 0,
            value: 1e12,
        }];
        let rhs = [(0, 1e13)];
        check.equation(0, EquationUnits::VOLTAGE, Some(1.))?;
        check.physical(0, 0.01, true)?;
        check.capture(&matrix, &rhs, &x)?;
        let tol = Tolerance {
            default_row: |_| DefaultRow::Voltage,
            relative: 1e-3,
            current: 1e-12,
            voltage: 1e-6,
        };
        assert!(!check.converged(&x, None, &tol)?);
        check.equation(0, EquationUnits::weighted(0., 1e6), Some(1.))?;
        assert!(check.converged(&x, None, &tol)?);
        Ok(())
    }
}
