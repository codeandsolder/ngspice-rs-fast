//! Bridge the accepted physical Taylor ABI to the actual bound MNA coordinates.
//! No constitutive laws, limiting, integration or candidate preparation here.

#[cfg(test)]
mod tests;

use std::collections::BTreeMap;

use model_kernel_api::{
    Capability, EquationKind, Kernel,
    layout::OutputShape,
    taylor::{TaylorBuffer, TaylorCapability, TaylorInput, TaylorPoint},
};

use super::{
    CELSIUS_TO_KELVIN, LocalPattern, LocalStamp, Physical, PreparedDevice, evaluation_error,
    kernel_error,
};
use crate::{
    devices::{
        physical_dae::{LocalGuard, TaylorContext},
        traits::PhysicalChargeHistory,
    },
    maths::taylor::Jet,
    primitives::{NodeId, Real, SpiceError, SpiceResult},
};

#[derive(Debug)]
pub(super) struct Workspace {
    order: usize,
    coordinates: Vec<Real>,
    output: TaylorBuffer,
}

impl Workspace {
    fn new(shape: OutputShape, order: usize) -> SpiceResult<Self> {
        let output = TaylorBuffer::new(shape, order).map_err(kernel_error)?;
        Ok(Self {
            order,
            coordinates: vec![0.; shape.width() * (order + 1)],
            output,
        })
    }
}

/// Gather physical charge gradients in global coordinates, summing aliases
/// within each coefficient before they become independent history constraints.
fn charge_gradients(
    point: &TaylorPoint<'_>,
    stride: usize,
    order: usize,
    entries: &[LocalStamp],
    columns: &[Option<usize>],
) -> SpiceResult<Vec<(usize, Jet)>> {
    let mut gradients = BTreeMap::<usize, Vec<Real>>::new();
    for entry in entries {
        if let (Some(slot), Some(column)) = (entry.capacitance, columns[entry.column]) {
            let values = gradients
                .entry(column)
                .or_insert_with(|| vec![0.; order + 1]);
            for (degree, value) in values.iter_mut().enumerate() {
                *value += point.capacitance[degree * stride + slot];
            }
        }
    }
    gradients
        .into_iter()
        .filter(|(_, coefficients)| coefficients.iter().any(|&v| v != 0.))
        .map(|(column, coefficients)| Ok((column, Jet::from_coefficients(coefficients)?)))
        .collect()
}

fn gather_coordinates(
    context: &TaylorContext<'_>,
    rows: &[Option<usize>],
    equations: &[model_kernel_api::Equation],
    thermal_offset: Real,
    coordinates: &mut [Real],
) -> SpiceResult<()> {
    let width = rows.len();
    for (degree, state) in context.state.iter().enumerate() {
        for (index, (&row, equation)) in rows.iter().zip(equations).enumerate() {
            let mut value = match row {
                Some(row) => state.get(row).ok_or_else(|| {
                    SpiceError::circuit("prepared Taylor coordinate outside state")
                })?,
                None => 0.,
            };
            if degree == 0 && equation.kind == EquationKind::Thermal {
                value += thermal_offset;
            }
            coordinates[degree * width + index] = value;
        }
    }
    Ok(())
}

fn stamp_output(
    context: &mut TaylorContext<'_>,
    rows: &[Option<usize>],
    equations: &[model_kernel_api::Equation],
    capability: Capability,
    point: &TaylorPoint<'_>,
    pattern: &LocalPattern,
    shape: OutputShape,
) -> SpiceResult<()> {
    let width = rows.len();
    let order = context.time.order();
    let g_stride = shape.conductance_entries();
    let c_stride = shape.capacitance_entries();
    for (i, &row) in rows.iter().enumerate() {
        let current = point.current.iter().skip(i).step_by(width).copied();
        let charge = Jet::from_coefficients(
            point
                .charge
                .iter()
                .skip(i)
                .step_by(width)
                .copied()
                .collect(),
        )?;
        context.prepared_value(
            row,
            current,
            &charge,
            equations[i].kind == EquationKind::Electrical,
        )?;
        if capability == Capability::Computed {
            let gradients = charge_gradients(point, c_stride, order, pattern.row(i), rows)?;
            context.record_charge(2 * i, &charge, gradients)?;
        }
        if let Some(row) = row {
            for entry in pattern.row(i) {
                if let Some(column) = rows[entry.column] {
                    for degree in 0..=order {
                        if let Some(slot) = entry.conductance {
                            context.output.conductance[degree].add(
                                row,
                                column,
                                point.conductance[degree * g_stride + slot],
                            )?;
                        }
                        if let Some(slot) = entry.capacitance {
                            context.output.capacitance[degree].add(
                                row,
                                column,
                                point.capacitance[degree * c_stride + slot],
                            )?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn record_guards(context: &mut TaylorContext<'_>, point: &TaylorPoint<'_>) -> SpiceResult<()> {
    if let Some(trace) = &mut context.output.guards {
        for guard in point.guards.records() {
            let surface = Jet::from_coefficients(
                (0..=guard.surface.order())
                    .map(|degree| guard.surface.coefficient(degree))
                    .collect(),
            )?;
            trace.extend(
                context.device,
                [LocalGuard::comparison(
                    usize::from(guard.site),
                    surface,
                    0.,
                    guard.selected,
                )],
            )?;
        }
    }
    Ok(())
}

impl<K: Kernel> PreparedDevice<K> {
    pub(super) fn visit_physical_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        if self.artifact.descriptor().charge == Capability::Computed {
            for (index, (&node, equation)) in self
                .terminals
                .iter()
                .zip(&self.artifact.descriptor().equations)
                .enumerate()
            {
                let electrical = equation.kind == EquationKind::Electrical;
                visit(PhysicalChargeHistory {
                    slot: 2 * index,
                    electrical: electrical.then_some(([node, NodeId::GROUND], 1.)),
                })?;
            }
        }
        Ok(())
    }

    pub(super) fn stamp_physical_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        self.check_context(
            context.model.temperature,
            context.model.nominal_temperature,
            context.model.gmin,
        )?;
        let descriptor = self.artifact.descriptor();
        let order = context.time.order();
        match descriptor.taylor {
            TaylorCapability::Computed { max_order } if order <= max_order => {}
            _ => {
                return Err(SpiceError::Unsupported {
                    feature: format!("physical Taylor order {order} for {}", self.name),
                    location: None,
                });
            }
        }
        let width = self.terminals.len();
        let rows = self
            .terminals
            .iter()
            .map(|&node| context.unknowns.checked_node_row(node))
            .collect::<SpiceResult<Vec<_>>>()?;
        let mut workspace = self.taylor_workspace.borrow_mut();
        if workspace.as_ref().is_none_or(|value| value.order != order) {
            *workspace = Some(Workspace::new(self.artifact.layout().shape(), order)?);
        }
        let Workspace {
            coordinates,
            output,
            ..
        } = workspace
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("missing prepared Taylor workspace"))?;
        gather_coordinates(
            context,
            &rows,
            &descriptor.equations,
            self.temperature.circuit_celsius + CELSIUS_TO_KELVIN,
            coordinates,
        )?;
        let mut point = output.point();
        let input = TaylorInput {
            order,
            coefficients: coordinates,
        };
        self.ensure_physical()?;
        match &*self.physical.borrow() {
            Physical::Scalar(data) => self.artifact.evaluate_taylor(data, input, &mut point),
            Physical::Lane(lane) => lane.taylor(input, &mut point),
            Physical::Seed(_) | Physical::Pending(_) => {
                return Err(SpiceError::circuit("unbound prepared recipe"));
            }
        }
        .map_err(evaluation_error)?;
        stamp_output(
            context,
            &rows,
            &descriptor.equations,
            descriptor.charge,
            &point,
            &self.pattern,
            self.artifact.layout().shape(),
        )?;
        // An exact physical germ is an exact trial, even when its
        // coefficient-zero scalar would select a different branch.
        if self.trial_workspace.is_some() {
            let offset = self.charge_state_count();
            for (index, &coordinate) in coordinates[..width].iter().enumerate() {
                context.candidate_state(offset + index, coordinate)?;
            }
            context.candidate_state(offset + width, 1.)?;
        }
        record_guards(context, &point)
    }
}
