//! Bridge the accepted physical Taylor ABI to the actual bound MNA coordinates.
//! No constitutive laws, limiting, integration or candidate preparation here.

#[cfg(test)]
mod tests;

use std::collections::BTreeMap;

use model_kernel_api::{
    Capability, Descriptor, Equation, EquationKind, Kernel,
    taylor::{TaylorBuffer, TaylorCapability, TaylorInput, TaylorPoint},
};

use super::{CELSIUS_TO_KELVIN, Physical, PreparedDevice, evaluation_error, kernel_error};
use crate::{
    devices::{
        physical_dae::{LocalGuard, TaylorContext},
        traits::PhysicalChargeHistory,
    },
    maths::taylor::Jet,
    primitives::{NodeId, Real, SourceLoc, SpiceError, SpiceResult},
};

#[derive(Debug)]
pub(in crate::devices) struct Workspace {
    order: usize,
    width: usize,
    coordinates: Vec<Real>,
    output: TaylorBuffer,
}

impl Workspace {
    fn new(width: usize, order: usize) -> SpiceResult<Self> {
        let output = TaylorBuffer::new(width, order).map_err(kernel_error)?;
        Ok(Self {
            order,
            width,
            coordinates: vec![0.; width * (order + 1)],
            output,
        })
    }
}

/// Local-to-global binding for a checked physical Taylor evaluation. All
/// callers use the same coefficient layout, row incidence and guard path.
pub(in crate::devices) struct Projection<'a> {
    rows: Vec<Option<usize>>,
    equations: &'a [Equation],
    order: usize,
}

/// Coordinate convention chosen by the physical artifact, never by its
/// output equations. The optional electrical reference does not affect
/// thermal or internal constitutive coordinates.
#[derive(Clone, Copy, Default)]
pub(in crate::devices) struct Origin {
    pub(in crate::devices) thermal_offset: Real,
    pub(in crate::devices) electrical_reference: Option<usize>,
}

pub(in crate::devices) struct Evaluation<'a> {
    coordinates: &'a [Real],
    point: TaylorPoint<'a>,
}

impl Evaluation<'_> {
    pub(in crate::devices) const fn coordinates(&self) -> &[Real] {
        self.coordinates
    }
}

impl<'a> Projection<'a> {
    pub(in crate::devices) fn new(
        context: &TaylorContext<'_>,
        descriptor: &'a Descriptor,
        terminals: &[NodeId],
        name: &str,
        location: Option<&SourceLoc>,
    ) -> SpiceResult<Self> {
        let order = context.time.order();
        if !matches!(descriptor.taylor, TaylorCapability::Computed { max_order } if order <= max_order)
        {
            return Err(SpiceError::Unsupported {
                feature: format!("physical Taylor order {order} for {name}"),
                location: location.cloned(),
            });
        }
        if descriptor.equations.len() != terminals.len() {
            return Err(SpiceError::circuit(
                "prepared Taylor coordinate width mismatch",
            ));
        }
        let rows = terminals
            .iter()
            .map(|&node| context.unknowns.checked_node_row(node))
            .collect::<SpiceResult<Vec<_>>>()?;
        Ok(Self {
            rows,
            equations: &descriptor.equations,
            order,
        })
    }

    pub(in crate::devices) fn evaluate<'w>(
        &self,
        context: &TaylorContext<'_>,
        workspace: &'w mut Option<Workspace>,
        origin: Origin,
        evaluate: impl FnOnce(TaylorInput<'_>, &mut TaylorPoint<'_>) -> SpiceResult<()>,
    ) -> SpiceResult<Evaluation<'w>> {
        let width = self.rows.len();
        if workspace
            .as_ref()
            .is_none_or(|value| value.order != self.order || value.width != width)
        {
            *workspace = Some(Workspace::new(width, self.order)?);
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
            &self.rows,
            self.equations,
            origin.thermal_offset,
            coordinates,
        )?;
        if let Some(reference) = origin.electrical_reference {
            if self
                .equations
                .get(reference)
                .is_none_or(|equation| equation.kind != EquationKind::Electrical)
            {
                return Err(SpiceError::circuit(
                    "invalid prepared Taylor electrical reference",
                ));
            }
            for degree in coordinates.chunks_exact_mut(width) {
                let voltage = degree[reference];
                for (value, equation) in degree.iter_mut().zip(self.equations) {
                    if equation.kind == EquationKind::Electrical {
                        *value -= voltage;
                    }
                }
            }
        }
        let mut point = output.point();
        evaluate(
            TaylorInput {
                order: self.order,
                coefficients: coordinates,
            },
            &mut point,
        )?;
        Ok(Evaluation {
            coordinates: &coordinates[..width],
            point,
        })
    }

    pub(in crate::devices) fn stamp(
        &self,
        context: &mut TaylorContext<'_>,
        history: impl Fn(usize) -> Option<(usize, Real)>,
        evaluation: &Evaluation<'_>,
    ) -> SpiceResult<()> {
        stamp_output(
            context,
            &self.rows,
            self.equations,
            history,
            &evaluation.point,
        )?;
        record_guards(context, &evaluation.point)
    }
}

/// Gather physical charge gradients in global coordinates, summing aliases
/// within each coefficient before they become independent history constraints.
fn charge_gradients(
    point: &TaylorPoint<'_>,
    width: usize,
    order: usize,
    row: usize,
    columns: &[Option<usize>],
) -> SpiceResult<Vec<(usize, Jet)>> {
    let mut gradients = BTreeMap::<usize, Vec<Real>>::new();
    for (local, column) in columns.iter().enumerate() {
        if let Some(column) = column {
            let values = gradients
                .entry(*column)
                .or_insert_with(|| vec![0.; order + 1]);
            for (degree, value) in values.iter_mut().enumerate() {
                *value += point.capacitance[(degree * width + row) * width + local];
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
    history: impl Fn(usize) -> Option<(usize, Real)>,
    point: &TaylorPoint<'_>,
) -> SpiceResult<()> {
    let width = rows.len();
    let order = context.time.order();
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
        if let Some((slot, normalization)) = history(i) {
            let gradients = charge_gradients(point, width, order, i, rows)?;
            context.record_charge(
                slot,
                &charge.scale(normalization),
                gradients
                    .into_iter()
                    .map(|(column, gradient)| (column, gradient.scale(normalization))),
            )?;
        }
        if let Some(row) = row {
            for (j, &column) in rows.iter().enumerate() {
                if let Some(column) = column {
                    for degree in 0..=order {
                        let index = (degree * width + i) * width + j;
                        context.output.conductance[degree].add(
                            row,
                            column,
                            point.conductance[index],
                        )?;
                        context.output.capacitance[degree].add(
                            row,
                            column,
                            point.capacitance[index],
                        )?;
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
        let projection = Projection::new(context, descriptor, &self.terminals, &self.name, None)?;
        self.ensure_physical()?;
        let mut workspace = self.taylor_workspace.borrow_mut();
        let evaluation = projection.evaluate(
            context,
            &mut workspace,
            Origin {
                thermal_offset: self.temperature.circuit_celsius + CELSIUS_TO_KELVIN,
                ..Origin::default()
            },
            |input, point| match &*self.physical.borrow() {
                Physical::Scalar(data) => self
                    .artifact
                    .evaluate_taylor(data, input, point)
                    .map_err(evaluation_error),
                Physical::Lane(lane) => lane.taylor(input, point).map_err(evaluation_error),
                Physical::Seed(_) | Physical::Pending(_) => {
                    Err(SpiceError::circuit("unbound prepared recipe"))
                }
            },
        )?;
        projection.stamp(
            context,
            |row| (descriptor.charge == Capability::Computed).then_some((2 * row, 1.)),
            &evaluation,
        )?;
        // An exact physical germ is an exact trial, even when its
        // coefficient-zero scalar would select a different branch.
        if self.trial_workspace.is_some() {
            let offset = self.charge_state_count();
            for (index, &coordinate) in evaluation.coordinates().iter().enumerate() {
                context.candidate_state(offset + index, coordinate)?;
            }
            context.candidate_state(offset + evaluation.coordinates().len(), 1.)?;
        }
        Ok(())
    }
}
