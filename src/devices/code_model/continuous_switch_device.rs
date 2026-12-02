//! Native continuous switch binding and signed MNA residual/Jacobian.

use super::continuous_switch::{Material, Point};
use super::source::{SourceModel, analog_pair};
use super::switch_control::{SwitchControl, read_pair};
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::physical_dae::{TaylorContext, TaylorControl};
use crate::devices::setup::MatrixSetup;
use crate::devices::traits::{ChargeContext, ControlReference, ConvergenceContext, MnaUnknowns};
use crate::devices::{
    BranchQuantity, Device, InitialVoltageLaw, InitialVoltageRelation, LinearContext, StampContext,
};
use crate::maths::Vector;
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};

#[derive(Debug)]
struct ContinuousSwitch {
    name: String,
    model: String,
    material: Material,
    control: SwitchControl,
    // Native continuous models store output first; signed threshold models
    // retain the original prepared schema's control-first port order.
    terminals: [NodeId; 4],
}

#[derive(Clone, Copy, Debug)]
struct Coordinates {
    output: [Option<usize>; 2],
    input: [Option<usize>; 2],
    control: [Option<usize>; 2],
    ammeter: Option<usize>,
}

impl Coordinates {
    fn sample(self, values: &Vector) -> SpiceResult<(Real, Real)> {
        Ok((
            read_pair(self.output, values)?,
            read_pair(self.control, values)?,
        ))
    }

    fn entries(
        self,
        g: Real,
        gm: Real,
        input_g: Real,
        mut emit: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        // Preserve the full Jacobian structure, even when the operating point
        // is on a constant-resistance segment or the output voltage is zero.
        let signed = |rows: [Option<usize>; 2]| [(rows[0], 1.), (rows[1], -1.)];
        for (row, sign) in signed(self.output) {
            let Some(row) = row else { continue };
            for (col, polarity) in signed(self.output) {
                if let Some(col) = col {
                    emit(row, col, sign * polarity * g)?;
                }
            }
            for (col, polarity) in signed(self.control) {
                if let Some(col) = col {
                    emit(row, col, sign * polarity * gm)?;
                }
            }
        }
        if input_g != 0. {
            for (row, sign) in signed(self.input) {
                let Some(row) = row else { continue };
                for (col, polarity) in signed(self.input) {
                    if let Some(col) = col {
                        emit(row, col, sign * polarity * input_g)?;
                    }
                }
            }
        }
        if let Some(branch) = self.ammeter {
            for (row, sign) in signed(self.input) {
                if let Some(row) = row {
                    emit(row, branch, sign)?;
                    emit(branch, row, sign)?;
                }
            }
        }
        Ok(())
    }
}

impl ContinuousSwitch {
    const fn input(&self) -> [NodeId; 2] {
        if self.material.is_signed_threshold() {
            [self.terminals[0], self.terminals[1]]
        } else {
            [self.terminals[2], self.terminals[3]]
        }
    }

    const fn output(&self) -> [NodeId; 2] {
        if self.material.is_signed_threshold() {
            [self.terminals[2], self.terminals[3]]
        } else {
            [self.terminals[0], self.terminals[1]]
        }
    }

    fn coordinates(
        &self,
        node: impl Fn(NodeId) -> Option<usize>,
        branch: Option<usize>,
        controls: &[usize],
    ) -> SpiceResult<Coordinates> {
        let output = self.output().map(&node);
        let input = self.input().map(node);
        let bound = self.control.rows(input, branch, controls)?;
        Ok(Coordinates {
            output,
            input,
            control: bound.coordinates,
            ammeter: bound.ammeter,
        })
    }

    fn linearization(
        &self,
        coordinates: Coordinates,
        values: &Vector,
    ) -> SpiceResult<(Point, Real, Real)> {
        let (voltage, control) = coordinates.sample(values)?;
        let point = self.material.point(control)?;
        let gm = point.dg * voltage;
        if !voltage.is_finite() || !gm.is_finite() {
            return Err(SpiceError::circuit("nonfinite continuous switch Jacobian"));
        }
        Ok((point, gm, control))
    }

    fn mna_coordinates(
        &self,
        unknowns: &MnaUnknowns,
        branch: Option<usize>,
        controls: &[usize],
    ) -> SpiceResult<Coordinates> {
        self.coordinates(|node| unknowns.node_row(node), branch, controls)
    }
}

impl Device for ContinuousSwitch {
    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'a'
    }

    fn model_name(&self) -> Option<&str> {
        Some(&self.model)
    }

    fn terminals(&self) -> &[NodeId] {
        if self.control.is_named() {
            &self.terminals[..2]
        } else {
            &self.terminals
        }
    }

    fn branch_currents(&self) -> usize {
        usize::from(self.control.is_sensor())
    }

    fn branch_quantity(&self, _branch: usize) -> BranchQuantity {
        BranchQuantity::InputCurrent
    }

    fn controlling_sources(&self) -> &[ControlReference] {
        self.control.references()
    }

    fn initial_voltage_relations(&self, _inductors_short: bool) -> Vec<InitialVoltageRelation> {
        if self.control.is_sensor() {
            vec![InitialVoltageRelation {
                terminals: self.input(),
                law: InitialVoltageLaw::Fixed(0.),
            }]
        } else {
            Vec::new()
        }
    }

    fn is_nonlinear(&self) -> bool {
        true
    }

    fn limits_voltage_steps(&self) -> bool {
        false
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        let coordinates = self.coordinates(
            |node| setup.node(node),
            setup.branches.clone().next(),
            setup.controls,
        )?;
        coordinates.entries(0., 0., self.material.control_g, |row, col, _| {
            setup.element(Some(row), Some(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if context.mode.is_ac() {
            return Err(SpiceError::circuit("continuous switch AC requires a bias"));
        }
        let coordinates = self.mna_coordinates(
            context.unknowns,
            context.branches.clone().next(),
            context.controls,
        )?;
        let (point, gm, control) = self.linearization(coordinates, context.solution)?;
        let rhs = gm * control;
        if !rhs.is_finite() {
            return Err(SpiceError::circuit("nonfinite continuous switch residual"));
        }
        coordinates.entries(point.g, gm, self.material.control_g, |row, col, value| {
            context.matrix.add(row, col, value)
        })?;
        // J*x - I(x) = dI/dc * c, since I = G(c) * V.
        for (row, sign) in [(coordinates.output[0], 1.), (coordinates.output[1], -1.)] {
            if let Some(row) = row {
                context.rhs.add_to(row, sign * rhs)?;
            }
        }
        Ok(())
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let coordinates =
            self.mna_coordinates(context.unknowns, context.branch, context.controls)?;
        let (point, gm, _) = self.linearization(coordinates, bias)?;
        coordinates.entries(point.g, gm, self.material.control_g, |row, col, value| {
            context.system.a.add(row, col, value)
        })
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    fn assemble_nonlinear_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let coordinates =
            self.mna_coordinates(context.unknowns, context.branch, context.controls)?;
        let controls = [
            TaylorControl {
                rows: coordinates.output,
                polarity: 1.,
            },
            TaylorControl {
                rows: coordinates.control,
                polarity: 1.,
            },
        ];
        let voltage = controls[0].input(0, context)?;
        let control = controls[1].input(1, context)?;
        let mut guards = context.output.guards.is_some().then(Vec::new);
        let current = self
            .material
            .taylor(control, &mut guards)?
            .multiply(&voltage);
        context.local_law(coordinates.output, &current, &controls, 1., None)?;
        if let (Some(trace), Some(guards)) = (&mut context.output.guards, guards) {
            trace.extend(context.device, guards)?;
        }
        // Keep the existing linear incidence for input loading and the
        // physical zero-voltage current sensor, without output duplicates.
        coordinates.entries(0., 0., self.material.control_g, |row, col, value| {
            context.linear_static(Some(row), Some(col), value)
        })
    }

    fn assemble_nonlinear_charge(&self, _context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        // No physical storage; the current-sensing branch is algebraic.
        Ok(())
    }

    fn noise(
        &self,
        context: &crate::devices::noise::NoiseContext<'_>,
        sources: &mut Vec<crate::devices::noise::NoiseSource>,
    ) -> SpiceResult<crate::devices::noise::DeviceNoise<'_>> {
        use crate::devices::noise::{DeviceNoise, NoiseFamily, NoiseKind, NoiseSource};
        if !self.material.is_signed_threshold() {
            // XSPICE switch models declare no noise generator.
            return Ok(DeviceNoise::Noiseless);
        }
        // The signed-threshold variant retains the prepared switch's thermal
        // resistor noise law, evaluated at the memoryless operating point.
        let coordinates = self.mna_coordinates(context.unknowns, None, context.controls)?;
        let (_, control) = coordinates.sample(context.bias)?;
        sources.push(NoiseSource::new(
            "",
            self.output(),
            NoiseKind::Thermal {
                conductance: self.material.point(control)?.g,
                temperature: context.circuit_kelvin(),
            },
        ));
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::VoltageSwitch,
            model: Some(&self.model),
            total: false,
        })
    }
}

impl crate::devices::DeviceConvergence for ContinuousSwitch {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        let coordinates =
            self.mna_coordinates(context.unknowns, context.branch, context.controls)?;
        let (voltage, control) = coordinates.sample(context.solution)?;
        let (prior, gm, prior_control) = self.linearization(coordinates, context.previous)?;
        let actual = self.material.point(control)?.g * voltage;
        let predicted = gm.mul_add(control - prior_control, prior.g * voltage);
        if !actual.is_finite() || !predicted.is_finite() {
            return Err(SpiceError::circuit(
                "nonfinite continuous switch convergence residual",
            ));
        }
        let tolerance = context
            .reltol
            .mul_add(actual.abs().max(predicted.abs()), context.abstol);
        Ok((actual - predicted).abs() > tolerance)
    }
}

pub(super) fn from_bound_ports(
    instance: &DeviceInstance,
    model: &ResolvedModel<'_>,
    material: Material,
    control: SwitchControl,
    input: [NodeId; 2],
    output: [NodeId; 2],
) -> SpiceResult<Box<dyn Device>> {
    let [cp, cn] = input;
    let [p, n] = output;
    let terminals = if material.is_signed_threshold() {
        if control.is_current() {
            return Err(SpiceError::parse(
                instance.location.clone(),
                "negative current-switch hysteresis",
            ));
        }
        [cp, cn, p, n]
    } else {
        [p, n, cp, cn]
    };
    Ok(Box::new(ContinuousSwitch {
        name: instance.name.clone(),
        model: model.card().name.clone(),
        material,
        control,
        terminals,
    }))
}

pub(super) fn instantiate(
    schema: SourceModel,
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let material = model.prepare(PreparationKey::Inputs, || {
        Material::compile(schema, model.card())
    })?;
    let [input, output] = instance.code_ports.as_slice() else {
        return Err(SpiceError::circuit("continuous switch port count mismatch"));
    };
    let input = &input.terminals[0];
    let control = SwitchControl::parse(input, &instance.location)?;
    nodes.transaction(|nodes| {
        let output = analog_pair(&output.terminals[0], nodes)?;
        let input = control.bind_nodes(input, nodes, &instance.location)?;
        from_bound_ports(instance, model, *material, control, input, output)
    })
}
