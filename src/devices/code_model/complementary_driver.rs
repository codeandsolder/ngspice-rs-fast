//! Reusable complementary output stage, with independent rail currents and
//! analysis-specific tangents. The shared kernel owns the electrical law.
use super::receiver_bank::{ReceiverBank, Word};
use super::source::{SourceModel, analog_pair, numeric_scalar};
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::noise::{DeviceNoise, NoiseContext, NoiseCoordinate, NoiseFamily, NoiseSource};
use crate::devices::traits::{ConvergenceContext, DeviceTransientEvents, TransientEventContext};
use crate::devices::{BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext};
use crate::maths::Vector;
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{Complex, NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::driver::{
    ComplementaryDriver, DriverResponse, DriverTangents, Linearization,
};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("complementary driver: {message}"))
}

fn material_error(error: impl std::fmt::Display) -> SpiceError {
    SpiceError::circuit(format!("complementary driver material: {error}"))
}

#[derive(Debug)]
struct Material {
    law: ComplementaryDriver,
    ac: Linearization,
    noise: Linearization,
    voltage_noise: Real,
    current_noise: Real,
    tolerance: Real,
    initial_power: Option<bool>,
}

impl Material {
    fn compile(card: &ModelCard) -> SpiceResult<Self> {
        SourceModel::ComplementaryDriver.validate_parameters(card)?;
        let mut physical = [0.; 4];
        let mut ac = Linearization::EXACT;
        let mut noise = Linearization::EXACT;
        let mut voltage_noise: Real = 0.;
        let mut current_noise: Real = 0.;
        let mut tolerance = 1e-12;
        let mut initial_power = None;
        for parameter in &card.parameters {
            let value = numeric_scalar(parameter)?;
            match parameter.name.as_str() {
                "resistance" => physical[0] = value,
                "crossover" => physical[1] = value,
                "compliance" => physical[2] = value,
                "leakage" => physical[3] = value,
                "ac_compliance_scale" => ac.compliance_slope_scale = value,
                "ac_clamp" => ac.clamp_negative_gain = matches!(value, 1.),
                "noise_clamp" => noise.clamp_negative_gain = matches!(value, 1.),
                "voltage_noise" => voltage_noise = value,
                "current_noise" => current_noise = value,
                "timetol" => tolerance = value,
                "initial_power" => initial_power = Some(matches!(value, 1.)),
                _ => return Err(invalid("unknown parameter")),
            }
        }
        let [resistance, crossover, compliance, leakage] = physical;
        let law = ComplementaryDriver::new(resistance, crossover, compliance, leakage)
            .map_err(material_error)?;
        if ac.compliance_slope_scale < 0.
            || tolerance <= 0.
            || [voltage_noise, current_noise]
                .iter()
                .any(|&value| value < 0. || !(value * value).is_finite())
        {
            return Err(invalid("invalid tangent, noise or event tolerance"));
        }
        Ok(Self {
            law,
            ac,
            noise,
            voltage_noise: voltage_noise * voltage_noise,
            current_noise: current_noise * current_noise,
            tolerance,
            initial_power,
        })
    }
}

/// Local voltages and the corresponding independent physical controls.
#[derive(Clone, Copy)]
struct Point {
    command: Real,
    source_drop: Real,
    sink_drop: Real,
    powered: bool,
}

impl Point {
    fn tangents(self, material: &Material, policy: Linearization) -> SpiceResult<DriverTangents> {
        material
            .law
            .small_signal(
                self.command,
                self.source_drop,
                self.sink_drop,
                self.powered,
                policy,
            )
            .map_err(material_error)
    }

    fn evaluate(self, material: &Material) -> SpiceResult<DriverResponse> {
        material
            .law
            .evaluate(self.command, self.source_drop, self.sink_drop, self.powered)
            .map_err(material_error)
    }
}

/// Current equation tangent with respect to (command, source drop, sink drop).
type Tangent = [Real; 3];

fn terminal_tangents(tangent: DriverTangents) -> [Tangent; 2] {
    [
        [
            -tangent.source.command_derivative - tangent.sink.command_derivative,
            -tangent.source.drop_derivative,
            tangent.sink.drop_derivative,
        ],
        [
            tangent.source.command_derivative,
            tangent.source.drop_derivative,
            0.,
        ],
    ]
}

fn terminal_currents(response: DriverResponse) -> [Real; 2] {
    [
        response.sink.current - response.source.current,
        response.source.current,
    ]
}

#[derive(Debug)]
struct Driver {
    name: String,
    model_name: String,
    // target, positive rail, negative rail, output, power+ and power-
    terminals: [NodeId; 6],
    material: std::sync::Arc<Material>,
}

impl Driver {
    fn receivers(&self) -> ReceiverBank<'_> {
        ReceiverBank {
            inputs: self.terminals[4..].as_chunks::<2>().0,
            initial_power: self.material.initial_power,
            initial_bits: None,
            tolerance: self.material.tolerance,
        }
    }

    fn point(&self, powered: Word, voltage: impl Fn(NodeId) -> Real) -> Point {
        let [target, positive, negative, output, ..] = self.terminals;
        let output = voltage(output);
        Point {
            command: voltage(target) - output,
            source_drop: voltage(positive) - output,
            sink_drop: output - voltage(negative),
            powered: matches!(powered, Word::Driven(_)),
        }
    }

    fn entries(
        &self,
        unknowns: &MnaUnknowns,
        first: usize,
        tangents: [Tangent; 2],
        mut add: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let [target, positive, negative, output, ..] =
            self.terminals.map(|node| unknowns.node_row(node));
        for (index, ([command, source, sink], terminal)) in
            tangents.into_iter().zip([output, positive]).enumerate()
        {
            let branch = first + index;
            add(branch, branch, 1.)?;
            for (row, sign) in [(terminal, 1.), (negative, -1.)] {
                if let Some(row) = row {
                    add(row, branch, sign)?;
                }
            }
            for (column, value) in [
                (target, -command),
                (positive, -source),
                (negative, sink),
                (output, command),
                (output, source),
                (output, -sink),
            ] {
                if let Some(column) = column {
                    add(branch, column, value)?;
                }
            }
        }
        Ok(())
    }
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let material = model.prepare(PreparationKey::Inputs, || Material::compile(model.card()))?;
    let [power, target, positive, negative, output] = instance.code_ports.as_slice() else {
        return Err(invalid("invalid port count"));
    };
    nodes.transaction(|nodes| {
        let [pp, pn] = analog_pair(&power.terminals[0], nodes)?;
        Ok(Box::new(Driver {
            name: instance.name.clone(),
            model_name: model.card().name.clone(),
            terminals: [
                nodes.intern(&target.terminals[0].positive)?,
                nodes.intern(&positive.terminals[0].positive)?,
                nodes.intern(&negative.terminals[0].positive)?,
                nodes.intern(&output.terminals[0].positive)?,
                pp,
                pn,
            ],
            material,
        }) as Box<dyn Device>)
    })
}

impl Device for Driver {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn model_name(&self) -> Option<&str> {
        Some(&self.model_name)
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn limits_voltage_steps(&self) -> bool {
        false
    }
    fn has_discrete_state(&self) -> bool {
        true
    }
    fn depends_on_time(&self) -> bool {
        true
    }
    fn state_count(&self) -> usize {
        self.receivers().state_count()
    }
    fn small_signal_uses_trial_state(&self) -> bool {
        true
    }
    fn branch_currents(&self) -> usize {
        2
    }
    fn branch_quantity(&self, branch: usize) -> BranchQuantity {
        if branch == 0 {
            BranchQuantity::Current
        } else {
            BranchQuantity::InputCurrent
        }
    }
    fn findable_branch(&self) -> Option<usize> {
        Some(0)
    }

    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        let first = setup.branch(0)?;
        self.entries(setup.unknowns, first, [[0.; 3]; 2], |row, col, _| {
            setup.element(Some(row), Some(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let powered = self.receivers().stamp_word(context)?;
        let point = self.point(powered, |node| context.node_voltage(node));
        let response = point.evaluate(&self.material)?;
        let tangents = terminal_tangents(DriverTangents {
            source: response.source.into(),
            sink: response.sink.into(),
        });
        let first = context.branch(0)?;
        self.entries(context.unknowns, first, tangents, |row, col, value| {
            context.matrix.add(row, col, value)
        })?;
        for (index, (current, [command, source, sink])) in terminal_currents(response)
            .into_iter()
            .zip(tangents)
            .enumerate()
        {
            let residual = (-sink).mul_add(
                point.sink_drop,
                (-source).mul_add(
                    point.source_drop,
                    (-command).mul_add(point.command, current),
                ),
            );
            if !residual.is_finite() {
                return Err(invalid("nonrepresentable Newton residual"));
            }
            context.rhs.add_to(first + index, residual)?;
        }
        Ok(())
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }
    fn transient_events(&self) -> Option<&dyn DeviceTransientEvents> {
        Some(self)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let voltage = |node| {
            context
                .unknowns
                .node_row(node)
                .and_then(|row| bias.get(row))
                .unwrap_or(0.)
        };
        let powered = self.receivers().frozen(context.states, voltage)?;
        let point = self.point(powered, voltage);
        let tangents = terminal_tangents(point.tangents(&self.material, self.material.ac)?);
        let first = context
            .branch
            .ok_or_else(|| invalid("missing terminal current coordinates"))?;
        self.entries(context.unknowns, first, tangents, |row, col, value| {
            context.system.a.add(row, col, value)
        })
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        if self.material.voltage_noise == 0. && self.material.current_noise == 0. {
            return Ok(DeviceNoise::Noiseless);
        }
        let powered = self
            .receivers()
            .frozen(context.states, |node| context.voltage(node))?;
        let point = self.point(powered, |node| context.voltage(node));
        let [out, rail] = terminal_tangents(point.tangents(&self.material, self.material.noise)?);
        let [target, _, negative, ..] = self.terminals;
        sources.push(NoiseSource::generalized(
            "command",
            self.material.voltage_noise,
            vec![
                (NoiseCoordinate::Branch(0), Complex::real(out[0])),
                (NoiseCoordinate::Branch(1), Complex::real(rail[0])),
            ],
        ));
        sources.push(NoiseSource::generalized(
            "input",
            self.material.current_noise,
            vec![
                (NoiseCoordinate::Node(target), Complex::real(1.)),
                (NoiseCoordinate::Node(negative), Complex::real(-1.)),
            ],
        ));
        sources.push(NoiseSource::generalized(
            "output",
            self.material.current_noise,
            vec![(NoiseCoordinate::Branch(0), Complex::real(1.))],
        ));
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::ComplementaryDriver,
            model: self.model_name(),
            total: true,
        })
    }

    fn assemble_nonlinear_charge(
        &self,
        _context: &mut crate::devices::traits::ChargeContext<'_>,
    ) -> SpiceResult<()> {
        Ok(())
    }
}

impl crate::devices::DeviceConvergence for Driver {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        if self.receivers().convergence_test(context)? {
            return Ok(true);
        }
        let powered = self.receivers().converged_word(context)?;
        let point = self.point(powered, |node| context.voltage(node));
        let first = context
            .branch
            .ok_or_else(|| invalid("missing terminal current coordinates"))?;
        for (index, expected) in terminal_currents(point.evaluate(&self.material)?)
            .into_iter()
            .enumerate()
        {
            let observed = context
                .solution
                .get(first + index)
                .ok_or_else(|| invalid("missing current solution"))?;
            let tolerance = context
                .reltol
                .mul_add(expected.abs().max(observed.abs()), context.abstol);
            if (expected - observed).abs() > tolerance {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

impl DeviceTransientEvents for Driver {
    fn next_boundary(&self, _accepted: &[Real]) -> SpiceResult<Option<Real>> {
        Ok(None)
    }
    fn discontinuity(&self, accepted: &[Real], candidate: &[Real]) -> SpiceResult<Option<Real>> {
        self.receivers().crossing(accepted, candidate)
    }
    fn refine_trial(
        &self,
        context: &TransientEventContext<'_>,
        trial: &mut [Real],
        _events: &mut crate::devices::state::BinaryEventQueue,
    ) -> SpiceResult<Option<Real>> {
        self.receivers().refine_trial(context, trial)
    }
}
