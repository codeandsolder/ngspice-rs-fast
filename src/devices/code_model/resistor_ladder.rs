//! Physical three-terminal ladder binding. Receiver samples belong to the
//! solver's transactional state; the electrical reduction belongs to the
//! shared material kernel.
use super::source::{SourceModel, analog_pair, numeric_scalar, numeric_vector};
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::noise::{
    BOLTZMANN, DeviceNoise, NoiseContext, NoiseCoordinate, NoiseFamily, NoiseSource,
};
use crate::devices::traits::{ConvergenceContext, DeviceTransientEvents, TransientEventContext};
use crate::devices::{BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext};
use crate::maths::Vector;
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{Complex, NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::ladder::{R2rLadder, TerminalNoise};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("resistor ladder: {message}"))
}

fn material_error(error: impl std::fmt::Display) -> SpiceError {
    SpiceError::circuit(format!("resistor ladder material: {error}"))
}

use super::receiver_bank::Word;

#[derive(Debug)]
struct Material {
    resistance: Real,
    off: Real,
    isolation: Real,
    tolerance: Real,
    high_termination: bool,
    thermal: bool,
    initial_power: Option<bool>,
    initial_bits: Option<Vec<Real>>,
}

impl Material {
    fn compile(card: &ModelCard) -> SpiceResult<Self> {
        SourceModel::ResistorLadder.validate_parameters(card)?;
        let mut result = Self {
            resistance: 0.,
            off: 0.,
            isolation: 0.,
            tolerance: 1e-12,
            high_termination: false,
            thermal: true,
            initial_power: None,
            initial_bits: None,
        };
        for parameter in &card.parameters {
            if parameter.name == "initial_bits" {
                result.initial_bits = Some(numeric_vector(parameter)?);
                continue;
            }
            let value = numeric_scalar(parameter)?;
            match parameter.name.as_str() {
                "resistance" => result.resistance = value,
                "off_conductance" => result.off = value,
                "isolation_conductance" => result.isolation = value,
                "timetol" => result.tolerance = value,
                "high_termination" => result.high_termination = matches!(value, 1.),
                "initial_power" => result.initial_power = Some(matches!(value, 1.)),
                "thermal" => result.thermal = matches!(value, 1.),
                _ => return Err(invalid("unknown parameter")),
            }
        }
        if result.tolerance <= 0. {
            return Err(invalid("nonpositive event tolerance"));
        }
        Ok(result)
    }

    fn driven(&self, word: u64, width: u32) -> SpiceResult<R2rLadder> {
        R2rLadder::reduce(word, width, self.high_termination, self.resistance)
            .map_err(material_error)
    }

    fn disconnected(&self, width: u32) -> SpiceResult<R2rLadder> {
        R2rLadder::disconnected(
            width,
            self.high_termination,
            self.resistance,
            self.off,
            self.isolation,
        )
        .map_err(material_error)
    }

    fn disconnected_noise(&self, width: u32) -> SpiceResult<TerminalNoise> {
        R2rLadder::disconnected_with_thermal_noise(
            width,
            self.high_termination,
            self.resistance,
            self.off,
            self.isolation,
        )
        .map(|(_, noise)| noise)
        .map_err(material_error)
    }
}

/// State slots: accepted time, power receiver, then one signed voltage
/// difference per data receiver in least-significant-first order.
#[derive(Debug)]
struct Ladder {
    name: String,
    model_name: String,
    terminals: Vec<NodeId>,
    material: std::sync::Arc<Material>,
    width: u32,
    // These are immutable electrical reductions, not accepted/trial state.
    disconnected: R2rLadder,
    disconnected_noise: std::sync::OnceLock<SpiceResult<TerminalNoise>>,
}

impl Ladder {
    fn reduction(&self, word: Word) -> SpiceResult<R2rLadder> {
        match word {
            Word::Driven(word) => self.material.driven(word, self.width),
            Word::Disconnected => Ok(self.disconnected),
        }
    }

    fn thermal_covariance(&self, word: Word) -> SpiceResult<TerminalNoise> {
        match word {
            Word::Driven(_) => self
                .reduction(word)?
                .thermal_noise()
                .map_err(material_error),
            Word::Disconnected => self
                .disconnected_noise
                .get_or_init(|| self.material.disconnected_noise(self.width))
                .clone(),
        }
    }

    fn electrical(&self) -> [NodeId; 3] {
        [self.terminals[0], self.terminals[1], self.terminals[2]]
    }

    // Two explicit oriented terminal current coordinates retain physical
    // output and reference loading, including controlled-source and noise
    // observations. The return KCL closes both currents exactly.
    fn entries(
        &self,
        reduction: R2rLadder,
        unknowns: &MnaUnknowns,
        first: usize,
        mut add: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let [reference, return_node, output] =
            self.electrical().map(|node| unknowns.node_row(node));
        for (index, node, other, shunt) in [
            (0, output, reference, reduction.return_output),
            (1, reference, output, reduction.reference_return),
        ] {
            let branch = first + index;
            add(branch, branch, 1.)?;
            if let Some(row) = node {
                add(row, branch, 1.)?;
                add(branch, row, -reduction.reference_output)?;
                add(branch, row, -shunt)?;
            }
            if let Some(row) = other {
                add(branch, row, reduction.reference_output)?;
            }
            if let Some(row) = return_node {
                add(row, branch, -1.)?;
                add(branch, row, shunt)?;
            }
        }
        Ok(())
    }

    fn receivers(&self) -> super::receiver_bank::ReceiverBank<'_> {
        super::receiver_bank::ReceiverBank {
            inputs: self.terminals[3..].as_chunks::<2>().0,
            initial_power: self.material.initial_power,
            initial_bits: self.material.initial_bits.as_deref(),
            tolerance: self.material.tolerance,
        }
    }
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let material = model.prepare(PreparationKey::Inputs, || Material::compile(model.card()))?;
    let [data, power, reference, return_port, output] = instance.code_ports.as_slice() else {
        return Err(invalid("invalid port count"));
    };
    let width = u32::try_from(data.terminals.len()).map_err(|_| invalid("invalid width"))?;
    if !(1..=64).contains(&width)
        || material
            .initial_bits
            .as_ref()
            .is_some_and(|bits| bits.len() != data.terminals.len())
    {
        return Err(invalid("invalid ladder or initial word width"));
    }
    material.driven(0, width)?;
    let disconnected = material.disconnected(width)?;
    nodes.transaction(|nodes| {
        let mut terminals = Vec::with_capacity(5 + data.terminals.len() * 2);
        for port in [reference, return_port, output] {
            terminals.push(nodes.intern(&port.terminals[0].positive)?);
        }
        terminals.extend(analog_pair(&power.terminals[0], nodes)?);
        for terminal in &data.terminals {
            terminals.extend(analog_pair(terminal, nodes)?);
        }
        Ok(Box::new(Ladder {
            name: instance.name.clone(),
            model_name: model.card().name.clone(),
            terminals,
            material,
            width,
            disconnected,
            disconnected_noise: std::sync::OnceLock::new(),
        }) as Box<dyn Device>)
    })
}

impl Device for Ladder {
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
        self.entries(self.disconnected, setup.unknowns, first, |row, col, _| {
            setup.element(Some(row), Some(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let word = self.receivers().stamp_word(context)?;
        let first = context.branch(0)?;
        self.entries(
            self.reduction(word)?,
            context.unknowns,
            first,
            |row, col, value| context.matrix.add(row, col, value),
        )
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
        let word = self.receivers().frozen(context.states, |node| {
            context
                .unknowns
                .node_row(node)
                .and_then(|row| bias.get(row))
                .unwrap_or(0.)
        })?;
        let first = context
            .branch
            .ok_or_else(|| invalid("missing terminal current coordinates"))?;
        self.entries(
            self.reduction(word)?,
            context.unknowns,
            first,
            |row, col, value| context.system.a.add(row, col, value),
        )
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        if !self.material.thermal {
            return Ok(DeviceNoise::Noiseless);
        }
        let word = self
            .receivers()
            .frozen(context.states, |node| context.voltage(node))?;
        let covariance = self.thermal_covariance(word)?;
        let temperature = context.circuit_kelvin();
        if !temperature.is_finite() || temperature <= 0. {
            return Err(invalid("invalid noise temperature"));
        }
        for (index, [output, reference]) in noise_columns(covariance)?.into_iter().enumerate() {
            sources.push(NoiseSource::generalized(
                &format!("ladder{index}"),
                4. * BOLTZMANN * temperature,
                vec![
                    (NoiseCoordinate::Branch(0), Complex::real(output)),
                    (NoiseCoordinate::Branch(1), Complex::real(reference)),
                ],
            ));
        }
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::ResistorLadder,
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

fn noise_columns(noise: TerminalNoise) -> SpiceResult<[[Real; 2]; 2]> {
    let swapped = noise.reference > noise.output;
    let (pivot, other) = if swapped {
        (noise.reference, noise.output)
    } else {
        (noise.output, noise.reference)
    };
    if pivot == 0. {
        return Ok([[0.; 2]; 2]);
    }
    let root = pivot.sqrt();
    let correlated = noise.cross / root;
    let residual = (-correlated).mul_add(correlated, other);
    if !residual.is_finite() || residual < -8. * Real::EPSILON * other {
        return Err(invalid("nonpositive thermal covariance"));
    }
    let residual = residual.max(0.).sqrt();
    Ok(if swapped {
        [[correlated, root], [residual, 0.]]
    } else {
        [[root, correlated], [0., residual]]
    })
}

impl crate::devices::DeviceConvergence for Ladder {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        self.receivers().convergence_test(context)
    }
}

impl DeviceTransientEvents for Ladder {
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
