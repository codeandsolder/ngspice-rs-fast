//! Physical three-terminal ladder binding. Receiver samples belong to the
//! solver's transactional state; the electrical reduction belongs to the
//! shared material kernel.
use super::source::{SourceModel, analog_pair, numeric_scalar, numeric_vector};
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::noise::{
    BOLTZMANN, DeviceNoise, NoiseContext, NoiseCoordinate, NoiseFamily, NoiseSource,
};
use crate::devices::traits::{ConvergenceContext, DeviceTransientEvents, TransientEventContext};
use crate::devices::{
    AnalysisMode, BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext,
};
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Word {
    Disconnected,
    Driven(u64),
}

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
                "high_termination" => result.high_termination = value == 1.,
                "initial_power" => result.initial_power = Some(value == 1.),
                "thermal" => result.thermal = value == 1.,
                _ => return Err(invalid("unknown parameter")),
            }
        }
        if result.tolerance <= 0. {
            return Err(invalid("nonpositive event tolerance"));
        }
        Ok(result)
    }

    fn reduce(&self, word: Word, width: u32) -> SpiceResult<R2rLadder> {
        match word {
            Word::Driven(word) => {
                R2rLadder::reduce(word, width, self.high_termination, self.resistance)
            }
            Word::Disconnected => R2rLadder::disconnected(
                width,
                self.high_termination,
                self.resistance,
                self.off,
                self.isolation,
            ),
        }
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
}

impl Ladder {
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

    fn samples<'a>(
        &self,
        storage: &'a mut [Real; 66],
        time: Real,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<&'a [Real]> {
        let samples = &mut storage[..self.state_count()];
        samples[0] = time;
        for (sample, [p, n]) in samples[1..]
            .iter_mut()
            .zip(self.terminals[3..].as_chunks::<2>().0)
        {
            *sample = voltage(*p) - voltage(*n);
        }
        if time < 0. || samples.iter().any(|sample| !sample.is_finite()) {
            return Err(invalid("nonfinite receiver sample or invalid time"));
        }
        Ok(samples)
    }

    fn word(&self, samples: &[Real], initial: bool) -> SpiceResult<Word> {
        if samples.len() != self.state_count() {
            return Err(invalid("invalid receiver state dimension"));
        }
        let power = if initial {
            self.material.initial_power.unwrap_or(samples[1] > 0.)
        } else {
            samples[1] > 0.
        };
        if !power {
            return Ok(Word::Disconnected);
        }
        let bits = if initial {
            self.material
                .initial_bits
                .as_deref()
                .unwrap_or(&samples[2..])
        } else {
            &samples[2..]
        };
        Ok(Word::Driven(
            bits.iter().enumerate().fold(0, |word, (bit, &sample)| {
                word | (u64::from(sample > 0.) << bit)
            }),
        ))
    }

    fn at_word(&self, samples: &[Real]) -> SpiceResult<Word> {
        self.word(samples, samples.first() == Some(&0.))
    }

    fn crossing(&self, old: &[Real], new: &[Real]) -> SpiceResult<Option<Real>> {
        let old_word = self.at_word(old)?;
        let new_word = self.at_word(new)?;
        let (start, end) = (old[0], new[0]);
        if end <= start {
            return Ok((old_word != new_word).then_some(end));
        }
        // The explicit initial state holds only for bias; its first release
        // is an event at time zero, not an interpolated receiver crossing.
        if start == 0. && self.word(old, false)? != old_word {
            return Ok(Some(start));
        }
        if old_word == new_word {
            return Ok(None);
        }
        // A powered ladder can change its code before a later power-off.
        // While disconnected, only the power input can affect the law.
        let count = if old_word == Word::Disconnected {
            2
        } else {
            old.len()
        };
        Ok((1..count)
            .filter(|&i| (old[i] > 0.) != (new[i] > 0.))
            .map(|i| super::crossing_time((start, old[i]), (end, new[i]), 0.).unwrap_or(end))
            .reduce(Real::min))
    }

    fn step_word(&self, old: Option<&[Real]>, samples: &[Real]) -> SpiceResult<Word> {
        if let Some(old) = old
            && self.crossing(old, samples)?.is_some_and(|at| at > old[0])
        {
            // Integrate the left law until the localized physical jump.
            self.at_word(old)
        } else {
            self.at_word(samples)
        }
    }

    fn frozen(
        &self,
        states: Option<&[Real]>,
        voltage: impl Fn(NodeId) -> Real,
    ) -> SpiceResult<Word> {
        if let Some(states) = states {
            self.at_word(states)
        } else {
            self.at_word(self.samples(&mut [0.; 66], 0., voltage)?)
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
    material.reduce(Word::Driven(0), width)?;
    material.reduce(Word::Disconnected, width)?;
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
        (self.terminals.len() - 3) / 2 + 1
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
        let reduction = self.material.reduce(Word::Driven(0), self.width)?;
        self.entries(reduction, setup.unknowns, first, |row, col, _| {
            setup.element(Some(row), Some(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let time = match context.mode {
            AnalysisMode::OperatingPoint | AnalysisMode::DcSweep => 0.,
            AnalysisMode::Transient { time, .. } | AnalysisMode::Instantaneous { time } => time,
            AnalysisMode::Ac { .. } => return Err(invalid("AC requires frozen bias")),
        };
        let mut storage = [0.; 66];
        let samples = self.samples(&mut storage, time, |node| context.node_voltage(node))?;
        let mut history = [0.; 66];
        let old = if context.integration.is_some() && time > 0. {
            let history = &mut history[..self.state_count()];
            for (slot, value) in history.iter_mut().enumerate() {
                *value = context
                    .states
                    .accepted(1, slot)
                    .ok_or_else(|| invalid("missing accepted receiver state"))?;
            }
            Some(&*history)
        } else {
            None
        };
        let word = self.step_word(old, samples)?;
        if !context.states.is_empty() {
            context.states.write_prefix(samples)?;
        }
        let first = context.branch(0)?;
        self.entries(
            self.material.reduce(word, self.width)?,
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
        let word = self.frozen(context.states, |node| {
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
            self.material.reduce(word, self.width)?,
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
        let word = self.frozen(context.states, |node| context.voltage(node))?;
        let covariance = match word {
            Word::Driven(_) => self.material.reduce(word, self.width)?.thermal_noise(),
            Word::Disconnected => R2rLadder::disconnected_with_thermal_noise(
                self.width,
                self.material.high_termination,
                self.material.resistance,
                self.material.off,
                self.material.isolation,
            )
            .map(|(_, noise)| noise),
        }
        .map_err(material_error)?;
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
        let mut storage = [0.; 66];
        let actual = self.samples(&mut storage, context.time, |node| context.voltage(node))?;
        let old = if context.integration.is_some() && context.time > 0. {
            Some(
                context
                    .history
                    .accepted(1)
                    .and_then(|state| state.get(context.state_range.clone()))
                    .ok_or_else(|| invalid("missing accepted receiver state"))?,
            )
        } else {
            None
        };
        Ok(self.step_word(old, actual)? != self.step_word(old, context.states)?)
    }
}

impl DeviceTransientEvents for Ladder {
    fn next_boundary(&self, _accepted: &[Real]) -> SpiceResult<Option<Real>> {
        Ok(None)
    }

    fn discontinuity(&self, accepted: &[Real], candidate: &[Real]) -> SpiceResult<Option<Real>> {
        self.crossing(accepted, candidate)
    }

    fn refine_trial(
        &self,
        context: &TransientEventContext<'_>,
        trial: &mut [Real],
    ) -> SpiceResult<Option<Real>> {
        let mut storage = [0.; 66];
        let samples = self.samples(&mut storage, context.time, |node| context.voltage(node))?;
        let start = context.accepted[0];
        let event = self.crossing(context.accepted, samples)?;
        trial.copy_from_slice(samples);
        // Once the bracket is within the specified time tolerance, commit
        // the converged right state; never interpolate the physical solution.
        if context.time - start <= self.material.tolerance {
            return Ok(None);
        }
        if let Some(at) = event {
            if at > start && at < context.time {
                return Ok(Some(at));
            }
            if at <= start && self.word(context.accepted, false)? != self.at_word(samples)? {
                let midpoint = start.midpoint(context.time);
                return Ok((midpoint > start && midpoint < context.time).then_some(midpoint));
            }
        }
        Ok(None)
    }
}
