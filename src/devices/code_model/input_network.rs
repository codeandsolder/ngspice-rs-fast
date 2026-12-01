//! Physical differential input network, independent of source spelling.
//!
//! The two sense channels can contain a loaded rational stage followed by
//! an isolated, resistive-output buffer. Capacitive rail currents are actual
//! circuit currents, not derivatives synthesized from a differential response.

mod spectral;
pub use spectral::InputSpectralLoading;

use super::rational::{LoadedVoltageSpec, PreparedLoadedVoltage};
use crate::devices::{
    Capacitor, Circuit, Device, ResistorNoise,
    elaboration::{ElaborationSize, reserve},
    passive_network::{AnalysisDamping, ConductanceLaw, DampingShunt},
    rlc::REACTIVE_STATE_COUNT,
};
use crate::primitives::{NodeAppend, NodeId, NodeKind, Real, SpiceError, SpiceResult};

/// Independent buffered pole following an optional loaded rational stage.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InputBufferPole {
    /// Output resistance of each isolated unity-gain buffer, in ohms.
    pub resistance: Real,
    /// Storage from each buffer output to the reference rail.
    pub capacitance: Real,
}

/// Resolved input material; no source-specific defaults are applied here.
#[derive(Debug, Clone, Copy)]
pub struct DifferentialInputSpec<'a> {
    /// Optional loaded stage per channel, referenced to the negative rail.
    pub compensation: Option<LoadedVoltageSpec<'a>>,
    /// Optional independent buffered pole after compensation.
    pub buffer: Option<InputBufferPole>,
    /// Capacitance from each physical input node to each rail, in input
    /// order and then positive/negative rail order.
    pub rail_capacitance: [[Real; 2]; 2],
    /// Capacitance between the two physical input nodes.
    pub differential_capacitance: Real,
    /// Conductance per farad multiplying configured GMIN, for the physical
    /// input capacitance matrix only (not the independent buffer pole).
    pub damping_scale: Real,
}

#[derive(Debug, Clone)]
struct Buffer {
    transfer: PreparedLoadedVoltage,
    capacitance: Real,
}

/// Validated reusable material for an occurrence of the differential input
/// network. Compiled rational coefficients are shared, not state histories.
#[derive(Debug, Clone)]
pub struct PreparedDifferentialInput {
    compensation: Option<PreparedLoadedVoltage>,
    buffer: Option<Buffer>,
    rail_capacitance: [[Real; 2]; 2],
    differential_capacitance: Real,
    damping_scale: Real,
    size: ElaborationSize,
}

pub(super) struct BoundInputNetwork {
    pub(super) devices: Vec<Box<dyn Device>>,
    pub(super) sense: [NodeId; 2],
}

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("differential input network: {message}"))
}

impl PreparedDifferentialInput {
    /// Validate coefficients and compile the immutable stages before binding.
    ///
    /// # Errors
    /// Nonfinite or unrepresentable physical coefficients or transfer material.
    pub fn prepare(spec: DifferentialInputSpec<'_>) -> SpiceResult<Self> {
        let compensation = spec
            .compensation
            .map(PreparedLoadedVoltage::compile)
            .transpose()?;
        let buffer = spec
            .buffer
            .map(|pole| {
                if !pole.resistance.is_finite()
                    || pole.resistance <= 0.
                    || !pole.capacitance.is_finite()
                    || pole.capacitance < 0.
                {
                    return Err(invalid("invalid isolated buffer pole"));
                }
                Ok(Buffer {
                    transfer: PreparedLoadedVoltage::compile(LoadedVoltageSpec {
                        transfer_numerator: &[1.],
                        impedance_numerator: &[pole.resistance],
                        denominator: &[1.],
                        frequency_scale: 1.,
                        initial: None,
                    })?,
                    capacitance: pole.capacitance,
                })
            })
            .transpose()?;
        if !spec.damping_scale.is_finite() {
            return Err(invalid("nonfinite damping scale"));
        }
        let mut size = ElaborationSize::default();
        for capacitance in spec
            .rail_capacitance
            .into_iter()
            .flatten()
            .chain([spec.differential_capacitance])
        {
            if !capacitance.is_finite() || !(capacitance * spec.damping_scale).is_finite() {
                return Err(invalid("nonfinite input capacitance or damping"));
            }
            if capacitance != 0. {
                size = size.checked_add(
                    ElaborationSize::new(
                        1 + usize::from(capacitance * spec.damping_scale != 0.),
                        0,
                        REACTIVE_STATE_COUNT,
                    ),
                    None,
                )?;
            }
        }
        if let Some(stage) = &compensation {
            let channel = ElaborationSize::new(1, 1, 2 * stage.order());
            size = size
                .checked_add(channel, None)?
                .checked_add(channel, None)?;
        }
        if let Some(pole) = &buffer {
            let storage = usize::from(pole.capacitance != 0.);
            let channel = ElaborationSize::new(1 + storage, 1, storage * REACTIVE_STATE_COUNT);
            size = size
                .checked_add(channel, None)?
                .checked_add(channel, None)?;
        }
        Ok(Self {
            compensation,
            buffer,
            rail_capacitance: spec.rail_capacitance,
            differential_capacitance: spec.differential_capacitance,
            damping_scale: spec.damping_scale,
            size,
        })
    }

    /// Bind atomically to the primary inputs and positive/negative rails.
    /// Returns the actual two sense nodes. Without buffering they are the
    /// original inputs; with buffering they are the last stage's outputs.
    ///
    /// # Errors
    /// Invalid terminal IDs, generated identity collisions or resource limits.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        inputs: [NodeId; 2],
        rails: [NodeId; 2],
    ) -> SpiceResult<[NodeId; 2]> {
        if name.is_empty()
            || inputs
                .into_iter()
                .chain(rails)
                .any(|id| circuit.nodes().node(id).is_none())
        {
            return Err(invalid("invalid terminal binding"));
        }
        let mut sense = inputs;
        circuit.add_prepared_devices(self.size, |nodes| {
            let bound = self.build(nodes, name, inputs, rails)?;
            sense = bound.sense;
            Ok(bound.devices)
        })?;
        Ok(sense)
    }

    // Also used by composite code-model elaboration; the caller owns the
    // enclosing node transaction and the complete generated device budget.
    pub(super) fn build(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        inputs: [NodeId; 2],
        rails: [NodeId; 2],
    ) -> SpiceResult<BoundInputNetwork> {
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, self.size.devices, None)?;
        let mut sense = inputs;
        for (index, node) in sense.iter_mut().enumerate() {
            if let Some(stage) = &self.compensation {
                *node = bind_stage(
                    nodes,
                    &mut devices,
                    stage,
                    format!("{name}#phase{index}"),
                    *node,
                    rails[1],
                )?;
            }
            if let Some(buffer) = &self.buffer {
                *node = bind_stage(
                    nodes,
                    &mut devices,
                    &buffer.transfer,
                    format!("{name}#buffer{index}"),
                    *node,
                    rails[1],
                )?;
                capacitance(
                    &mut devices,
                    &format!("{name}#pole{index}"),
                    [*node, rails[1]],
                    buffer.capacitance,
                    0.,
                )?;
            }
        }
        for (index, (&node, row)) in sense.iter().zip(self.rail_capacitance).enumerate() {
            for (rail, (&terminal, value)) in rails.iter().zip(row).enumerate() {
                capacitance(
                    &mut devices,
                    &format!("{name}#input{index}rail{rail}"),
                    [node, terminal],
                    value,
                    self.damping_scale,
                )?;
            }
        }
        capacitance(
            &mut devices,
            &format!("{name}#differential"),
            sense,
            self.differential_capacitance,
            self.damping_scale,
        )?;
        Ok(BoundInputNetwork { devices, sense })
    }
}

fn bind_stage(
    nodes: &mut NodeAppend<'_>,
    devices: &mut Vec<Box<dyn Device>>,
    stage: &PreparedLoadedVoltage,
    name: String,
    input: NodeId,
    reference: NodeId,
) -> SpiceResult<NodeId> {
    if nodes.get(&name).is_some() {
        return Err(invalid("internal node identity collision"));
    }
    let output = nodes.intern(&name)?;
    nodes.set_kind(output, NodeKind::Internal)?;
    devices.push(Box::new(stage.bind(
        name,
        [output, reference],
        [input, reference],
    )?));
    Ok(output)
}

fn capacitance(
    devices: &mut Vec<Box<dyn Device>>,
    name: &str,
    terminals: [NodeId; 2],
    value: Real,
    damping_scale: Real,
) -> SpiceResult<()> {
    if value == 0. {
        return Ok(());
    }
    let scale = value * damping_scale;
    if scale != 0. {
        let law = ConductanceLaw {
            constant: 0.,
            gmin_scale: scale,
        };
        devices.push(Box::new(DampingShunt::new(
            format!("r{name}#damping"),
            terminals,
            AnalysisDamping {
                steady: law,
                small_signal: law,
                transient: law,
                ..Default::default()
            },
            ResistorNoise {
                noisy: false,
                ..Default::default()
            },
            None,
        )));
    }
    devices.push(Box::new(Capacitor::new(
        format!("c{name}"),
        terminals,
        value,
        None,
    )?));
    Ok(())
}
