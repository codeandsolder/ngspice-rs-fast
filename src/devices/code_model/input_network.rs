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
    resistance: Real,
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

/// Ordered electrical candidates for the two differential inputs.
///
/// Only the primary pair carries the physical capacitance matrix and phase filter.
/// Additional candidates have an unloaded copy of the bandwidth pole.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InputCandidates {
    /// Physical primary nodes, in positive/negative order.
    pub primary: [NodeId; 2],
    /// Optional unloaded alternative sense nodes in the same order.
    pub secondary: [Option<NodeId>; 2],
}

impl InputCandidates {
    /// A differential input with no secondary candidates.
    #[must_use = "the candidate set defines the input wiring"]
    pub const fn primary(nodes: [NodeId; 2]) -> Self {
        Self {
            primary: nodes,
            secondary: [None; 2],
        }
    }

    fn nodes(self) -> impl Iterator<Item = NodeId> {
        self.primary
            .into_iter()
            .chain(self.secondary.into_iter().flatten())
    }
}

pub(super) struct BoundInputNetwork {
    pub(super) devices: Vec<Box<dyn Device>>,
    pub(super) sense: InputCandidates,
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
                    resistance: pole.resistance,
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

    /// Bind atomically to the primary/secondary candidates and positive/
    /// negative rails. Returns the resulting sense identities in the same
    /// order, including absent secondary candidates.
    /// # Errors
    /// Invalid terminal IDs, generated identity collisions, unrepresentable
    /// unloaded pole or resource limits.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        inputs: InputCandidates,
        rails: [NodeId; 2],
    ) -> SpiceResult<InputCandidates> {
        if name.is_empty()
            || inputs
                .nodes()
                .chain(rails)
                .any(|id| circuit.nodes().node(id).is_none())
        {
            return Err(invalid("invalid terminal binding"));
        }
        let secondary = self.secondary_stage(inputs)?;
        let size = self.binding_size(inputs, secondary.as_ref())?;
        let mut sense = inputs;
        circuit.add_prepared_devices(size, |nodes| {
            let bound = self.build(nodes, name, inputs, rails, secondary.as_ref())?;
            sense = bound.sense;
            Ok(bound.devices)
        })?;
        Ok(sense)
    }

    // Only the unloaded secondary path uses this ideal rational response.
    // The primary buffer must retain its physical resistor and capacitor,
    // whose displacement current returns to the supply.
    pub(super) fn secondary_stage(
        &self,
        inputs: InputCandidates,
    ) -> SpiceResult<Option<PreparedLoadedVoltage>> {
        if inputs.secondary.iter().all(Option::is_none) {
            return Ok(None);
        }
        let Some(buffer) = &self.buffer else {
            return Ok(None);
        };
        if buffer.capacitance == 0. {
            return Ok(None);
        }
        let product = buffer.resistance * buffer.capacitance;
        let scale = if product.is_normal() {
            product.recip()
        } else {
            // Form the reciprocal without an overflowing/underflowing RC
            // intermediate. Split factors share a bounded significand.
            let (r, re) = crate::primitives::numeric::split_power(buffer.resistance);
            let (c, ce) = crate::primitives::numeric::split_power(buffer.capacitance);
            crate::primitives::numeric::scale_power((r * c).recip(), -re - ce)
        };
        Ok(Some(PreparedLoadedVoltage::compile(LoadedVoltageSpec {
            transfer_numerator: &[1.],
            impedance_numerator: &[0.],
            denominator: &[1., 1.],
            frequency_scale: scale,
            initial: None,
        })?))
    }

    pub(super) fn binding_size(
        &self,
        inputs: InputCandidates,
        secondary: Option<&PreparedLoadedVoltage>,
    ) -> SpiceResult<ElaborationSize> {
        let Some(stage) = secondary else {
            return Ok(self.size);
        };
        let mut size = self.size;
        for _ in inputs.secondary.into_iter().flatten() {
            size = size.checked_add(ElaborationSize::new(1, 1, 2 * stage.order()), None)?;
        }
        Ok(size)
    }

    // Also used by composite code-model elaboration; the caller owns the
    // enclosing node transaction and the complete generated device budget.
    pub(super) fn build(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        inputs: InputCandidates,
        rails: [NodeId; 2],
        secondary: Option<&PreparedLoadedVoltage>,
    ) -> SpiceResult<BoundInputNetwork> {
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(
            &mut devices,
            self.binding_size(inputs, secondary)?.devices,
            None,
        )?;
        let mut sense = inputs;
        for (index, node) in sense.primary.iter_mut().enumerate() {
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
        for (index, (&node, row)) in sense.primary.iter().zip(self.rail_capacitance).enumerate() {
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
            sense.primary,
            self.differential_capacitance,
            self.damping_scale,
        )?;
        if let Some(stage) = secondary {
            for (index, candidate) in sense.secondary.iter_mut().enumerate() {
                if let Some(node) = candidate {
                    *node = bind_stage(
                        nodes,
                        &mut devices,
                        stage,
                        format!("{name}#secondary{index}"),
                        *node,
                        rails[1],
                    )?;
                }
            }
        }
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
