//! Atomic physical amplifier graph elaboration.
//!
//! The normalized occurrence supplies the material, gain, control, filter,
//! damping and storage values. No source-specific defaults are applied here.
//! Both single-stage and Miller graphs use the same rail driver, physical
//! capacitance, and rational transfer implementations.
use super::{
    input_network::{InputCandidates, PreparedDifferentialInput},
    input_noise::{InputCurrentNoise, InputCurrentNoiseSpec},
    rail_driver::{
        CommandInput, CommandSpec, EnableInput, Multiplier, RailDriver, RailDriverSpec,
        SmallSignalPolicy,
    },
};
use crate::devices::{
    Capacitor, Circuit, Device, ResistorNoise,
    elaboration::{ElaborationSize, reserve},
    passive_network::{AnalysisDamping, ConductanceLaw, DampingShunt},
    rlc::REACTIVE_STATE_COUNT,
};
use crate::primitives::{NodeId, NodeKind, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::driver::{ComplementaryDriver, input::InputShaper};

/// Electrical ports of a normalized amplifier occurrence.
#[derive(Debug, Clone, Copy)]
pub struct AmplifierPorts {
    /// Ordered primary/secondary differential sense candidates.
    pub inputs: InputCandidates,
    /// Positive and negative power rails.
    pub rails: [NodeId; 2],
    /// Physical output.
    pub output: NodeId,
    /// Optional multiplicative input and offset.
    pub multiplier: Option<Multiplier>,
    /// Optional shared voltage-enable condition.
    pub enable: Option<EnableInput>,
}

/// Explicit per-stage physical and analysis material.
#[derive(Debug, Clone, Copy)]
pub struct AmplifierStage {
    /// Prepared constitutive driver, including constant passive conductance.
    pub driver: ComplementaryDriver,
    /// Signed voltage-to-command transconductance.
    pub transconductance: Real,
    /// Independent analysis tangent policy.
    pub small_signal: SmallSignalPolicy,
    /// Optional output-relative lower/upper voltage bounds.
    pub bounds: [Option<Real>; 2],
    /// Optional minimum rail span for this stage only.
    pub minimum_supply: Option<Real>,
    /// Explicit oriented equilibrium command voltage for this stage.
    pub bias_command: Option<Real>,
    /// Additional noiseless per-rail conductance per configured GMIN.
    pub gmin_scale: [Real; 2],
}

/// A first rail stage driving an internal Miller node.
#[derive(Debug, Clone, Copy)]
pub struct MillerStage {
    /// Differential-input stage (signed gain includes the required polarity).
    pub input: AmplifierStage,
    /// Physical storage between internal and output nodes.
    pub capacitance: Real,
}

/// Resolved physical amplifier material reusable across node bindings.
#[derive(Debug, Clone)]
pub struct AmplifierSpec {
    /// Input compensation, independent bandwidth and capacitance network.
    pub input: PreparedDifferentialInput,
    /// Shared rail-relative input limiting material.
    pub shaper: InputShaper,
    /// Offset added to the oriented differential voltage.
    pub input_offset: Real,
    /// Output stage (the differential stage for single-stage amplifiers).
    pub output: AmplifierStage,
    /// Optional Miller stage before the output stage.
    pub miller: Option<MillerStage>,
    /// Output-to-positive/negative-rail capacitances.
    pub output_capacitance: [Real; 2],
    /// Optional physical primary-input noise sources.
    pub current_noise: Option<InputCurrentNoiseSpec>,
}

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("amplifier: {message}"))
}

fn cap_size(value: Real) -> SpiceResult<ElaborationSize> {
    if !value.is_finite() {
        return Err(invalid("nonfinite storage"));
    }
    let count = usize::from(value != 0.);
    Ok(ElaborationSize::new(count, 0, count * REACTIVE_STATE_COUNT))
}

fn append_cap(
    devices: &mut Vec<Box<dyn Device>>,
    name: String,
    terminals: [NodeId; 2],
    value: Real,
) -> SpiceResult<()> {
    if value != 0. {
        devices.push(Box::new(Capacitor::new(name, terminals, value, None)?));
    }
    Ok(())
}

impl AmplifierStage {
    fn size(&self) -> SpiceResult<ElaborationSize> {
        if self.gmin_scale.iter().any(|value| !value.is_finite()) {
            return Err(invalid("nonfinite configured-GMIN conductance scale"));
        }
        Ok(ElaborationSize::new(
            1 + self.gmin_scale.iter().filter(|&&value| value != 0.).count(),
            0,
            0,
        ))
    }

    fn append(
        &self,
        devices: &mut Vec<Box<dyn Device>>,
        name: &str,
        terminals: [NodeId; 3],
        input: CommandInput,
        multiplier: Option<Multiplier>,
        enable: Option<EnableInput>,
    ) -> SpiceResult<()> {
        devices.push(Box::new(RailDriver::new(
            name,
            terminals,
            &RailDriverSpec {
                material: self.driver,
                command: CommandSpec {
                    input,
                    transconductance: self.transconductance,
                    multiplier,
                    output_bounds: self.bounds,
                    enable,
                    minimum_supply: self.minimum_supply,
                    bias_command: self.bias_command,
                },
                small_signal: self.small_signal,
            },
        )?));
        let [upper, output, lower] = terminals;
        for (index, (nodes, scale)) in [[upper, output], [output, lower]]
            .into_iter()
            .zip(self.gmin_scale)
            .enumerate()
        {
            if scale != 0. {
                let law = ConductanceLaw {
                    constant: 0.,
                    gmin_scale: scale,
                };
                devices.push(Box::new(DampingShunt::new(
                    format!("r{name}#gmin{index}"),
                    nodes,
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
        }
        Ok(())
    }
}

impl AmplifierSpec {
    fn stage_size(&self) -> SpiceResult<ElaborationSize> {
        let mut size = self.output.size()?;
        if let Some(miller) = &self.miller {
            size = size.checked_add(ElaborationSize::new(0, 1, 0), None)?;
            size = size.checked_add(miller.input.size()?, None)?;
            size = size.checked_add(cap_size(miller.capacitance)?, None)?;
        }
        for value in self.output_capacitance {
            size = size.checked_add(cap_size(value)?, None)?;
        }
        size.checked_add(
            ElaborationSize::new(usize::from(self.current_noise.is_some()), 0, 0),
            None,
        )
    }

    /// Bind the whole physical occurrence in one node/device transaction.
    ///
    /// # Errors
    /// Invalid material, terminal identities, duplicate generated names or
    /// resource limits. A failed operation leaves the circuit unchanged.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        ports: AmplifierPorts,
    ) -> SpiceResult<()> {
        if name.is_empty()
            || ports
                .inputs
                .primary
                .into_iter()
                .chain(ports.inputs.secondary.into_iter().flatten())
                .chain(ports.rails)
                .chain([ports.output])
                .chain(ports.multiplier.into_iter().flat_map(|m| m.terminals))
                .chain(ports.enable.into_iter().map(|e| e.node))
                .any(|node| circuit.nodes().node(node).is_none())
        {
            return Err(invalid("invalid terminal binding"));
        }
        let secondary = self.input.secondary_stage(ports.inputs)?;
        let size = self
            .input
            .binding_size(ports.inputs, secondary.as_ref())?
            .checked_add(self.stage_size()?, None)?;
        circuit.add_prepared_devices(size, |nodes| {
            let bound =
                self.input
                    .build(nodes, name, ports.inputs, ports.rails, secondary.as_ref())?;
            let mut devices = bound.devices;
            let additional = size.devices - devices.len();
            reserve(&mut devices, additional, None)?;
            let differential = CommandInput::Differential {
                primary: bound.sense.primary,
                secondary: bound.sense.secondary,
                shaper: self.shaper,
                offset: self.input_offset,
            };
            let [upper, lower] = ports.rails;
            let (input, multiplier) = if let Some(miller) = &self.miller {
                let internal = format!("{name}#miller");
                if nodes.get(&internal).is_some() {
                    return Err(invalid("internal Miller node identity collision"));
                }
                let node = nodes.intern(&internal)?;
                nodes.set_kind(node, NodeKind::Internal)?;
                miller.input.append(
                    &mut devices,
                    &internal,
                    [upper, node, lower],
                    differential,
                    ports.multiplier,
                    ports.enable,
                )?;
                append_cap(
                    &mut devices,
                    format!("c{name}#miller"),
                    [node, ports.output],
                    miller.capacitance,
                )?;
                (CommandInput::RailMidpoint { node }, None)
            } else {
                (differential, ports.multiplier)
            };
            self.output.append(
                &mut devices,
                name,
                [upper, ports.output, lower],
                input,
                multiplier,
                ports.enable,
            )?;
            for (index, (rail, value)) in ports
                .rails
                .into_iter()
                .zip(self.output_capacitance)
                .enumerate()
            {
                append_cap(
                    &mut devices,
                    format!("c{name}#output{index}"),
                    [ports.output, rail],
                    value,
                )?;
            }
            if let Some(spec) = self.current_noise {
                devices.push(Box::new(InputCurrentNoise::new(
                    format!("{name}#inputnoise"),
                    ports.inputs.primary,
                    ports.rails,
                    spec,
                )?));
            }
            Ok(devices)
        })
    }
}
