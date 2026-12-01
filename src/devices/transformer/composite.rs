//! Source-neutral composition of finite magnetic winding and passive laws.
use super::{Material, Regularization, Transformer};
pub use crate::devices::nonlinear_storage::SaturatingFlux;
use crate::devices::nonlinear_storage::saturating_inductor;
use crate::devices::{
    BranchQuantity, Capacitor, Circuit, Device, Inductor, LinearContext, Resistor, ResistorNoise,
    StampContext, ThermalConductance,
    elaboration::{ElaborationSize, reserve},
    linear::branch_stamp,
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    nport::PortTerminals,
    rlc::{REACTIVE_STATE_COUNT, valid_linear_storage_initial},
    setup::MatrixSetup,
};
use crate::maths::Vector;
use crate::primitives::{NodeAppend, NodeId, NodeKind, Real, SpiceError, SpiceResult};
use std::sync::Arc;

/// Physical magnetizing branch. Currents are positive into the internal primary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MagnetizingBranch {
    /// Explicit physical flux law, independent of source syntax.
    pub law: MagnetizingLaw,
    /// Optional initial magnetizing current in amperes.
    pub initial_current: Option<Real>,
}

/// Constitutive law of the internal primary's magnetic branch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MagnetizingLaw {
    /// Constant inductance in henries.
    Linear(Real),
    /// Monotonic nonlinear flux law, with an analytic differential.
    Saturating(SaturatingFlux),
}

/// Already resolved physical transformer parameters. No dialect defaults.
#[derive(Debug, Clone, Copy)]
pub struct PhysicalTransformerParameters {
    /// Finite winding coupling and individual winding shunts.
    pub winding: Regularization,
    /// Capacitance directly across the external primary.
    pub primary_capacitance: Real,
    /// Conductance from the primary positive terminal to each secondary positive terminal.
    pub insulation_conductance: Real,
    /// Series resistance ahead of the internal primary, in ohms.
    pub series_resistance: Real,
    /// Series leakage inductance in henries.
    pub series_inductance: Real,
    /// Optional initial series current in amperes.
    pub series_initial_current: Option<Real>,
    /// Conductance in parallel with the entire series R+L branch.
    pub series_conductance: Real,
    /// Optional magnetic storage across the internal primary.
    pub magnetizing: Option<MagnetizingBranch>,
    /// Conductance directly across the internal primary. A signed negative
    /// value is an active shunt; its thermal PSD is undefined and noise
    /// analysis reports an error instead of manufacturing negative noise.
    pub magnetizing_conductance: Real,
}

/// Immutable declaration-scoped composite preparation.
#[derive(Debug, Clone)]
pub struct PhysicalTransformer {
    material: Arc<Material>,
    parameters: PhysicalTransformerParameters,
}

fn nonnegative(value: Real) -> bool {
    value.is_finite() && value >= 0.
}

fn signed_conductance(value: Real) -> bool {
    value.is_finite() && (value == 0. || (1. / value).is_finite())
}

fn conductance(value: Real) -> bool {
    value >= 0. && signed_conductance(value)
}

impl PhysicalTransformer {
    /// Prepare a finite winding composite from explicit physical coefficients.
    /// # Errors
    /// Invalid or nonrepresentable turns, parasitics or initial conditions.
    pub fn prepare(
        turns: Vec<Real>,
        parameters: PhysicalTransformerParameters,
    ) -> SpiceResult<Self> {
        let material = Arc::new(Material::new(
            turns.into_iter(),
            Some(parameters.winding),
            |message| SpiceError::circuit(message),
        )?);
        let p = parameters;
        if !nonnegative(p.primary_capacitance)
            || !conductance(p.insulation_conductance)
            || !nonnegative(p.series_resistance)
            || (p.series_resistance > 0. && !(1. / p.series_resistance).is_finite())
            || !nonnegative(p.series_inductance)
            || !conductance(p.series_conductance)
            || !signed_conductance(p.magnetizing_conductance)
            || !valid_linear_storage_initial(p.series_inductance, p.series_initial_current)
            || (p.series_inductance == 0. && p.series_initial_current.is_some())
            || p.magnetizing.is_some_and(|m| match m.law {
                MagnetizingLaw::Linear(l) => {
                    l <= 0. || !valid_linear_storage_initial(l, m.initial_current)
                }
                MagnetizingLaw::Saturating(_) => m.initial_current.is_some_and(|i| !i.is_finite()),
            })
        {
            return Err(SpiceError::circuit(
                "invalid physical transformer coefficients",
            ));
        }
        if let Some(MagnetizingBranch {
            law: MagnetizingLaw::Saturating(law),
            initial_current: Some(current),
        }) = p.magnetizing
        {
            law.evaluate(current)?;
        }
        Ok(Self {
            material,
            parameters,
        })
    }

    /// Atomically bind an occurrence. The instance name and winding-current
    /// aliases identify external positive-terminal currents, including the
    /// insulation and primary capacitance currents.
    /// # Errors
    /// Invalid ports, duplicate identities or exhausted elaboration limits.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        ports: &[PortTerminals],
    ) -> SpiceResult<()> {
        if name.is_empty()
            || ports.len() != self.material.ratios.len()
            || ports.iter().any(|port| port.positive == port.negative)
        {
            return Err(SpiceError::circuit(
                "invalid physical transformer occurrence",
            ));
        }
        circuit.add_prepared_devices(self.size()?, |nodes| self.build(nodes, name, ports))
    }

    fn size(&self) -> SpiceResult<ElaborationSize> {
        let parameters = self.parameters;
        let resistance = usize::from(parameters.series_resistance > 0.);
        let leakage = usize::from(parameters.series_inductance > 0.);
        let magnetizing = usize::from(parameters.magnetizing.is_some());
        let capacitance = usize::from(parameters.primary_capacitance > 0.);
        let insulation = if parameters.insulation_conductance > 0. {
            self.material.ratios.len() - 1
        } else {
            0
        };
        let count = 2
            + resistance
            + leakage
            + magnetizing
            + capacitance
            + usize::from(resistance + leakage > 0 && parameters.series_conductance > 0.)
            + usize::from(parameters.magnetizing_conductance != 0.);
        ElaborationSize::new(
            count,
            self.material.ratios.len(),
            (leakage + magnetizing + capacitance) * REACTIVE_STATE_COUNT,
        )
        .checked_add(
            ElaborationSize::new(insulation, resistance + leakage, 0),
            None,
        )
    }

    fn build_series(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        external_positive: NodeId,
        devices: &mut Vec<Box<dyn Device>>,
    ) -> SpiceResult<NodeId> {
        let p = self.parameters;
        let mut positive = external_positive;
        if p.series_resistance > 0. {
            let next = new_node(nodes, &format!("{name}#series_r"), NodeKind::Internal)?;
            devices.push(Box::new(Resistor::new(
                format!("{name}#series_r"),
                [positive, next],
                p.series_resistance,
            )?));
            positive = next;
        }
        if p.series_inductance > 0. {
            let next = new_node(nodes, &format!("{name}#series_l"), NodeKind::Internal)?;
            devices.push(Box::new(Inductor::new(
                format!("{name}#series_l"),
                [positive, next],
                p.series_inductance,
                p.series_initial_current,
            )?));
            positive = next;
        }
        Ok(positive)
    }

    fn build(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        ports: &[PortTerminals],
    ) -> SpiceResult<Vec<Box<dyn Device>>> {
        let p = self.parameters;
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, self.size()?.devices, None)?;
        let mut external = Vec::new();
        let mut probes = Vec::new();
        reserve(&mut external, ports.len(), None)?;
        reserve(
            &mut probes,
            ports
                .len()
                .checked_mul(2)
                .ok_or_else(|| SpiceError::circuit("transformer terminal count overflows"))?,
            None,
        )?;
        for (index, port) in ports.iter().enumerate() {
            let alias = new_node(nodes, &format!("{name}#port{index}"), NodeKind::ProbeAlias)?;
            external.push(PortTerminals {
                positive: alias,
                negative: port.negative,
            });
            probes.extend([port.positive, alias]);
        }
        devices.push(Box::new(ExternalCurrents {
            name: name.to_owned(),
            terminals: probes,
        }));
        let primary = external[0];
        let mut core = external.clone();
        let positive = self.build_series(nodes, name, primary.positive, &mut devices)?;
        core[0].positive = positive;
        devices.push(Box::new(Transformer::bind(
            format!("{name}#core"),
            None,
            Arc::clone(&self.material),
            core.into_iter().map(Ok),
        )?));
        if p.primary_capacitance > 0. {
            devices.push(Box::new(Capacitor::new(
                format!("{name}#primary_c"),
                [primary.positive, primary.negative],
                p.primary_capacitance,
                None,
            )?));
        }
        if p.insulation_conductance > 0. {
            for (index, port) in external.iter().enumerate().skip(1) {
                devices.push(Box::new(Resistor::new(
                    format!("{name}#insulation{index}"),
                    [primary.positive, port.positive],
                    1. / p.insulation_conductance,
                )?));
            }
        }
        if positive != primary.positive && p.series_conductance > 0. {
            devices.push(Box::new(Resistor::new(
                format!("{name}#series_g"),
                [primary.positive, positive],
                1. / p.series_conductance,
            )?));
        }
        if let Some(m) = p.magnetizing {
            let name = format!("{name}#magnetizing_l");
            let terminals = [positive, primary.negative];
            let storage: Box<dyn Device> = match m.law {
                MagnetizingLaw::Linear(value) => {
                    Box::new(Inductor::new(name, terminals, value, m.initial_current)?)
                }
                MagnetizingLaw::Saturating(law) => {
                    saturating_inductor(name, terminals, law, m.initial_current)?
                }
            };
            devices.push(storage);
        }
        if p.magnetizing_conductance != 0. {
            devices.push(Box::new(
                Resistor::new(
                    format!("{name}#magnetizing_g"),
                    [positive, primary.negative],
                    1. / p.magnetizing_conductance,
                )?
                .with_noise(ResistorNoise {
                    thermal_conductance: ThermalConductance::Nonnegative,
                    ..Default::default()
                }),
            ));
        }
        Ok(devices)
    }
}

fn new_node(nodes: &mut NodeAppend<'_>, name: &str, kind: NodeKind) -> SpiceResult<NodeId> {
    if nodes.get(name).is_some() {
        return Err(SpiceError::circuit(format!(
            "transformer node collision: {name}"
        )));
    }
    let id = nodes.intern(name)?;
    nodes.set_kind(id, kind)?;
    Ok(id)
}

/// Exact zero-voltage series constraints, one per external positive terminal.
/// They preserve ordered named branch currents without adding physical shunts.
#[derive(Debug, Clone)]
struct ExternalCurrents {
    name: String,
    terminals: Vec<NodeId>,
}

impl Device for ExternalCurrents {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn branch_currents(&self) -> usize {
        self.terminals.len() / 2
    }
    fn branch_quantity(&self, index: usize) -> BranchQuantity {
        if index == 0 {
            BranchQuantity::Current
        } else {
            BranchQuantity::WindingCurrent(index)
        }
    }
    fn findable_branch(&self) -> Option<usize> {
        Some(0)
    }
    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        for (index, port) in self.terminals.as_chunks::<2>().0.iter().enumerate() {
            setup.voltage_branch(port[0], port[1], setup.branch(index)?);
        }
        Ok(true)
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        for (index, port) in self.terminals.as_chunks::<2>().0.iter().enumerate() {
            let row = context.branch(index)?;
            branch_stamp(context.matrix, context.unknowns, [port[0], port[1]], row)?;
        }
        Ok(())
    }
    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        let first = context
            .branch
            .ok_or_else(|| SpiceError::circuit("missing transformer port rows"))?;
        for (index, port) in self.terminals.as_chunks::<2>().0.iter().enumerate() {
            branch_stamp(
                &mut context.system.a,
                context.unknowns,
                [port[0], port[1]],
                first + index,
            )?;
        }
        Ok(())
    }
    fn assemble_pole_zero(&self, context: &mut LinearContext<'_>, _: &Vector) -> SpiceResult<()> {
        self.assemble_linear(context)
    }
    fn noise(
        &self,
        _: &NoiseContext<'_>,
        _: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        Ok(DeviceNoise::Noiseless)
    }
    fn stamp_series_voltage_probe(
        &self,
        rows: std::ops::Range<usize>,
        branch: usize,
        rhs: &mut Vector,
    ) -> SpiceResult<()> {
        if rows.len() != self.branch_currents() || branch >= rows.len() {
            return Err(SpiceError::circuit("invalid transformer port probe"));
        }
        rhs.add_to(rows.start + branch, 1.)
    }
    fn distortion(
        &self,
        _: &crate::devices::distortion::DistortionContext<'_>,
    ) -> SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }
    fn sensitivity(
        &self,
        _: &crate::devices::ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        Ok(Box::new(
            crate::devices::sensitivity::FixedLinearSensitivity::new(self, false),
        ))
    }
}
