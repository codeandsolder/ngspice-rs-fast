//! Memoryless multiwinding transformer constraints.
//!
//! With signed turns ratios `r_i = N_i/N_0` and currents entering the
//! positive terminals, `v_i = r_i v_0` and `sum(r_i i_i) = 0`.
//! All winding currents are explicit MNA unknowns. No magnetic storage,
//! leakage inductance, or artificial conductance is introduced in ideal mode.
//! Finite mode couples adjacent turns-normalized voltages through an
//! explicit resistance, with independent differential shunts.

pub mod composite;
use std::sync::Arc;

use crate::devices::{
    BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext,
    code_model::source::{SourceModel, analog_pair, numeric_scalar, numeric_vector},
    distortion::{DeviceDistortion, DistortionContext},
    models::{PreparationKey, ResolvedModel},
    noise::{BOLTZMANN, DeviceNoise, NoiseContext, NoiseCoordinate, NoiseFamily, NoiseSource},
    nport::PortTerminals,
    setup::MatrixSetup,
};
use crate::maths::{SparseMatrix, Vector};
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{Complex, NodeAppend, NodeId, Real, SpiceError, SpiceResult};

/// Explicit finite winding regularization. Neither coefficient is a global
/// solver tolerance; both belong to the selected physical/source model.
#[derive(Debug, Clone, Copy)]
pub struct Regularization {
    /// Resistance between adjacent turns-normalized winding voltages.
    pub edge_resistance: Real,
    /// Differential shunt conductance of every winding.
    pub shunt_conductance: Real,
}

/// One scaled reciprocal edge: q is a scaled edge current, so the two
/// terminal-current coefficients and two voltage coefficients are identical.
#[derive(Debug)]
struct Edge {
    left: Real,
    right: Real,
    resistance: Real,
}

impl Edge {
    fn new(
        left: Real,
        right: Real,
        resistance: Real,
        invalid: &impl Fn(&str) -> SpiceError,
    ) -> SpiceResult<Self> {
        let scale = left.abs().min(right.abs());
        let coefficients = [scale / left, -scale / right];
        let scaled_root = resistance.sqrt() * scale;
        let resistance = scaled_root * scaled_root;
        if !resistance.is_finite()
            || resistance <= 0.
            || coefficients.iter().any(|&v| !v.is_finite() || v == 0.)
        {
            return Err(invalid("unrepresentable scaled transformer edge"));
        }
        Ok(Self {
            left: coefficients[0],
            right: coefficients[1],
            resistance,
        })
    }
}

#[derive(Debug)]
struct FiniteLaw {
    edges: Vec<Edge>,
    shunt: Real,
}

impl FiniteLaw {
    fn incident(&self, winding: usize) -> impl Iterator<Item = (usize, Real)> {
        [
            winding
                .checked_sub(1)
                .map(|index| (index, self.edges[index].right)),
            self.edges.get(winding).map(|edge| (winding, edge.left)),
        ]
        .into_iter()
        .flatten()
    }
}

/// Model-declaration data shared by every occurrence.
#[derive(Debug)]
struct Material {
    ratios: Vec<Real>,
    finite: Option<FiniteLaw>,
}

impl Material {
    fn new(
        mut turns: impl ExactSizeIterator<Item = Real>,
        regularization: Option<Regularization>,
        invalid: impl Fn(&str) -> SpiceError,
    ) -> SpiceResult<Self> {
        let count = turns.len();
        if count < 2 || count.checked_mul(2).is_none() {
            return Err(invalid("invalid transformer winding count"));
        }
        let reference = turns
            .next()
            .ok_or_else(|| invalid("missing reference turns"))?;
        if !reference.is_finite() || reference == 0. {
            return Err(invalid("invalid reference turns"));
        }
        let mut ratios = Vec::new();
        ratios
            .try_reserve_exact(count)
            .map_err(|_| invalid("cannot allocate winding ratios"))?;
        ratios.push(1.);
        let mut finite = if let Some(settings) = regularization {
            if !settings.edge_resistance.is_finite()
                || settings.edge_resistance <= 0.
                || !settings.shunt_conductance.is_finite()
                || settings.shunt_conductance < 0.
            {
                return Err(invalid("invalid finite transformer regularization"));
            }
            let mut edges = Vec::new();
            edges
                .try_reserve_exact(count - 1)
                .map_err(|_| invalid("cannot allocate winding edges"))?;
            Some(FiniteLaw {
                edges,
                shunt: settings.shunt_conductance,
            })
        } else {
            None
        };
        let mut previous = reference;
        for value in turns {
            let ratio = value / reference;
            if !value.is_finite() || !ratio.is_finite() || ratio == 0. {
                return Err(invalid(
                    "turns and relative turns must be finite and nonzero",
                ));
            }
            ratios.push(ratio);
            if let Some((law, settings)) = finite.as_mut().zip(regularization) {
                law.edges.push(Edge::new(
                    previous,
                    value,
                    settings.edge_resistance,
                    &invalid,
                )?);
            }
            previous = value;
        }
        Ok(Self { ratios, finite })
    }

    fn compile(card: &ModelCard) -> SpiceResult<Self> {
        let schema = SourceModel::from_base(&card.base)
            .ok_or_else(|| SpiceError::parse(card.location.clone(), "invalid transformer model"))?;
        schema.validate_parameters(card)?;
        let mut turns: Option<Vec<Real>> = None;
        let mut resistance = None;
        let mut shunt = None;
        for parameter in &card.parameters {
            let invalid = |message: &str| SpiceError::parse(parameter.location.clone(), message);
            match parameter.name.as_str() {
                "turns" => {
                    let next = numeric_vector(parameter)?;
                    if next.len() < 2
                        || next.iter().any(|value| {
                            let ratio = *value / next[0];
                            *value == 0. || !value.is_finite() || !ratio.is_finite() || ratio == 0.
                        })
                    {
                        return Err(invalid("invalid transformer turns"));
                    }
                    if turns
                        .as_ref()
                        .is_some_and(|previous| previous.len() != next.len())
                    {
                        return Err(invalid(
                            "duplicate turns vectors have different winding counts",
                        ));
                    }
                    turns = Some(next);
                }
                "edge_resistance" => resistance = Some(numeric_scalar(parameter)?),
                "shunt_conductance" => shunt = Some(numeric_scalar(parameter)?),
                _ => return Err(invalid("unregistered transformer parameter")),
            }
        }
        let invalid = |message: &str| SpiceError::parse(card.location.clone(), message);
        let turns = turns.ok_or_else(|| invalid("missing transformer turns"))?;
        let regularization = if schema == SourceModel::RegularizedTransformer {
            Some(Regularization {
                edge_resistance: resistance.ok_or_else(|| invalid("missing edge resistance"))?,
                shunt_conductance: shunt.ok_or_else(|| invalid("missing shunt conductance"))?,
            })
        } else {
            None
        };
        Self::new(turns.into_iter(), regularization, invalid)
    }
}

/// Transformer with ordered, independently connected windings.
#[derive(Debug, Clone)]
pub struct Transformer {
    name: String,
    model: Option<String>,
    terminals: Vec<NodeId>,
    material: Arc<Material>,
}

impl Transformer {
    /// Construct from signed, finite, nonzero turns and ordered terminal pairs.
    ///
    /// # Errors
    /// Invalid name, fewer than two windings, degenerate terminal pairs,
    /// unrepresentable turns ratios or allocation failure.
    pub fn new(name: impl Into<String>, windings: &[(PortTerminals, Real)]) -> SpiceResult<Self> {
        let name = name.into();
        let material = Arc::new(Material::new(
            windings.iter().map(|&(_, turns)| turns),
            None,
            |message| SpiceError::circuit(format!("{name}: {message}")),
        )?);
        Self::bind(
            name,
            None,
            material,
            windings.iter().map(|&(port, _)| Ok(port)),
        )
    }

    /// Construct a finite transformer, retaining absolute signed turns.
    ///
    /// # Errors
    /// Invalid terminal pairs, turns, regularization or numerical scaling.
    pub fn new_regularized(
        name: impl Into<String>,
        windings: &[(PortTerminals, Real)],
        regularization: Regularization,
    ) -> SpiceResult<Self> {
        let name = name.into();
        let material = Arc::new(Material::new(
            windings.iter().map(|&(_, turns)| turns),
            Some(regularization),
            |message| SpiceError::circuit(format!("{name}: {message}")),
        )?);
        Self::bind(
            name,
            None,
            material,
            windings.iter().map(|&(port, _)| Ok(port)),
        )
    }

    fn bind(
        name: String,
        model: Option<String>,
        material: Arc<Material>,
        ports: impl ExactSizeIterator<Item = SpiceResult<PortTerminals>>,
    ) -> SpiceResult<Self> {
        let invalid = |message: &str| SpiceError::circuit(format!("{name}: {message}"));
        if name.is_empty() || ports.len() != material.ratios.len() {
            return Err(invalid(
                "transformer name and winding count must match model",
            ));
        }
        let terminal_count = ports
            .len()
            .checked_mul(2)
            .ok_or_else(|| invalid("winding dimensions overflow"))?;
        let mut terminals = Vec::new();
        terminals
            .try_reserve_exact(terminal_count)
            .map_err(|_| invalid("cannot allocate winding terminals"))?;
        for port in ports {
            let port = port?;
            if port.positive == port.negative {
                return Err(invalid("a winding must have distinct terminals"));
            }
            terminals.extend([port.positive, port.negative]);
        }
        Ok(Self {
            name,
            model,
            terminals,
            material,
        })
    }

    /// Signed voltage ratios in winding order, relative to winding zero.
    #[must_use = "the signed turns ratios describe each winding voltage constraint"]
    pub fn ratios(&self) -> &[Real] {
        &self.material.ratios
    }

    fn entries(
        &self,
        unknowns: &MnaUnknowns,
        first: usize,
        mut add: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        if first
            .checked_add(self.branch_currents())
            .is_none_or(|end| end > unknowns.len())
        {
            return Err(SpiceError::circuit(
                "missing transformer winding-current rows",
            ));
        }
        if let Some(law) = &self.material.finite {
            return self.finite_entries(unknowns, first, law, add);
        }
        let reference_p = unknowns.checked_node_row(self.terminals[0])?;
        let reference_n = unknowns.checked_node_row(self.terminals[1])?;
        for (index, (pair, &ratio)) in self
            .terminals
            .as_chunks::<2>()
            .0
            .iter()
            .zip(self.ratios())
            .enumerate()
        {
            let branch = first + index;
            let p = unknowns.checked_node_row(pair[0])?;
            let n = unknowns.checked_node_row(pair[1])?;
            // Electrical KCL, with positive branch current entering the winding.
            if let Some(p) = p {
                add(p, branch, 1.)?;
            }
            if let Some(n) = n {
                add(n, branch, -1.)?;
            }
            // The first branch equation enforces ampere-turn balance.
            add(first, branch, ratio)?;
            if index != 0 {
                // All remaining branch equations enforce voltage ratios.
                if let Some(p) = p {
                    add(branch, p, 1.)?;
                }
                if let Some(n) = n {
                    add(branch, n, -1.)?;
                }
                if let Some(p) = reference_p {
                    add(branch, p, -ratio)?;
                }
                if let Some(n) = reference_n {
                    add(branch, n, ratio)?;
                }
            }
        }
        Ok(())
    }

    // Current rows remain explicit for all windings, including their shunt
    // currents. Auxiliary edge rows avoid large cancelling nodal entries.
    fn finite_entries(
        &self,
        unknowns: &MnaUnknowns,
        first: usize,
        law: &FiniteLaw,
        mut add: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        let edge_first = first + self.ratios().len();
        for (index, pair) in self.terminals.as_chunks::<2>().0.iter().enumerate() {
            let branch = first + index;
            let p = unknowns.checked_node_row(pair[0])?;
            let n = unknowns.checked_node_row(pair[1])?;
            add(branch, branch, 1.)?;
            for (node, sign) in [(p, 1.), (n, -1.)] {
                if let Some(row) = node {
                    add(row, branch, sign)?;
                    add(branch, row, -law.shunt * sign)?;
                    for (edge_index, coefficient) in law.incident(index) {
                        add(edge_first + edge_index, row, coefficient * sign)?;
                    }
                }
            }
            for (edge_index, coefficient) in law.incident(index) {
                add(branch, edge_first + edge_index, -coefficient)?;
            }
            if let Some(edge) = law.edges.get(index) {
                add(edge_first + index, edge_first + index, -edge.resistance)?;
            }
        }
        Ok(())
    }

    fn stamp_into(
        &self,
        matrix: &mut SparseMatrix,
        unknowns: &MnaUnknowns,
        first: Option<usize>,
    ) -> SpiceResult<()> {
        let first =
            first.ok_or_else(|| SpiceError::circuit("missing transformer branch binding"))?;
        self.entries(unknowns, first, |row, col, value| {
            matrix.add(row, col, value)
        })
    }
}

impl Device for Transformer {
    fn name(&self) -> &str {
        &self.name
    }

    fn model_name(&self) -> Option<&str> {
        self.model.as_deref()
    }

    fn designator(&self) -> char {
        'a'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn branch_currents(&self) -> usize {
        self.ratios().len()
            + self
                .material
                .finite
                .as_ref()
                .map_or(0, |law| law.edges.len())
    }

    fn branch_quantity(&self, branch: usize) -> BranchQuantity {
        if branch == 0 {
            BranchQuantity::Current
        } else if branch < self.ratios().len() {
            BranchQuantity::WindingCurrent(branch)
        } else {
            BranchQuantity::ConstraintCurrent(branch - self.ratios().len())
        }
    }

    fn findable_branch(&self) -> Option<usize> {
        Some(0)
    }

    fn stamp_series_voltage_probe(
        &self,
        rows: std::ops::Range<usize>,
        branch: usize,
        rhs: &mut Vector,
    ) -> SpiceResult<()> {
        if rows.len() != self.branch_currents() || branch >= self.ratios().len() {
            return Err(SpiceError::circuit(
                "invalid transformer voltage probe binding",
            ));
        }
        if let Some(law) = &self.material.finite {
            let edge_first = rows.start + self.ratios().len();
            rhs.add_to(rows.start + branch, -law.shunt)?;
            for (index, coefficient) in law.incident(branch) {
                rhs.add_to(edge_first + index, coefficient)?;
            }
            return Ok(());
        }
        if branch == 0 {
            // v0_internal = v0_external - 1: the perturbation belongs
            // to every ratio equation, not the ampere-turn balance row.
            for (row, &ratio) in rows.skip(1).zip(self.ratios().iter().skip(1)) {
                rhs.add_to(row, -ratio)?;
            }
            Ok(())
        } else {
            rhs.add_to(rows.start + branch, 1.)
        }
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        let first = setup.branch(0)?;
        self.entries(setup.unknowns, first, |row, col, _| {
            setup.element(Some(row), Some(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let first = context.branch(0)?;
        self.stamp_into(context.matrix, context.unknowns, Some(first))
    }

    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        self.stamp_into(&mut context.system.a, context.unknowns, context.branch)
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        _bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_linear(context)
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let Some(law) = &self.material.finite else {
            return Ok(DeviceNoise::Noiseless);
        };
        let temperature = context.circuit_kelvin();
        if !temperature.is_finite() || temperature <= 0. {
            return Err(SpiceError::circuit("invalid transformer noise temperature"));
        }
        let thermal = 4. * BOLTZMANN * temperature;
        let count = self.ratios().len();
        // Shunt noise enters the measured winding-current equation, so
        // current observations and controlled sources see the same noise.
        if law.shunt > 0. {
            for index in 0..count {
                sources.push(NoiseSource::generalized(
                    &format!("shunt{index}"),
                    thermal * law.shunt,
                    vec![(NoiseCoordinate::Branch(index), Complex::real(1.))],
                ));
            }
        }
        // Each dissipative normalized edge has a series thermal voltage
        // generator; the same scaling used in the constraint sets its PSD.
        for (index, edge) in law.edges.iter().enumerate() {
            sources.push(NoiseSource::generalized(
                &format!("edge{index}"),
                thermal * edge.resistance,
                vec![(NoiseCoordinate::Branch(count + index), Complex::real(1.))],
            ));
        }
        Ok(DeviceNoise::Sources {
            family: NoiseFamily::Transformer,
            model: self.model_name(),
            total: true,
        })
    }

    fn sensitivity(
        &self,
        _context: &crate::devices::ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        // The vector of turns is not an IF_REAL scalar setter. Keep the
        // physical constraints in the baseline and every scalar replay.
        Ok(Box::new(
            crate::devices::sensitivity::FixedLinearSensitivity::new(self, false),
        ))
    }

    fn distortion(&self, _context: &DistortionContext<'_>) -> SpiceResult<DeviceDistortion> {
        Ok(DeviceDistortion::Linear)
    }
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let [port] = instance.code_ports.as_slice() else {
        return Err(SpiceError::circuit(
            "transformer requires one vector of winding pairs",
        ));
    };
    let material = model.prepare(PreparationKey::Inputs, || Material::compile(model.card()))?;
    // This is an instance-local check and must not enter the model cache.
    if port.terminals.len() != material.ratios.len() {
        return Err(SpiceError::parse(
            instance.location.clone(),
            "turns must match winding pairs",
        ));
    }
    nodes.transaction(|nodes| {
        let ports = port.terminals.iter().map(|terminal| {
            let [positive, negative] = analog_pair(terminal, nodes)?;
            Ok(PortTerminals { positive, negative })
        });
        Ok(Box::new(Transformer::bind(
            instance.name.clone(),
            Some(model.card().name.clone()),
            material,
            ports,
        )?) as Box<dyn Device>)
    })
}
