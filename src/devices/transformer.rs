//! Memoryless, lossless multiwinding ideal transformer.
//!
//! With signed turns ratios `r_i = N_i/N_0` and currents entering the
//! positive terminals, `v_i = r_i v_0` and `sum(r_i i_i) = 0`.
//! All winding currents are explicit MNA unknowns. No magnetic storage,
//! leakage inductance, or artificial conductance is introduced.

use std::sync::Arc;

use crate::devices::{
    BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext,
    code_model::source::{SourceModel, analog_pair, numeric_vector},
    distortion::{DeviceDistortion, DistortionContext},
    models::{PreparationKey, ResolvedModel},
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    nport::PortTerminals,
    setup::MatrixSetup,
};
use crate::maths::{SparseMatrix, Vector};
use crate::netlist::ast::{DeviceInstance, ModelCard};
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};

/// Model-declaration data shared by every occurrence. The turns are
/// normalized once; model preparation never owns instance nodes or errors.
#[derive(Debug)]
struct Material {
    ratios: Vec<Real>,
}

impl Material {
    fn new(
        mut turns: impl ExactSizeIterator<Item = Real>,
        invalid: impl Fn(&str) -> SpiceError,
    ) -> SpiceResult<Self> {
        let count = turns.len();
        if count < 2 {
            return Err(invalid("ideal transformer requires at least two windings"));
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
        for turns in turns {
            let ratio = turns / reference;
            if !turns.is_finite() || !ratio.is_finite() || ratio == 0. {
                return Err(invalid(
                    "turns and relative turns must be finite and nonzero",
                ));
            }
            ratios.push(ratio);
        }
        Ok(Self { ratios })
    }

    fn compile(card: &ModelCard) -> SpiceResult<Self> {
        SourceModel::IdealTransformer.validate_parameters(card)?;
        let mut material: Option<Self> = None;
        for parameter in &card.parameters {
            let invalid = |message: &str| SpiceError::parse(parameter.location.clone(), message);
            let next = Self::new(numeric_vector(parameter)?.into_iter(), invalid)?;
            if material
                .as_ref()
                .is_some_and(|previous| previous.ratios.len() != next.ratios.len())
            {
                return Err(invalid(
                    "duplicate turns vectors have different winding counts",
                ));
            }
            material = Some(next);
        }
        material
            .ok_or_else(|| SpiceError::parse(card.location.clone(), "missing transformer turns"))
    }
}

/// Ideal transformer with ordered, independently connected windings.
#[derive(Debug, Clone)]
pub struct IdealTransformer {
    name: String,
    model: Option<String>,
    terminals: Vec<NodeId>,
    material: Arc<Material>,
}

impl IdealTransformer {
    /// Construct from signed, finite, nonzero turns and ordered terminal pairs.
    ///
    /// # Errors
    /// Invalid name, fewer than two windings, degenerate terminal pairs,
    /// unrepresentable turns ratios or allocation failure.
    pub fn new(name: impl Into<String>, windings: &[(PortTerminals, Real)]) -> SpiceResult<Self> {
        let name = name.into();
        let material = Arc::new(Material::new(
            windings.iter().map(|&(_, turns)| turns),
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
            .checked_add(self.ratios().len())
            .is_none_or(|end| end > unknowns.len())
        {
            return Err(SpiceError::circuit(
                "missing transformer winding-current rows",
            ));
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

impl Device for IdealTransformer {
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
    }

    fn branch_quantity(&self, branch: usize) -> BranchQuantity {
        if branch == 0 {
            BranchQuantity::Current
        } else {
            BranchQuantity::WindingCurrent(branch)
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
        if rows.len() != self.ratios().len() || branch >= rows.len() {
            return Err(SpiceError::circuit(
                "invalid transformer voltage probe binding",
            ));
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
        _context: &NoiseContext<'_>,
        _sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        Ok(DeviceNoise::Noiseless)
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
        Ok(Box::new(IdealTransformer::bind(
            instance.name.clone(),
            Some(model.card().name.clone()),
            material,
            ports,
        )?) as Box<dyn Device>)
    })
}
