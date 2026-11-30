//! Memoryless, lossless multiwinding ideal transformer.
//!
//! With signed turns ratios r_i = N_i/N_0 and currents entering the
//! positive terminals, v_i = r_i v_0 and sum(r_i i_i) = 0.
//! All winding currents are explicit MNA unknowns. No magnetic storage,
//! leakage inductance, or artificial conductance is introduced.

use crate::devices::{
    BranchQuantity, Device, LinearContext, MnaUnknowns, StampContext,
    distortion::{DeviceDistortion, DistortionContext},
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    nport::PortTerminals,
    setup::MatrixSetup,
};
use crate::maths::{SparseMatrix, Vector};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

/// Ideal transformer with ordered, independently connected windings.
#[derive(Debug, Clone)]
pub struct IdealTransformer {
    name: String,
    model: Option<String>,
    terminals: Vec<NodeId>,
    ratios: Vec<Real>,
}

impl IdealTransformer {
    /// Construct from signed, finite, nonzero turns and ordered terminal pairs.
    ///
    /// # Errors
    /// Invalid name, fewer than two windings, degenerate terminal pairs,
    /// unrepresentable turns ratios or allocation failure.
    pub fn new(name: impl Into<String>, windings: &[(PortTerminals, Real)]) -> SpiceResult<Self> {
        let name = name.into();
        let invalid = |message: &str| SpiceError::circuit(format!("{name}: {message}"));
        if name.is_empty() || windings.len() < 2 {
            return Err(invalid(
                "ideal transformer requires a name and at least two windings",
            ));
        }
        let reference = windings[0].1;
        if !reference.is_finite() || reference == 0. {
            return Err(invalid("invalid reference turns"));
        }
        let terminal_count = windings
            .len()
            .checked_mul(2)
            .ok_or_else(|| invalid("winding dimensions overflow"))?;
        let mut terminals = Vec::new();
        let mut ratios = Vec::new();
        terminals
            .try_reserve_exact(terminal_count)
            .map_err(|_| invalid("cannot allocate winding terminals"))?;
        ratios
            .try_reserve_exact(windings.len())
            .map_err(|_| invalid("cannot allocate winding ratios"))?;
        for &(port, turns) in windings {
            let ratio = turns / reference;
            if !turns.is_finite() || !ratio.is_finite() || ratio == 0. {
                return Err(invalid(
                    "turns and relative turns must be finite and nonzero",
                ));
            }
            if port.positive == port.negative {
                return Err(invalid("a winding must have distinct terminals"));
            }
            terminals.extend([port.positive, port.negative]);
            ratios.push(ratio);
        }
        Ok(Self {
            name,
            model: None,
            terminals,
            ratios,
        })
    }

    /// Signed voltage ratios in winding order, relative to winding zero.
    #[must_use = "the signed turns ratios describe each winding voltage constraint"]
    pub fn ratios(&self) -> &[Real] {
        &self.ratios
    }

    fn entries(
        &self,
        unknowns: &MnaUnknowns,
        first: usize,
        mut add: impl FnMut(usize, usize, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        if first
            .checked_add(self.ratios.len())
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
            .zip(&self.ratios)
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
        self.ratios.len()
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
        if rows.len() != self.ratios.len() || branch >= rows.len() {
            return Err(SpiceError::circuit(
                "invalid transformer voltage probe binding",
            ));
        }
        if branch == 0 {
            // v0_internal = v0_external - 1: the perturbation belongs
            // to every ratio equation, not the ampere-turn balance row.
            for (row, &ratio) in rows.skip(1).zip(self.ratios.iter().skip(1)) {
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

    fn distortion(&self, _context: &DistortionContext<'_>) -> SpiceResult<DeviceDistortion> {
        Ok(DeviceDistortion::Linear)
    }
}

pub(super) fn instantiate(
    instance: &crate::netlist::ast::DeviceInstance,
    nodes: &mut crate::primitives::NodeAppend<'_>,
    model: &crate::devices::models::ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    use crate::devices::code_model::source::{SourceModel, analog_pair, numeric_vector};

    SourceModel::IdealTransformer.validate_parameters(model.card())?;
    let [port] = instance.code_ports.as_slice() else {
        return Err(SpiceError::circuit(
            "transformer requires one vector of winding pairs",
        ));
    };
    let mut turns = None;
    for parameter in &model.card().parameters {
        let values = numeric_vector(parameter)?;
        if values.len() != port.terminals.len() || values.len() < 2 {
            return Err(SpiceError::parse(
                parameter.location.clone(),
                "turns must match at least two winding pairs",
            ));
        }
        let reference = values[0];
        if values.iter().any(|&value| {
            let ratio = value / reference;
            !ratio.is_finite() || ratio == 0.
        }) {
            return Err(SpiceError::parse(
                parameter.location.clone(),
                "turns and relative turns must be finite and nonzero",
            ));
        }
        turns = Some(values);
    }
    let turns = turns.ok_or_else(|| {
        SpiceError::parse(model.card().location.clone(), "missing transformer turns")
    })?;
    nodes.transaction(|nodes| {
        let mut windings = Vec::new();
        windings.try_reserve_exact(turns.len()).map_err(|error| {
            SpiceError::circuit(format!("cannot allocate transformer windings: {error}"))
        })?;
        for (terminal, turns) in port.terminals.iter().zip(turns) {
            let [positive, negative] = analog_pair(terminal, nodes)?;
            windings.push((PortTerminals { positive, negative }, turns));
        }
        let mut device = IdealTransformer::new(instance.name.clone(), &windings)?;
        device.model = Some(model.card().name.clone());
        Ok(Box::new(device) as Box<dyn Device>)
    })
}
