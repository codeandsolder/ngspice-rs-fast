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
            terminals,
            ratios,
        })
    }

    /// Signed voltage ratios in winding order, relative to winding zero.
    #[must_use]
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
        for (index, (pair, &ratio)) in self.terminals.chunks_exact(2).zip(&self.ratios).enumerate()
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
