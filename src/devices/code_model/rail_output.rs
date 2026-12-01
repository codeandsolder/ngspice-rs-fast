//! Complementary rail-output topology and physical assembly shared by powered receivers.
use crate::devices::noise::{NoiseContext, NoiseKind, NoiseSource};
use crate::devices::rlc::ReactiveLoad;
use crate::devices::traits::{
    ChargeContext, ConvergenceContext, InitialVoltageStorage, PhysicalChargeHistory,
    VoltageStorageHistory,
};
use crate::devices::{LinearContext, StampContext};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::rail_divider::{RailConductances, RailDivider};

fn material_error(error: impl std::fmt::Display) -> SpiceError {
    SpiceError::circuit(format!("rail output material: {error}"))
}

#[derive(Clone, Copy, Debug)]
pub(super) struct RailOutputMaterial {
    divider: RailDivider,
    capacitances: [Real; 2],
    off: [Real; 2],
    damping: Real,
}

impl RailOutputMaterial {
    pub(super) fn new(
        resistance: [Real; 2],
        multiplier: Real,
        capacitances: [Real; 2],
        off: [Real; 2],
        damping: Real,
    ) -> SpiceResult<Self> {
        if capacitances
            .into_iter()
            .chain(off)
            .chain([damping])
            .any(|value| !value.is_finite() || value < 0.)
        {
            return Err(SpiceError::circuit(
                "invalid rail output storage or damping",
            ));
        }
        Ok(Self {
            divider: RailDivider::new(resistance[0], resistance[1], multiplier)
                .map_err(material_error)?,
            capacitances,
            off,
            damping,
        })
    }
    fn conductances(
        self,
        phase: Option<Real>,
        complement: bool,
        gmin: Real,
    ) -> SpiceResult<RailConductances> {
        phase
            .map_or_else(
                || RailConductances::new(gmin * self.off[0], gmin * self.off[1]),
                |phase| self.divider.at(if complement { 1. - phase } else { phase }),
            )
            .map_err(material_error)
    }
}

#[derive(Clone, Copy, Debug)]
struct Branch {
    pair: [NodeId; 2],
    complement: bool,
    upper: bool,
    capacitance: Real,
    slot: Option<usize>,
}

#[derive(Debug)]
pub(super) struct RailOutputNetwork {
    material: RailOutputMaterial,
    branches: Vec<Branch>,
    state_count: usize,
}

impl RailOutputNetwork {
    pub(super) fn new(
        material: RailOutputMaterial,
        rails: [NodeId; 2],
        outputs: [Option<NodeId>; 2],
        first_slot: usize,
    ) -> Self {
        let mut slot = first_slot;
        let mut branches = Vec::with_capacity(4);
        for (index, node) in outputs.into_iter().enumerate() {
            let Some(node) = node else { continue };
            for (rail, pair) in [[rails[0], node], [node, rails[1]]].into_iter().enumerate() {
                let capacitance = material.capacitances[rail];
                let storage = (capacitance > 0. && pair[0] != pair[1]).then(|| {
                    let current = slot;
                    slot += 2;
                    current
                });
                branches.push(Branch {
                    pair,
                    complement: index != 0,
                    upper: rail == 0,
                    capacitance,
                    slot: storage,
                });
            }
        }
        Self {
            material,
            branches,
            state_count: slot - first_slot,
        }
    }

    pub(super) const fn state_count(&self) -> usize {
        self.state_count
    }

    fn branches(&self) -> impl Iterator<Item = Branch> + '_ {
        self.branches.iter().copied()
    }
    fn conductance(&self, branch: Branch, phase: Option<Real>, gmin: Real) -> SpiceResult<Real> {
        let rails = self.material.conductances(phase, branch.complement, gmin)?;
        Ok(if branch.upper {
            rails.upper
        } else {
            rails.lower
        })
    }

    fn damping(&self, branch: Branch, gmin: Real) -> Real {
        branch.capacitance * self.material.damping * gmin
    }

    pub(super) fn truncation_slots(&self) -> Vec<usize> {
        self.branches().filter_map(|branch| branch.slot).collect()
    }

    pub(super) fn initial_voltage_storages(&self) -> Vec<InitialVoltageStorage> {
        self.branches()
            .filter_map(|branch| {
                Some(InitialVoltageStorage {
                    terminals: branch.pair,
                    voltage: None,
                    slot: branch.slot?,
                    history: VoltageStorageHistory::Linear(branch.capacitance),
                    equation: None,
                })
            })
            .collect()
    }

    pub(super) fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for branch in self.branches() {
            if let Some(slot) = branch.slot {
                visit(PhysicalChargeHistory {
                    slot,
                    electrical: Some((branch.pair, 1.)),
                })?;
            }
        }
        Ok(())
    }

    pub(super) fn setup_matrix(&self, setup: &mut crate::devices::setup::MatrixSetup<'_>) {
        for branch in self.branches() {
            setup.conductance(branch.pair[0], branch.pair[1]);
        }
    }

    pub(super) fn stamp(
        &self,
        name: &str,
        phase: Option<Real>,
        context: &mut StampContext<'_>,
    ) -> SpiceResult<()> {
        let gmin = context.configured_gmin;
        for branch in self.branches() {
            let conductance = self.conductance(branch, phase, gmin)? + self.damping(branch, gmin);
            crate::devices::linear::nodal_stamp(
                context.matrix,
                context.unknowns,
                branch.pair,
                conductance,
            )?;
            if let Some(slot) = branch.slot {
                ReactiveLoad {
                    bias: None,
                    name,
                    terminals: branch.pair,
                    value: branch.capacitance,
                    initial: None,
                    slot,
                }
                .stamp_capacitor(context)?;
            }
        }
        Ok(())
    }
    pub(super) fn assemble_small_signal(
        &self,
        phase: Option<Real>,
        context: &mut LinearContext<'_>,
    ) -> SpiceResult<()> {
        let gmin = context.model_context.configured_gmin;
        for branch in self.branches() {
            context.nodal(
                branch.pair,
                self.conductance(branch, phase, gmin)? + self.damping(branch, gmin),
                false,
            )?;
            context.nodal(branch.pair, branch.capacitance, true)?;
        }
        Ok(())
    }

    pub(super) fn assemble_nonlinear_charge(
        &self,
        context: &mut ChargeContext<'_>,
    ) -> SpiceResult<()> {
        for branch in self.branches() {
            if branch.slot.is_some() {
                let [p, n] = branch.pair;
                context.branch(
                    branch.pair,
                    branch.capacitance * (context.voltage(p) - context.voltage(n)),
                    branch.capacitance,
                )?;
            }
        }
        Ok(())
    }
    pub(super) fn noise(
        &self,
        phase: Option<Real>,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<()> {
        let gmin = context.model_context.configured_gmin;
        for branch in self.branches() {
            let conductances = self
                .material
                .conductances(phase, branch.complement, gmin)?
                .thermal_noise()
                .map_err(material_error)?;
            let suffix = match (branch.complement, branch.upper) {
                (false, true) => "_q_upper",
                (false, false) => "_q_lower",
                (true, true) => "_bar_upper",
                (true, false) => "_bar_lower",
            };
            sources.push(NoiseSource::new(
                suffix,
                branch.pair,
                NoiseKind::Thermal {
                    conductance: conductances[usize::from(!branch.upper)],
                    temperature: context.circuit_kelvin(),
                },
            ));
        }
        Ok(())
    }
    pub(super) fn convergence_test(
        &self,
        expected: Option<Real>,
        observed: Option<Real>,
        context: &ConvergenceContext<'_>,
    ) -> SpiceResult<bool> {
        let gmin = context.model_context.configured_gmin;
        for branch in self.branches() {
            let [p, n] = branch.pair;
            let voltage = context.voltage(p) - context.voltage(n);
            let expected = self.conductance(branch, expected, gmin)? * voltage;
            let observed = self.conductance(branch, observed, gmin)? * voltage;
            if !expected.is_finite() || !observed.is_finite() {
                return Err(SpiceError::circuit("nonfinite rail output current"));
            }
            if (expected - observed).abs()
                > context
                    .reltol
                    .mul_add(expected.abs().max(observed.abs()), context.abstol)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
