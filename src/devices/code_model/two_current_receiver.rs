//! Shared two-current rail-output device contract.
//!
//! The physical law owns its electrical terminals, constitutive equations
//! and analysis-specific tangents. The device owns the common receiver
//! state, branch identity, convergence admission and transient event hooks.
use super::receiver_bank::{ReceiverBank, Word};
use crate::devices::noise::{DeviceNoise, NoiseContext, NoiseSource};
use crate::devices::setup::MatrixSetup;
use crate::devices::traits::{
    ChargeContext, ConvergenceContext, DeviceTransientEvents, TransientEventContext,
};
use crate::devices::{BranchQuantity, Device, DeviceConvergence, LinearContext, StampContext};
use crate::maths::Vector;
use crate::primitives::{NodeId, Real, SpiceResult};

/// Physical law with two observable oriented terminal currents and a
/// differential receiver bank. Electrical equations remain law-specific.
pub(super) trait RailLaw: std::fmt::Debug + 'static {
    fn identity(&self) -> (&str, &str, &[NodeId]);
    fn receivers(&self) -> ReceiverBank<'_>;
    fn limits_voltage_steps(&self) -> bool {
        true
    }
    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool>;
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()>;
    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()>;
    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>>;
    /// Linear laws need only the common receiver-state comparison.
    fn check_currents(&self, _context: &ConvergenceContext<'_>, _word: Word) -> SpiceResult<bool> {
        Ok(false)
    }
}

/// A typed, zero-extra-storage device adapter for the shared contract.
#[derive(Debug)]
#[repr(transparent)]
pub(super) struct RailDevice<L>(pub(super) L);

impl<L: RailLaw> Device for RailDevice<L> {
    fn name(&self) -> &str {
        self.0.identity().0
    }

    fn designator(&self) -> char {
        'a'
    }

    fn model_name(&self) -> Option<&str> {
        Some(self.0.identity().1)
    }

    fn terminals(&self) -> &[NodeId] {
        self.0.identity().2
    }

    fn is_nonlinear(&self) -> bool {
        true
    }

    fn limits_voltage_steps(&self) -> bool {
        self.0.limits_voltage_steps()
    }

    fn has_discrete_state(&self) -> bool {
        true
    }

    fn depends_on_time(&self) -> bool {
        true
    }

    fn state_count(&self) -> usize {
        self.0.receivers().state_count()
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

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        self.0.setup_matrix(setup)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        self.0.stamp(context)
    }

    fn convergence_hook(&self) -> Option<&dyn DeviceConvergence> {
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
        self.0.assemble_small_signal(context, bias)
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        self.0.noise(context, sources)
    }

    fn assemble_nonlinear_charge(&self, _context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        Ok(())
    }
}

impl<L: RailLaw> DeviceConvergence for RailDevice<L> {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        let (word, changed) = self.0.receivers().convergence(context)?;
        if changed {
            return Ok(true);
        }
        self.0.check_currents(context, word)
    }
}

impl<L: RailLaw> DeviceTransientEvents for RailDevice<L> {
    fn next_boundary(&self, _accepted: &[Real]) -> SpiceResult<Option<Real>> {
        Ok(None)
    }

    fn discontinuity(&self, accepted: &[Real], candidate: &[Real]) -> SpiceResult<Option<Real>> {
        self.0.receivers().crossing(accepted, candidate)
    }

    fn refine_trial(
        &self,
        context: &TransientEventContext<'_>,
        trial: &mut [Real],
        _events: &mut crate::devices::state::BinaryEventQueue,
    ) -> SpiceResult<Option<Real>> {
        self.0.receivers().refine_trial(context, trial)
    }
}
