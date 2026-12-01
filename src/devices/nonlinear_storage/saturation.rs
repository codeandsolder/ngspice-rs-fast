//! Analytic monotonic magnetic flux, sharing nonlinear storage integration.
use super::{Kind, Rows, StoragePoint, stamp_storage, storage_converges};
use crate::devices::{
    ConvergenceContext, Device, InitialCoordinate, InitialCoordinateHistory, ModelContext,
    StampContext,
    linear::LinearContext,
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    passive_bias::{self, PassiveInitialization},
    physical_dae::TaylorContext,
    setup::MatrixSetup,
    traits::{ChargeContext, MnaUnknowns, StorageKind},
};
use crate::maths::{Vector, taylor::Jet};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

/// Monotonic saturating flux Phi(i)=Lsat*i+(L0-Lsat)*I0*atan(i/I0).
/// The inductance is the derivative of this flux, not Phi(i)/i.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaturatingFlux {
    low_field: Real,
    saturated: Real,
    knee: Real,
}

impl SaturatingFlux {
    /// Prepare a positive, non-increasing differential inductance.
    /// # Errors
    /// Invalid or nonrepresentable inductance or current scale.
    pub fn new(low_field: Real, saturated: Real, knee: Real) -> SpiceResult<Self> {
        if !low_field.is_finite()
            || !saturated.is_finite()
            || saturated <= 0.
            || low_field < saturated
            || !knee.is_finite()
            || knee <= 0.
            || !(1. / knee).is_finite()
        {
            return Err(SpiceError::circuit("invalid saturating magnetic flux law"));
        }
        Ok(Self {
            low_field,
            saturated,
            knee,
        })
    }

    /// Return the signed stored flux (Wb) and differential inductance (H).
    /// # Errors
    /// Nonfinite current or constitutive result.
    pub fn evaluate(self, current: Real) -> SpiceResult<(Real, Real)> {
        let point = self.at(current)?;
        Ok((point.stored, point.differential))
    }

    fn at(self, current: Real) -> SpiceResult<StoragePoint> {
        let delta = self.low_field - self.saturated;
        let magnitude = current.abs();
        // Scale before squaring; atan2 preserves the correct limit even if
        // current/knee is too large to represent.
        let (integral, slope) = if magnitude <= self.knee {
            let ratio = current / self.knee;
            let integral = if ratio == 0. {
                current
            } else {
                current * (ratio.atan() / ratio)
            };
            (integral, delta / ratio.mul_add(ratio, 1.))
        } else {
            let ratio = self.knee / magnitude;
            (
                self.knee * current.atan2(self.knee),
                ((delta * ratio) * ratio) / ratio.mul_add(ratio, 1.),
            )
        };
        let point = StoragePoint {
            stored: self.saturated.mul_add(current, delta * integral),
            differential: self.saturated + slope,
        };
        if !point.stored.is_finite() || !point.differential.is_finite() || point.differential <= 0.
        {
            return Err(SpiceError::circuit("nonfinite saturating magnetic flux"));
        }
        Ok(point)
    }

    fn taylor(self, current: &Jet) -> SpiceResult<(Jet, Jet)> {
        let center = current.value();
        let point = self.at(center)?;
        let scale = self.knee.max(center.abs());
        let normalized = Jet::from_coefficients(
            current
                .coefficients()
                .iter()
                .map(|value| *value / scale)
                .collect(),
        )?;
        let ratio = self.knee / scale;
        let numerator = ((self.low_field - self.saturated) * ratio) * ratio;
        let denominator = normalized.multiply(&normalized).offset(ratio * ratio);
        let gradient = denominator
            .reciprocal()?
            .scale(numerator)
            .offset(self.saturated);
        let value = current.compose_derivative(point.stored, &gradient);
        value.check()?;
        gradient.check()?;
        Ok((value, gradient))
    }
}

/// A native current-controlled storage element with nonlinear magnetic flux.
#[derive(Debug, Clone)]
pub(in crate::devices) struct SaturatingInductor {
    name: String,
    terminals: [NodeId; 2],
    law: SaturatingFlux,
    initial: Option<Real>,
    bias: Option<Box<PassiveInitialization>>,
}

impl SaturatingInductor {
    pub(in crate::devices) fn new(
        name: String,
        terminals: [NodeId; 2],
        law: SaturatingFlux,
        initial: Option<Real>,
    ) -> SpiceResult<Self> {
        if let Some(current) = initial {
            law.at(current)?;
        }
        Ok(Self {
            name,
            terminals,
            law,
            initial,
            bias: None,
        })
    }

    fn rows(&self, unknowns: &MnaUnknowns, branch: Option<usize>) -> SpiceResult<Rows> {
        Rows::bind(self.terminals, Kind::Inductor, unknowns, branch)
    }

    fn initial(&self) -> Option<Real> {
        passive_bias::initial_value(self.bias.as_deref(), self.initial)
    }
}

impl Device for SaturatingInductor {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'l'
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn branch_currents(&self) -> usize {
        1
    }
    fn expression_current_branch(&self) -> Option<usize> {
        Some(0)
    }
    fn state_count(&self) -> usize {
        2
    }
    fn truncation_slot(&self) -> Option<usize> {
        Some(0)
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn limits_voltage_steps(&self) -> bool {
        false
    }

    fn bind_passive_initialization(&mut self, policy: PassiveInitialization) -> SpiceResult<()> {
        passive_bias::bind(&mut self.bias, StorageKind::Inductor, policy)
    }

    fn passive_initialization(&self) -> Option<&PassiveInitialization> {
        self.bias.as_deref()
    }

    fn initial_coordinates(&self, _: &ModelContext) -> SpiceResult<Vec<InitialCoordinate>> {
        Ok(vec![InitialCoordinate {
            coordinate: 0,
            equation: 0,
            value: self.initial().unwrap_or(0.),
            history: InitialCoordinateHistory::EquationCharge {
                slot: 0,
                scale: -1.,
            },
        }])
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        let branch = setup.branch(0)?;
        setup.inductor(self.terminals[0], self.terminals[1], branch);
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, Some(context.branch(0)?))?;
        let coordinate = rows.coordinate(context.solution)?;
        let current = if context.states.initial_conditions() {
            self.initial().unwrap_or(coordinate)
        } else if context.mode.is_bias()
            && context.bias_analysis == Some(crate::primitives::AnalysisKind::Transient)
        {
            self.exact_startup_storage().unwrap_or(coordinate)
        } else {
            coordinate
        };
        stamp_storage(
            rows,
            context,
            self.terminals,
            self.bias.as_deref(),
            current,
            self.law.at(current)?,
        )
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        rows.static_stamp(&mut context.system.a)?;
        rows.dynamic_stamp(
            &mut context.system.e,
            self.law.at(rows.coordinate(bias)?)?.differential,
        )
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    fn assemble_nonlinear_charge(&self, context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        let point = self.law.at(rows.coordinate(context.state)?)?;
        context.charge.add_to(rows.branch, -point.stored)?;
        rows.dynamic_stamp(context.jacobian, point.differential)
    }

    fn assemble_nonlinear_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        for (row, col, value) in rows.static_entries() {
            context.linear_static(row, col, value)?;
        }
        let coordinate = context.variable(Some(rows.branch))?;
        let (value, gradient) = self.law.taylor(&coordinate)?;
        context.branch_taylor(
            [None, Some(rows.branch)],
            [Some(rows.branch), None],
            &value,
            &gradient,
            true,
        )
    }

    fn noise(
        &self,
        _: &NoiseContext<'_>,
        _: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        Ok(DeviceNoise::Noiseless)
    }

    fn physical_terminal_current(&self, _: &[Real], branches: &[Real]) -> Option<Real> {
        branches.first().copied()
    }
}

impl crate::devices::DeviceConvergence for SaturatingInductor {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        let Some(integration) = context.integration else {
            return Ok(false);
        };
        let rows = self.rows(context.unknowns, context.branch)?;
        storage_converges(
            rows,
            context,
            self.terminals,
            integration,
            self.law.at(rows.coordinate(context.solution)?)?,
        )
    }
}
