//! Exact, unintegrated real residuals and Taylor germs for physical DAEs.
//!
//! The same prepared devices and original MNA coordinates are used for both
//! F(x,t), Q(x,t), and explicit non-exact rate laws R(x,dx/dt,t), so
//! the equation is F + dQ/dt + R = 0. No integration
//! coefficient, time discretization, or device limiting is introduced. A
//! retained continuation conductance, if present, acts only on original
//! electrical KCL rows in both residual and Taylor evaluations.

mod guards;
mod rates;
mod workspace;
pub(super) use workspace::PhysicalTaylorWorkspace;
use workspace::{PointDegrees, PointPool};

/// Topology-bound path-dependent history, independent of the Taylor germ.
#[derive(Clone, Debug)]
pub(crate) struct RateHistoryBinding {
    pub(crate) name: String,
    pub(crate) slot: usize,
    pub(crate) drive_slot: usize,
    pub(crate) drive: TaylorControl,
}

pub(crate) struct RateSample {
    pub(crate) drive: TaylorControl,
    pub(crate) rate: Real,
}

pub(crate) struct HistoryBindings {
    pub(crate) exact: Vec<(usize, String)>,
    pub(crate) rates: Vec<RateHistoryBinding>,
}
pub use rates::RateTaylor;

use crate::devices::{
    AnalysisMode, Forcing, Limit, LoadRequest, ModelContext, PreparedRun, StateHistory,
    TransientTiming, TrialState,
};
use crate::maths::{SparseMatrix, Vector};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Region {
    Sign(std::cmp::Ordering),
    Interval(usize),
    Discrete(u64),
}

/// The actual comparison identity within an executed device kernel.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum GuardSite {
    Indexed(usize),
    Constitutive(crate::maths::taylor::BranchSite),
}

/// One operation's active branch and the adjacent candidate boundaries in
/// its operand coordinate. The site and operand discriminator are stable
/// across evaluations of the same compiled kernel.
#[derive(Debug, Clone)]
pub(crate) struct LocalGuard {
    pub site: GuardSite,
    pub operand: u8,
    pub region: Region,
    pub argument: crate::maths::taylor::Jet,
    pub boundaries: [Option<Real>; 2],
}

#[derive(Debug, Clone)]
struct Guard {
    device: usize,
    local: LocalGuard,
}

/// Observations belong to a disposable physical point until it is accepted.
#[derive(Debug, Default, Clone)]
pub(crate) struct BranchTrace {
    guards: Vec<Guard>,
    coefficients: usize,
}

/// Terminal currents selected for observation, indexed by device ordinal
/// and the bound terminal layout (including its inferred ground slot).
/// They come from the solved Taylor germ, never a new scalar load.
pub(crate) type PhysicalCurrents = BTreeMap<usize, Vec<Real>>;

pub(crate) struct TerminalTaylor<'a> {
    rows: &'a [usize],
    residual: Vec<Real>,
    charge: Vec<Real>,
}

impl<'a> TerminalTaylor<'a> {
    pub(crate) fn new(rows: &'a [usize]) -> Self {
        Self {
            rows,
            residual: vec![0.; rows.len()],
            charge: vec![0.; rows.len()],
        }
    }

    fn add(&mut self, row: Option<usize>, value: Real, charge: bool) {
        if let Some(slot) = row.and_then(|row| self.rows.iter().position(|&r| r == row)) {
            let values = if charge {
                &mut self.charge
            } else {
                &mut self.residual
            };
            values[slot] += value;
        }
    }

    pub(crate) fn finish(mut self, scale: Real) -> SpiceResult<Vec<Real>> {
        for (residual, charge) in self.residual.iter_mut().zip(self.charge) {
            *residual += charge / scale;
        }
        self.residual.push(-self.residual.iter().sum::<Real>());
        if self.residual.iter().any(|value| !value.is_finite()) {
            return Err(SpiceError::circuit("nonfinite physical terminal current"));
        }
        Ok(self.residual)
    }
}

/// Exact physical residuals and their Jacobians with respect to the state.
pub struct PhysicalDaePoint {
    /// Static physical residual, including independent time forcing.
    pub residual: Vector,
    /// Signed charge and flux by equation row.
    pub charge: Vector,
    /// Jacobian of the static residual.
    pub conductance: SparseMatrix,
    /// Jacobian of charge and flux.
    pub capacitance: SparseMatrix,
}

/// Fixed physical operators and bindings for one validated model/timing key.
/// Evaluators may outlive a cache replacement without observing its changes.
pub(super) struct PreparedPhysical {
    model: ModelContext,
    timing: TransientTiming,
    linear: crate::devices::linear::LinearSystem,
    regularization: Real,
    storage_bindings: Vec<(usize, String)>,
    rate_bindings: Vec<RateHistoryBinding>,
    auxiliary_slots: Vec<usize>,
    auxiliary_rows: Vec<std::ops::Range<usize>>,
}

impl PreparedPhysical {
    fn new(
        run: &PreparedRun<'_>,
        model: ModelContext,
        timing: TransientTiming,
    ) -> SpiceResult<Self> {
        let circuit = run.circuit();
        let n = circuit.unknown_count();
        if model.source_factor.to_bits() != 1_f64.to_bits() {
            return Err(SpiceError::circuit(
                "physical DAE requires an unscaled source context",
            ));
        }
        run.validate_physical_dae(&model, true)?;
        let mut linear = run.transient_forcing_system(&model)?;
        linear.bind_transient_timing(&timing)?;
        let regularization = circuit.continuation_diagonal();
        circuit.stamp_nodal_regularization(&mut linear.a, regularization)?;
        let bindings = run.physical_taylor_storage_bindings(&model)?;
        let mut auxiliary_slots = Vec::new();
        let mut occupied = std::collections::BTreeSet::new();
        let mut auxiliary_rows = Vec::new();
        let mut width = n;
        for slots in run.physical_auxiliary_bindings(&model)? {
            let end = width
                .checked_add(slots.len())
                .ok_or_else(|| SpiceError::circuit("physical auxiliary dimension overflow"))?;
            auxiliary_rows.push(width..end);
            width = end;
            for slot in slots {
                if bindings
                    .exact
                    .binary_search_by_key(&slot, |binding| binding.0)
                    .is_err()
                    || !occupied.insert(slot)
                {
                    return Err(SpiceError::circuit(
                        "invalid physical auxiliary storage binding",
                    ));
                }
                auxiliary_slots.push(slot);
            }
        }
        if width != n {
            for matrix in [&mut linear.a, &mut linear.e] {
                let mut expanded = SparseMatrix::new(width, width);
                for term in matrix.triplets() {
                    expanded.add(term.row, term.col, term.value)?;
                }
                expanded.fold_duplicates();
                *matrix = expanded;
            }
        }

        Ok(Self {
            model,
            timing,
            linear,
            regularization,
            storage_bindings: bindings.exact,
            rate_bindings: bindings.rates,
            auxiliary_slots,
            auxiliary_rows,
        })
    }

    fn matches(&self, model: &ModelContext, timing: TransientTiming, regularization: Real) -> bool {
        self.model
            .same_preparation(model, crate::devices::models::PreparationDependencies::ALL)
            && self.timing == timing
            && self.regularization.to_bits() == regularization.to_bits()
    }

    fn validate_history(&self, output: &PhysicalDaeTaylor, coefficients: usize) -> SpiceResult<()> {
        if !output
            .storage
            .keys()
            .copied()
            .eq(self.storage_bindings.iter().map(|(slot, _)| *slot))
            || output
                .storage
                .values()
                .any(|charge| charge.values.len() != coefficients)
        {
            return Err(SpiceError::circuit(
                "physical Taylor storage does not match declared history bindings",
            ));
        }
        if output.rate_history.len() != self.rate_bindings.len()
            || self.rate_bindings.iter().any(|binding| {
                output.rate_history.get(&binding.slot).is_none_or(|sample| {
                    sample.drive.rows != binding.drive.rows
                        || sample.drive.polarity.to_bits() != binding.drive.polarity.to_bits()
                })
            })
        {
            return Err(SpiceError::circuit(
                "physical Taylor rate history does not match declared bindings",
            ));
        }
        Ok(())
    }
}

/// The scalar load is a separate path. A Taylor-only evaluator must not
/// allocate an unused numerical matrix, trial history or residual vectors.
struct ScalarWorkspace {
    trial: Option<TrialState>,
    rhs: Vector,
    point: PhysicalDaePoint,
}

impl ScalarWorkspace {
    fn new(circuit: &crate::devices::Circuit) -> SpiceResult<Self> {
        let n = circuit.unknown_count();
        Ok(Self {
            trial: None,
            rhs: Vector::zeros(n),
            point: PhysicalDaePoint {
                residual: Vector::zeros(n),
                charge: Vector::zeros(n),
                conductance: circuit.new_matrix()?,
                capacitance: SparseMatrix::new(n, n),
            },
        })
    }
}

/// A topology-bound evaluator reusing the static matrix, charge operator,
/// and disposable trial storage. Evaluating a point never publishes history.
pub struct PhysicalDae<'run, 'circuit> {
    run: &'run PreparedRun<'circuit>,
    prepared: std::sync::Arc<PreparedPhysical>,
    accepted_clocks: Option<&'run [Real]>,
    history: StateHistory,
    scalar: Option<ScalarWorkspace>,
}

impl<'run, 'circuit> PhysicalDae<'run, 'circuit> {
    pub(super) fn new(
        run: &'run PreparedRun<'circuit>,
        model: ModelContext,
        timing: TransientTiming,
    ) -> SpiceResult<Self> {
        let mut cached = run.physical_taylor.prepared.borrow_mut();
        let prepared = if let Some(prepared) = cached.as_ref().filter(|prepared| {
            prepared.matches(&model, timing, run.circuit().continuation_diagonal())
        }) {
            std::sync::Arc::clone(prepared)
        } else {
            let prepared = std::sync::Arc::new(PreparedPhysical::new(run, model, timing)?);
            *cached = Some(std::sync::Arc::clone(&prepared));
            prepared
        };
        Ok(Self {
            run,
            prepared,
            accepted_clocks: None,
            history: run.circuit().independent_state_history()?,
            scalar: None,
        })
    }

    /// Borrow a read-only history revision for clocked constitutive laws.
    /// No derivative-array trial may publish a clock transition.
    pub(crate) const fn with_clock_history(mut self, values: &'run [Real]) -> Self {
        self.accepted_clocks = Some(values);
        self
    }

    /// Number of electrical and independent physical-only unknowns.
    #[must_use = "physical Taylor state vectors must match the augmented equation width"]
    pub fn unknown_count(&self) -> usize {
        self.prepared.linear.a.rows()
    }

    /// Extend a conventional MNA seed with accepted physical state values.
    pub(crate) fn extend_seed(&self, seed: &Vector, history: &[Real]) -> SpiceResult<Vector> {
        if seed.len() != self.run.circuit().unknown_count() {
            return Err(SpiceError::circuit("invalid physical MNA seed"));
        }
        let mut values = seed.as_slice().to_vec();
        for &slot in &self.prepared.auxiliary_slots {
            values.push(
                *history
                    .get(slot)
                    .filter(|value| value.is_finite())
                    .ok_or_else(|| SpiceError::circuit("missing physical auxiliary seed"))?,
            );
        }
        Ok(Vector::from(values))
    }

    pub(crate) fn storage_bindings(&self) -> &[(usize, String)] {
        &self.prepared.storage_bindings
    }

    pub(crate) fn rate_bindings(&self) -> &[RateHistoryBinding] {
        &self.prepared.rate_bindings
    }

    /// Analytic coefficients of the independent forcing in the same
    /// physical equation coordinates as the residual.
    ///
    /// # Errors
    /// As [`crate::devices::linear::LinearSystem::transient_taylor_rhs`].
    pub fn forcing_taylor_rhs(
        &self,
        time: Real,
        scale: Real,
        order: usize,
        limit: Limit,
    ) -> SpiceResult<Vec<Vector>> {
        self.prepared
            .linear
            .transient_taylor_rhs(time, scale, order, limit)
    }

    /// Assemble exact one-sided physical Taylor coefficients from the same prepared
    /// device topology and analytic independent forcing.
    ///
    /// # Errors
    /// Invalid state jet, unsupported nonlinear Taylor kernel, singular
    /// constitutive expansion or nonfinite result.
    pub fn evaluate_taylor(
        &self,
        state: &[Vector],
        time: Real,
        scale: Real,
        limit: Limit,
    ) -> SpiceResult<PhysicalDaeTaylor> {
        self.run
            .physical_taylor
            .coefficients
            .evaluate(|| self.evaluate_taylor_inner(state, time, scale, limit, false))
    }

    pub(crate) const fn derivative_workspace(&self) -> &crate::analysis::DerivativeArrayWorkspace {
        &self.run.physical_taylor.derivative
    }

    pub(crate) fn evaluate_taylor_with_guards(
        &self,
        state: &[Vector],
        time: Real,
        scale: Real,
        limit: Limit,
    ) -> SpiceResult<PhysicalDaeTaylor> {
        self.run
            .physical_taylor
            .coefficients
            .evaluate(|| self.evaluate_taylor_inner(state, time, scale, limit, true))
    }

    fn evaluate_taylor_inner(
        &self,
        state: &[Vector],
        time: Real,
        scale: Real,
        limit: Limit,
        collect_guards: bool,
    ) -> SpiceResult<PhysicalDaeTaylor> {
        use crate::maths::taylor::{Jet, MAX_ORDER};
        let n = self.unknown_count();
        if state.is_empty()
            || state.len() > MAX_ORDER + 1
            || state
                .iter()
                .any(|vector| vector.len() != n || !vector.is_finite())
            || n.saturating_mul(state.len()) > 8_388_608
        {
            return Err(SpiceError::circuit(
                "invalid physical Taylor state or resource limit",
            ));
        }
        let order = state.len() - 1;
        let workspace = &self.run.physical_taylor;
        let mut scratch = workspace.linear.borrow_mut();
        let workspace::LinearScratch {
            forcing,
            reversed,
            forcing_spare,
            reversed_spare,
        } = &mut *scratch;
        forcing_spare.reset(forcing, state.len(), n)?;
        self.prepared
            .linear
            .transient_taylor_rhs_into(time, scale, limit, forcing)?;
        let (state, time) = if limit == Limit::Left {
            reversed_spare.reset(reversed, state.len(), n)?;
            for (target, source) in reversed.iter_mut().zip(state) {
                target.copy_values_from(source);
            }
            negate_odd_vectors(reversed);
            negate_odd_vectors(forcing);
            (reversed.as_slice(), Jet::affine(order, time, -scale))
        } else {
            (state, Jet::affine(order, time, scale))
        };
        let mut output = workspace.checkout();
        output.reset_linear(&self.prepared.linear, state, forcing)?;
        output.storage.retain(|slot, _| {
            self.prepared
                .storage_bindings
                .binary_search_by_key(slot, |(key, _)| *key)
                .is_ok()
        });
        if collect_guards {
            output.guards = Some(std::mem::take(&mut output.guard_spare));
        }
        self.run.dae_nonlinear_taylor(
            &self.prepared.model,
            state,
            &time,
            ClockTaylor {
                timing: self.prepared.timing,
                accepted: self.accepted_clocks,
                scale,
                limit,
            },
            &mut output,
            &self.prepared.auxiliary_rows,
        )?;
        if limit == Limit::Left {
            negate_odd_vectors(&mut output.residual);
            negate_odd_vectors(&mut output.charge);
            for storage in output.storage.values_mut() {
                for coefficients in std::iter::once(&mut storage.values).chain(
                    storage
                        .gradients
                        .iter_mut()
                        .map(|(_, coefficients)| coefficients),
                ) {
                    for value in coefficients.iter_mut().skip(1).step_by(2) {
                        *value = -*value;
                    }
                }
            }
            negate_odd_matrices(&mut output.conductance)?;
            negate_odd_matrices(&mut output.capacitance)?;
            if let Some(rate) = &mut output.rate {
                rate.reverse()?;
            }
        }
        output.validate()?;
        self.prepared.validate_history(&output, state.len())?;
        Ok(output)
    }

    /// Evaluate at an explicitly chosen time and side of a source event.
    ///
    /// # Errors
    /// Nonfinite state/time, invalid constitutive law or unsupported physics.
    pub fn evaluate(
        &mut self,
        state: &Vector,
        time: Real,
        limit: Limit,
    ) -> SpiceResult<&PhysicalDaePoint> {
        if self
            .run
            .circuit()
            .devices()
            .iter()
            .any(|d| d.clocked_forcing().is_some())
        {
            return Err(SpiceError::Unsupported {
                feature: "scalar memoryless DAE for runtime-triggered sources".to_owned(),
                location: None,
            });
        }
        if !self.prepared.rate_bindings.is_empty() || !self.prepared.auxiliary_slots.is_empty() {
            return Err(SpiceError::Unsupported {
                feature: "memoryless physical DAE for non-exact storage rate laws".to_owned(),
                location: None,
            });
        }
        if !time.is_finite() {
            return Err(SpiceError::circuit("nonfinite physical DAE time"));
        }
        if self.scalar.is_none() {
            self.scalar = Some(ScalarWorkspace::new(self.run.circuit())?);
        }
        let scalar = self
            .scalar
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("missing scalar physical workspace"))?;
        let point = &mut scalar.point;
        point.conductance.clear();
        point.capacitance.clear();
        scalar.rhs.clear();
        let mut trial = self.history.trial_reusing(scalar.trial.take());
        let loaded = self.run.load(
            &LoadRequest {
                mode: AnalysisMode::Instantaneous { time },
                solution: state,
                model_context: &self.prepared.model,
                integration: None,
                history: &self.history,
                forcing: Some(Forcing {
                    limit,
                    timing: self.prepared.timing,
                }),
            },
            &mut point.conductance,
            &mut scalar.rhs,
            &mut trial,
        );
        scalar.trial = Some(trial);
        loaded?;
        self.run
            .circuit()
            .stamp_nodal_regularization(&mut point.conductance, self.prepared.regularization)?;
        point
            .conductance
            .mul_vector_into(state, &mut point.residual)?;
        for (residual, rhs) in point
            .residual
            .as_mut_slice()
            .iter_mut()
            .zip(scalar.rhs.as_slice())
        {
            *residual -= rhs;
        }
        self.prepared
            .linear
            .e
            .mul_vector_into(state, &mut point.charge)?;
        for term in self.prepared.linear.e.triplets() {
            point.capacitance.add(term.row, term.col, term.value)?;
        }
        self.run.dae_nonlinear_charge(
            &self.prepared.model,
            state,
            time,
            &mut point.charge,
            &mut point.capacitance,
        )?;
        point.capacitance.fold_duplicates();
        if !point.residual.is_finite() || !point.charge.is_finite() {
            return Err(SpiceError::circuit("nonfinite physical DAE residual"));
        }
        Ok(point)
    }
}

fn negate_odd_vectors(vectors: &mut [Vector]) {
    for vector in vectors.iter_mut().skip(1).step_by(2) {
        for value in vector.as_mut_slice() {
            *value = -*value;
        }
    }
}

fn negate_odd_matrices(matrices: &mut [SparseMatrix]) -> SpiceResult<()> {
    for matrix in matrices.iter_mut().skip(1).step_by(2) {
        matrix.negate_raw_stamps()?;
    }
    Ok(())
}

/// A device-local stored charge, in its history units rather than the
/// signed sum of all device contributions to a global MNA equation.
#[derive(Default)]
pub(crate) struct LocalChargeTaylor {
    pub(crate) values: Vec<Real>,
    pub(crate) gradients: Vec<(usize, Vec<Real>)>,
}

/// Coefficients of the physical equations and their state Jacobians.
///
/// Index k denotes the coefficient of the k-th normalized time power.
/// Jacobian coefficients act by convolution on corrections to state jets.
#[derive(Default)]
pub struct PhysicalDaeTaylor {
    /// Static residual coefficients.
    pub residual: Vec<Vector>,
    /// Charge/flux coefficients.
    pub charge: Vec<Vector>,
    /// Static Jacobian coefficients.
    pub conductance: Vec<SparseMatrix>,
    /// Charge/flux Jacobian coefficients.
    pub capacitance: Vec<SparseMatrix>,
    /// Non-exact differential laws, absent for memoryless devices.
    pub rate: Option<RateTaylor>,
    pub(crate) guards: Option<BranchTrace>,
    pub(crate) candidate_states: Vec<(usize, Real)>,
    pub(crate) terminal_currents: PhysicalCurrents,
    pub(crate) storage: BTreeMap<usize, LocalChargeTaylor>,
    pub(crate) rate_history: BTreeMap<usize, RateSample>,
    storage_coefficients: usize,
    owner: Option<std::sync::Weak<PointPool>>,
    spare: PointDegrees,
    guard_spare: BranchTrace,
    rate_spare: Option<RateTaylor>,
    pub(super) expressions: crate::devices::behavioural::PhysicalExpressionWorkspace,
}

impl PhysicalDaeTaylor {
    /// Remove trial data, retaining reusable buffer capacity. The next
    /// evaluation must repopulate every active value and history binding.
    fn clear_trial(&mut self) {
        if let Some(mut trace) = self.guards.take() {
            trace.guards.clear();
            trace.coefficients = 0;
            self.guard_spare = trace;
        }
        if let Some(rate) = self.rate.take() {
            self.rate_spare = Some(rate);
        }
        self.candidate_states.clear();
        self.terminal_currents.clear();
        for charge in self.storage.values_mut() {
            charge.values.clear();
        }
        self.rate_history.clear();
        self.storage_coefficients = 0;
    }

    fn reset_linear(
        &mut self,
        system: &crate::devices::linear::LinearSystem,
        state: &[Vector],
        forcing: &[Vector],
    ) -> SpiceResult<()> {
        self.clear_trial();
        let n = system.a.rows();
        let count = state.len();
        self.spare.residual.reset(&mut self.residual, count, n)?;
        self.spare.charge.reset(&mut self.charge, count, n)?;
        self.spare
            .conductance
            .reset(&mut self.conductance, count, n);
        self.spare
            .capacitance
            .reset(&mut self.capacitance, count, n);
        if count != 0 {
            self.conductance[0].clone_from(&system.a);
            self.capacitance[0].clone_from(&system.e);
        }
        for (degree, x) in state.iter().enumerate() {
            let f = &mut self.residual[degree];
            system.a.mul_vector_into(x, f)?;
            for (a, b) in f.as_mut_slice().iter_mut().zip(forcing[degree].as_slice()) {
                *a -= b;
            }
            system.e.mul_vector_into(x, &mut self.charge[degree])?;
        }
        Ok(())
    }

    fn rate_workspace(&mut self, width: usize, order: usize) -> SpiceResult<&mut RateTaylor> {
        if self.rate.is_none() {
            let mut rate = self.rate_spare.take().unwrap_or_default();
            rate.reset(width, order)?;
            self.rate = Some(rate);
        }
        self.rate
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("missing Taylor rate workspace"))
    }

    fn validate(&mut self) -> SpiceResult<()> {
        if let Some(rate) = &mut self.rate {
            rate.validate()?;
        }
        for matrix in self.conductance.iter_mut().chain(&mut self.capacitance) {
            matrix.fold_duplicates();
            if matrix
                .triplets()
                .iter()
                .any(|entry| !entry.value.is_finite())
            {
                return Err(SpiceError::circuit("nonfinite physical Taylor Jacobian"));
            }
        }
        if self
            .residual
            .iter()
            .chain(&self.charge)
            .any(|vector| !vector.is_finite())
        {
            return Err(SpiceError::circuit("nonfinite physical Taylor residual"));
        }
        Ok(())
    }
}

impl Drop for PhysicalDaeTaylor {
    fn drop(&mut self) {
        if let Some(owner) = self.owner.take() {
            workspace::return_point(self, &owner);
        }
    }
}

/// A normalized local constitutive voltage and its absolute MNA incidence.
#[derive(Clone, Copy, Debug)]
pub(crate) struct TaylorControl {
    pub(crate) rows: [Option<usize>; 2],
    pub(crate) polarity: Real,
}

impl TaylorControl {
    pub(crate) fn input<const N: usize>(
        self,
        index: usize,
        context: &TaylorContext<'_>,
    ) -> SpiceResult<crate::maths::taylor::differential::Differential<N>> {
        let v = context
            .variable(self.rows[0])?
            .add(&context.variable(self.rows[1])?.scale(-1.))
            .scale(self.polarity);
        crate::maths::taylor::differential::Differential::variable(index, v)
    }
}

/// Convert sparse local partials to absolute MNA columns, combining aliases
/// before stamping or recording device-local charge.
fn absolute_gradients<const N: usize>(
    law: &crate::maths::taylor::differential::Differential<N>,
    controls: &[TaylorControl; N],
) -> Vec<(usize, crate::maths::taylor::Jet)> {
    let mut absolute = std::collections::BTreeMap::<usize, crate::maths::taylor::Jet>::new();
    for (derivative, control) in law.gradient.iter().zip(controls) {
        if let Some(derivative) = derivative
            && control.rows[0] != control.rows[1]
        {
            for (row, sign) in control
                .rows
                .into_iter()
                .zip([control.polarity, -control.polarity])
            {
                if let Some(row) = row {
                    let term = derivative.clone().scale(sign);
                    let entry = if let Some(old) = absolute.remove(&row) {
                        old.add(&term)
                    } else {
                        term
                    };
                    absolute.insert(row, entry);
                }
            }
        }
    }
    absolute
        .into_iter()
        .filter(|(_, gradient)| !gradient.is_zero())
        .collect()
}

/// Accepted clock history and analysis timing for one physical evaluation.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ClockTaylor<'a> {
    pub(crate) timing: TransientTiming,
    pub(crate) accepted: Option<&'a [Real]>,
    pub(crate) scale: Real,
    pub(crate) limit: Limit,
}

/// Device-local bindings and accumulation target for exact physical jets.
/// Construction is restricted to the prepared physical DAE evaluator.
pub struct TaylorContext<'a> {
    pub(crate) device: usize,
    pub(crate) auxiliary: std::ops::Range<usize>,
    pub(crate) state_rows: std::ops::Range<usize>,
    pub(crate) model: &'a ModelContext,
    pub(crate) unknowns: &'a crate::devices::MnaUnknowns,
    pub(crate) branch: Option<usize>,
    pub(crate) controls: &'a [usize],
    pub(crate) state: &'a [Vector],
    pub(crate) time: &'a crate::maths::taylor::Jet,
    pub(crate) clocks: Option<ClockTaylor<'a>>,
    pub(crate) output: &'a mut PhysicalDaeTaylor,
    pub(crate) terminal_taylor: Option<TerminalTaylor<'a>>,
}

/// Run a device-local constitutive test without a circuit-level trace or
/// MNA bindings. Use the same context and guard selection as the evaluator;
/// tests of stamping or state access must instead construct a circuit.
#[cfg(test)]
pub(super) fn with_untraced_local_taylor_context<T>(
    model: &ModelContext,
    time: &crate::maths::taylor::Jet,
    evaluate: impl FnOnce(&mut TaylorContext<'_>) -> SpiceResult<T>,
) -> SpiceResult<T> {
    let mut output = PhysicalDaeTaylor::default();
    evaluate(&mut TaylorContext {
        device: 0,
        auxiliary: 0..0,
        state_rows: 0..0,
        model,
        unknowns: &crate::devices::MnaUnknowns::new(),
        branch: None,
        controls: &[],
        state: &[],
        time,
        clocks: None,
        output: &mut output,
        terminal_taylor: None,
    })
}

impl TaylorContext<'_> {
    /// Evaluate and, for event tracing, record a strict comparison on the
    /// same one-sided jet used by the constitutive law. Equality belongs
    /// to the unselected branch, not an artificial third region.
    pub(crate) fn guard_compare(
        &mut self,
        slot: usize,
        argument: &crate::maths::taylor::Jet,
        boundary: Real,
        direction: std::cmp::Ordering,
    ) -> SpiceResult<bool> {
        let selected = argument.compare(boundary) == Some(direction);
        if let Some(trace) = &mut self.output.guards {
            trace.extend(
                self.device,
                [LocalGuard::comparison(
                    slot,
                    argument.clone(),
                    boundary,
                    selected,
                )],
            )?;
        }
        Ok(selected)
    }

    /// Retain the value chosen by the physical germ, not the scalar value
    /// at an isolated branch boundary.
    pub(crate) fn candidate_state(&mut self, slot: usize, value: Real) -> SpiceResult<()> {
        if self.output.guards.is_some() {
            let row = self
                .state_rows
                .start
                .checked_add(slot)
                .filter(|&row| self.state_rows.contains(&row))
                .ok_or_else(|| SpiceError::circuit("invalid physical candidate slot"))?;
            if !value.is_finite() {
                return Err(SpiceError::circuit("nonfinite physical candidate state"));
            }
            self.output.candidate_states.push((row, value));
        }
        Ok(())
    }

    /// Publish a local value and its signed physical rate together.
    pub(crate) fn candidate_pair(
        &mut self,
        slot: usize,
        value: &crate::maths::taylor::Jet,
    ) -> SpiceResult<()> {
        self.candidate_state(slot, value.value())?;
        let rate = value.coefficients().get(1).copied().unwrap_or(0.)
            / self.time.coefficients().get(1).copied().unwrap_or(1.);
        self.candidate_state(slot + 1, rate)
    }

    pub(crate) fn variable(&self, column: Option<usize>) -> SpiceResult<crate::maths::taylor::Jet> {
        use crate::maths::taylor::Jet;
        column.map_or_else(
            || Ok(Jet::constant(self.time.order(), 0.)),
            |column| {
                Jet::from_coefficients(
                    self.state
                        .iter()
                        .map(|x| x.get(column).unwrap_or(Real::NAN)),
                )
            },
        )
    }

    fn observe_term(
        &mut self,
        row: Option<usize>,
        jet: &crate::maths::taylor::Jet,
        scale: Real,
        charge: bool,
    ) {
        if let Some(observation) = &mut self.terminal_taylor {
            let degree = usize::from(charge);
            let value = jet.coefficients().get(degree).copied().unwrap_or(0.);
            observation.add(row, scale * value, charge);
        }
    }

    fn observe_branch(
        &mut self,
        rows: [Option<usize>; 2],
        jet: &crate::maths::taylor::Jet,
        charge: bool,
    ) {
        self.observe_term(rows[0], jet, 1., charge);
        self.observe_term(rows[1], jet, -1., charge);
    }

    pub(crate) fn static_value(
        &mut self,
        row: Option<usize>,
        jet: &crate::maths::taylor::Jet,
        scale: Real,
    ) -> SpiceResult<()> {
        self.observe_term(row, jet, scale, false);
        if let Some(row) = row {
            for (vector, &value) in self.output.residual.iter_mut().zip(jet.coefficients()) {
                vector.add_to(row, scale * value)?;
            }
        }
        Ok(())
    }

    /// One prepared row already in physical residual/charge units.
    /// Only electrical rows enter terminal current observations.
    pub(crate) fn prepared_value(
        &mut self,
        row: Option<usize>,
        current: impl Iterator<Item = Real> + Clone,
        charge: &crate::maths::taylor::Jet,
        electrical: bool,
    ) -> SpiceResult<()> {
        if electrical {
            if let Some(observation) = &mut self.terminal_taylor {
                observation.add(row, current.clone().next().unwrap_or(0.), false);
            }
            self.observe_term(row, charge, 1., true);
        }
        if let Some(row) = row {
            for (vector, value) in self.output.residual.iter_mut().zip(current) {
                vector.add_to(row, value)?;
            }
            for (vector, &value) in self.output.charge.iter_mut().zip(charge.coefficients()) {
                vector.add_to(row, value)?;
            }
        }
        Ok(())
    }

    pub(crate) fn static_gradient(
        &mut self,
        row: Option<usize>,
        column: Option<usize>,
        jet: &crate::maths::taylor::Jet,
        scale: Real,
    ) -> SpiceResult<()> {
        if let (Some(row), Some(column)) = (row, column) {
            for (matrix, &value) in self.output.conductance.iter_mut().zip(jet.coefficients()) {
                matrix.add(row, column, scale * value)?;
            }
        }
        Ok(())
    }

    /// Retain a device's own charge jet and sparse state gradient for
    /// independent initial storage and companion constraints.
    pub(crate) fn record_charge(
        &mut self,
        slot: usize,
        value: &crate::maths::taylor::Jet,
        gradients: impl IntoIterator<Item = (usize, crate::maths::taylor::Jet)>,
    ) -> SpiceResult<()> {
        if slot.saturating_add(1) >= self.state_rows.len() {
            return Err(SpiceError::circuit("invalid physical Taylor charge slot"));
        }
        let degree = self.state.len();
        let account = |count: &mut usize| -> SpiceResult<()> {
            *count = count
                .checked_add(degree)
                .filter(|&count| count <= 8_388_608)
                .ok_or_else(|| {
                    SpiceError::circuit("physical Taylor charge coefficient budget exceeded")
                })?;
            Ok(())
        };
        value.check()?;
        if value.coefficients().len() != degree {
            return Err(SpiceError::circuit("invalid physical Taylor charge order"));
        }
        let output = &mut *self.output;
        let charge = output
            .storage
            .entry(self.state_rows.start + slot)
            .or_default();
        if !charge.values.is_empty() {
            return Err(SpiceError::circuit("duplicate physical Taylor charge slot"));
        }
        account(&mut output.storage_coefficients)?;
        charge.values.extend_from_slice(value.coefficients());
        let mut count = 0;
        for (column, gradient) in gradients {
            gradient.check()?;
            if column >= self.state[0].len() || gradient.coefficients().len() != degree {
                return Err(SpiceError::circuit(
                    "invalid physical Taylor charge gradient",
                ));
            }
            account(&mut output.storage_coefficients)?;
            if let Some((old_column, coefficients)) = charge.gradients.get_mut(count) {
                *old_column = column;
                coefficients.clear();
                coefficients.extend_from_slice(gradient.coefficients());
            } else {
                charge
                    .gradients
                    .push((column, gradient.coefficients().to_vec()));
            }
            count += 1;
        }
        charge.gradients.truncate(count);
        Ok(())
    }

    /// Stamp one scalar constitutive law between two rows, controlled by
    /// the difference of two columns. Static and charge equations use the
    /// same incidence and chain rule; aliased terminals cancel exactly.
    pub(crate) fn branch_taylor(
        &mut self,
        rows: [Option<usize>; 2],
        columns: [Option<usize>; 2],
        value: &crate::maths::taylor::Jet,
        gradient: &crate::maths::taylor::Jet,
        charge: bool,
    ) -> SpiceResult<()> {
        if rows[0] == rows[1] {
            return Ok(());
        }
        self.observe_branch(rows, value, charge);
        let (values, jacobians) = if charge {
            (&mut self.output.charge, &mut self.output.capacitance)
        } else {
            (&mut self.output.residual, &mut self.output.conductance)
        };
        for (row, sign) in rows.into_iter().zip([1., -1.]) {
            if let Some(row) = row {
                for (vector, &coefficient) in values.iter_mut().zip(value.coefficients()) {
                    vector.add_to(row, sign * coefficient)?;
                }
                if columns[0] != columns[1] {
                    for (column, orientation) in columns.into_iter().zip([sign, -sign]) {
                        if let Some(column) = column {
                            for (matrix, &coefficient) in
                                jacobians.iter_mut().zip(gradient.coefficients())
                            {
                                matrix.add(row, column, orientation * coefficient)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Stamp a normalized multi-coordinate law, optionally preserving its
    /// separate history coordinate (without physical polarity/multiplier).
    pub(crate) fn local_law<const N: usize>(
        &mut self,
        rows: [Option<usize>; 2],
        law: &crate::maths::taylor::differential::Differential<N>,
        controls: &[TaylorControl; N],
        scale: Real,
        charge_slot: Option<usize>,
    ) -> SpiceResult<()> {
        let gradients = absolute_gradients(law, controls);
        let physical = gradients
            .iter()
            .map(|(row, g)| (*row, g.clone().scale(scale)))
            .collect::<Vec<_>>();
        self.branch_gradients(
            rows,
            &law.value.clone().scale(scale),
            &physical,
            charge_slot.is_some(),
        )?;
        if let Some(slot) = charge_slot {
            self.record_charge(slot, &law.value, gradients)?;
        }
        Ok(())
    }

    /// Independent first-order state: tau * dz/dt + z - input = 0.
    /// Record z rather than tau*z so numerical history uses the actual
    /// state units. The auxiliary row is not an electrical KCL row.
    pub(crate) fn relaxation_state<const N: usize>(
        &mut self,
        row: usize,
        slot: usize,
        state: &crate::maths::taylor::differential::Differential<N>,
        input: &crate::maths::taylor::differential::Differential<N>,
        controls: &[TaylorControl; N],
        tau: Real,
    ) -> SpiceResult<()> {
        let residual = state.clone().add(&input.clone().scale(-1.));
        self.local_law([Some(row), None], &residual, controls, 1., None)?;
        self.linear_charge(Some(row), Some(row), tau)?;
        self.record_charge(slot, &state.value, absolute_gradients(state, controls))
    }

    /// Stamp a multi-coordinate constitutive law using its absolute sparse
    /// state derivatives. The caller has already combined aliased columns.
    pub(crate) fn branch_gradients(
        &mut self,
        rows: [Option<usize>; 2],
        value: &crate::maths::taylor::Jet,
        gradients: &[(usize, crate::maths::taylor::Jet)],
        charge: bool,
    ) -> SpiceResult<()> {
        if rows[0] == rows[1] {
            return Ok(());
        }
        value.check()?;
        self.observe_branch(rows, value, charge);
        let (values, jacobians) = if charge {
            (&mut self.output.charge, &mut self.output.capacitance)
        } else {
            (&mut self.output.residual, &mut self.output.conductance)
        };
        for (row, sign) in rows.into_iter().zip([1., -1.]) {
            if let Some(row) = row {
                for (vector, &coefficient) in values.iter_mut().zip(value.coefficients()) {
                    vector.add_to(row, sign * coefficient)?;
                }
                for (column, gradient) in gradients {
                    gradient.check()?;
                    for (matrix, &coefficient) in jacobians.iter_mut().zip(gradient.coefficients())
                    {
                        matrix.add(row, *column, sign * coefficient)?;
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn linear_static(
        &mut self,
        row: Option<usize>,
        column: Option<usize>,
        coefficient: Real,
    ) -> SpiceResult<()> {
        if let (Some(row), Some(column)) = (row, column)
            && coefficient != 0.
        {
            if let Some(observation) = &mut self.terminal_taylor {
                observation.add(
                    Some(row),
                    coefficient * self.state[0].as_slice()[column],
                    false,
                );
            }
            self.output.conductance[0].add(row, column, coefficient)?;
            for (vector, x) in self.output.residual.iter_mut().zip(self.state) {
                vector.add_to(row, coefficient * x.as_slice()[column])?;
            }
        }
        Ok(())
    }

    /// Stamp a constant two-terminal conductance, including aliased or
    /// grounded ends, in physical electrical coordinates.
    pub(crate) fn linear_resistor(
        &mut self,
        rows: [Option<usize>; 2],
        conductance: Real,
    ) -> SpiceResult<()> {
        if rows[0] != rows[1] && conductance != 0. {
            for (row, sign) in rows.into_iter().zip([1., -1.]) {
                self.linear_static(row, rows[0], sign * conductance)?;
                self.linear_static(row, rows[1], -sign * conductance)?;
            }
        }
        Ok(())
    }

    pub(crate) fn linear_charge(
        &mut self,
        row: Option<usize>,
        column: Option<usize>,
        coefficient: Real,
    ) -> SpiceResult<()> {
        if let (Some(row), Some(column)) = (row, column)
            && coefficient != 0.
        {
            if let Some(observation) = &mut self.terminal_taylor {
                let rate = self
                    .state
                    .get(1)
                    .map_or(0., |state| state.as_slice()[column]);
                observation.add(Some(row), coefficient * rate, true);
            }
            self.output.capacitance[0].add(row, column, coefficient)?;
            for (vector, x) in self.output.charge.iter_mut().zip(self.state) {
                vector.add_to(row, coefficient * x.as_slice()[column])?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod workspace_tests {
    use super::*;
    use crate::analysis::RunConfig;
    use crate::netlist::{Parser, source::parse_deck_text};
    use std::{path::Path, sync::Arc};

    #[test]
    fn immutable_preparation_is_reused_and_invalidated_by_all_inputs() -> SpiceResult<()> {
        let deck = parse_deck_text(
            Path::new("physical-cache.cir"),
            "physical cache\nv1 in 0 PULSE(0 1 0)\nr1 in a 1k\nc1 a 0 1u\n.end\n",
        );
        let netlist = Parser::new().parse_deck(&deck)?;
        let mut circuit = RunConfig::from_netlist(&netlist)?.circuit(&netlist)?;
        circuit.finalize()?;
        let run = circuit.prepare_run();
        let model = ModelContext::default();
        let timing = TransientTiming::new(1e-6, 1e-3, 1e-6)?;
        let first = run.prepare_physical_dae(&model, timing)?;
        let reused = run.prepare_physical_dae(&model, timing)?;
        assert!(Arc::ptr_eq(&first.prepared, &reused.prepared));
        assert!(first.scalar.is_none());
        let another_timing = TransientTiming::new(2e-6, 1e-3, 2e-6)?;
        let changed = run.prepare_physical_dae(&model, another_timing)?;
        assert!(!Arc::ptr_eq(&first.prepared, &changed.prepared));
        assert_eq!(first.prepared.timing, timing);
        let another_model = ModelContext {
            temperature: 54.,
            ..model
        };
        let changed_model = run.prepare_physical_dae(&another_model, another_timing)?;
        assert!(!Arc::ptr_eq(&changed.prepared, &changed_model.prepared));
        circuit.set_continuation_diagonal(1e-8);
        let regularized = run.prepare_physical_dae(&another_model, another_timing)?;
        assert!(!Arc::ptr_eq(&changed_model.prepared, &regularized.prepared));
        assert_eq!(
            regularized.prepared.regularization.to_bits(),
            1e-8_f64.to_bits()
        );
        assert_eq!(first.prepared.regularization.to_bits(), 0_f64.to_bits());
        Ok(())
    }
}
