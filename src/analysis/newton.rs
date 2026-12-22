//! Reusable, disposable Newton loads for DC and companion transient solves.
//!
//! C references: `niiter.c`, `niconv.c`, `cktop.c`. Step control follows
//! [`StepLimiting`]: by default ([`StepLimiting::Device`]) the phased solve
//! leaves it to the devices, which limit their own junction/FET voltages as
//! ngspice does (`DEVpnjlim`/`DEVfetlim`/`DEVlimvds`, see
//! [`crate::devices::limiting`]) and mark limited loads nonconvergent; the
//! port's earlier bounded global voltage-step damping remains available as
//! the [`StepLimiting::Global`] fallback policy and is what the unphased
//! [`solve`]/[`solve_counted`] apply (their loads cannot limit).
//! No trial or continuation stage invokes device acceptance hooks.
//!
//! [`solve_phased`] additionally tags each load with C's `MODEINITF` phase
//! ([`IterationPhase`], `niiter.c`), hands it the previous load's trial (C's
//! `CKTstate0` survives between iterations) and refuses to converge on a load
//! a device marked nonconvergent (C `CKTnoncon`), as the S/W switches need.
use crate::devices::circuit::PreparedTransient;
use crate::devices::{
    AnalysisMode, ConvergenceRequest, Forcing, IterationPhase, LoadRequest, ModelContext,
    PreparedRun, StateHistory, TrialState,
};
use crate::maths::{SparseMatrix, Vector};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// Largest accepted per-solve Newton iteration limit (`maxiter`, deck `itl1`).
pub const MAX_ITERATIONS: usize = 10_000;

/// How Newton bounds the step between iterates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StepLimiting {
    /// ngspice's policy (`niiter.c` applies no global damping by default):
    /// in [`solve_phased`] the devices limit their own controlling voltages
    /// in every load ([`crate::devices::limiting`]) and the iterate is never
    /// damped. Nonlinear devices without limiting in C (behavioural sources,
    /// switches) take full steps, as in C.
    #[default]
    Device,
    /// The port's original bounded policy, kept as a fallback: devices load
    /// exactly at the iterate and the largest nodal step is scaled down to
    /// [`NewtonOptions::voltage_step`] (on the rows of
    /// `bias::limited_rows`). Loads for this policy must forbid
    /// device limiting ([`crate::devices::TrialState::with_device_limiting`]).
    Global,
}

impl StepLimiting {
    /// Whether devices limit their own voltages (trials allow it).
    #[must_use = "the result determines whether device voltage limiting is permitted during this Newton load"]
    pub const fn is_device(self) -> bool {
        matches!(self, Self::Device)
    }
}

/// Finite work and physical voltage/current tolerances for Newton iteration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOptions {
    /// Maximum loads/solves per continuation stage.
    pub max_iterations: usize,
    /// Relative iterate tolerance (C `CKTreltol`).
    pub reltol: Real,
    /// Absolute voltage tolerance (V).
    pub vntol: Real,
    /// Absolute current tolerance (A).
    pub abstol: Real,
    /// Maximum nodal voltage change per iteration (V) under
    /// [`StepLimiting::Global`] (and in the unphased [`solve`]); limits trial
    /// exponentials.
    pub voltage_step: Real,
    /// Step control of [`solve_phased`]; see [`StepLimiting`].
    pub limiting: StepLimiting,
    /// C `CKTdiagGmin`: the conductance gmin stepping adds to every
    /// internal diagonal element of SPARSE's frame before each factorization
    /// (`LoadGmin` in `SMPreorder`/`SMPluFac`); zero otherwise.
    pub diag_gmin: Real,
    /// C `MODEDC && CKThadNodeset`: the solve has nodesets, so `NIiter`'s
    /// `ipass` keeps the first `MODEINITFLOAT` pass after `MODEINITFIX`
    /// from converging.
    pub had_nodeset: bool,
    /// Keep the final unfolded real Jacobian with its factors for subsequent
    /// small-signal or adjoint right-hand sides. Ordinary bias callers do
    /// not pay for this retained operator.
    pub retain_linearization: bool,
}
impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            max_iterations: 100,
            // ngspice's defaults (cktntask.c): CKTreltol, CKTvoltTol, CKTabstol.
            reltol: crate::devices::DEFAULT_RELTOL,
            vntol: 1e-6,
            abstol: 1e-12,
            voltage_step: 0.2,
            limiting: StepLimiting::Device,
            diag_gmin: 0.,
            had_nodeset: false,
            retain_linearization: false,
        }
    }
}
impl NewtonOptions {
    /// Validate tolerances and bounded work before the first load.
    ///
    /// # Errors
    /// Returns a numerical error for invalid tolerances, damping limits, or iteration budgets.
    pub fn validate(&self) -> SpiceResult<()> {
        if !(1..=MAX_ITERATIONS).contains(&self.max_iterations)
            || [self.reltol, self.vntol, self.abstol, self.voltage_step]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0.)
            || !self.diag_gmin.is_finite()
            || self.diag_gmin < 0.
        {
            return Err(failure(
                "invalid Newton tolerances, voltage limit or iteration budget",
            ));
        }
        Ok(())
    }
}

/// A converged Newton solution and the trial of the load that produced it.
#[derive(Debug)]
pub struct NewtonSolution<T> {
    /// Converged physical MNA values.
    pub values: Vector,
    /// Trial data belonging to `values`, not to the preceding iterate.
    pub trial: T,
    /// The solve of the last load (C's `CKTrhs` when `NIiter` returns: the
    /// iterate after `values`, which `.sens` multiplies its `delta_Y` by).
    pub next: Vector,
    /// Number of solves, bounded by [`NewtonOptions::max_iterations`].
    pub iterations: usize,
}

/// Solve `J(x) x_new = b_equivalent(x)` using fresh, immutable trial loads.
///
/// `branch_rows[r]` selects current tolerance for unknown `r` and voltage
/// tolerance for its KVL equation. Other rows use voltage iterate/current KCL
/// tolerances, as `NIiter` does (see [`solve_phased`]): no device convergence
/// tests, and the global voltage-step damping of [`StepLimiting::Global`].
/// The callback must not commit state.
///
/// # Errors
/// Invalid dimensions/settings, load failures, singular/nonfinite systems, or
/// exhaustion of the iteration budget. No acceptance hooks are called.
pub fn solve<T>(
    initial: &Vector,
    branch_rows: &[bool],
    options: &NewtonOptions,
    load: impl FnMut(&Vector) -> SpiceResult<(SparseMatrix, Vector, T)>,
) -> SpiceResult<NewtonSolution<T>> {
    solve_counted(initial, branch_rows, options, load).map_err(|failure| failure.error)
}

/// Why a fully loaded but unaccepted iterate was retained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NewtonResumeReason {
    /// `NIiter` exceeded the per-solve iteration limit.
    IterationLimit,
    /// The loaded system could not produce a usable Newton update.
    NumericalFailure,
}

/// A coherent, disposable iterate after a numerical failure. Neither the
/// values nor its load trial has passed the acceptance tests.
#[derive(Debug, Clone, PartialEq)]
pub struct NewtonResume<T> {
    /// The finite iterate used by the last load.
    pub values: Vector,
    /// The device state produced by that load, not accepted history.
    pub trial: T,
    /// The phase of that load (`NIiter` returns before advancing it).
    pub phase: IterationPhase,
    /// Whether a timestep retry may use this coordinate seed.
    pub reason: NewtonResumeReason,
}

/// A failed Newton solve and the number of iterations it consumed.
#[derive(Debug, Clone, PartialEq)]
pub struct NewtonFailure<T> {
    /// Why the solve failed (unchanged from [`solve`]).
    pub error: SpiceError,
    /// Load attempts, including a failed load. C checks the iteration limit
    /// after a solve, so an exhausted solve includes the over-limit pass.
    pub iterations: usize,
    /// C's `CKTrhsOld`, `CKTstate0` and `MODEINITF` at a failed numerical solve.
    /// A continuation closing solve can resume them, while a transient
    /// retry uses only the coordinate seed of an iteration-limit failure.
    /// Errors before a complete finite load need not have a coherent state.
    pub resume: Option<Box<NewtonResume<T>>>,
}

/// [`solve`] that also reports the work a failed solve used, so a caller owning a
/// total work budget (DC continuation) charges exactly what was spent.
///
/// # Errors
/// As [`solve`], with the iteration count in [`NewtonFailure`].
pub fn solve_counted<T>(
    initial: &Vector,
    branch_rows: &[bool],
    options: &NewtonOptions,
    load: impl FnMut(&Vector) -> SpiceResult<(SparseMatrix, Vector, T)>,
) -> Result<NewtonSolution<T>, NewtonFailure<T>> {
    solve_counted_limited(initial, branch_rows, None, options, load)
}

/// Apply voltage-step damping only to selected matrix rows.
///
/// [`solve_counted`] whose voltage-step damping watches only the rows marked
/// in `limited_rows` (all non-branch rows when `None`). Devices that C never
/// limits, such as behavioural sources (`asrcload.c` has no limiting), opt out
/// through [`crate::devices::Device::limits_voltage_steps`]; see
/// [`crate::analysis::bias::limited_rows`].
///
/// # Errors
/// As [`solve_counted`], plus a `limited_rows` of the wrong length.
pub fn solve_counted_limited<T>(
    initial: &Vector,
    branch_rows: &[bool],
    limited_rows: Option<&[bool]>,
    options: &NewtonOptions,
    mut load: impl FnMut(&Vector) -> SpiceResult<(SparseMatrix, Vector, T)>,
) -> Result<NewtonSolution<T>, NewtonFailure<T>> {
    let mut storage = LoadStorage::default();
    iterate(
        IterationInput {
            initial,
            branch_rows,
            limited_rows,
            coordinate_kinds: None,
            private_storage: &[],
            options,
        },
        Phases {
            first: IterationPhase::Junction,
            previous: None,
            nonconvergent: |_: &T| false,
            damped: true,
            initial_transient: false,
            nodesets: options.had_nodeset,
        },
        &mut storage,
        |x: &Vector, _, _: Option<&T>, storage: &mut LoadStorage<T>| {
            let (matrix, rhs, trial) = load(x)?;
            storage.loaded(matrix, rhs);
            Ok(trial)
        },
        |_: &Vector, _: &Vector, _: &T, _| Ok(false),
        |_: &mut T| {},
    )
}

/// How a phased solve starts (C `NIiter`'s initial `MODEINITF`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhasePolicy {
    /// A DC operating point from scratch: `MODEINITJCT` for the first load,
    /// `MODEINITFIX` until the iterate first converges, then `MODEINITFLOAT`.
    OperatingPoint,
    /// A point continuing accepted history (a transient timepoint or a
    /// warm-started DC sweep point): `MODEINITPRED`, then `MODEINITFLOAT`.
    Predicted,
    /// The first transient timepoint (`MODEINITTRAN`): loaded as
    /// [`Self::Predicted`], but `NIiter` reorders on its first two passes.
    InitialTransient,
    /// Resume the initialization phase of a failed regularized Newton load.
    /// The caller supplies its disposable trial as the predecessor.
    Resume(IterationPhase),
}

/// [`solve_counted`] for device trials with C's Newton phases.
///
/// `load(x, phase, previous)` must build its trial with
/// [`StateHistory::trial_in(phase, previous)`](crate::devices::StateHistory::trial_in). A load whose
/// trial [`TrialState::is_nonconvergent`] never ends the solve (C: `CKTnoncon`
/// set by a device). Otherwise `NIconvTest` compares successive iterates and
/// then calls `device_test(new, old, trial, regularization)`, the devices' convergence tests
/// (C `CKTconvTest`, see [`crate::devices::Circuit::convergence_test`]),
/// which returns `true` when a device has not converged. The mode sequence
/// and reordering are `NIiter`'s; see `iterate`. A `continued` trial (the converged trial
/// of a preceding continuation stage, as `cktop.c` continues its stepping
/// stages in `MODEINITFLOAT` with `CKTstate0` intact) starts the solve in
/// `MODEINITFLOAT` with that trial as the previous iterate instead. Devices
/// without discrete state load identically in every phase, so their solves
/// and iteration counts match [`solve_counted`].
///
/// `limited_rows` selects the rows watched by voltage-step damping, as in
/// [`solve_counted_limited`].
///
/// # Errors
/// As [`solve_counted_limited`].
#[expect(
    clippy::too_many_arguments,
    reason = "public phased solver exposes independent load and convergence callbacks, seed, row selection and continuation state"
)]
pub fn solve_phased(
    initial: &Vector,
    branch_rows: &[bool],
    limited_rows: Option<&[bool]>,
    options: &NewtonOptions,
    policy: PhasePolicy,
    continued: Option<TrialState>,
    mut load: impl FnMut(
        &Vector,
        IterationPhase,
        Option<&TrialState>,
    ) -> SpiceResult<(SparseMatrix, Vector, TrialState)>,
    device_test: impl FnMut(
        &Vector,
        &Vector,
        &TrialState,
        Option<&crate::maths::linear::Regularization>,
    ) -> SpiceResult<bool>,
) -> Result<NewtonSolution<TrialState>, NewtonFailure<TrialState>> {
    let mut storage = LoadStorage::default();
    solve_phased_into(
        IterationInput {
            initial,
            branch_rows,
            limited_rows,
            coordinate_kinds: None,
            private_storage: &[],
            options,
        },
        policy,
        continued,
        &mut storage,
        |guess, phase, previous, storage| {
            let (matrix, rhs, trial) = load(guess, phase, previous)?;
            storage.loaded(matrix, rhs);
            Ok(trial)
        },
        device_test,
    )
}

/// The common reference phase/convergence engine for both the value-returning
/// public solver and in-place circuit loads. No second Newton algorithm.
fn solve_phased_into(
    input: IterationInput<'_>,
    policy: PhasePolicy,
    continued: Option<TrialState>,
    storage: &mut LoadStorage<TrialState>,
    mut load: impl FnMut(
        &Vector,
        IterationPhase,
        Option<&TrialState>,
        &mut LoadStorage<TrialState>,
    ) -> SpiceResult<TrialState>,
    device_test: impl FnMut(
        &Vector,
        &Vector,
        &TrialState,
        Option<&crate::maths::linear::Regularization>,
    ) -> SpiceResult<bool>,
) -> Result<NewtonSolution<TrialState>, NewtonFailure<TrialState>> {
    let options = input.options;
    if matches!(policy, PhasePolicy::Resume(_)) && continued.is_none() {
        return Err(NewtonFailure {
            error: failure("resuming Newton requires its previous load trial"),
            iterations: 0,
            resume: None,
        });
    }
    let first = match (policy, &continued) {
        (PhasePolicy::Resume(phase), _) => phase,
        (_, Some(_)) => IterationPhase::Float,
        (PhasePolicy::OperatingPoint, None) => IterationPhase::Junction,
        (PhasePolicy::Predicted | PhasePolicy::InitialTransient, None) => IterationPhase::Predict,
    };
    iterate(
        input,
        Phases {
            first,
            previous: continued,
            nonconvergent: TrialState::is_nonconvergent,
            damped: !options.limiting.is_device(),
            initial_transient: policy == PhasePolicy::InitialTransient,
            nodesets: options.had_nodeset,
        },
        storage,
        |x, phase, previous, storage| {
            let trial = load(x, phase, previous, storage)?;
            if trial.device_limiting() != options.limiting.is_device() {
                return Err(failure(
                    "Newton load trial does not match the step-limiting policy",
                ));
            }
            Ok(trial)
        },
        device_test,
        TrialState::release_predecessor,
    )
}

/// The two circuit-load modes driven by the real Newton solver. Keeping
/// transient-only state together prevents DC callers from accidentally
/// providing integration coefficients or the transient convergence time.
pub(super) enum CircuitLoad<'a, 'p> {
    Bias {
        prepared: &'a PreparedRun<'a>,
        context: &'a ModelContext,
        history: &'a StateHistory,
        forcing: Option<Forcing>,
        explicit_bias: bool,
    },
    Transient {
        attempt: &'a mut PreparedTransient<'p>,
        uic: bool,
    },
}

/// One immutable binding of a Newton load's physical context and history.
/// Only a transient attempt lends its separate disposable workspace.
struct BoundCircuitLoad<'a, 'p> {
    prepared: &'a PreparedRun<'a>,
    context: &'a ModelContext,
    history: &'a StateHistory,
    forcing: Option<Forcing>,
    time: Real,
    integration: Option<&'a crate::maths::Coefficients>,
    uic: Option<bool>,
    explicit_bias: bool,
    attempt: Option<&'a mut PreparedTransient<'p>>,
}

impl<'p> CircuitLoad<'_, 'p> {
    const fn bind(&mut self) -> BoundCircuitLoad<'_, 'p> {
        match self {
            Self::Bias {
                prepared,
                context,
                history,
                forcing,
                explicit_bias,
            } => BoundCircuitLoad {
                prepared,
                context,
                history,
                forcing: *forcing,
                time: 0.,
                integration: None,
                uic: None,
                explicit_bias: *explicit_bias,
                attempt: None,
            },
            Self::Transient { attempt, uic } => BoundCircuitLoad {
                prepared: attempt.run(),
                context: attempt.context(),
                history: attempt.history(),
                forcing: None,
                time: attempt.time(),
                integration: Some(attempt.coefficients()),
                uic: Some(*uic),
                explicit_bias: false,
                attempt: Some(&mut **attempt),
            },
        }
    }
}

/// The shared device-backed Newton driver. Each iteration creates its trial
/// from accepted history and the previous disposable trial, stamps the circuit,
/// and runs device convergence tests with the same options that loaded it.
/// Acceptance is deliberately left to the outer analysis.
pub(super) struct CircuitNewton<'a, 'p> {
    pub branch_rows: &'a [bool],
    pub limited_rows: Option<&'a [bool]>,
    pub options: &'a NewtonOptions,
    pub load: CircuitLoad<'a, 'p>,
    pub workspace: &'a mut CircuitNewtonWorkspace,
}

impl CircuitNewton<'_, '_> {
    /// The bias point may add forcing rows after the circuit load; ordinary
    /// transient trials pass a no-op postload. The phase sequence and device
    /// state never escape the common driver until Newton has converged.
    pub(super) fn solve(
        &mut self,
        initial: &Vector,
        policy: PhasePolicy,
        continued: Option<TrialState>,
        mut after_load: impl FnMut(IterationPhase, &mut SparseMatrix, &mut Vector) -> SpiceResult<()>,
    ) -> Result<NewtonSolution<TrialState>, NewtonFailure<TrialState>> {
        // Both stamping and convergence read the same attempt-bound model
        // and accepted history, with no second caller-supplied identity.
        let BoundCircuitLoad {
            prepared,
            context,
            history,
            forcing,
            time,
            integration,
            uic,
            explicit_bias,
            mut attempt,
        } = self.load.bind();
        let circuit = prepared.circuit();
        let nodal_regularization = circuit.regularization_nodes();
        let gmin = self.options.diag_gmin;
        let options = NewtonOptions {
            diag_gmin: if nodal_regularization.is_some() && gmin.is_finite() && gmin >= 0. {
                0.
            } else {
                gmin
            },
            ..*self.options
        };
        solve_phased_into(
            IterationInput {
                initial,
                branch_rows: self.branch_rows,
                coordinate_kinds: Some(circuit.convergence_kinds()),
                private_storage: if integration.is_some() {
                    circuit.private_storage_rows()
                } else {
                    &[]
                },
                limited_rows: self.limited_rows,
                options: &options,
            },
            policy,
            continued,
            self.workspace.load_for(integration.is_none(), &options),
            |guess, phase, previous, storage| {
                let spare = storage.spare_trial.take();
                let mut trial = history
                    .trial_in_reusing(phase, previous, spare)?
                    .with_device_limiting(options.limiting.is_device())
                    .with_convergence_tolerances(options.reltol, options.abstol)
                    .with_prepared_exact(
                        explicit_bias
                            || (options.had_nodeset
                                && matches!(phase, IterationPhase::Junction | IterationPhase::Fix)),
                    );
                if let Some(uic) = uic {
                    trial = trial
                        .with_initial_transient(
                            policy == PhasePolicy::InitialTransient
                                && phase == IterationPhase::Predict,
                        )
                        .with_uic(uic);
                }
                let (matrix, rhs) = storage.prepare_load(circuit, phase)?;
                if let Some(attempt) = &mut attempt {
                    attempt.load(guess, matrix, rhs, &mut trial)?;
                } else {
                    prepared.load(
                        &LoadRequest {
                            mode: AnalysisMode::OperatingPoint,
                            solution: guess,
                            model_context: context,
                            integration: None,
                            history,
                            forcing,
                        },
                        matrix,
                        rhs,
                        &mut trial,
                    )?;
                }
                circuit.stamp_nodal_regularization(matrix, gmin)?;
                matrix.capture_bias_group(rhs, guess)?;
                after_load(phase, matrix, rhs)?;
                Ok(trial)
            },
            |new, old, trial, regularization| {
                prepared.convergence_test(&ConvergenceRequest {
                    regularization,
                    solution: new,
                    previous: old,
                    trial,
                    history,
                    model_context: context,
                    time,
                    integration,
                    reltol: options.reltol,
                    abstol: options.abstol,
                    vntol: options.vntol,
                })
            },
        )
    }
}

#[derive(Default)]
struct IterateBuffers {
    current: Vector,
    next: Vector,
    correction: Vector,
    lost_update: Vec<Real>,
    nominal: Vector,
    linear: crate::maths::NiWorkspace,
}

/// One ordinary Newton driver's disposable load slots. The matrix/RHS stay
/// owned by the solve across loads; only the trial returned at convergence
/// escapes to acceptance. This storage is also reused across DC continuation
/// stages and transient rejected/accepted attempts.
struct LoadStorage<T> {
    matrix: Option<SparseMatrix>,
    rhs: Option<Vector>,
    spare_trial: Option<T>,
    buffers: IterateBuffers,
    correction: Correction,
    physical_bias: bool,
    probe_transient: bool,
    retain_linearization: bool,
}

impl<T> Default for LoadStorage<T> {
    fn default() -> Self {
        Self {
            matrix: None,
            rhs: None,
            spare_trial: None,
            buffers: IterateBuffers::default(),
            correction: Correction::Absolute,
            physical_bias: false,
            probe_transient: false,
            retain_linearization: false,
        }
    }
}

impl<T> LoadStorage<T> {
    fn configure_recovery(&mut self, bias: bool, options: &NewtonOptions) {
        self.physical_bias = bias && options.diag_gmin == 0.;
        self.probe_transient = !bias;
        self.retain_linearization = self.physical_bias && options.retain_linearization;
    }

    const fn begin_iteration(&mut self, progress: &mut Progress<T>) -> usize {
        progress.iterations += 1;
        let iteration = progress.iterations;
        // A prolonged absolute-coordinate bias solve may be unable to pass
        // NIconvTest at all. Give the inexpensive ordinary iteration its
        // initial passes, then evaluate the same equations in update
        // coordinates instead of waiting for all continuation stages to fail.
        // This is a recovery trigger, not a change to the iteration budget.
        if self.physical_bias
            && iteration > ABSOLUTE_RECOVERY_PASSES
            && !self.correction.capturing()
        {
            self.correction = Correction::First;
        }
        iteration
    }

    const fn linearization(&self, phase: IterationPhase, flagged: bool) -> Linearization {
        Linearization {
            correction: self.correction,
            retain: self.retain_linearization,
            exact_bias: self.physical_bias && matches!(phase, IterationPhase::Float) && !flagged,
        }
    }

    fn loaded(&mut self, matrix: SparseMatrix, rhs: Vector) {
        self.matrix = Some(matrix);
        self.rhs = Some(rhs);
    }

    /// Check the assembled system and fold duplicates before factorization.
    fn checked_system(&mut self, n: usize) -> SpiceResult<(&mut SparseMatrix, &mut Vector)> {
        let matrix = self
            .matrix
            .as_mut()
            .ok_or_else(|| failure("Newton load returned no matrix"))?;
        let rhs = self
            .rhs
            .as_mut()
            .ok_or_else(|| failure("Newton load returned no RHS"))?;
        check(matrix, rhs, n)?;
        matrix.fold_duplicates();
        Ok((matrix, rhs))
    }
}

/// Persistent numerical scratch for a single circuit/analysis driver.
///
/// A changed matrix pattern is recognized before reusing any bound stamps;
/// state reuse is checked independently against accepted history revision.
#[derive(Default)]
pub struct CircuitNewtonWorkspace {
    load: LoadStorage<TrialState>,
}

impl CircuitNewtonWorkspace {
    /// Reclaim a consumed iterate's storage for the next Newton solve.
    pub fn recycle_current(&mut self, current: Vector) {
        self.load.buffers.current = current;
    }

    /// Reclaim a consumed next-iterate buffer for the next Newton solve.
    pub fn recycle_next(&mut self, next: Vector) {
        self.load.buffers.next = next;
    }

    fn load_for(&mut self, bias: bool, options: &NewtonOptions) -> &mut LoadStorage<TrialState> {
        self.load.configure_recovery(bias, options);
        &mut self.load
    }
}

impl LoadStorage<TrialState> {
    fn prepare_load(
        &mut self,
        circuit: &crate::devices::Circuit,
        phase: IterationPhase,
    ) -> SpiceResult<(&mut SparseMatrix, &mut Vector)> {
        let n = circuit.unknown_count();
        let pattern = circuit.matrix_pattern();
        let reusable = self.matrix.as_ref().is_some_and(|matrix| {
            matrix.rows() == n
                && matrix.cols() == n
                && match (pattern.as_ref(), matrix.bound_values()) {
                    (Some(pattern), Some((existing, _))) => {
                        std::sync::Arc::ptr_eq(pattern, existing)
                    }
                    (None, None) => true,
                    _ => false,
                }
        });
        if !reusable {
            self.matrix = Some(circuit.new_matrix()?);
        }
        if self.rhs.as_ref().is_none_or(|rhs| rhs.len() != n) {
            self.rhs = Some(Vector::zeros(n));
        }
        let matrix = self
            .matrix
            .as_mut()
            .ok_or_else(|| failure("missing Newton matrix"))?;
        let rhs = self
            .rhs
            .as_mut()
            .ok_or_else(|| failure("missing Newton RHS"))?;
        matrix.clear();
        rhs.clear();
        let capture_bias = self.physical_bias && phase == IterationPhase::Float;
        matrix.record_original(
            self.correction.capturing() || self.retain_linearization || capture_bias,
        );
        rhs.record_original(self.correction.capturing() || capture_bias);
        matrix.record_bias_residual(capture_bias)?;
        Ok((matrix, rhs))
    }
}

/// Immutable numerical inputs and coordinate layout shared by every load
/// in a Newton attempt.
#[derive(Clone, Copy)]
struct IterationInput<'a> {
    initial: &'a Vector,
    branch_rows: &'a [bool],
    limited_rows: Option<&'a [bool]>,
    coordinate_kinds: Option<&'a [crate::devices::ConvergenceKind]>,
    private_storage: &'a [(usize, usize)],
    options: &'a NewtonOptions,
}

struct Phases<T, F> {
    first: IterationPhase,
    previous: Option<T>,
    nonconvergent: F,
    /// Apply the global voltage-step damping ([`StepLimiting::Global`]).
    damped: bool,
    /// `MODEINITTRAN`: `NIiter` reorders on the first iteration and again
    /// after it.
    initial_transient: bool,
    /// `MODEDC` with nodesets (`CKThadNodeset`): the first `MODEINITFLOAT`
    /// iterate after `MODEINITFIX` never converges (`ipass`).
    nodesets: bool,
}

impl<T, F> Phases<T, F> {
    /// Float is the only mode in which the current load may be accepted.
    /// The first floating pass after a nodeset-fixed phase is compulsory.
    const fn float_converged(
        nodesets: bool,
        phase: IterationPhase,
        noncon: bool,
        ipass: &mut bool,
    ) -> bool {
        if !matches!(phase, IterationPhase::Float) {
            return false;
        }
        let pending = nodesets && *ipass;
        if nodesets {
            *ipass = false;
        }
        !noncon && !pending
    }

    /// C's MODEINITF transition after a nonconverged/initializing load.
    /// `MODEINITFLOAT` leaves the mode unchanged; its convergence decision
    /// and special nodeset `ipass` still belong to the main iteration loop.
    const fn advance(
        initial_transient: bool,
        phase: &mut IterationPhase,
        reorder: &mut bool,
        ipass: &mut bool,
        noncon: bool,
        iterno: usize,
    ) {
        match phase {
            IterationPhase::Junction => {
                *phase = IterationPhase::Fix;
                *reorder = true;
            }
            IterationPhase::Fix => {
                if !noncon {
                    *phase = IterationPhase::Float;
                }
                *ipass = true;
            }
            IterationPhase::Predict => {
                if initial_transient && iterno <= 1 {
                    *reorder = true;
                }
                *phase = IterationPhase::Float;
            }
            IterationPhase::Float => {}
        }
    }
}

/// Counts load attempts and owns the retry iterate for all Newton entry points.
struct Progress<T> {
    iterations: usize,
    resume: Option<Box<NewtonResume<T>>>,
}

impl<T> Default for Progress<T> {
    fn default() -> Self {
        Self {
            iterations: 0,
            resume: None,
        }
    }
}

impl<T> Progress<T> {
    fn retain_failure(
        &mut self,
        error: SpiceError,
        guess: &mut Vector,
        trial: T,
        phase: IterationPhase,
        reason: NewtonResumeReason,
    ) -> SpiceError {
        if matches!(error, SpiceError::Numerical { .. }) && guess.is_finite() {
            self.resume = Some(Box::new(NewtonResume {
                values: std::mem::take(guess),
                trial,
                phase,
                reason,
            }));
        }
        error
    }

    /// Validate the solved coordinate before consuming the loaded trial.
    /// On failure transfer the state belonging to the current load, not
    /// the unsuccessful Newton update.
    fn checked_trial(
        &mut self,
        buffers: &mut IterateBuffers,
        trial: T,
        phase: IterationPhase,
        options: &NewtonOptions,
    ) -> SpiceResult<T> {
        match check_iteration_result(self.iterations, &buffers.next, options) {
            Ok(()) => Ok(trial),
            Err(error) => {
                let reason = if buffers.next.is_finite() {
                    NewtonResumeReason::IterationLimit
                } else {
                    NewtonResumeReason::NumericalFailure
                };
                Err(self.retain_failure(error, &mut buffers.current, trial, phase, reason))
            }
        }
    }
}

/// Per-attempt progress and disposable iterate buffers. The buffers are
/// returned to the persistent load workspace on both success and failure.
struct IterationScratch<T> {
    progress: Progress<T>,
    buffers: IterateBuffers,
}

fn iterate<T, F: Fn(&T) -> bool>(
    input: IterationInput<'_>,
    phases: Phases<T, F>,
    storage: &mut LoadStorage<T>,
    load: impl FnMut(&Vector, IterationPhase, Option<&T>, &mut LoadStorage<T>) -> SpiceResult<T>,
    device_test: impl FnMut(
        &Vector,
        &Vector,
        &T,
        Option<&crate::maths::linear::Regularization>,
    ) -> SpiceResult<bool>,
    release_previous: impl Fn(&mut T),
) -> Result<NewtonSolution<T>, NewtonFailure<T>> {
    let mut scratch = IterationScratch {
        progress: Progress::default(),
        buffers: std::mem::take(&mut storage.buffers),
    };
    let result = iterate_inner(
        input,
        phases,
        storage,
        load,
        device_test,
        release_previous,
        &mut scratch,
    );
    storage.buffers = scratch.buffers;
    result.map_err(|error| NewtonFailure {
        error,
        iterations: scratch.progress.iterations,
        resume: scratch.progress.resume,
    })
}

impl IterationInput<'_> {
    /// Validate dimensions and numerical options, then initialize the
    /// disposable iterate workspace before the first load.
    fn prepare(self, buffers: &mut IterateBuffers) -> SpiceResult<usize> {
        self.options.validate()?;
        let n = self.initial.len();
        if n != self.branch_rows.len()
            || self.limited_rows.is_some_and(|rows| rows.len() != n)
            || self.coordinate_kinds.is_some_and(|rows| rows.len() != n)
            || !self.initial.is_finite()
        {
            return Err(failure(
                "Newton requires a square system, finite solution and matching row kinds",
            ));
        }
        buffers.current.copy_values_from(self.initial);
        buffers.linear.begin_solve();
        Ok(n)
    }
}

/// C `NIiter` (`niiter.c`, the SPARSE path) over disposable loads.
///
/// Each pass loads at the present iterate, factors the matrix of the
/// circuit (reordering under `NISHOULDREORDER`: every `MODEINITJCT` load,
/// the load after it, and the first two loads of `MODEINITTRAN`; otherwise
/// refactoring, which after a zero pivot reloads at the same iterate and
/// reorders) with `diag_gmin` on the diagonal, and solves. Past
/// `max_iterations` it fails. A load that set `CKTnoncon` (a device trial
/// marked nonconvergent) and the first pass never converge; otherwise
/// `NIconvTest` compares the new iterate with the previous one (`reltol`
/// with `vntol` for node rows and `abstol` for branch rows) and then runs the
/// devices' convergence tests (`device_test(new, old, trial, regularization)`, C
/// `CKTconvTest`). Mode changes follow `NIiter`: `MODEINITJCT` to
/// `MODEINITFIX`, which ends at the first converged pass, `MODEINITPRED`
/// (and `MODEINITTRAN`) to `MODEINITFLOAT`, where a converged pass returns
/// the iterate that pass loaded (C's `CKTrhsOld`, within the tolerances of
/// the new one) with that load's trial (C's `CKTstate0`); no further load
/// is made.
fn iterate_inner<T, F: Fn(&T) -> bool>(
    input: IterationInput<'_>,
    phases: Phases<T, F>,
    storage: &mut LoadStorage<T>,
    mut load: impl FnMut(&Vector, IterationPhase, Option<&T>, &mut LoadStorage<T>) -> SpiceResult<T>,
    mut device_test: impl FnMut(
        &Vector,
        &Vector,
        &T,
        Option<&crate::maths::linear::Regularization>,
    ) -> SpiceResult<bool>,
    release_previous: impl Fn(&mut T),
    scratch: &mut IterationScratch<T>,
) -> SpiceResult<NewtonSolution<T>> {
    let IterationScratch { progress, buffers } = scratch;
    let n = input.prepare(buffers)?;
    let IterationInput {
        branch_rows,
        limited_rows,
        coordinate_kinds,
        private_storage,
        options,
        ..
    } = input;
    let mut phase = phases.first;
    let mut previous = phases.previous;
    let mut reorder = phases.initial_transient;
    let mut ipass = false;
    // Each solve begins in ordinary absolute coordinates. A cancellation-
    // dominated nominal solution or prolonged physical bias solve can switch
    // to exact original-stamp correction coordinates.
    storage.correction = Correction::Absolute;
    loop {
        // NIiter increments before checking the CKTload return code.
        let iterno = storage.begin_iteration(progress);
        let mut trial = load(&buffers.current, phase, previous.as_ref(), storage)?;
        let flagged = (phases.nonconvergent)(&trial);
        let linearization = storage.linearization(phase, flagged);
        let probe_transient = storage.probe_transient;
        let (matrix, rhs) = storage.checked_system(n)?;
        reorder |= phase == IterationPhase::Junction;
        match linearised_solve(matrix, rhs, buffers, reorder, options, linearization) {
            Ok(crate::maths::NiStep::Solved) => reorder = false,
            Ok(crate::maths::NiStep::ZeroPivot) => {
                // E_SINGULAR from SMPluFac: NISHOULDREORDER and `continue`,
                // reloading at the same iterate.
                reorder = true;
                release_previous(&mut trial);
                storage.spare_trial = previous.replace(trial);
                continue;
            }
            Err(error) => {
                return Err(progress.retain_failure(
                    error,
                    &mut buffers.current,
                    trial,
                    phase,
                    NewtonResumeReason::NumericalFailure,
                ));
            }
        }
        if phases.damped {
            damp(
                &mut buffers.next,
                &buffers.current,
                branch_rows,
                limited_rows,
                options.voltage_step,
            );
        }
        reconstruct_storage(matrix, rhs, &mut buffers.next, private_storage)?;
        trial = progress.checked_trial(buffers, trial, phase, options)?;
        let noncon = flagged
            || iterno == 1
            || !converged(
                &buffers.next,
                &buffers.current,
                branch_rows,
                coordinate_kinds,
                options,
            )
            || device_test(
                &buffers.next,
                &buffers.current,
                &trial,
                buffers.linear.regularization(),
            )?;
        let decision = CorrectionCheck {
            noncon,
            phase,
            probe_transient,
            branch_rows,
            coordinate_kinds,
            options,
        }
        .decide_loaded(linearization, matrix, rhs, buffers)?;
        storage.correction = decision.correction;
        let noncon = decision.noncon;
        if decision.replay {
            // Retain the same iterate, phase and predecessor for the probe.
            release_previous(&mut trial);
            storage.spare_trial = Some(trial);
            continue;
        }
        let (guess, next) = (&mut buffers.current, &mut buffers.next);
        if Phases::<T, F>::float_converged(phases.nodesets, phase, noncon, &mut ipass) {
            return Ok(accept_loaded(storage, guess, next, trial, previous, iterno));
        }
        Phases::<T, F>::advance(
            phases.initial_transient,
            &mut phase,
            &mut reorder,
            &mut ipass,
            noncon,
            iterno,
        );
        release_previous(&mut trial);
        storage.spare_trial = previous.replace(trial);
        std::mem::swap(guess, next);
    }
}
/// `NIiter` returns before swapping `CKTrhs` and `CKTrhsOld`: the accepted
/// coordinates belong to the last loaded trial, not the next Newton iterate.
fn accept_loaded<T>(
    storage: &mut LoadStorage<T>,
    guess: &mut Vector,
    next: &mut Vector,
    trial: T,
    previous: Option<T>,
    iterations: usize,
) -> NewtonSolution<T> {
    // The returned trial retains its predecessor until the last reader
    // releases it. Only then may shared history scratch be reused.
    if storage.spare_trial.is_none() {
        storage.spare_trial = previous;
    }
    NewtonSolution {
        values: std::mem::take(guess),
        trial,
        next: std::mem::take(next),
        iterations,
    }
}

// Eight inexpensive absolute passes cover the normal short bias solves;
// subsequent recovery is still bounded by the original NI iteration limit.
const ABSOLUTE_RECOVERY_PASSES: usize = 8;

#[derive(Clone, Copy)]
struct Linearization {
    correction: Correction,
    retain: bool,
    exact_bias: bool,
}

/// A corrective load must be followed by a state-owning reload if the
/// first correction changes the solution. Subsequent loads use the same
/// convergence test as the absolute-coordinate solver.
#[derive(Clone, Copy)]
enum Correction {
    Absolute,
    Probe,
    First,
    Subsequent,
}

impl Correction {
    const fn capturing(self) -> bool {
        !matches!(self, Self::Absolute)
    }

    fn after_solve(
        self,
        noncon: bool,
        phase: IterationPhase,
        guess: &Vector,
        next: &Vector,
        risk: impl FnOnce() -> bool,
    ) -> (Self, bool) {
        match self {
            Self::Absolute if !noncon && phase != IterationPhase::Junction && risk() => {
                // Fix must still advance to Float. A converged Float pass
                // must reload rather than accept the absolute solution.
                (Self::First, phase == IterationPhase::Float)
            }
            Self::First => (Self::Subsequent, noncon || next != guess),
            _ => (self, noncon),
        }
    }
}

struct CorrectionDecision {
    correction: Correction,
    noncon: bool,
    replay: bool,
}

struct CorrectionCheck<'a> {
    noncon: bool,
    phase: IterationPhase,
    probe_transient: bool,
    branch_rows: &'a [bool],
    coordinate_kinds: Option<&'a [crate::devices::ConvergenceKind]>,
    options: &'a NewtonOptions,
}

impl CorrectionCheck<'_> {
    fn decide_loaded(
        self,
        linearization: Linearization,
        matrix: &mut SparseMatrix,
        rhs: &Vector,
        buffers: &mut IterateBuffers,
    ) -> SpiceResult<CorrectionDecision> {
        let correction = linearization.correction;
        let options = self.options;
        let branch_rows = self.branch_rows;
        let coordinate_kinds = self.coordinate_kinds;
        let mut decision = self.decide(
            correction,
            &buffers.current,
            &mut buffers.next,
            &mut buffers.nominal,
            |values| {
                coordinate_kinds.is_some()
                    && options.diag_gmin == 0.
                    && correction_risk(matrix, rhs, values, options)
            },
        );
        if !decision.noncon && !decision.replay && linearization.exact_bias {
            use crate::maths::sparse::{BiasDefaultRow, BiasResidualTolerance};
            let kinds =
                coordinate_kinds.ok_or_else(|| failure("missing physical bias row kinds"))?;
            decision.noncon = !matrix.bias_residual_converged(
                &buffers.current,
                correction
                    .capturing()
                    .then_some(buffers.lost_update.as_slice()),
                &BiasResidualTolerance {
                    default_row: |row| {
                        if kinds[row] == crate::devices::ConvergenceKind::Constitutive {
                            BiasDefaultRow::Family
                        } else if branch_rows[row] {
                            BiasDefaultRow::Voltage
                        } else {
                            BiasDefaultRow::Kcl
                        }
                    },
                    relative: options.reltol,
                    current: options.abstol,
                    voltage: options.vntol,
                },
            )?;
        }
        Ok(decision)
    }

    fn decide(
        self,
        correction: Correction,
        guess: &Vector,
        next: &mut Vector,
        nominal: &mut Vector,
        risk: impl FnOnce(&Vector) -> bool,
    ) -> CorrectionDecision {
        let (correction, noncon) = match correction {
            Correction::Probe => {
                // A roundoff probe is not an extra nonlinear iteration.
                // Compare the two solves of the same load at the absolute
                // numerical tolerance, independent of the nonlinear step.
                let absolute = NewtonOptions {
                    reltol: 0.,
                    ..*self.options
                };
                if !self.noncon
                    && converged(
                        next,
                        nominal,
                        self.branch_rows,
                        self.coordinate_kinds,
                        &absolute,
                    )
                {
                    next.copy_values_from(nominal);
                    (Correction::Absolute, false)
                } else {
                    // A materially different solution must own a new load.
                    (Correction::First, true)
                }
            }
            Correction::Absolute
                if self.probe_transient && !self.noncon && self.phase == IterationPhase::Float =>
            {
                if risk(next) {
                    nominal.copy_values_from(next);
                    return CorrectionDecision {
                        correction: Correction::Probe,
                        noncon: true,
                        replay: true,
                    };
                }
                (Correction::Absolute, false)
            }
            _ => correction.after_solve(self.noncon, self.phase, guess, next, || risk(next)),
        };
        CorrectionDecision {
            correction,
            noncon,
            replay: false,
        }
    }
}

/// A roundoff envelope on the scale of the original stamped products and
/// RHS terms. Compare the coefficient with the coordinate it actually
/// multiplies: a large auxiliary coefficient and an unrelated voltage do
/// not imply cancellation in any physical equation.
fn correction_risk(
    matrix: &SparseMatrix,
    rhs: &Vector,
    values: &Vector,
    options: &NewtonOptions,
) -> bool {
    let threshold = options.abstol / (8. * Real::EPSILON);
    rhs.peak_stamp() >= threshold || matrix.has_large_original_product(values, threshold)
}

/// [`StepLimiting::Global`]: scale the step so no watched nodal voltage moves
/// by more than `limit` (all non-branch rows when `limited_rows` is `None`).
fn damp(
    next: &mut Vector,
    guess: &Vector,
    branch_rows: &[bool],
    limited_rows: Option<&[bool]>,
    limit: Real,
) {
    let largest_voltage_step = next
        .as_slice()
        .iter()
        .zip(guess.as_slice())
        .zip(branch_rows)
        .enumerate()
        .filter(|(row, (_, branch))| !**branch && limited_rows.is_none_or(|limited| limited[*row]))
        .map(|(_, ((new, old), _))| (new - old).abs())
        .fold(0., Real::max);
    let damping = (limit / largest_voltage_step).min(1.);
    if damping < 1. {
        for (new, old) in next.as_mut_slice().iter_mut().zip(guess.as_slice()) {
            *new = old + damping * (*new - old);
        }
    }
}
fn check_iteration_result(
    iterations: usize,
    next: &Vector,
    options: &NewtonOptions,
) -> SpiceResult<()> {
    if !next.is_finite() {
        return Err(failure("nonfinite Newton iterate"));
    }
    if iterations > options.max_iterations {
        return Err(failure(format!(
            "Newton iteration limit ({}) reached",
            options.max_iterations
        )));
    }
    Ok(())
}

/// The explicit storage formulation has a private coordinate with a
/// two-term linear evolution equation. Reconstruct that coordinate from
/// the solved physical derivative, not from cancellation in the nonlinear
/// constitutive row. This is a local back-substitution in the same system;
/// neither the electrical solution nor its KCL rows are changed. The
/// ordinary nonlinear convergence check still verifies the storage law.
fn reconstruct_storage(
    matrix: &SparseMatrix,
    rhs: &Vector,
    next: &mut Vector,
    coordinates: &[(usize, usize)],
) -> SpiceResult<()> {
    for &(coordinate, derivative) in coordinates {
        let pivot = matrix.get(coordinate, coordinate);
        if pivot == 0. {
            return Err(failure("missing private storage evolution pivot"));
        }
        let coefficient = matrix.get(coordinate, derivative);
        let value =
            (-coefficient).mul_add(next.as_slice()[derivative], rhs.as_slice()[coordinate]) / pivot;
        next.set(coordinate, value)?;
    }
    Ok(())
}

/// One `NIiter` solve, in absolute or correction coordinates. Both use
/// the same assembled Jacobian, pivot policy and reusable factor frame.
/// The exact residual is only evaluated for a captured physical load.
fn linearised_solve(
    matrix: &mut SparseMatrix,
    rhs: &mut Vector,
    buffers: &mut IterateBuffers,
    reorder: bool,
    options: &NewtonOptions,
    linearization: Linearization,
) -> SpiceResult<crate::maths::NiStep> {
    let IterateBuffers {
        current: guess,
        next,
        correction,
        lost_update,
        linear: workspace,
        ..
    } = buffers;
    // A validated zero-dimensional MNA system has exactly one solution.
    // Keep ordinary load, phase, convergence and trial handling intact;
    // the numerical factorization interface still requires a nonempty matrix.
    if guess.is_empty() {
        next.copy_values_from(guess);
        return Ok(crate::maths::NiStep::Solved);
    }
    let capturing = linearization.correction.capturing();
    if linearization.exact_bias {
        matrix.finish_bias_residual(rhs, guess, capturing)?;
    }
    let solve_rhs = if capturing {
        if linearization.exact_bias {
            matrix.physical_bias_correction_into(guess, correction)?;
        } else {
            // Limited/startup loads still solve the device's chosen affine
            // linearization, not a physical residual at another coordinate.
            matrix.original_correction_into(rhs, guess, correction)?;
        }
        correction
    } else {
        rhs
    };
    let step = if linearization.retain {
        crate::maths::linear::solve_ni_recorded(matrix, solve_rhs, workspace, next, reorder)?
    } else {
        crate::maths::solve_ni(
            matrix,
            solve_rhs,
            workspace,
            next,
            reorder,
            options.diag_gmin,
        )?
    };
    if capturing && matches!(step, crate::maths::NiStep::Solved) {
        let capture = matrix.capturing_bias_residual();
        if capture {
            lost_update.resize(guess.len(), 0.);
        }
        for (index, (new, old)) in next
            .as_mut_slice()
            .iter_mut()
            .zip(guess.as_slice())
            .enumerate()
        {
            let update = *new;
            *new += old;
            // Do not compensate a merely tolerance-small coordinate
            // change. Only a genuinely unrepresentable update is eligible.
            if capture {
                lost_update[index] = if new.to_bits() == old.to_bits() {
                    update
                } else {
                    0.
                };
            }
        }
    }
    Ok(step)
}

fn check(matrix: &SparseMatrix, rhs: &Vector, n: usize) -> SpiceResult<()> {
    if matrix.rows() != n || matrix.cols() != n || rhs.len() != n || !rhs.is_finite() {
        return Err(failure("invalid Newton load dimensions or nonfinite RHS"));
    }
    Ok(())
}
fn converged(
    new: &Vector,
    old: &Vector,
    branch: &[bool],
    kinds: Option<&[crate::devices::ConvergenceKind]>,
    options: &NewtonOptions,
) -> bool {
    use crate::devices::ConvergenceKind;
    new.as_slice()
        .iter()
        .zip(old.as_slice())
        .zip(branch)
        .enumerate()
        .all(|(row, ((new, old), branch))| {
            let kind = kinds.map_or(
                if *branch {
                    ConvergenceKind::Current
                } else {
                    ConvergenceKind::Voltage
                },
                |kinds| kinds[row],
            );
            let absolute = match kind {
                ConvergenceKind::Current => options.abstol,
                ConvergenceKind::Voltage => options.vntol,
                ConvergenceKind::Constitutive => return true,
            };
            let relative = options.reltol * new.abs().max(old.abs());
            (new - old).abs() <= relative + absolute
        })
}

fn failure(message: impl Into<String>) -> SpiceError {
    SpiceError::Numerical {
        context: "Newton".into(),
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use ngspice_conformance::arithmetic as oracle_math;

    use super::*;
    #[test]
    fn reusable_workspace_resets_values_and_rebinds_foreign_topology() {
        use crate::netlist::{Parser, source::parse_deck_text};
        use std::{path::Path, sync::Arc};
        let circuit = |body: &str| {
            let netlist = Parser::new()
                .parse_deck(&parse_deck_text(Path::new("newton-workspace.cir"), body))
                .unwrap();
            crate::devices::Circuit::from_netlist(&netlist).unwrap()
        };
        let a = circuit("first circuit\nv1 in 0 1\nr1 in 0 1k\n.end\n");
        let b = circuit("second circuit\nv1 in 0 1\nr1 in out 1k\nr2 out 0 1k\n.end\n");
        assert_ne!(a.unknown_count(), b.unknown_count());
        let mut storage = CircuitNewtonWorkspace::default();
        let (matrix, rhs) = storage
            .load
            .prepare_load(&a, IterationPhase::Float)
            .unwrap();
        matrix.set(0, 0, 12.).unwrap();
        rhs.set(0, 14.).unwrap();
        let rhs_address = rhs.as_slice().as_ptr();
        let (matrix, rhs) = storage
            .load
            .prepare_load(&a, IterationPhase::Float)
            .unwrap();
        assert_eq!(matrix.get(0, 0).to_bits(), 0_f64.to_bits());
        assert_eq!(rhs.as_slice().as_ptr(), rhs_address);
        assert!(
            rhs.as_slice()
                .iter()
                .all(|&value| value.to_bits() == 0_f64.to_bits())
        );

        // A similarly sized, but foreign verified pattern must never be
        // reused as another circuit's stamp workspace.
        let foreign = Arc::new(crate::maths::Pattern::new(a.unknown_count(), [(0, 0)]).unwrap());
        storage.load.matrix = Some(SparseMatrix::bound(Arc::clone(&foreign)).unwrap());
        let (matrix, rhs) = storage
            .load
            .prepare_load(&a, IterationPhase::Float)
            .unwrap();
        assert_eq!(rhs.as_slice().as_ptr(), rhs_address);
        assert!(
            matrix
                .bound_values()
                .is_none_or(|(pattern, _)| !Arc::ptr_eq(pattern, &foreign))
        );
        let (matrix, rhs) = storage
            .load
            .prepare_load(&b, IterationPhase::Float)
            .unwrap();
        assert_eq!(matrix.rows(), b.unknown_count());
        assert_eq!(rhs.len(), b.unknown_count());
        assert!(rhs.as_slice().iter().all(|&value| value == 0.));
    }

    #[test]
    fn iterate_buffers_swap_reuse_and_preserve_retry_ownership() {
        let options = NewtonOptions {
            max_iterations: 8,
            ..NewtonOptions::default()
        };
        let mut storage = LoadStorage::default();
        let initial = Vector::zeros(2);
        let mut addresses = Vec::new();
        let mut run = |initial: &Vector, storage: &mut LoadStorage<()>, drift| {
            let pattern =
                std::sync::Arc::new(crate::maths::Pattern::new(2, [(0, 0), (1, 1)]).unwrap());
            let mut matrix = SparseMatrix::bound(pattern).unwrap();
            matrix.set(0, 0, 1.).unwrap();
            matrix.set(1, 1, 1.).unwrap();
            let phases = Phases {
                first: IterationPhase::Junction,
                previous: None,
                nonconvergent: |(): &()| false,
                damped: false,
                initial_transient: false,
                nodesets: false,
            };
            iterate(
                IterationInput {
                    initial,
                    branch_rows: &[false; 2],
                    limited_rows: None,
                    coordinate_kinds: None,
                    private_storage: &[],
                    options: &options,
                },
                phases,
                storage,
                |guess, _, _, storage| {
                    addresses.push(guess.as_slice().as_ptr());
                    let value = if drift {
                        guess.get(0).unwrap() + 1.
                    } else {
                        2.
                    };
                    let mut rhs = storage.rhs.take().unwrap_or_else(|| Vector::zeros(2));
                    rhs.set(0, value)?;
                    rhs.set(1, -value)?;
                    storage.loaded(matrix.clone(), rhs);
                    Ok(())
                },
                |_, _, (), _| Ok(false),
                |(): &mut ()| {},
            )
        };
        let first = run(&initial, &mut storage, false).unwrap();
        let expected = [
            first.values.as_slice().as_ptr(),
            first.next.as_slice().as_ptr(),
        ];
        assert_ne!(expected[0], expected[1]);
        assert_eq!(first.values.as_slice(), &[2., -2.]);
        assert_eq!(first.next, first.values);
        // Recycle both consumed outputs just as the caller does after use.
        storage.buffers.current = first.values;
        storage.buffers.next = first.next;
        let failed = run(&initial, &mut storage, true).unwrap_err();
        assert_eq!(failed.iterations, options.max_iterations + 1);
        let last = failed.resume.unwrap().values;
        assert_eq!(last.as_slice(), &[8., -8.]);
        assert!(expected.contains(&last.as_slice().as_ptr()));
        storage.buffers.current = last;
        let recovered = run(&initial, &mut storage, false).unwrap();
        assert_eq!(recovered.values.as_slice(), &[2., -2.]);
        assert!(addresses.iter().all(|address| expected.contains(address)));
    }

    #[test]
    fn failed_load_retains_matching_trial_and_initialization_phase() {
        let options = NewtonOptions {
            max_iterations: 2,
            voltage_step: 100.,
            ..NewtonOptions::default()
        };
        // A nonconvergent scalar map never leaves MODEINITFIX.
        // Return the loaded coordinate as the trial to prove ownership.
        let failed = solve_counted(&Vector::zeros(1), &[false], &options, |x| {
            let value = x.get(0).unwrap();
            let mut matrix = SparseMatrix::new(1, 1);
            matrix.add(0, 0, 1.)?;
            let mut rhs = Vector::zeros(1);
            rhs.set(0, value + 1.)?;
            Ok((matrix, rhs, value))
        })
        .unwrap_err();
        assert_eq!(failed.iterations, 3);
        let resume = failed.resume.unwrap();
        assert_eq!(resume.phase, IterationPhase::Fix);
        assert_eq!(resume.reason, NewtonResumeReason::IterationLimit);
        assert_eq!(resume.values.as_slice(), &[2.]);
        assert_eq!(resume.trial.to_bits(), 2_f64.to_bits());
    }

    #[test]
    fn singular_loaded_system_retains_the_loaded_state_without_claiming_an_iteration_limit() {
        let options = NewtonOptions::default();
        let initial = Vector::zeros(1);
        let failed = solve_counted(&initial, &[false], &options, |_| {
            Ok((SparseMatrix::new(1, 1), Vector::zeros(1), 42_u32))
        })
        .unwrap_err();
        let resume = failed.resume.unwrap();
        assert_eq!(resume.reason, NewtonResumeReason::NumericalFailure);
        assert_eq!(resume.values, initial);
        assert_eq!(resume.trial, 42);
    }

    #[test]
    fn closing_resume_uses_the_retained_phase_and_device_state() {
        let history = StateHistory::new(1);
        let options = NewtonOptions {
            max_iterations: 2,
            ..NewtonOptions::default()
        };
        let build = |value: Real,
                     next: Real,
                     phase: IterationPhase,
                     previous: Option<&TrialState>|
         -> SpiceResult<_> {
            let mut trial = history.trial_in(phase, previous)?;
            history.device(&mut trial, 0..1)?.set(0, value)?;
            let mut matrix = SparseMatrix::new(1, 1);
            matrix.add(0, 0, 1.)?;
            let mut rhs = Vector::zeros(1);
            rhs.set(0, next)?;
            Ok((matrix, rhs, trial))
        };
        let failure = solve_phased(
            &Vector::zeros(1),
            &[false],
            None,
            &options,
            PhasePolicy::OperatingPoint,
            None,
            |x, phase, previous| {
                let v = x.get(0).unwrap();
                build(v, v + 1., phase, previous)
            },
            |_, _, _, _| Ok(false),
        )
        .unwrap_err();
        let resume = failure.resume.unwrap();
        assert_eq!(resume.phase, IterationPhase::Fix);
        assert_eq!(resume.trial.phase(), resume.phase);
        assert_eq!(resume.trial.values(), resume.values.as_slice());
        let mut first = true;
        let solved = solve_phased(
            &resume.values,
            &[false],
            None,
            &NewtonOptions::default(),
            PhasePolicy::Resume(resume.phase),
            Some(resume.trial),
            |x, phase, previous| {
                if first {
                    assert_eq!(phase, IterationPhase::Fix);
                    assert_eq!(previous.unwrap().values(), x.as_slice());
                    first = false;
                }
                build(x.get(0).unwrap(), 3., phase, previous)
            },
            |_, _, _, _| Ok(false),
        )
        .unwrap();
        assert!(!first);
        assert_eq!(solved.values.as_slice(), &[3.]);
        assert_eq!(solved.trial.values(), &[3.]);
        assert_eq!(solved.trial.phase(), IterationPhase::Float);
    }

    /// Exercise the correction policy through the actual Newton driver, not
    /// just the decision enum. A large but exact load must replay the same
    /// predecessor; a physically wrong rounded solution must advance and
    /// acquire its own state before acceptance.
    #[test]
    fn transient_correction_probe_preserves_or_advances_trial_history() {
        use crate::devices::ConvergenceKind;

        for cancellation in [false, true] {
            let options = NewtonOptions::default();
            let mut storage = LoadStorage::default();
            storage.configure_recovery(false, &options);
            let mut loads = Vec::new();
            let phases = Phases {
                first: IterationPhase::Predict,
                previous: None,
                nonconvergent: |_: &usize| false,
                damped: false,
                initial_transient: false,
                nodesets: false,
            };
            let solution = iterate(
                IterationInput {
                    initial: &Vector::zeros(1),
                    branch_rows: &[true],
                    limited_rows: None,
                    coordinate_kinds: Some(&[ConvergenceKind::Current]),
                    private_storage: &[],
                    options: &options,
                },
                phases,
                &mut storage,
                |guess, phase, previous, storage| {
                    let capture = storage.correction.capturing();
                    loads.push((phase, guess.as_slice()[0], previous.copied(), capture));
                    let mut a = SparseMatrix::new(1, 1);
                    let mut b = Vector::zeros(1);
                    a.record_original(capture);
                    b.record_original(capture);
                    if cancellation {
                        // The sequentially assembled RHS loses one ampere.
                        // Its exact original-stamp sum is one ampere.
                        a.add(0, 0, 1.)?;
                        b.add_to(0, 9_007_199_254_740_992.)?;
                        b.add_to(0, 1.)?;
                        b.add_to(0, -9_007_199_254_740_992.)?;
                    } else {
                        // The peak heuristic selects this load, but the
                        // ordinary linear solution is already exact.
                        a.add(0, 0, 1_099_511_627_776.)?;
                        b.add_to(0, 1_099_511_627_776.)?;
                    }
                    storage.loaded(a, b);
                    Ok(loads.len())
                },
                |_, _, _, _| Ok(false),
                |_: &mut usize| {},
            )
            .unwrap();
            assert_eq!(solution.values.as_slice(), &[1.]);
            assert_eq!(solution.next, solution.values);
            assert_eq!(solution.trial, loads.len());
            assert_eq!(solution.iterations, loads.len());
            let nominal = if cancellation { 0. } else { 1. };
            assert_eq!(
                loads[..3],
                [
                    (IterationPhase::Predict, 0., None, false),
                    (IterationPhase::Float, nominal, Some(1), false),
                    (IterationPhase::Float, nominal, Some(1), true),
                ]
            );
            if cancellation {
                // A genuine error may not publish the stale trial at zero.
                assert_eq!(loads[3..], [(IterationPhase::Float, 1., Some(3), true)]);
            } else {
                assert_eq!(loads.len(), 3);
            }
        }
    }

    #[test]
    fn solves_nonlinear_equation_and_returns_state_at_solution() {
        let initial = Vector::zeros(1);
        let solution = solve(&initial, &[false], &NewtonOptions::default(), |x| {
            let v = x.as_slice()[0];
            let mut a = SparseMatrix::new(1, 1);
            a.add(0, 0, v.exp())?;
            let mut b = Vector::zeros(1);
            b.add_to(0, oracle_math::add_product(2. - v.exp(), v.exp(), v))?;
            Ok((a, b, v))
        })
        .unwrap();
        assert!((solution.values.as_slice()[0] - 2_f64.ln()).abs() < 1e-9);
        assert_eq!(solution.trial, solution.values.as_slice()[0]);
    }
    #[test]
    fn counted_solve_reports_the_iterations_used_by_success_and_failure() {
        let identity = |_: &Vector| -> SpiceResult<(SparseMatrix, Vector, ())> {
            let mut a = SparseMatrix::new(1, 1);
            a.add(0, 0, 1.)?;
            Ok((a, Vector::zeros(1), ()))
        };
        // x_{n+1} = x_n + 1 never converges.
        let drifting = |x: &Vector| -> SpiceResult<(SparseMatrix, Vector, ())> {
            let mut a = SparseMatrix::new(1, 1);
            a.add(0, 0, 1.)?;
            let mut b = Vector::zeros(1);
            b.add_to(0, x.as_slice()[0] + 1.)?;
            Ok((a, b, ()))
        };
        let far = Vector::zeros(1);
        let options = NewtonOptions {
            max_iterations: 3,
            ..NewtonOptions::default()
        };
        // NIiter fails after the solve that exceeds the limit: 3 + 1 passes.
        let failure = solve_counted(&far, &[false], &options, drifting).unwrap_err();
        assert_eq!(failure.iterations, 4);
        assert!(failure.error.to_string().contains("iteration limit"));
        assert_eq!(
            solve(&far, &[false], &options, drifting).unwrap_err(),
            failure.error
        );
        // MODEINITJCT, MODEINITFIX, then a converged MODEINITFLOAT pass.
        let solved = solve_counted(&Vector::zeros(1), &[false], &options, identity).unwrap();
        assert_eq!(solved.iterations, 3);
        let rejected = NewtonOptions {
            max_iterations: 0,
            ..options
        };
        let failure = solve_counted(&far, &[false], &rejected, identity).unwrap_err();
        assert_eq!(failure.iterations, 0);
    }
    #[test]
    fn failed_load_is_charged_to_the_attempt_budget() {
        let mut loads = 0;
        let error = failure("device load failed");
        let failed = solve_counted(
            &Vector::zeros(1),
            &[false],
            &NewtonOptions::default(),
            |_| {
                loads += 1;
                if loads == 2 {
                    return Err(error.clone());
                }
                let mut matrix = SparseMatrix::new(1, 1);
                matrix.add(0, 0, 1.)?;
                Ok((matrix, Vector::zeros(1), ()))
            },
        )
        .unwrap_err();
        assert_eq!(failed.error, error);
        assert_eq!(loads, 2);
        assert_eq!(failed.iterations, loads);
        assert!(failed.resume.is_none());
    }

    #[test]
    fn rejects_singular_homogeneous_system_and_invalid_settings() {
        assert!(
            solve(
                &Vector::zeros(1),
                &[false],
                &NewtonOptions::default(),
                |_| Ok((SparseMatrix::new(1, 1), Vector::zeros(1), ()))
            )
            .is_err()
        );
        assert!(
            NewtonOptions {
                abstol: Real::NAN,
                ..NewtonOptions::default()
            }
            .validate()
            .is_err()
        );
    }
}
