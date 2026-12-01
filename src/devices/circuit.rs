//! The circuit: nodes, unknowns and device instances.
//!
//! The C equivalent is `CKTcircuit` in `src/include/ngspice/cktdefs.h`, built by
//! `CKTcrtElt`/`CKTbindNode` and friends in `src/spicelib/devices/ckt*.c`. The
//! port keeps the same two-step shape:
//!
//! 1. nodes and devices are *added*, in deck order;
//! 2. [`Circuit::finalize`] numbers the MNA unknowns, which must happen
//!    after every node and device is known, because device-made unknowns
//!    (internal nodes, branch currents) get rows after the parsed nodes, in
//!    C's setup order.
//!
//! Step 2 is easy to forget, so the analyses call
//! [`Circuit::finalize`], which validates the graph and rebuilds the numbering
//! in one go.

pub(crate) mod bin_sweep;
mod candidate;
pub(crate) use bin_sweep::{BinnedDeck, GeometryEdit};
pub use candidate::CandidateEdit;

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::sync::Arc;

use crate::maths::{Coefficients, SparseMatrix, Vector};
use crate::primitives::DenseSets;
use crate::primitives::{NodeId, NodeKind, NodeTable, Real, SpiceError, SpiceResult};

use crate::devices::elaboration::{
    ElaborationLimits, ElaborationSize, ExpansionKind, PlannedBatch, reserve, resource_error,
};
use crate::devices::linear::Forcing;
use crate::devices::ltra::{LtraWork, LtraWorkspace};
use crate::devices::models::{ModelContext, PreparationDependencies};
use crate::devices::mutual::validation::ValidationBudget;
use crate::devices::mutual::{CouplingSite, MutualLimits, pair_count};
use crate::devices::state::{
    DelayHistories, DelayLayout, DeviceState, HistoryPublication, LoadWindows, StateHistory,
    StateSnapshot, TrialState,
};
use crate::devices::sweep::{
    GeometryScale, InstanceOverride, InstanceTarget, ParameterKey, ResistorMetadata,
    ResistorOverride,
};
use crate::devices::traits::{
    AcceptContext, AnalysisMode, Device, InductanceValue, MnaUnknowns, MutualTerm, StampContext,
    StampRhs, winding_reference,
};

/// Validated borrowed incidence of elaborated devices and circuit nodes.
///
/// The ordered terminal bindings already contain every incidence; no graph
/// snapshot is constructed. Node IDs and device ordinals are separate
/// namespaces, neither of which is an MNA row.
#[derive(Debug)]
pub struct CircuitIncidence<'a> {
    nodes: usize,
    devices: &'a [ElaboratedDevice],
}

impl CircuitIncidence<'_> {
    /// Number of circuit nodes, including ground and unused nodes.
    #[must_use = "the count defines the circuit node namespace"]
    pub const fn node_count(&self) -> usize {
        self.nodes
    }

    /// Number of elaborated devices, including devices with no terminals.
    #[must_use = "the count defines the device ordinal namespace"]
    pub const fn device_count(&self) -> usize {
        self.devices.len()
    }

    /// Borrow the terminals of one device, retaining repeated ports and
    /// zero-based terminal order.
    #[must_use = "the slice is the device's exact port binding"]
    pub fn terminals(&self, device: usize) -> Option<&[NodeId]> {
        self.devices.get(device).map(|d| d.terminals())
    }

    /// Structural components, including isolated nodes and devices. This is
    /// not a DC path or nonsingularity check.
    ///
    /// # Errors
    /// The dense component workspace cannot be allocated.
    pub fn components(&self) -> SpiceResult<CircuitComponents> {
        let count = self
            .nodes
            .checked_add(self.devices.len())
            .ok_or_else(|| SpiceError::circuit("incidence vertex count overflow"))?;
        let mut sets = DenseSets::new(count)?;
        for (index, device) in self.devices.iter().enumerate() {
            for terminal in device.terminals() {
                sets.union(self.nodes + index, terminal.index());
            }
        }
        Ok(CircuitComponents {
            nodes: self.nodes,
            labels: sets.into_partition()?,
        })
    }
}

/// Owned structural partition. Labels are contiguous, in first-member order
/// (nodes first, then devices), and shared across the two namespaces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CircuitComponents {
    nodes: usize,
    labels: Vec<usize>,
}

impl CircuitComponents {
    /// Component labels indexed by circuit node ID.
    #[must_use = "the labels identify structural node connectivity"]
    pub fn nodes(&self) -> &[usize] {
        &self.labels[..self.nodes]
    }

    /// Component labels indexed by device ordinal.
    #[must_use = "the labels identify structural device connectivity"]
    pub fn devices(&self) -> &[usize] {
        &self.labels[self.nodes..]
    }

    /// Number of distinct components, including isolated vertices.
    #[must_use = "the count describes the structural partition"]
    pub fn count(&self) -> usize {
        self.labels.iter().copied().max().map_or(0, |n| n + 1)
    }
}

// Test-only counters at the actual shared preparation operations, not a
// synthetic estimate from point counts. Thread-local for parallel unit tests.
#[cfg(test)]
#[doc(hidden)]
pub mod preparation_metrics {
    #[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
    pub struct Counts {
        pub(crate) name_lookups: usize,
        pub(crate) bindings: usize,
        pub(crate) contexts: usize,
        pub(crate) recipe_views: usize,
        pub(crate) recipe_copies: usize,
        pub(crate) rebound_groups: usize,
        pub(crate) changed_lanes: usize,
        pub(crate) setters: usize,
        pub(crate) replacement_validations: usize,
        pub(crate) physical_validations: usize,
        pub(crate) small_signal_assemblies: usize,
        pub(crate) small_signal_device_loads: usize,
        pub(crate) truncation_visits: usize,
        pub(crate) delay_limit_visits: usize,
        pub(crate) delay_update_visits: usize,
        pub(crate) accept_notification_visits: usize,
        pub(crate) accept_validation_visits: usize,
        pub(crate) convergence_visits: usize,
    }

    thread_local! {
        static COUNTS: std::cell::Cell<Counts> = const { std::cell::Cell::new(Counts {
            name_lookups: 0, bindings: 0, contexts: 0, recipe_views: 0, recipe_copies: 0, rebound_groups: 0, changed_lanes: 0, setters: 0,
            replacement_validations: 0, physical_validations: 0, small_signal_assemblies: 0, small_signal_device_loads: 0, truncation_visits: 0, delay_limit_visits: 0, delay_update_visits: 0, accept_notification_visits: 0, accept_validation_visits: 0, convergence_visits: 0,
        }) };
    }

    pub fn record(update: impl FnOnce(&mut Counts)) {
        COUNTS.with(|cell| {
            let mut counts = cell.get();
            update(&mut counts);
            cell.set(counts);
        });
    }

    #[must_use = "the returned counters record the operations since the last reset"]
    pub fn take() -> Counts {
        COUNTS.with(|cell| cell.replace(Counts::default()))
    }
}

/// Name-to-ordinal index built during setup and retained only for the
/// lifetime of the finalized topology.
#[derive(Default)]
struct DeviceNames(BTreeMap<String, usize>);

impl DeviceNames {
    fn insert(&mut self, name: &str, index: usize) {
        self.0.entry(name.to_ascii_lowercase()).or_insert(index);
    }

    fn get(&self, name: &str) -> Option<usize> {
        let name = if name.bytes().any(|b| b.is_ascii_uppercase()) {
            Cow::Owned(name.to_ascii_lowercase())
        } else {
            Cow::Borrowed(name)
        };
        self.0.get(name.as_ref()).copied()
    }

    fn current_reference(
        &self,
        devices: &[ElaboratedDevice],
        name: &str,
    ) -> Option<(usize, Option<usize>)> {
        if let Some(index) = self.get(name) {
            return Some((index, None));
        }
        let (base, branch) = winding_reference(name)?;
        let index = self.get(base)?;
        let device = &devices[index];
        (branch < device.branch_currents()
            && device.branch_quantity(branch) == super::BranchQuantity::WindingCurrent(branch))
        .then_some((index, Some(branch)))
    }
}

/// Elaborated provenance of a device, kept as one record rather than three
/// independently extended lists. Its ordinal indexes the device slice.
#[derive(Debug, Default, PartialEq, Eq)]
struct DeviceOrigin {
    /// The parsed model name (lowercase), or C's default model.
    model: Option<String>,
    /// Nodes this device creates in its `DEVsetup`, in creation order.
    internal_nodes: Vec<NodeId>,
    /// The URC setup which generated this device and its model.
    generated_by: Option<usize>,
    /// Source-level passive-network membership, independent of URC setup ordering.
    prepared_network: Option<PreparedNetworkRole>,
    /// The resolved occurrence-level choice is immutable with its network.
    conditional_network_selection: Option<super::passive_network::ConditionalNetworkSelection>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PreparedNetworkRole {
    StoragePrimary,
    Member,
}

/// One elaborated device together with its setup provenance.
#[derive(Debug)]
pub struct ElaboratedDevice {
    device: Box<dyn Device>,
    origin: DeviceOrigin,
}

impl std::ops::Deref for ElaboratedDevice {
    type Target = dyn Device;
    fn deref(&self) -> &Self::Target {
        self.device.as_ref()
    }
}

impl AsRef<dyn Device> for ElaboratedDevice {
    fn as_ref(&self) -> &(dyn Device + 'static) {
        self.device.as_ref()
    }
}

/// Elaborated devices and finalized bindings have separate lifecycles.
///
/// Bindings are inaccessible until finalization publishes a layout.
#[derive(Default)]
pub struct Circuit {
    native_task_started: std::cell::Cell<bool>,
    nodes: NodeTable,
    devices: Vec<ElaboratedDevice>,
    absent_storage: super::passive_network::AbsentStorage,
    bindings: TopologyBindings,
    mutual_limits: MutualLimits,
    elaboration_limits: ElaborationLimits,
    binned_deck: Option<Arc<BinnedDeck>>,
    prepared_node_initializations:
        BTreeMap<NodeId, crate::devices::passive_bias::NodeInitialization>,
    prepared_initialization_analyses: Option<BTreeSet<(crate::primitives::AnalysisKind, bool)>>,
    pub(super) runtime: CircuitRuntime,
}

/// Setup-only numbering and topology.
///
/// The identity is published only after every validation and allocation succeeds.
#[derive(Default)]
struct TopologyBindings {
    unknowns: MnaUnknowns,
    names: DeviceNames,
    order: Vec<usize>,
    lifecycle: LifecycleBindings,
    branch_rows: Vec<std::ops::Range<usize>>,
    convergence_kinds: Vec<crate::devices::ConvergenceKind>,
    private_storage_rows: Vec<(usize, usize)>,
    regularization_nodes: Option<Vec<usize>>,
    reported_currents: Vec<super::passive_network::BoundCurrentReport>,
    current_controls: std::collections::BTreeMap<usize, usize>,
    control_rows: Vec<Vec<usize>>,
    state_rows: Arc<[std::ops::Range<usize>]>,
    state_len: usize,
    stochastic_sources: Vec<usize>,
    prepared_devices: Vec<usize>,
    native_devices: Vec<usize>,
    native_bsim3_v32: Vec<usize>,
    context_devices: Vec<usize>,
    derived_storage_shunts: Vec<(usize, usize)>,
    native_mixed: Option<crate::analysis::digital::NativeTopology>,
    mutual: MutualBinding,
    identity: Option<TopologyId>,
}

pub(crate) struct TruncationSlot {
    pub(crate) base: usize,
    pub(crate) explicit_derivative: bool,
    pub(crate) derived: bool,
}

pub(crate) struct TruncationBinding {
    pub(crate) index: usize,
    pub(crate) rows: std::ops::Range<usize>,
    pub(crate) slots: Vec<TruncationSlot>,
    pub(crate) timestep: bool,
}

/// Sparse immutable device ordinals for the active lifecycle hooks. Load
/// order and insertion order differ and are intentionally retained separately.
#[derive(Default)]
struct LifecycleBindings {
    convergence: Vec<usize>,
    accept_validators: Vec<usize>,
    accept_notifiers: Vec<usize>,
    delays: Vec<usize>,
    delay_load_order: Vec<usize>,
    delay_layout: DelayLayout,
    truncation: Vec<TruncationBinding>,
}

impl LifecycleBindings {
    fn new(
        devices: &[ElaboratedDevice],
        order: &[usize],
        state_rows: &[std::ops::Range<usize>],
    ) -> Self {
        let mut result = Self::default();
        for (index, device) in devices.iter().enumerate() {
            if device.accept_validator().is_some() {
                result.accept_validators.push(index);
            }
            if device.accept_notifier().is_some() {
                result.accept_notifiers.push(index);
            }
            if device.delay_line().is_some() {
                result.delays.push(index);
            }
        }
        result.truncation = devices
            .iter()
            .enumerate()
            .filter_map(|(index, device)| {
                let rows = state_rows[index].clone();
                let storage = device.initial_expression_storage();
                let slots: Vec<_> = device
                    .truncation_slots()
                    .into_iter()
                    .map(|slot| TruncationSlot {
                        base: rows.start + slot,
                        explicit_derivative: storage
                            .as_ref()
                            .is_some_and(|storage| storage.slot == slot),
                        derived: storage.as_ref().is_some_and(|storage| {
                            storage.slot == slot
                                && storage.policy == crate::devices::InitialStoragePolicy::Derived
                        }),
                    })
                    .collect();
                let timestep = !rows.is_empty() && device.timestep_control().is_some();
                (!slots.is_empty() || timestep).then_some(TruncationBinding {
                    index,
                    rows,
                    slots,
                    timestep,
                })
            })
            .collect();
        result.delay_layout = DelayLayout::new(devices.len(), &result.delays);
        for &index in order {
            if devices[index].convergence_hook().is_some() {
                result.convergence.push(index);
            }
            if devices[index].delay_line().is_some() {
                result.delay_load_order.push(index);
            }
        }
        result
    }
}

/// Independently validated numeric candidate sites, in netlist setter order.
/// A worker owns these values without changing the `Copy` `ModelContext` or the
/// original immutable device recipes.
#[derive(Debug, Clone, Copy)]
pub(crate) enum CandidateNumericOverride {
    Resistor(ResistorOverride),
    Instance(InstanceOverride),
}

impl CandidateNumericOverride {
    const fn device(self) -> usize {
        match self {
            Self::Resistor(target) => target.device(),
            Self::Instance(target) => target.device(),
        }
    }

    fn same_recipe(self, other: Self) -> bool {
        match (self, other) {
            (Self::Resistor(a), Self::Resistor(b)) => {
                a.topology() == b.topology()
                    && a.device() == b.device()
                    && a.supplied().to_bits() == b.supplied().to_bits()
            }
            (Self::Instance(a), Self::Instance(b)) => {
                a.topology() == b.topology()
                    && a.device() == b.device()
                    && a.parameter() == b.parameter()
                    && a.value().to_bits() == b.value().to_bits()
            }
            _ => false,
        }
    }
}

/// Analysis state and caches, never a source of topology truth.
#[derive(Default)]
pub(super) struct CircuitRuntime {
    pub(super) observations: crate::devices::observe::ObservationPlan,
    initial_revision: std::cell::RefCell<Arc<()>>,
    pattern: std::cell::RefCell<Option<Arc<crate::maths::Pattern>>>,
    carried_state: std::cell::RefCell<Option<StateSnapshot>>,
    continuation_diagonal: std::cell::Cell<Real>,
    completed: Vec<crate::primitives::AnalysisKind>,
    last_digital_stats: Option<crate::analysis::digital::Stats>,
    final_transient: std::cell::RefCell<Option<StateSnapshot>>,
    unknown_names: std::cell::RefCell<Option<crate::maths::UnknownNames>>,
    fixed_stamps: std::cell::RefCell<crate::maths::FixedStamps>,
    mutual_evaluation: std::cell::RefCell<Option<MutualEvaluation>>,
    // At most one idle physical preparation; live runs exclusively lease
    // it and never share mutable tiles with another live run.
    prepared_idle: std::cell::RefCell<Option<PreparedPoint>>,
    candidate_overrides: Vec<CandidateNumericOverride>,
    control_overrides: Vec<CandidateNumericOverride>,
}

/// A process-local, never recycled identity for a validated topology.
///
/// It fits in `Copy` analysis requests; exhaustion is an explicit error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TopologyId(std::num::NonZeroU64);

impl TopologyId {
    fn allocate() -> SpiceResult<Self> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT: AtomicU64 = AtomicU64::new(1);
        let mut id = NEXT.load(Ordering::Relaxed);
        loop {
            let next = id
                .checked_add(1)
                .ok_or_else(|| SpiceError::circuit("topology identity space exhausted"))?;
            match NEXT.compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed) {
                Ok(_) => {
                    return std::num::NonZeroU64::new(id)
                        .map(Self)
                        .ok_or_else(|| SpiceError::circuit("invalid zero topology identity"));
                }
                Err(observed) => id = observed,
            }
        }
    }
}

/// One inductor pair coupled by a K device, by device ordinal.
#[derive(Debug, Clone, Copy, PartialEq)]
struct MutualPair {
    /// The K device.
    coupling: usize,
    first: usize,
    second: usize,
}

/// The resolved K couplings of a circuit.
#[derive(Debug, Clone, Default)]
struct MutualBinding {
    pairs: Vec<MutualPair>,
    groups: Vec<CoupledGroup>,
    degrees: BTreeMap<usize, usize>,
    setup_rows: BTreeMap<usize, Vec<(usize, usize)>>,
}

/// The actual physical input values used for a verified coupling load.
/// Cache by bit pattern, not by analysis/temperature guesses, so any
/// contextual device or setter can invalidate it without special rules.
#[derive(Debug, Clone)]
struct MutualEvaluation {
    values: BTreeMap<usize, InductanceValue>,
    mutuals: Vec<Real>,
    terms: PreparedMutualTerms,
}

impl MutualEvaluation {
    fn matches(&self, values: &BTreeMap<usize, InductanceValue>, mutuals: &[Real]) -> bool {
        fn bits(value: &InductanceValue) -> ([u64; 3], Option<u64>) {
            (
                [
                    value.effective.to_bits(),
                    value.coupling_base.to_bits(),
                    value.initial.to_bits(),
                ],
                value.exact_startup.map(Real::to_bits),
            )
        }
        self.values.len() == values.len()
            && self
                .values
                .iter()
                .zip(values)
                .all(|((a, x), (b, y))| a == b && bits(x) == bits(y))
            && self.mutuals.len() == mutuals.len()
            && self
                .mutuals
                .iter()
                .zip(mutuals)
                .all(|(x, y)| x.to_bits() == y.to_bits())
    }
}

/// No allocation for the ordinary uncoupled circuit. A checked coupled
/// circuit shares its complete stamp input across successive loads.
#[derive(Debug, Clone, Default)]
pub(super) struct PreparedMutualTerms(Option<Arc<[Vec<MutualTerm>]>>);

impl std::ops::Deref for PreparedMutualTerms {
    type Target = [Vec<MutualTerm>];

    fn deref(&self) -> &Self::Target {
        self.0.as_deref().unwrap_or(&[])
    }
}

/// Analysis-owned effective device preparation.
///
/// The circuit is borrowed immutably for the run, so no topology edit can invalidate a live view.
/// Only the most recent exact model context is retained. Observation scratch
/// retains capacity, not accepted or previous trial state. Transient attempts
/// borrow their accepted history and reuse this run's LTRA scratch allocation;
/// the prepared inputs themselves remain local to a single attempt.
pub struct PreparedRun<'a> {
    circuit: &'a Circuit,
    point: std::cell::RefCell<Option<PreparedPoint>>,
    ltra: std::cell::RefCell<LtraWorkspace>,
    pub(super) observation_work:
        std::cell::RefCell<Option<crate::devices::observe::ObservationWorkspace>>,
}

impl Drop for PreparedRun<'_> {
    fn drop(&mut self) {
        if let Some(point) = self.point.get_mut().take()
            && (!self.circuit.bindings.prepared_devices.is_empty()
                || !self.circuit.bindings.context_devices.is_empty()
                || !self.circuit.bindings.native_devices.is_empty()
                || !point.targets.is_empty()
                || !self.circuit.bindings.derived_storage_shunts.is_empty())
        {
            self.circuit.runtime.prepared_idle.replace(Some(point));
        }
    }
}

/// One transient proposal, binding exact time, physical context and immutable
/// accepted history for repeated Newton loads and isolated observations.
/// Exclusive scratch ownership prevents another proposal from reusing it.
pub(crate) struct PreparedTransient<'a> {
    pub(super) run: &'a PreparedRun<'a>,
    history: &'a StateHistory,
    context: &'a ModelContext,
    coefficients: &'a Coefficients,
    time: Real,
    forcing: Forcing,
    pub(super) workspace: std::cell::RefMut<'a, LtraWorkspace>,
}

impl Drop for PreparedTransient<'_> {
    fn drop(&mut self) {
        self.workspace.finish();
    }
}

impl<'a> PreparedTransient<'a> {
    pub(crate) const fn time(&self) -> Real {
        self.time
    }

    pub(crate) const fn run(&self) -> &'a PreparedRun<'a> {
        self.run
    }

    pub(crate) const fn coefficients(&self) -> &'a Coefficients {
        self.coefficients
    }

    pub(crate) const fn history(&self) -> &'a StateHistory {
        self.history
    }

    pub(crate) const fn context(&self) -> &'a ModelContext {
        self.context
    }

    /// A request can vary the Newton solution but never the accepted history
    /// or model/time parameters that determine a prepared delay input.
    pub(super) const fn request<'s>(&self, solution: &'s Vector) -> LoadRequest<'s>
    where
        'a: 's,
    {
        LoadRequest {
            mode: AnalysisMode::Transient {
                time: self.time,
                dt: self.coefficients.dt(),
            },
            solution,
            model_context: self.context,
            integration: Some(self.coefficients),
            history: self.history,
            forcing: Some(self.forcing),
        }
    }

    pub(crate) fn load(
        &mut self,
        solution: &Vector,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        trial: &mut TrialState,
    ) -> SpiceResult<()> {
        let request = self.request(solution);
        self.workspace.work.newton_loads += 1;
        self.run.circuit.load_prepared(
            self.run,
            &request,
            matrix,
            rhs,
            trial,
            Some(&mut self.workspace),
        )
    }
}

pub(super) struct PreparedPoint {
    context: ModelContext,
    context_valid: bool,
    dependencies: PreparationDependencies,
    targets: Vec<CandidateNumericOverride>,
    replacements: Vec<(usize, Box<dyn Device>)>,
    overlay: Vec<Option<std::num::NonZeroUsize>>,
    convergence: Option<Vec<usize>>,
    mutual: std::cell::OnceCell<PreparedMutualTerms>,
    prepared_batches: std::cell::RefCell<crate::devices::prepared_model::batch::Plan>,
    pub(super) native_batches: super::osdi::batch::Plan,
}

/// Staged replacements own only changed recipes. Retained ordinals borrow the
/// previous point until the physical transaction commits, then move ownership.
#[derive(Default)]
struct StagedOverlay {
    targets: Vec<CandidateNumericOverride>,
    devices: Vec<(usize, Box<dyn Device>)>,
    retained: Vec<usize>,
}

impl StagedOverlay {
    fn device<'a>(
        &'a self,
        circuit: &'a Circuit,
        previous: Option<&'a PreparedPoint>,
        ordinal: usize,
    ) -> &'a dyn Device {
        if let Some(previous) = previous
            && self.retained.binary_search(&ordinal).is_ok()
        {
            previous.device(circuit, ordinal)
        } else {
            effective_device(circuit, &self.devices, ordinal)
        }
    }
}

fn effective_device<'a>(
    circuit: &'a Circuit,
    replacements: &'a [(usize, Box<dyn Device>)],
    ordinal: usize,
) -> &'a dyn Device {
    replacements
        .binary_search_by_key(&ordinal, |(index, _)| *index)
        .map_or_else(
            |_| circuit.devices[ordinal].as_ref(),
            |index| replacements[index].1.as_ref(),
        )
}

impl PreparedPoint {
    pub(super) fn device<'a>(&'a self, circuit: &'a Circuit, ordinal: usize) -> &'a dyn Device {
        self.overlay.get(ordinal).copied().flatten().map_or_else(
            || circuit.devices[ordinal].as_ref(),
            |slot| self.replacements[slot.get() - 1].1.as_ref(),
        )
    }

    fn has_target(&self, ordinal: usize) -> bool {
        self.targets
            .binary_search_by_key(&ordinal, |target| target.device())
            .is_ok()
    }

    fn recipe_context_matches(
        &self,
        circuit: &Circuit,
        context: &ModelContext,
        ordinal: usize,
    ) -> bool {
        self.context_valid
            && self.context.same_preparation(
                context,
                circuit.devices[ordinal]
                    .preparation_dependencies()
                    .union(self.device(circuit, ordinal).preparation_dependencies()),
            )
    }

    fn batches(
        &self,
    ) -> SpiceResult<std::cell::RefMut<'_, crate::devices::prepared_model::batch::Plan>> {
        self.prepared_batches
            .try_borrow_mut()
            .map_err(|_| SpiceError::circuit("prepared batch plan already active"))
    }

    pub(super) fn mutual(&self, circuit: &Circuit) -> SpiceResult<PreparedMutualTerms> {
        if let Some(terms) = self.mutual.get() {
            return Ok(terms.clone());
        }
        let terms = circuit.mutual_terms_with_replacements(&self.context, &self.replacements)?;
        Ok(self.mutual.get_or_init(|| terms).clone())
    }
}

/// Contiguous invariant blocks retain unfolded stamps. Dependent devices
/// occupy their original positions between blocks, including shared rows.
pub(crate) struct SpectralLoadPlan {
    segments: Vec<SpectralLoadSegment>,
}

struct SpectralLoadSegment {
    ordinals: Vec<usize>,
    invariant: Option<crate::devices::linear::LinearSystem>,
}

/// Destination and optional statement provenance for a single linearization.
struct BiasLinearizedOutput<'a> {
    system: &'a mut crate::devices::linear::LinearSystem,
    pole_zero_setups: u32,
    ranges: Option<&'a mut Vec<PoleZeroRange>>,
}

struct BiasLinearizedLoad<'a> {
    circuit: &'a Circuit,
    point: &'a PreparedPoint,
    context: &'a ModelContext,
    bias: &'a Vector,
    state: Option<&'a [Real]>,
    mutual: PreparedMutualTerms,
    batches: std::cell::RefMut<'a, crate::devices::prepared_model::batch::Plan>,
}

impl BiasLinearizedLoad<'_> {
    fn prepare_native(&self) -> SpiceResult<()> {
        self.point.native_batches.evaluate(|index| {
            let device = super::osdi::batch::native(self.point.device(self.circuit, index))
                .ok_or_else(|| SpiceError::circuit("native OSDI batch device changed"))?;
            let states = self
                .state
                .and_then(|state| state.get(self.circuit.bindings.state_rows[index].clone()));
            device.prepare_bias(
                self.context,
                states,
                super::osdi::NativeAnalysis::Ac,
                |node| {
                    self.circuit
                        .bindings
                        .unknowns
                        .node_row(node)
                        .and_then(|row| self.bias.get(row))
                        .unwrap_or(0.)
                },
            )
        })
    }

    fn stamp(
        &mut self,
        index: usize,
        system: &mut crate::devices::linear::LinearSystem,
        pole_zero_setups: u32,
        statements: Option<&mut Vec<crate::maths::pencil::PencilTerm>>,
    ) -> SpiceResult<()> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.small_signal_device_loads += 1);
        let circuit = self.circuit;
        let device = self.point.device(circuit, index);
        let range = &circuit.bindings.branch_rows[index];
        let mut linear = crate::devices::linear::LinearContext {
            model_context: self.context,
            system,
            unknowns: &circuit.bindings.unknowns,
            branch: (!range.is_empty()).then_some(range.start),
            controls: circuit.controls(index)?,
            mutual: self.mutual.get(index).map_or(&[], Vec::as_slice),
            states: self
                .state
                .map(|state| {
                    state
                        .get(circuit.bindings.state_rows[index].clone())
                        .ok_or_else(|| SpiceError::circuit("bias state is too short"))
                })
                .transpose()?,
            pole_zero_statements: statements,
            pole_zero_setups,
        };
        if let Some(native) = super::osdi::batch::native(device) {
            native.stamp_ac_evaluated(&mut linear)
        } else if let Some(output) = self.batches.point(index, self.bias, |_, _| Ok(()))? {
            device.assemble_prepared(&mut linear, &output.point)
        } else if pole_zero_setups > 0 {
            device.assemble_pole_zero(&mut linear, self.bias)
        } else {
            device.assemble_small_signal(&mut linear, self.bias)
        }
    }
}

impl<'a> PreparedRun<'a> {
    /// The finalized circuit borrowed by this analysis.
    #[must_use = "the borrowed circuit provides the topology associated with this prepared run"]
    pub const fn circuit(&self) -> &'a Circuit {
        self.circuit
    }

    pub(super) fn point(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<std::cell::Ref<'_, PreparedPoint>> {
        let current = self
            .point
            .try_borrow()
            .map_err(|_| SpiceError::circuit("prepared candidate transaction already active"))?;
        if let Ok(point) = std::cell::Ref::filter_map(current, |current| {
            current.as_ref().filter(|point| {
                point.context_valid
                    && point
                        .context
                        .same_preparation(context, PreparationDependencies::ALL)
            })
        }) {
            return Ok(point);
        }
        // Validate once on a context transition. Do not discard a valid
        // preparation on error (including a foreign override).
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        if !self.reuse_preparation(context)? {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.contexts += 1);
            let staged = self
                .circuit
                .replacements(context, self.point.borrow().as_ref())?;
            self.install_point(context, staged, std::cell::OnceCell::new())?;
        }
        std::cell::Ref::filter_map(self.point.borrow(), Option::as_ref)
            .map_err(|_| SpiceError::circuit("missing prepared model context"))
    }

    // The full context still changes even if the physical recipe does not.
    // Validate before entering this method; rejected input must not publish
    // either a new context or a partially updated physical candidate.
    fn reuse_preparation(&self, context: &ModelContext) -> SpiceResult<bool> {
        let mut current = self
            .point
            .try_borrow_mut()
            .map_err(|_| SpiceError::circuit("prepared candidate is borrowed"))?;
        let Some(point) = current.as_mut().filter(|point| {
            point.context_valid && point.context.same_preparation(context, point.dependencies)
        }) else {
            return Ok(false);
        };
        point.context = *context;
        Ok(true)
    }

    fn preparation_dependencies(
        &self,
        replacements: &[(usize, Box<dyn Device>)],
    ) -> PreparationDependencies {
        let circuit = self.circuit;
        let bindings = &circuit.bindings;
        // A setter can change the concrete type. Include its original and
        // effective dependencies, as well as native recipes without overlays.
        bindings
            .context_devices
            .iter()
            .copied()
            .chain(bindings.prepared_devices.iter().copied())
            .chain(bindings.native_devices.iter().copied())
            .chain(bindings.mutual.degrees.keys().copied())
            .chain(
                bindings
                    .derived_storage_shunts
                    .iter()
                    .map(|&(_, primary)| primary),
            )
            .chain(replacements.iter().map(|(index, _)| *index))
            .fold(PreparationDependencies::OVERRIDE_SLOTS, |inputs, index| {
                inputs
                    .union(circuit.devices[index].preparation_dependencies())
                    .union(
                        effective_device(circuit, replacements, index).preparation_dependencies(),
                    )
            })
    }

    fn install_point(
        &self,
        context: &ModelContext,
        staged: StagedOverlay,
        mutual: std::cell::OnceCell<PreparedMutualTerms>,
    ) -> SpiceResult<()> {
        let StagedOverlay {
            targets,
            devices: mut replacements,
            retained: staged_retained,
        } = staged;
        let mut current = self
            .point
            .try_borrow_mut()
            .map_err(|_| SpiceError::circuit("prepared candidate is borrowed"))?;
        let retained = self.prepare_instances(
            context,
            &mut replacements,
            current.as_ref(),
            &staged_retained,
        )?;
        reserve(&mut replacements, retained.len(), None)?;
        // Reserve before rebinding prepared tiles: a failed allocation
        // must not discard the previously valid point. Retain the storage
        // across context transitions and clear only formerly replaced ordinals.
        let mut fresh_overlay = Vec::new();
        if !replacements.is_empty() || !retained.is_empty() {
            let slots = current
                .as_mut()
                .map_or(&mut fresh_overlay, |point| &mut point.overlay);
            let additional = self.circuit.devices.len().saturating_sub(slots.len());
            reserve(slots, additional, None)?;
        }
        let prepared_batches = {
            if let Some(previous) = current.as_ref() {
                let mut plan = previous.batches()?;
                plan.rebind(
                    |index| {
                        if retained.binary_search(&index).is_ok() {
                            previous.device(self.circuit, index)
                        } else {
                            effective_device(self.circuit, &replacements, index)
                        }
                    },
                    |index| retained.binary_search(&index).is_ok(),
                    &self.circuit.bindings.unknowns,
                )?;
                std::mem::take(&mut *plan)
            } else {
                crate::devices::prepared_model::batch::Plan::new(
                    self.circuit.devices.len(),
                    &self.circuit.bindings.unknowns,
                    self.circuit
                        .bindings
                        .prepared_devices
                        .iter()
                        .copied()
                        .map(|index| (index, effective_device(self.circuit, &replacements, index))),
                )?
            }
        };
        let mut overlay = if let Some(previous) = current.as_mut() {
            let mut slots = std::mem::take(&mut previous.overlay);
            for (ordinal, _) in &previous.replacements {
                slots[*ordinal] = None;
            }
            slots
        } else {
            fresh_overlay
        };
        // Ownership moves only after every physical tile transaction succeeds.
        // On error the previous views, buffers, and physical data remain live.
        if let Some(previous) = current.as_mut() {
            replacements.extend(
                std::mem::take(&mut previous.replacements)
                    .into_iter()
                    .filter(|(index, _)| retained.binary_search(index).is_ok()),
            );
            replacements.sort_unstable_by_key(|(index, _)| *index);
        }
        let convergence = self.replacement_convergence(&replacements);
        if replacements.is_empty() {
            overlay.clear();
        } else {
            overlay.resize(self.circuit.devices.len(), None);
            for (slot, (ordinal, _)) in replacements.iter().enumerate() {
                overlay[*ordinal] = std::num::NonZeroUsize::new(slot + 1);
            }
        }
        let native_batches = self.native_batch_plan(&replacements, &retained, current.as_mut());
        let dependencies = self.preparation_dependencies(&replacements);
        *current = Some(PreparedPoint {
            context: *context,
            context_valid: true,
            dependencies,
            targets,
            replacements,
            overlay,
            convergence,
            mutual,
            prepared_batches: std::cell::RefCell::new(prepared_batches),
            native_batches,
        });
        Ok(())
    }

    fn native_batch_plan(
        &self,
        replacements: &[(usize, Box<dyn Device>)],
        retained: &[usize],
        previous: Option<&mut PreparedPoint>,
    ) -> super::osdi::batch::Plan {
        let native = &self.circuit.bindings.native_devices;
        if let Some(previous) = previous
            && native
                .iter()
                .all(|index| retained.binary_search(index).is_ok())
        {
            return std::mem::take(&mut previous.native_batches);
        }
        super::osdi::batch::Plan::new(
            native
                .iter()
                .copied()
                .map(|index| (index, effective_device(self.circuit, replacements, index))),
        )
    }

    fn prepare_osdi_sessions(
        &self,
        context: &ModelContext,
        replacements: &mut Vec<(usize, Box<dyn Device>)>,
        previous: Option<&PreparedPoint>,
        staged_retained: &[usize],
    ) -> SpiceResult<Vec<usize>> {
        let native = &self.circuit.bindings.native_devices;
        if native.is_empty() {
            return Ok(Vec::new());
        }
        for index in native {
            if replacements
                .binary_search_by_key(index, |(ordinal, _)| *ordinal)
                .is_ok()
                || staged_retained.binary_search(index).is_ok()
            {
                return Err(SpiceError::circuit(
                    "native OSDI replacement requires explicit preparation",
                ));
            }
        }
        let staged = super::osdi::batch::Plan::prepare_run(
            native
                .iter()
                .copied()
                .map(|index| (index, self.circuit.devices[index].as_ref())),
            |index| previous.map(|point| point.device(self.circuit, index)),
            context,
        )?;
        if !staged.replacements.is_empty() {
            replacements.extend(staged.replacements);
            replacements.sort_unstable_by_key(|(index, _)| *index);
        }
        Ok(staged.retained)
    }

    fn replacement_convergence(
        &self,
        replacements: &[(usize, Box<dyn Device>)],
    ) -> Option<Vec<usize>> {
        replacements
            .iter()
            .any(|(index, device)| {
                device.convergence_hook().is_some()
                    != self.circuit.devices[*index].convergence_hook().is_some()
            })
            .then(|| {
                self.circuit
                    .load_order()
                    .filter(|&index| {
                        effective_device(self.circuit, replacements, index)
                            .convergence_hook()
                            .is_some()
                    })
                    .collect()
            })
    }

    fn prepare_context_devices(
        &self,
        context: &ModelContext,
        replacements: &mut Vec<(usize, Box<dyn Device>)>,
        previous: Option<&PreparedPoint>,
        staged_retained: &[usize],
    ) -> SpiceResult<Vec<usize>> {
        // Context-only native storage models are independent of the
        // physical tile ownership contract. Append new entries instead of
        // shifting a sorted vector for every device.
        let original = replacements.len();
        let mut retained = Vec::new();
        for &index in &self.circuit.bindings.context_devices {
            if staged_retained.binary_search(&index).is_ok() {
                continue;
            }
            if let Ok(slot) =
                replacements[..original].binary_search_by_key(&index, |(ordinal, _)| *ordinal)
            {
                if let Some(device) = replacements[slot].1.reprepare_context(context)? {
                    replacements[slot].1 = device;
                }
            } else {
                if let Some(previous) = previous
                    && !previous.has_target(index)
                    && self.circuit.devices[index].prepared_batch_key().is_none()
                    && previous.recipe_context_matches(self.circuit, context, index)
                {
                    if previous.overlay.get(index).is_some_and(Option::is_some) {
                        retained.push(index);
                    }
                    continue;
                }
                if let Some(device) = self.circuit.devices[index].reprepare_context(context)? {
                    replacements.push((index, device));
                }
            }
        }
        replacements.sort_unstable_by_key(|(index, _)| *index);
        Ok(retained)
    }

    fn prepare_instances(
        &self,
        context: &ModelContext,
        replacements: &mut Vec<(usize, Box<dyn Device>)>,
        previous: Option<&PreparedPoint>,
        staged_retained: &[usize],
    ) -> SpiceResult<Vec<usize>> {
        let mut native_retained =
            self.prepare_context_devices(context, replacements, previous, staged_retained)?;
        let osdi_retained =
            self.prepare_osdi_sessions(context, replacements, previous, staged_retained)?;
        native_retained.extend(osdi_retained);
        let original = replacements.len();
        let mut retained = Vec::new();
        let mut regroup = false;
        for &index in &self.circuit.bindings.prepared_devices {
            if staged_retained.binary_search(&index).is_ok() {
                retained.push(index);
                continue;
            }
            let prior = previous.map(|point| point.device(self.circuit, index));
            let slot =
                replacements[..original].binary_search_by_key(&index, |(ordinal, _)| *ordinal);
            let recipe = slot.map_or_else(
                |_| self.circuit.devices[index].as_ref(),
                |slot| replacements[slot].1.as_ref(),
            );
            if let Some(prior) = prior
                && previous
                    .is_some_and(|point| point.overlay.get(index).is_some_and(Option::is_some))
                && recipe.matches_prepared_run_instance(context, prior)
            {
                retained.push(index);
                continue;
            }
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.recipe_views += 1);
            regroup |=
                self.bind_prepared_view(context, replacements, index, slot.ok(), prior, None)?;
        }
        replacements.sort_unstable_by_key(|(index, _)| *index);
        retained.sort_unstable();
        if regroup {
            // A different artifact changes tile membership. Existing lane
            // views cannot be transferred into a different physical owner.
            let original = replacements.len();
            for index in std::mem::take(&mut retained) {
                #[cfg(test)]
                preparation_metrics::record(|counts| counts.recipe_views += 1);
                let prior = previous.map(|point| point.device(self.circuit, index));
                let slot = replacements[..original]
                    .binary_search_by_key(&index, |(ordinal, _)| *ordinal)
                    .ok();
                let recipe = if staged_retained.binary_search(&index).is_ok() {
                    Some(prior.ok_or_else(|| SpiceError::circuit("missing retained recipe"))?)
                } else {
                    None
                };
                self.bind_prepared_view(context, replacements, index, slot, prior, recipe)?;
            }
            replacements.sort_unstable_by_key(|(index, _)| *index);
        } else {
            // An overridden recipe may match the existing view exactly.
            // Discard the temporary recipe, retaining the already bound view.
            replacements.retain(|(index, _)| retained.binary_search(index).is_err());
        }
        // Native setter groups do not belong to physical tiles and survive
        // even when a prepared artifact changes membership.
        retained.extend(
            staged_retained
                .iter()
                .copied()
                .filter(|&index| self.circuit.devices[index].prepared_batch_key().is_none()),
        );
        retained.append(&mut native_retained);
        retained.sort_unstable();
        Ok(retained)
    }

    // A changed setter already owns a fresh recipe. Bind it directly instead
    // of allocating a second copy of its name, rows, values and scratch.
    fn bind_prepared_view(
        &self,
        context: &ModelContext,
        replacements: &mut Vec<(usize, Box<dyn Device>)>,
        index: usize,
        slot: Option<usize>,
        previous: Option<&dyn Device>,
        retained_recipe: Option<&dyn Device>,
    ) -> SpiceResult<bool> {
        let baseline = self.circuit.devices[index].as_ref();
        let key = if let Some(slot) = slot {
            let device = &mut replacements[slot].1;
            device.bind_prepared_recipe(context, baseline, previous)?;
            device.prepared_batch_key()
        } else {
            let mut device = retained_recipe
                .unwrap_or(baseline)
                .clone_prepared_recipe()?;
            device.bind_prepared_recipe(context, baseline, previous)?;
            let key = device.prepared_batch_key();
            replacements.push((index, device));
            key
        };
        Ok(previous.is_some_and(|old| old.prepared_batch_key() != key))
    }

    /// Begin a proposal without eagerly evaluating devices: preserve load-order
    /// errors and avoid allocating convolution weights for non-LTRA devices.
    pub(crate) fn transient_attempt<'s>(
        &'s self,
        history: &'s StateHistory,
        context: &'s ModelContext,
        time: Real,
        coefficients: &'s Coefficients,
        forcing: Forcing,
    ) -> SpiceResult<PreparedTransient<'s>> {
        let mut workspace = self
            .ltra
            .try_borrow_mut()
            .map_err(|_| SpiceError::circuit("a transient proposal is already active"))?;
        workspace.begin();
        Ok(PreparedTransient {
            run: self,
            history,
            context,
            coefficients,
            time,
            forcing,
            workspace,
        })
    }

    pub(crate) fn ltra_work(&self) -> LtraWork {
        self.ltra.borrow().work
    }

    /// Validate the ordered overrides at a physical point without stamping.
    /// # Errors
    /// Invalid model context, foreign targets, conflicting setters, or device physics.
    pub fn validate_context(&self, context: &ModelContext) -> SpiceResult<()> {
        self.point(context).map(|_| ())
    }

    /// Validate effective device inputs for DC, independently of any bias.
    /// The prepared replacement view and mutual-term validation are exactly
    /// those used by the real load; AC-only laws are not evaluated.
    /// # Errors
    /// Invalid context, replacement, contextual device input or mutual coupling.
    pub fn validate_dc_inputs(&self, context: &ModelContext) -> SpiceResult<()> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.physical_validations += 1);
        let point = self.point(context)?;
        point.mutual(self.circuit)?;
        let inputs = Self::dc_device_context(context);
        for index in self.circuit.load_order() {
            point
                .device(self.circuit, index)
                .validate_dc_inputs(&inputs)?;
        }
        Ok(())
    }

    /// Validate replaced devices after confirming the unchanged recipes at
    /// the same scalar context. General setters can change mutual coupling;
    /// independent resistance/source replacements cannot.
    pub(crate) fn validate_dc_replacements(
        &self,
        context: &ModelContext,
        coupling_may_change: bool,
    ) -> SpiceResult<()> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.replacement_validations += 1);
        let point = self.point(context)?;
        if coupling_may_change {
            point.mutual(self.circuit)?;
        }
        let inputs = Self::dc_device_context(context);
        for (_, device) in &point.replacements {
            device.validate_dc_inputs(&inputs)?;
        }
        Ok(())
    }

    // Each effective recipe already incorporates its own setters. A device's
    // pure input check deliberately sees shared scalar inputs, not the other
    // devices' override tables, just as its real DC load does.
    const fn dc_device_context(context: &ModelContext) -> ModelContext {
        ModelContext {
            resistor_overrides: [None; crate::devices::MAX_RESISTOR_OVERRIDES],
            instance_overrides: [None; crate::devices::MAX_INSTANCE_OVERRIDES],
            ..*context
        }
    }

    /// Load a disposable trial using this run's prepared effective devices.
    /// # Errors
    /// As [`Circuit::load`]; a changed context is revalidated before use.
    pub fn load(
        &self,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        trial: &mut TrialState,
    ) -> SpiceResult<()> {
        self.circuit
            .load_prepared(self, request, matrix, rhs, trial, None)
    }

    /// Check convergence using the same effective devices as the load.
    /// # Errors
    /// As [`Circuit::convergence_test`].
    pub fn convergence_test(&self, request: &ConvergenceRequest<'_>) -> SpiceResult<bool> {
        self.circuit.convergence_prepared(self, request)
    }

    /// Record persistent MODEINITSMSIG slots using the effective devices.
    /// # Errors
    /// As [`Circuit::record_small_signal_state`].
    pub fn record_small_signal_state(
        &self,
        context: &ModelContext,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.circuit
            .record_small_signal_state_prepared(self, context, bias)
    }

    /// Build independent physical small-signal state at a sampled orbit
    /// point, without publishing any carried analysis state.
    pub(crate) fn independent_small_signal_snapshot(
        &self,
        context: &ModelContext,
        bias: &Vector,
        values: &[Real],
    ) -> SpiceResult<StateSnapshot> {
        let mut state = values.to_vec();
        self.circuit
            .small_signal_slots(self, context, bias, &mut state)?;
        self.circuit.bind_state(state)
    }

    /// Assemble the small-signal system with this run's effective devices.
    /// # Errors
    /// As [`Circuit::small_signal_system_at`].
    pub fn small_signal_system_at(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.circuit
            .bias_linearized_system(self, context, bias, state, 0, None)
    }

    /// Reassemble after a changed bias, retaining the complete operator and
    /// source arenas. The nonlinear load itself must run at every new bias.
    pub(crate) fn refresh_small_signal_system(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: &StateSnapshot,
        system: &mut crate::devices::linear::LinearSystem,
    ) -> SpiceResult<()> {
        self.circuit.bias_linearized_system_into(
            self,
            context,
            bias,
            Some(state),
            BiasLinearizedOutput {
                system,
                pole_zero_setups: 0,
                ranges: None,
            },
        )
    }

    /// Discover dependencies of the effective (possibly overridden) devices.
    pub(crate) fn spectral_dependencies(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<(bool, bool)> {
        let point = self.point(context)?;
        let mut varies = false;
        let mut reassemble = false;
        for index in self.circuit.load_order() {
            let device = point.device(self.circuit, index);
            varies |= device.depends_on_frequency();
            reassemble |= device.small_signal_depends_on_frequency();
        }
        Ok((varies, reassemble))
    }

    /// Bind invariant device blocks once at the fixed operating point.
    pub(crate) fn bind_spectral_load(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: &StateSnapshot,
    ) -> SpiceResult<SpectralLoadPlan> {
        let circuit = self.circuit;
        let point = self.point(context)?;
        let mut load = BiasLinearizedLoad {
            circuit,
            point: &point,
            context,
            bias,
            state: circuit.snapshot_values(Some(state))?,
            mutual: point.mutual(circuit)?,
            batches: point.batches()?,
        };
        load.prepare_native()?;
        load.batches.begin();
        let mut segments: Vec<SpectralLoadSegment> = Vec::new();
        for index in circuit.load_order() {
            let invariant = !point
                .device(circuit, index)
                .small_signal_depends_on_frequency();
            if segments
                .last()
                .is_none_or(|segment| segment.invariant.is_some() != invariant)
            {
                segments.push(SpectralLoadSegment {
                    ordinals: Vec::new(),
                    invariant: invariant.then(|| {
                        crate::devices::linear::LinearSystem::new(circuit.unknown_count())
                    }),
                });
            }
            let segment = segments
                .last_mut()
                .ok_or_else(|| SpiceError::circuit("missing spectral load segment"))?;
            if let Some(block) = &mut segment.invariant {
                load.stamp(index, block, 0, None)?;
            } else {
                segment.ordinals.push(index);
            }
        }
        Ok(SpectralLoadPlan { segments })
    }

    /// Rebuild the changing contributions while replaying invariant blocks in
    /// their exact original stamp order. The plan is scoped to the unchanged
    /// bias, state and non-frequency model inputs of this analysis.
    pub(crate) fn refresh_spectral_load(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: &StateSnapshot,
        plan: &SpectralLoadPlan,
        system: &mut crate::devices::linear::LinearSystem,
    ) -> SpiceResult<()> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.small_signal_assemblies += 1);
        let circuit = self.circuit;
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        let point = self.point(context)?;
        let mut load = BiasLinearizedLoad {
            circuit,
            point: &point,
            context,
            bias,
            state: circuit.snapshot_values(Some(state))?,
            mutual: point.mutual(circuit)?,
            batches: point.batches()?,
        };
        load.batches.begin();
        system.clear();
        system.a.set_pivot_tolerances(context.pivot);
        for segment in &plan.segments {
            if let Some(block) = &segment.invariant {
                system.append_raw(block)?;
            } else {
                for &index in &segment.ordinals {
                    load.stamp(index, system, 0, None)?;
                }
            }
        }
        system.a.fold_duplicates();
        Ok(())
    }

    /// Transient source timing and fixed linear equations, without
    /// evaluating nonlinear devices at an artificial zero bias. The actual
    /// nonlinear static and transient equations are loaded by Newton.
    pub(crate) fn transient_forcing_system(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.circuit.assemble_linear_devices(self, context, true)
    }

    /// The constant linear operators and source bindings of a physical DAE.
    /// Nonlinear devices are handled by the ordinary exact load and their
    /// separate physical charge laws. Reject history-dependent equations
    /// before any frequency-domain Newton iteration.
    pub(crate) fn dae_linear_part(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.validate_physical_dae(context, false)?;
        self.transient_forcing_system(context)
    }

    /// Prepare the memoryless physical DAE with independent forcing at the
    /// requested time, rather than treating it as a DC or integrated load.
    ///
    /// # Errors
    /// History-dependent or unsupported model, or invalid linear assembly.
    pub fn prepare_physical_dae(
        &self,
        context: &ModelContext,
        timing: crate::devices::TransientTiming,
    ) -> SpiceResult<crate::devices::physical_dae::PhysicalDae<'_, 'a>> {
        self.validate_physical_dae(context, true)?;
        let linear = self.transient_forcing_system(context)?;
        crate::devices::physical_dae::PhysicalDae::new(self, *context, timing, linear)
    }

    fn validate_physical_dae(
        &self,
        context: &ModelContext,
        time_dependent: bool,
    ) -> SpiceResult<()> {
        let point = self.point(context)?;
        for index in self.circuit.load_order() {
            let device = point.device(self.circuit, index);
            if (!time_dependent && device.depends_on_time())
                || device.depends_on_frequency()
                || (!device.supports_memoryless_physical_dae()
                    && (!time_dependent || !device.supports_physical_time_law()))
                || device.delay_line().is_some()
                || (device.has_discrete_state()
                    && (!time_dependent || device.clocked_forcing().is_none()))
            {
                return Err(SpiceError::Unsupported {
                    feature: format!("memoryless physical DAE for {}", device.name()),
                    location: None,
                });
            }
        }
        Ok(())
    }

    /// Add exact nonlinear device charge and its derivative to a linear
    /// charge assembly. The same effective recipes are used as in `load()`.
    pub(crate) fn dae_nonlinear_charge(
        &self,
        context: &ModelContext,
        state: &Vector,
        time: Real,
        charge: &mut Vector,
        jacobian: &mut SparseMatrix,
    ) -> SpiceResult<()> {
        self.assemble_charge_for(
            context,
            state,
            time,
            charge,
            jacobian,
            self.circuit.load_order(),
        )
    }

    pub(crate) fn physical_taylor_storage_bindings(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<crate::devices::physical_dae::HistoryBindings> {
        use crate::devices::physical_dae::{HistoryBindings, RateHistoryBinding, TaylorControl};
        let point = self.point(context)?;
        let mut bindings = Vec::new();
        let mut rates = Vec::new();
        let mut occupied = Vec::new();
        for index in self.circuit.load_order() {
            let device = point.device(self.circuit, index);
            let range = self
                .circuit
                .state_rows(index)
                .ok_or_else(|| SpiceError::circuit("missing physical Taylor history range"))?;
            let mut bind = |slot: usize| {
                if slot.saturating_add(1) >= range.len() {
                    return Err(SpiceError::circuit(
                        "physical Taylor history pair outside device",
                    ));
                }
                let slot = range.start + slot;
                occupied.push(slot);
                Ok(slot)
            };
            device.physical_charge_histories(&mut |history| {
                bindings.push((bind(history.slot)?, device.name().to_owned()));
                Ok(())
            })?;
            device.physical_rate_histories(&mut |history| {
                if !history.polarity.is_finite() || history.polarity == 0. {
                    return Err(SpiceError::circuit("invalid physical Taylor drive scale"));
                }
                let [positive, negative] = history.drive;
                rates.push(RateHistoryBinding {
                    name: device.name().to_owned(),
                    slot: bind(history.slot)?,
                    drive_slot: bind(history.drive_slot)?,
                    drive: TaylorControl {
                        rows: [
                            self.circuit.unknowns().checked_node_row(positive)?,
                            self.circuit.unknowns().checked_node_row(negative)?,
                        ],
                        polarity: history.polarity,
                    },
                });
                Ok(())
            })?;
        }
        occupied.sort_unstable();
        if occupied
            .windows(2)
            .any(|pair| pair[0].saturating_add(1) >= pair[1])
        {
            return Err(SpiceError::circuit(
                "overlapping physical Taylor history pairs",
            ));
        }
        bindings.sort_unstable_by_key(|binding| binding.0);
        rates.sort_unstable_by_key(|binding| binding.slot);
        Ok(HistoryBindings {
            exact: bindings,
            rates,
        })
    }

    pub(crate) fn physical_auxiliary_bindings(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<Vec<Vec<usize>>> {
        let point = self.point(context)?;
        let mut bindings = vec![Vec::new(); self.circuit.devices().len()];
        for index in self.circuit.load_order() {
            let device = point.device(self.circuit, index);
            let range = self
                .circuit
                .state_rows(index)
                .ok_or_else(|| SpiceError::circuit("missing physical auxiliary history range"))?;
            for slot in device.physical_auxiliary_states() {
                if slot.saturating_add(1) >= range.len() {
                    return Err(SpiceError::circuit(
                        "physical auxiliary history outside device",
                    ));
                }
                bindings[index].push(range.start + slot);
            }
        }
        Ok(bindings)
    }

    pub(crate) fn dae_nonlinear_taylor(
        &self,
        model: &ModelContext,
        state: &[Vector],
        time: &crate::maths::taylor::Jet,
        clocks: crate::devices::physical_dae::ClockTaylor<'_>,
        output: &mut crate::devices::physical_dae::PhysicalDaeTaylor,
        auxiliary: &[std::ops::Range<usize>],
    ) -> SpiceResult<()> {
        let point = self.point(model)?;
        for index in self.circuit.load_order() {
            let device = point.device(self.circuit, index);
            if device.is_nonlinear() {
                let terminal_taylor = if output.guards.is_some() {
                    self.circuit
                        .runtime
                        .observations
                        .physical_rows(index)
                        .map(crate::devices::physical_dae::TerminalTaylor::new)
                } else {
                    None
                };
                let mut context = crate::devices::physical_dae::TaylorContext {
                    device: index,
                    auxiliary: auxiliary[index].clone(),
                    state_rows: self
                        .circuit
                        .state_rows(index)
                        .ok_or_else(|| SpiceError::circuit("missing Taylor state range"))?,
                    model,
                    unknowns: &self.circuit.bindings.unknowns,
                    branch: self.circuit.bindings.branch_rows[index].clone().next(),
                    controls: self.circuit.controls(index)?,
                    state,
                    time,
                    clocks: Some(clocks),
                    output,
                    terminal_taylor,
                };
                device
                    .assemble_nonlinear_taylor(&mut context)
                    .map_err(|error| match error {
                        SpiceError::Circuit { message } => SpiceError::circuit(format!(
                            "{}: physical Taylor evaluation at t = {:e}: {message}",
                            device.name(),
                            time.value()
                        )),
                        other => other,
                    })?;
                if let Some(terminal_taylor) = context.terminal_taylor.take() {
                    let scale = time.coefficients().get(1).copied().ok_or_else(|| {
                        SpiceError::circuit("missing physical observation time scale")
                    })?;
                    let currents = terminal_taylor.finish(scale)?;
                    context.output.terminal_currents.insert(index, currents);
                }
            }
        }
        Ok(())
    }

    /// Populate a physical trial from its solved one-sided state. Devices
    /// whose history is already fully specified must not be evaluated again
    /// at the scalar boundary (which may select an isolated, undefined branch).
    pub(crate) fn physical_candidate_state(
        &self,
        request: &LoadRequest<'_>,
        canonical: &[(usize, Real)],
        currents: crate::devices::physical_dae::PhysicalCurrents,
    ) -> SpiceResult<TrialState> {
        let mut trial = request.history.trial();
        trial.set_physical_currents(currents);
        let mut covered = vec![false; trial.values().len()];
        for &(slot, value) in canonical {
            let flag = covered
                .get_mut(slot)
                .ok_or_else(|| SpiceError::circuit("invalid physical history slot"))?;
            *flag = true;
            request
                .history
                .set_candidate_slot(&mut trial, slot, value)?;
        }
        let point = self.point(request.model_context)?;
        let mutual = point.mutual(self.circuit)?;
        let n = request.solution.len();
        let mut matrix = SparseMatrix::new(n, n);
        let mut rhs = Vector::zeros(n);
        for index in self.circuit.load_order() {
            let mut rows = self
                .circuit
                .state_rows(index)
                .ok_or_else(|| SpiceError::circuit("missing physical state range"))?;
            if rows.all(|slot| covered[slot]) {
                continue;
            }
            matrix.clear();
            rhs.clear();
            self.circuit.stamp_isolated(
                index,
                point.device(self.circuit, index),
                request,
                &mut matrix,
                StampRhs::dense(&mut rhs),
                request.history.device_of(&mut trial, index)?,
                &mutual,
                None,
            )?;
        }
        // Partial device loads may have overwritten canonical coordinates.
        for &(slot, value) in canonical {
            request
                .history
                .set_candidate_slot(&mut trial, slot, value)?;
        }
        trial.snapshot()?;
        Ok(trial)
    }

    /// Assemble only selected physical charge equations for a constrained
    /// instantaneous load. Uses the same prepared model and physical kernel
    /// as the frequency-domain DAE; does not evaluate unrelated devices.
    pub(crate) fn assemble_charge_for(
        &self,
        context: &ModelContext,
        state: &Vector,
        time: Real,
        charge: &mut Vector,
        jacobian: &mut SparseMatrix,
        indices: impl Iterator<Item = usize>,
    ) -> SpiceResult<()> {
        let point = self.point(context)?;
        let mut input = crate::devices::traits::ChargeContext {
            model: context,
            unknowns: &self.circuit.bindings.unknowns,
            branch: None,
            controls: &[],
            state,
            time,
            charge,
            jacobian,
        };
        for index in indices {
            let device = point.device(self.circuit, index);
            if device.is_nonlinear() {
                input.branch = self.circuit.bindings.branch_rows[index].clone().next();
                input.controls = self.circuit.controls(index)?;
                device.assemble_nonlinear_charge(&mut input)?;
            }
        }
        Ok(())
    }
}

static MODEL_CONTEXT_LOCATION: std::sync::LazyLock<crate::primitives::SourceLoc> =
    std::sync::LazyLock::new(|| {
        crate::primitives::SourceLoc::new(std::path::PathBuf::from("<model-context>"), 1, 1)
    });

/// A K card resolved without expanding its complete graph.
struct ResolvedCard {
    coupling: usize,
    inductors: Vec<usize>,
    pairs: usize,
}

/// A fixed connected component. Local rows are increasing device ordinals.
/// Edges are grouped by unordered matrix cell and retain the original pair
/// order within a cell, including repeated and reversed K cards.
#[derive(Debug, Clone)]
struct CoupledGroup {
    inductors: Vec<usize>,
    edges: Vec<GroupEdge>,
    first_coupling: usize,
}

#[derive(Debug, Clone, Copy)]
struct GroupEdge {
    pair: usize,
    first_row: usize,
    second_row: usize,
}

struct GroupPlan {
    first_coupling: usize,
    nodes: usize,
    pairs: usize,
}

/// Count the mutual-specific payload before any pair expansion. The plan
/// charges both orientations of stamp terms, the current and cached evaluation,
/// matrix position declarations, per-reference indices and group work arrays.
/// Actual allocator/tree overhead and unrelated circuit storage are separate.
fn mutual_storage_bytes(
    pairs: usize,
    references: usize,
    cards: usize,
    devices: usize,
) -> Option<usize> {
    let pair_bytes = size_of::<MutualPair>()
        + size_of::<GroupEdge>()
        + 3 * size_of::<(usize, usize)>()
        + 2 * size_of::<Real>()
        + 4 * size_of::<MutualTerm>();
    let reference_bytes =
        12 * size_of::<usize>() + 2 * size_of::<InductanceValue>() + 2 * size_of::<Real>();
    let card_bytes = size_of::<ResolvedCard>()
        + size_of::<GroupPlan>()
        + size_of::<CoupledGroup>()
        + size_of::<Vec<(usize, usize)>>();
    pairs
        .checked_mul(pair_bytes)?
        .checked_add(references.checked_mul(reference_bytes)?)?
        .checked_add(cards.checked_mul(card_bytes)?)?
        .checked_add(devices.checked_mul(3 * size_of::<Vec<MutualTerm>>())?)
}

/// Linear-reference connectivity and group sizes, checked before pair expansion.
struct CouplingTopology {
    degrees: BTreeMap<usize, usize>,
    positions: BTreeMap<usize, usize>,
    labels: Vec<usize>,
    plans: BTreeMap<usize, GroupPlan>,
}

impl CouplingTopology {
    fn plan(
        cards: &[ResolvedCard],
        devices: &[ElaboratedDevice],
        limits: MutualLimits,
        first_site: CouplingSite<'_>,
    ) -> SpiceResult<Self> {
        let site = |coupling: usize| CouplingSite::of(devices[coupling].as_ref());
        // The connectivity of a K clique is exactly the connectivity of
        // its star. Do this before any quadratic expansion.
        let mut degrees = BTreeMap::<usize, usize>::new();
        for card in cards {
            for &inductor in &card.inductors {
                *degrees.entry(inductor).or_default() += card.inductors.len() - 1;
            }
        }
        let positions: BTreeMap<_, _> = degrees
            .keys()
            .copied()
            .enumerate()
            .map(|(position, device)| (device, position))
            .collect();
        let mut systems = DenseSets::new(positions.len())?;
        for card in cards {
            let first = positions[&card.inductors[0]];
            for second in &card.inductors[1..] {
                systems.union(first, positions[second]);
            }
        }
        let labels = systems.into_labels();
        let mut plans = BTreeMap::<usize, GroupPlan>::new();
        for card in cards {
            let label = labels[positions[&card.inductors[0]]];
            let plan = plans.entry(label).or_insert(GroupPlan {
                first_coupling: card.coupling,
                nodes: 0,
                pairs: 0,
            });
            // Already covered by the checked aggregate pair count.
            plan.pairs += card.pairs;
        }
        for &label in &labels {
            plans
                .get_mut(&label)
                .ok_or_else(|| first_site.resource("missing coupled group"))?
                .nodes += 1;
        }

        // Charge the minimum validation work, even if every group will be
        // certified by a sparse bound. Dense fallback is charged separately
        // before its matrix allocation, once actual coefficients are known.
        let mut minimum_work = ValidationBudget::new(limits);
        for plan in plans.values() {
            let group_site = site(plan.first_coupling);
            if plan.nodes > limits.group_inductors || u32::try_from(plan.nodes).is_err() {
                return Err(group_site.resource(format_args!(
                    "mutual connected-group size limit exceeded ({} inductors, limit {})",
                    plan.nodes, limits.group_inductors
                )));
            }
            minimum_work.charge_sparse(plan.nodes, plan.pairs, group_site)?;
        }

        Ok(Self {
            degrees,
            positions,
            labels,
            plans,
        })
    }
}

impl MutualBinding {
    fn from_cards(
        cards: Vec<ResolvedCard>,
        total_pairs: usize,
        branch_rows: &[std::ops::Range<usize>],
        devices: &[ElaboratedDevice],
        limits: MutualLimits,
    ) -> SpiceResult<Self> {
        let Some(first_card) = cards.first() else {
            return Ok(Self::default());
        };
        let site = |coupling: usize| CouplingSite::of(devices[coupling].as_ref());
        let first_site = site(first_card.coupling);

        let CouplingTopology {
            degrees,
            positions,
            labels,
            plans,
        } = CouplingTopology::plan(&cards, devices, limits, first_site)?;

        let mut groups = BTreeMap::new();
        for (label, plan) in plans {
            let group_site = site(plan.first_coupling);
            groups.insert(
                label,
                CoupledGroup {
                    inductors: group_site.reserve(plan.nodes)?,
                    edges: group_site.reserve(plan.pairs)?,
                    first_coupling: plan.first_coupling,
                },
            );
        }
        let mut local = first_site.reserve(positions.len())?;
        for (&device, &label) in positions.keys().zip(&labels) {
            let group = groups
                .get_mut(&label)
                .ok_or_else(|| first_site.resource("missing coupled group"))?;
            local.push(group.inductors.len());
            group.inductors.push(device);
        }

        let mut pairs = first_site.reserve(total_pairs)?;
        let mut setup_rows = BTreeMap::new();
        for card in cards {
            let group_site = site(card.coupling);
            let label = labels[positions[&card.inductors[0]]];
            let group = groups
                .get_mut(&label)
                .ok_or_else(|| group_site.resource("missing coupled group"))?;
            let mut rows = group_site.reserve(card.pairs)?;
            for (position, &first) in card.inductors.iter().enumerate() {
                for &second in &card.inductors[position + 1..] {
                    let a = local[positions[&first]];
                    let b = local[positions[&second]];
                    group.edges.push(GroupEdge {
                        pair: pairs.len(),
                        first_row: a.min(b),
                        second_row: a.max(b),
                    });
                    pairs.push(MutualPair {
                        coupling: card.coupling,
                        first,
                        second,
                    });
                    rows.push((branch_rows[first].start, branch_rows[second].start));
                }
            }
            // C's instance list visits each K card's original pairs in reverse.
            rows.reverse();
            setup_rows.insert(card.coupling, rows);
        }
        for group in groups.values_mut() {
            group
                .edges
                .sort_unstable_by_key(|edge| (edge.first_row, edge.second_row, edge.pair));
        }
        Ok(Self {
            pairs,
            groups: groups.into_values().collect(),
            degrees,
            setup_rows,
        })
    }
}

/// One device convergence test pass ([`Circuit::convergence_test`]).
#[derive(Debug, Clone, Copy)]
pub struct ConvergenceRequest<'a> {
    /// The new iterate (C `CKTrhs`).
    pub solution: &'a Vector,
    /// The iterate the last load used (C `CKTrhsOld`).
    pub previous: &'a Vector,
    /// Accepted revision used by the last load.
    pub history: &'a StateHistory,
    /// The last load's trial (C `CKTstate0`).
    pub trial: &'a TrialState,
    /// Temperatures and `gmin` of the solve.
    pub model_context: &'a ModelContext,
    /// Transient time, zero otherwise.
    pub time: Real,
    /// Companion formula for the current transient step.
    pub integration: Option<&'a Coefficients>,
    /// C `CKTreltol`.
    pub reltol: Real,
    /// C `CKTabstol`.
    pub abstol: Real,
    /// C `CKTvoltTol`.
    pub vntol: Real,
}

/// The driver quantities [`Circuit::accept_transient_point`] and
/// [`Circuit::delay_timestep_limit`] pass to delay lines.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DelayAcceptance {
    /// C `CKTdeltaOld[0..3]` ([`crate::devices::delay::DeltaOld`]).
    pub steps: crate::devices::delay::DeltaOld,
    /// C `CKTminBreak` as delay lines see it: the smallest sample spacing
    /// recorded.
    pub min_break: Real,
    /// The `t = 0` point that initializes the delay histories.
    pub start: bool,
    /// The run's relative tolerance (C `CKTreltol`).
    pub reltol: Real,
    /// The run's absolute current tolerance (C `CKTabstol`).
    pub abstol: Real,
}

/// One trial load of every device (C `CKTload`).
#[derive(Debug, Clone, Copy)]
pub struct LoadRequest<'a> {
    /// Which analysis is loading.
    pub mode: AnalysisMode,
    /// The present solution the trial linearizes around.
    pub solution: &'a Vector,
    /// Circuit and nominal temperatures.
    pub model_context: &'a ModelContext,
    /// Companion integration coefficients, for companion transient loads.
    pub integration: Option<&'a Coefficients>,
    /// The accepted state history this trial reads.
    pub history: &'a StateHistory,
    /// Source-forcing context, required by companion transient loads (sources
    /// evaluate their waveform at the mode's time) and `None` otherwise.
    pub forcing: Option<Forcing>,
}

impl fmt::Debug for Circuit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Circuit")
            .field("nodes", &self.nodes.len())
            .field("unknowns", &self.bindings.unknowns.len())
            .field(
                "devices",
                &self
                    .devices
                    .iter()
                    .map(|device| device.name())
                    .collect::<Vec<_>>(),
            )
            .finish_non_exhaustive()
    }
}

fn assemble_numeric_targets(
    context: &ModelContext,
    overrides: &[CandidateNumericOverride],
    count: usize,
) -> SpiceResult<Vec<CandidateNumericOverride>> {
    let mut targets = Vec::new();
    targets.try_reserve(count).map_err(|error| {
        SpiceError::circuit(format!("cannot allocate candidate device sites: {error}"))
    })?;
    targets.extend(
        context
            .resistor_overrides
            .iter()
            .flatten()
            .copied()
            .map(CandidateNumericOverride::Resistor),
    );
    targets.extend(
        context
            .instance_overrides
            .iter()
            .flatten()
            .copied()
            .map(CandidateNumericOverride::Instance),
    );
    targets.extend_from_slice(overrides);
    Ok(targets)
}

// Script edits supersede candidate sites, and a DC point supersedes both.
// Normalize resistance to its canonical instance setter, so a resistance
// edit and a different parameter of the same resistor can coexist. Retain
// setter order for independent sites and the last occurrence of each site.
fn ordered_control_targets(
    targets: impl IntoIterator<Item = CandidateNumericOverride>,
) -> SpiceResult<Vec<CandidateNumericOverride>> {
    let mut unique = BTreeMap::new();
    for (order, target) in targets.into_iter().enumerate() {
        let value = match target {
            CandidateNumericOverride::Resistor(value) => InstanceTarget::new(
                value.topology(),
                value.device(),
                ParameterKey::Native("resistance"),
                GeometryScale::Identity,
            )
            .at(value.supplied())?,
            CandidateNumericOverride::Instance(value) => value,
        };
        unique.insert((value.device(), value.parameter()), (order, value));
    }
    let mut ordered: Vec<_> = unique.into_values().collect();
    ordered.sort_unstable_by_key(|(order, _)| *order);
    Ok(ordered
        .into_iter()
        .map(|(_, value)| CandidateNumericOverride::Instance(value))
        .collect())
}

impl Circuit {
    /// An empty circuit holding only ground.
    #[must_use = "the new circuit must be retained to elaborate and simulate devices"]
    pub fn new() -> Self {
        Self::default()
    }

    /// Start an analysis-owned preparation scope. It lazily validates the
    /// first context, then reuses its effective devices until that context
    /// changes. Separate scopes cannot share disposable trial state.
    #[must_use = "the prepared run retains the per-analysis point and load workspace"]
    pub fn prepare_run(&self) -> PreparedRun<'_> {
        PreparedRun {
            circuit: self,
            point: std::cell::RefCell::new(self.runtime.prepared_idle.take()),
            ltra: std::cell::RefCell::new(LtraWorkspace::new()),
            observation_work: std::cell::RefCell::new(None),
        }
    }

    /// Construct an empty circuit with explicit mutual-inductor budgets.
    #[must_use = "discarding the new circuit loses the specified mutual coupling limits"]
    pub fn with_mutual_limits(limits: MutualLimits) -> Self {
        Self {
            mutual_limits: limits,
            ..Self::default()
        }
    }

    /// Construct an empty circuit with explicit aggregate elaboration limits.
    #[must_use = "discarding the new circuit loses the specified elaboration limits"]
    pub fn with_elaboration_limits(limits: ElaborationLimits) -> Self {
        Self {
            elaboration_limits: limits,
            ..Self::default()
        }
    }

    fn declared_state_slots(
        devices: &[ElaboratedDevice],
        at: Option<&crate::primitives::SourceLoc>,
    ) -> SpiceResult<usize> {
        devices.iter().try_fold(0_usize, |total, device| {
            total
                .checked_add(device.state_count())
                .ok_or_else(|| resource_error(at, "aggregate state slots overflow"))
        })
    }

    fn physical_elaboration_size(&self) -> SpiceResult<ElaborationSize> {
        Ok(ElaborationSize::new(
            self.devices.len(),
            self.nodes.len() - 1,
            Self::declared_state_slots(&self.devices, None)?,
        ))
    }

    fn elaboration_size(&self) -> SpiceResult<ElaborationSize> {
        self.physical_elaboration_size()?.checked_add(
            ElaborationSize::new(
                self.absent_storage.names.len(),
                self.absent_storage.isolated(&self.nodes).count(),
                0,
            ),
            None,
        )
    }

    /// Source-visible currents that are identically zero, without a device.
    pub(crate) fn absent_storage_currents(&self) -> impl Iterator<Item = &str> {
        self.absent_storage.names.iter().map(String::as_str)
    }

    pub(crate) fn absent_storage_voltage_nodes(&self) -> impl Iterator<Item = &str> {
        self.absent_storage.isolated(&self.nodes)
    }

    pub(super) fn is_absent_storage(&self, name: &str) -> bool {
        self.absent_storage.contains(name)
    }

    pub(crate) fn projected_output_count(&self) -> usize {
        self.reported_currents().len()
            + self.absent_storage.names.len()
            + self.absent_storage.isolated(&self.nodes).count()
    }

    /// The node table.
    #[must_use = "the node table resolves circuit node identities"]
    pub const fn nodes(&self) -> &NodeTable {
        &self.nodes
    }

    /// The MNA unknown numbering. Only valid after [`Circuit::finalize`].
    #[must_use = "the unknown layout maps circuit coordinates to matrix rows"]
    pub const fn unknowns(&self) -> &MnaUnknowns {
        &self.bindings.unknowns
    }

    /// The device instances, in insertion order.
    #[must_use = "the elaborated devices define the circuit topology"]
    pub fn devices(&self) -> &[ElaboratedDevice] {
        &self.devices
    }

    /// Resolve the effective source timelines in a finalized circuit, without
    /// constructing a linear system or re-elaborating a deck. Expanded
    /// subcircuit names and the source setter/PORT ordering are retained.
    /// Each yielded result can fail when analysis-specific defaults are invalid.
    pub fn source_timelines(
        &self,
        timing: crate::devices::TransientTiming,
    ) -> impl Iterator<Item = SpiceResult<crate::devices::SourceTimeline<'_>>> + '_ {
        let error = self.check_numbering().err();
        let valid = error.is_none();
        error
            .into_iter()
            .map(Err)
            .chain(self.devices.iter().filter_map(move |device| {
                if !valid {
                    return None;
                }
                let (kind, waveform) = device.independent_waveform()?;
                Some(
                    waveform
                        .resolve(&timing)
                        .map(|waveform| crate::devices::SourceTimeline {
                            name: device.name(),
                            kind,
                            waveform,
                        }),
                )
            }))
    }

    /// Replace one elaborated device.
    ///
    /// Invalidate all bindings and analysis state before the edit;
    /// finalize again before analysis.
    ///
    /// Private nodes and generated device groups are owned by their original
    /// elaboration recipe. Replace such a group by elaborating a new deck.
    ///
    /// # Errors
    /// Unknown ordinal, or replacement of a generated/private-node device.
    pub fn replace_device(&mut self, index: usize, device: Box<dyn Device>) -> SpiceResult<()> {
        let origin = &self
            .devices
            .get(index)
            .ok_or_else(|| SpiceError::circuit("device ordinal out of bounds"))?
            .origin;
        if origin.prepared_network.is_some()
            || !origin.internal_nodes.is_empty()
            || origin.generated_by.is_some()
            || self
                .devices
                .iter()
                .any(|entry| entry.origin.generated_by == Some(index))
        {
            return Err(SpiceError::circuit(
                "replace generated or private-node devices by re-elaboration",
            ));
        }
        if self.is_absent_storage(device.name()) {
            return Err(SpiceError::circuit(format!(
                "duplicate instance name '{}'",
                device.name()
            )));
        }
        let mut size = self.elaboration_size()?;
        size.states = size
            .states
            .checked_sub(self.devices[index].state_count())
            .and_then(|n| n.checked_add(device.state_count()))
            .ok_or_else(|| resource_error(None, "replacement state slots overflow"))?;
        self.elaboration_limits.check(size, None)?;
        Self::validate_conditional_network_topology(
            self.devices.iter(),
            Some((index, device.as_ref())),
            None,
        )?;
        self.invalidate_topology();
        self.devices[index] = ElaboratedDevice {
            device,
            origin: DeviceOrigin::default(),
        };
        Ok(())
    }

    /// Reorder two devices and their provenance.
    ///
    /// Update generated-owner references; no positional binding survives the edit.
    ///
    /// # Errors
    /// An ordinal is outside the elaborated device list.
    pub fn swap_devices(&mut self, first: usize, second: usize) -> SpiceResult<()> {
        if first >= self.devices.len() || second >= self.devices.len() {
            return Err(SpiceError::circuit("device ordinal out of bounds"));
        }
        if first != second {
            self.invalidate_topology();
            self.devices.swap(first, second);
            for entry in &mut self.devices {
                let origin = &mut entry.origin;
                origin.generated_by = origin.generated_by.map(|index| {
                    if index == first {
                        second
                    } else if index == second {
                        first
                    } else {
                        index
                    }
                });
            }
        }
        Ok(())
    }

    fn invalidate_topology(&mut self) {
        self.binned_deck = None;
        if self.bindings.identity.is_some() {
            self.bindings = TopologyBindings::default();
            self.runtime = CircuitRuntime::default();
        }
    }

    fn apply_prepared_waveforms(
        &mut self,
        waveforms: Vec<(String, crate::devices::prepared_waveform::PreparedForcing)>,
    ) -> SpiceResult<()> {
        if waveforms.is_empty() {
            return Ok(());
        }
        let mut prepared = BTreeMap::new();
        for (name, forcing) in waveforms {
            if prepared.insert(name, forcing).is_some() {
                return Err(SpiceError::circuit("duplicate expanded prepared waveform"));
            }
        }
        for device in &mut self.devices {
            if let Some(forcing) = prepared.remove(device.name()) {
                let source = (&mut *device.device as &mut dyn std::any::Any)
                    .downcast_mut::<crate::devices::IndependentSource>()
                    .ok_or_else(|| {
                        SpiceError::circuit(
                            "prepared waveform identity is not an independent source",
                        )
                    })?;
                source.bind_prepared(forcing)?;
            }
        }
        if !prepared.is_empty() {
            return Err(SpiceError::circuit("unbound expanded prepared waveform"));
        }
        Ok(())
    }

    fn apply_prepared_initializations(
        &mut self,
        bound: crate::netlist::prepared_initialization::BoundInitializations,
    ) -> SpiceResult<()> {
        self.prepared_initialization_analyses = bound.analyses;
        if !bound.devices.is_empty() {
            let names = self.validate_topology()?;
            for (name, policy) in bound.devices {
                let index = names.get(&name).ok_or_else(|| {
                    SpiceError::circuit(format!("unknown prepared passive occurrence {name}"))
                })?;
                self.devices[index]
                    .device
                    .bind_passive_initialization(policy)?;
            }
            self.invalidate_topology();
        }
        for (name, policy) in bound.nodes {
            self.bind_node_initialization(&name, policy)?;
        }
        Ok(())
    }

    /// Bind a fully resolved source-prepared passive occurrence before
    /// any analysis or observation plan is constructed. Ordinary decks do
    /// not install these equations.
    ///
    /// # Errors
    /// Unknown device or incompatible physical storage family.
    pub fn bind_passive_initialization(
        &mut self,
        name: &str,
        policy: crate::devices::passive_bias::PassiveInitialization,
    ) -> SpiceResult<()> {
        let index = self
            .devices
            .iter()
            .position(|device| device.name().eq_ignore_ascii_case(name))
            .ok_or_else(|| {
                SpiceError::circuit(format!("unknown prepared passive occurrence {name}"))
            })?;
        self.devices[index]
            .device
            .bind_passive_initialization(policy)?;
        self.invalidate_topology();
        Ok(())
    }

    /// Bind a source-prepared voltage hint to its resolved node. The first
    /// declaration targeting the same physical node wins.
    ///
    /// # Errors
    /// An unknown node or ground.
    pub fn bind_node_initialization(
        &mut self,
        name: &str,
        policy: crate::devices::passive_bias::NodeInitialization,
    ) -> SpiceResult<()> {
        let node = self
            .nodes
            .get(name)
            .filter(|node| *node != NodeId::GROUND)
            .ok_or_else(|| SpiceError::circuit(format!("invalid prepared node hint {name}")))?;
        if let std::collections::btree_map::Entry::Vacant(entry) =
            self.prepared_node_initializations.entry(node)
        {
            entry.insert(policy);
            self.invalidate_topology();
        }
        Ok(())
    }

    pub(crate) fn validate_prepared_analysis(
        &self,
        kind: crate::primitives::AnalysisKind,
        uic: bool,
    ) -> SpiceResult<()> {
        if self
            .prepared_initialization_analyses
            .as_ref()
            .is_some_and(|analyses| !analyses.contains(&(kind, uic)))
        {
            return Err(SpiceError::circuit(format!(
                "prepared initialization was not bound for {} (uic={uic}); elaborate the requested analysis first",
                kind.as_str()
            )));
        }
        Ok(())
    }

    pub(crate) fn requires_analysis_context(&self) -> bool {
        !self.prepared_node_initializations.is_empty()
            || self
                .devices
                .iter()
                .any(|device| device.requires_analysis_context())
    }

    pub(crate) fn has_explicit_bias_constraints(
        &self,
        analysis: crate::primitives::AnalysisKind,
    ) -> bool {
        self.prepared_node_initializations
            .values()
            .any(|policy| policy.constrains(analysis))
            || self
                .devices
                .iter()
                .any(|device| device.has_active_passive_bias(analysis))
    }

    pub(crate) fn prepared_node_hints(
        &self,
    ) -> impl Iterator<Item = (NodeId, &crate::devices::passive_bias::NodeInitialization)> {
        self.prepared_node_initializations
            .iter()
            .map(|(&node, policy)| (node, policy))
    }

    /// Number of device instances.
    #[must_use = "the device count determines the size of per-instance workspaces"]
    pub const fn device_count(&self) -> usize {
        self.devices.len()
    }

    /// Size of the MNA system.
    #[must_use = "the unknown count determines the linear system dimensions"]
    pub const fn unknown_count(&self) -> usize {
        self.bindings.unknowns.len()
    }

    /// Adds a node, or returns the existing one.
    ///
    /// Matrix rows change as nodes are added, so call
    /// [`Circuit::finalize`] once the circuit is complete.
    /// # Errors
    /// Node identity or allocation capacity is exhausted.
    pub fn add_node(&mut self, name: &str) -> SpiceResult<NodeId> {
        let before = self.nodes.len();
        let limit = self.elaboration_limits.nodes;
        let node = self.nodes.transaction(|nodes| {
            let node = nodes.intern(name)?;
            self.absent_storage.validate_voltage_binding(nodes)?;
            if (nodes.len() - 1).saturating_add(self.absent_storage.isolated(nodes).count()) > limit
            {
                return Err(resource_error(
                    None,
                    format!("aggregate non-ground nodes exceed {limit}"),
                ));
            }
            Ok(node)
        })?;
        if self.nodes.len() != before {
            self.invalidate_topology();
        }
        Ok(node)
    }

    fn rebuild_unknowns_in_order(
        &mut self,
        order: &[usize],
        names: &DeviceNames,
    ) -> SpiceResult<()> {
        use crate::devices::setup::CDeviceType;

        self.runtime.unknown_names.get_mut().take();
        self.runtime.fixed_stamps.get_mut().forget();
        let mut owned = vec![false; self.nodes.len()];
        for node in self
            .devices
            .iter()
            .flat_map(|entry| &entry.origin.internal_nodes)
        {
            if let Some(slot) = owned.get_mut(node.index()) {
                *slot = true;
            }
        }
        self.bindings
            .unknowns
            .rebuild_deferring(&self.nodes, |node| owned[node.index()]);
        self.bindings.branch_rows = vec![0..0; self.devices.len()];
        // `CKTmkCur` runs once per device: in its own DEVsetup, or earlier
        // when a CCCS/CCVS/CSW/ASRC setup asks `CKTfndBranch` for it
        // (`VSRCfindBr`, `VCVSfindBr`, `CCVSfindBr` and `ASRCfindBr` create the
        // branch on demand), so a controlling source's branch is numbered
        // where its first user is set up.
        let mut allocated = vec![false; self.devices.len()];
        let mut allocate_branch = |unknowns: &mut MnaUnknowns, index: usize| -> SpiceResult<()> {
            if allocated[index] {
                return Ok(());
            }
            allocated[index] = true;
            let count = self.devices[index].branch_currents();
            let start = unknowns.len();
            unknowns.add_rows(count)?;
            self.bindings.branch_rows[index] = start..unknowns.len();
            Ok(())
        };
        for &index in order {
            let kind = self.devices[index].c_device_type();
            // vsrcset.c, ccvsset.c and asrcset.c create their own branch before
            // anything else; the other setups create internal nodes first.
            let branches_first = matches!(kind, CDeviceType::Vsrc | CDeviceType::Ccvs)
                || (kind == CDeviceType::Asrc && self.devices[index].branch_currents() > 0);
            if branches_first {
                allocate_branch(&mut self.bindings.unknowns, index)?;
            }
            // cccsset.c, ccvsset.c, cswsetup.c and asrcset.c call
            // CKTfndBranch for each controlling source, in order.
            for control in self.devices[index].controlling_sources() {
                if let Some((target, branch)) = names
                    .current_reference(&self.devices, &control.name)
                    .map(|(target, branch)| {
                        (
                            self.bindings
                                .current_controls
                                .get(&target)
                                .copied()
                                .unwrap_or(target),
                            branch,
                        )
                    })
                    && (branch.is_some()
                        || self.devices[index]
                            .control_branch(self.devices[target].as_ref())
                            .is_some())
                {
                    allocate_branch(&mut self.bindings.unknowns, target)?;
                }
            }
            for &node in &self.devices[index].origin.internal_nodes {
                self.bindings.unknowns.assign_deferred(node);
            }
            allocate_branch(&mut self.bindings.unknowns, index)?;
        }
        self.bindings.convergence_kinds =
            vec![crate::devices::ConvergenceKind::Voltage; self.bindings.unknowns.len()];
        for (device, rows) in self.devices.iter().zip(&self.bindings.branch_rows) {
            for node in device.constitutive_nodes() {
                let row = self
                    .bindings
                    .unknowns
                    .node_row(*node)
                    .ok_or_else(|| SpiceError::circuit("unbound constitutive node"))?;
                self.bindings.convergence_kinds[row] = device.constitutive_convergence(*node);
            }
            for (local, row) in rows.clone().enumerate() {
                self.bindings.convergence_kinds[row] = device.branch_convergence(local);
            }
        }
        let mut state_rows = Vec::with_capacity(self.devices.len());
        self.bindings.state_len = 0;
        for device in &self.devices {
            let states = device.state_count();
            let end = self
                .bindings
                .state_len
                .checked_add(states)
                .ok_or_else(|| SpiceError::circuit("device state slot count overflow"))?;
            state_rows.push(self.bindings.state_len..end);
            self.bindings.state_len = end;
        }
        self.bindings.state_rows = state_rows.into();
        self.bindings.control_rows = self
            .devices
            .iter()
            .map(|device| self.resolve_controls(device.as_ref(), names))
            .collect::<SpiceResult<_>>()?;
        self.bindings.private_storage_rows = self.bind_private_storage()?;
        self.bindings.regularization_nodes = self.bind_regularization_nodes();
        self.bindings.mutual = self.resolve_mutual(names)?;
        Ok(())
    }

    /// Mixed-unit constitutive systems require a physical nodal regularization.
    ///
    /// Unlike the legacy SPARSE internal diagonal, a conductance in an
    /// original electrical KCL row cannot perturb a charge, flux or
    /// derivative equation, regardless of numerical pivot permutations.
    fn bind_regularization_nodes(&self) -> Option<Vec<usize>> {
        use crate::devices::BranchQuantity;
        let mixed = self
            .devices
            .iter()
            .zip(&self.bindings.branch_rows)
            .any(|(device, rows)| {
                !device.non_voltage_nodes().is_empty()
                    || device.has_passive_bias()
                    || (0..rows.len())
                        .any(|local| device.branch_quantity(local) != BranchQuantity::Current)
            });
        mixed.then(|| {
            self.physical_voltage_nodes()
                .filter_map(|node| self.bindings.unknowns.node_row(node.id))
                .collect()
        })
    }

    /// Bind each private expression storage coordinate and its derivative
    /// output. The linear evolution equation belongs to the private
    /// coordinate's own row; other devices cannot address that coordinate.
    fn bind_private_storage(&self) -> SpiceResult<Vec<(usize, usize)>> {
        use crate::devices::InitialStorageRow;
        let controlled: std::collections::BTreeSet<_> = self
            .bindings
            .control_rows
            .iter()
            .flatten()
            .copied()
            .collect();
        let mut bindings = Vec::new();
        for (index, device) in self.devices.iter().enumerate() {
            let Some(storage) = device.initial_expression_storage() else {
                continue;
            };
            let rows = &self.bindings.branch_rows[index];
            let bind = |local| match local {
                InitialStorageRow::Branch(index) => rows.clone().nth(index),
                InitialStorageRow::Signal(node) => self.bindings.unknowns.node_row(node),
            };
            let (Some(coordinate), Some(derivative)) =
                (bind(storage.equation), bind(storage.gauge))
            else {
                return Err(SpiceError::circuit("invalid private storage coordinate"));
            };
            if !matches!(storage.equation, InitialStorageRow::Branch(_))
                || coordinate == derivative
                || controlled.contains(&coordinate)
            {
                return Err(SpiceError::circuit(
                    "expression storage coordinate is not private",
                ));
            }
            bindings.push((coordinate, derivative));
        }
        Ok(bindings)
    }

    /// Preflight every K card in linear input work before expanding any
    /// pairs, then resolve its names in original card order.
    fn resolve_mutual(&self, names: &DeviceNames) -> SpiceResult<MutualBinding> {
        let limits = self.mutual_limits;
        let (total_pairs, card_count) = self.preflight_mutual(limits)?;
        if card_count == 0 {
            return Ok(MutualBinding::default());
        }

        // Every card passed aggregate resource preflight. Only resolved
        // references, not pairs, are materialized until group bounds pass.
        let mut cards = Vec::new();
        for (coupling, device) in self.devices.iter().enumerate() {
            let Some(description) = device.mutual_coupling() else {
                continue;
            };
            let site = CouplingSite::of(device.as_ref());
            if cards.is_empty() {
                cards = site.reserve(card_count)?;
            }
            let mut inductors = site.reserve(description.inductors.len())?;
            let mut seen = BTreeSet::new();
            for reference in description.inductors {
                let failure = |message: String| match &reference.location {
                    Some(location) => SpiceError::parse(location.clone(), message),
                    None => SpiceError::circuit(message),
                };
                let Some(index) = names.get(&reference.name) else {
                    let reason = if self.is_absent_storage(&reference.name) {
                        "coupling to zero-multiplicity storage"
                    } else {
                        "coupling to non-existent inductor"
                    };
                    return Err(failure(format!(
                        "{}: {reason} {}",
                        device.name(),
                        reference.name
                    )));
                };
                let target = &self.devices[index];
                if target.designator() == 'l'
                    && target.inductance(&ModelContext::default()).is_none()
                {
                    return Err(failure(format!(
                        "{}: {} has no constant coupling inductance; K with expression-controlled inductors requires an explicit coupled flux law",
                        device.name(),
                        target.name()
                    )));
                }
                if target.inductance(&ModelContext::default()).is_none()
                    || self.bindings.branch_rows[index].len() != 1
                {
                    return Err(failure(format!(
                        "{}: {} is not an inductor (a K card couples inductors only)",
                        device.name(),
                        target.name()
                    )));
                }
                if !seen.insert(index) {
                    return Err(failure(format!(
                        "{}: couples inductor {} to itself",
                        device.name(),
                        target.name()
                    )));
                }
                inductors.push(index);
            }
            let pairs = pair_count(inductors.len())
                .ok_or_else(|| site.resource("mutual pair count overflows"))?;
            cards.push(ResolvedCard {
                coupling,
                inductors,
                pairs,
            });
        }
        MutualBinding::from_cards(
            cards,
            total_pairs,
            &self.bindings.branch_rows,
            &self.devices,
            limits,
        )
    }

    fn preflight_mutual(&self, limits: MutualLimits) -> SpiceResult<(usize, usize)> {
        let mut total_pairs = 0_usize;
        let mut references = 0_usize;
        let mut card_count = 0_usize;
        for device in &self.devices {
            let Some(description) = device.mutual_coupling() else {
                continue;
            };
            let site = CouplingSite::of(device.as_ref());
            let count = description.inductors.len();
            if count < 2 {
                return Err(site.resource("a K card couples at least two inductors"));
            }
            let pairs =
                pair_count(count).ok_or_else(|| site.resource("mutual pair count overflows"))?;
            total_pairs = total_pairs
                .checked_add(pairs)
                .ok_or_else(|| site.resource("aggregate mutual pair count overflows"))?;
            if total_pairs > limits.pairs {
                return Err(site.resource(format_args!(
                    "mutual pair limit exceeded (aggregate {total_pairs} pairs, limit {})",
                    limits.pairs
                )));
            }
            references = references
                .checked_add(count)
                .ok_or_else(|| site.resource("mutual reference count overflows"))?;
            card_count = card_count
                .checked_add(1)
                .ok_or_else(|| site.resource("mutual card count overflows"))?;
            let bytes =
                mutual_storage_bytes(total_pairs, references, card_count, self.devices.len())
                    .ok_or_else(|| site.resource("mutual storage byte count overflows"))?;
            if bytes > limits.storage_bytes {
                return Err(site.resource(format_args!(
                    "mutual storage limit exceeded (planned {bytes} bytes, limit {})",
                    limits.storage_bytes
                )));
            }
        }
        Ok((total_pairs, card_count))
    }

    /// The mutual-inductance terms of every device's branch equation under
    /// `context`, by device ordinal (empty when the circuit has no K device).
    ///
    /// `M = k sqrt(|L1 L2|)` from the inductors' coupling inductances (C
    /// `MUTtemp`). Every inductive system (a connected group of coupled
    /// inductors, found by dense component binding) is checked: its inductance matrix must
    /// be positive semidefinite. C only warns ("is not positive definite",
    /// `muttemp.c`) and then simulates a system that stores negative energy;
    /// the port rejects it. See [`crate::devices::mutual`].
    ///
    /// # Errors
    /// Stale numbering, unresolved K references, invalid inductances or a
    /// system that is not positive semidefinite.
    pub fn mutual_terms(&self, context: &ModelContext) -> SpiceResult<Vec<Vec<MutualTerm>>> {
        Ok(self.prepared_mutual_terms(context)?.to_vec())
    }

    fn prepared_mutual_terms(&self, context: &ModelContext) -> SpiceResult<PreparedMutualTerms> {
        self.check_numbering()?;
        let replacements = if self.bindings.mutual.pairs.is_empty() {
            Vec::new()
        } else {
            self.replacements(context, None)?.devices
        };
        self.mutual_terms_with_replacements(context, &replacements)
    }

    /// The same load's already prepared overrides are also the source of
    /// coupling values; do not rebuild their contextual devices a second time.
    pub(super) fn mutual_terms_with_replacements(
        &self,
        context: &ModelContext,
        replacements: &[(usize, Box<dyn Device>)],
    ) -> SpiceResult<PreparedMutualTerms> {
        self.mutual_terms_with_devices(context, |index| effective_device(self, replacements, index))
    }

    fn mutual_terms_with_devices<'a>(
        &self,
        context: &ModelContext,
        device_at: impl Fn(usize) -> &'a dyn Device,
    ) -> SpiceResult<PreparedMutualTerms> {
        if self.bindings.mutual.pairs.is_empty() {
            return Ok(PreparedMutualTerms::default());
        }
        let mut values = BTreeMap::new();
        for &index in self.bindings.mutual.degrees.keys() {
            let device = device_at(index);
            let value = device.inductance(context).ok_or_else(|| {
                SpiceError::circuit(format!("{} is not an inductor", device.name()))
            })??;
            if value.effective < 0. {
                return Err(SpiceError::circuit(format!(
                    "{}: coupled inductive system cannot be positive semidefinite with negative self-inductance",
                    device.name()
                )));
            }
            values.insert(index, value);
        }
        let site = CouplingSite::of(self.devices[self.bindings.mutual.pairs[0].coupling].as_ref());
        let mut mutuals = site.reserve(self.bindings.mutual.pairs.len())?;
        // INDload adds each K's flux in the MUT instance list's order, the
        // last card first (instances are prepended).
        for pair in self.bindings.mutual.pairs.iter().rev() {
            let (a, b) = (values[&pair.first], values[&pair.second]);
            let coefficient = device_at(pair.coupling)
                .mutual_coupling()
                .ok_or_else(|| SpiceError::circuit("stale coupling override"))?
                .coefficient;
            let inductance = coefficient * (a.coupling_base * b.coupling_base).abs().sqrt();
            if inductance != 0. && (a.effective == 0. || b.effective == 0.) {
                return Err(SpiceError::circuit(
                    "nonzero mutual inductance with zero effective self-inductance is not positive semidefinite",
                ));
            }
            if !inductance.is_finite() {
                return Err(SpiceError::circuit(format!(
                    "{}: nonfinite mutual inductance",
                    self.devices[pair.coupling].name()
                )));
            }
            mutuals.push(inductance);
        }
        // PSD additions use pair order while the INDload flux sum uses
        // reverse pair order. Both remain unchanged.
        mutuals.reverse();
        if let Some(cached) = &*self.runtime.mutual_evaluation.borrow()
            && cached.matches(&values, &mutuals)
        {
            return Ok(cached.terms.clone());
        }
        self.check_inductive_systems(&values, &mutuals)?;
        let mut terms = site.reserve(self.devices.len())?;
        terms.resize_with(self.devices.len(), Vec::new);
        for (&device, &degree) in &self.bindings.mutual.degrees {
            terms[device] = site.reserve(degree)?;
        }
        for (pair, &inductance) in self.bindings.mutual.pairs.iter().zip(&mutuals).rev() {
            let (a, b) = (values[&pair.first], values[&pair.second]);
            terms[pair.first].push(MutualTerm {
                row: self.bindings.branch_rows[pair.second].start,
                inductance,
                initial: b.initial,
                exact_startup: b.exact_startup,
            });
            terms[pair.second].push(MutualTerm {
                row: self.bindings.branch_rows[pair.first].start,
                inductance,
                initial: a.initial,
                exact_startup: a.exact_startup,
            });
        }
        let terms = PreparedMutualTerms(Some(terms.into()));
        self.runtime
            .mutual_evaluation
            .replace(Some(MutualEvaluation {
                values,
                mutuals,
                terms: terms.clone(),
            }));
        Ok(terms)
    }

    /// `MUTtemp`'s inductive-system check, as a rejection: every connected
    /// group of coupled inductors must have a positive semidefinite
    /// inductance matrix. The test runs on the matrix actually stamped
    /// (self-inductances `INDinduct / m`, mutuals from `INDinduct`) normalized
    /// to a unit diagonal (`M_ij / sqrt(L_i L_j)`, a congruence that preserves
    /// definiteness), whose eigenvalues are compared with a rounding
    /// tolerance of `64 n eps` times the largest magnitude. C's own check puts
    /// `INDinduct` on the diagonal; when only the stamped matrix fails (an
    /// `m != 1`), the message says that C stays silent.
    fn check_inductive_systems(
        &self,
        values: &std::collections::BTreeMap<usize, InductanceValue>,
        mutuals: &[Real],
    ) -> SpiceResult<()> {
        let mut budget = ValidationBudget::new(self.mutual_limits);
        for group in &self.bindings.mutual.groups {
            let site = CouplingSite::of(self.devices[group.first_coupling].as_ref());
            let mut smallest =
                |diagonal: fn(&InductanceValue) -> Real| -> SpiceResult<Option<Real>> {
                    // Coalesce only for PSD validation, not for the stamped or
                    // stored mutual terms. Each cell sees the same additions in
                    // the same order as the original dense construction.
                    let cells = group
                        .edges
                        .chunk_by(|a, b| (a.first_row, a.second_row) == (b.first_row, b.second_row))
                        .map(|edges| {
                            let first = &edges[0];
                            let value = edges.iter().fold(0.0, |sum, edge| {
                                let pair = &self.bindings.mutual.pairs[edge.pair];
                                let scale = (diagonal(&values[&pair.first])
                                    * diagonal(&values[&pair.second]))
                                .sqrt();
                                // A zero self inductance leaves a unit diagonal and
                                // zero normalized coupling, exactly as before.
                                let normalized = if scale == 0.0 {
                                    0.0
                                } else {
                                    mutuals[edge.pair] / scale
                                };
                                sum + normalized
                            });
                            (first.first_row, first.second_row, value)
                        });
                    budget.check(group.inductors.len(), group.edges.len(), cells, site)
                };
            // Compare the actually stamped matrix first, and the undivided
            // C diagonal only when needed for diagnostic classification.
            if let Some(stamped) = smallest(|value| value.effective)? {
                let c_indefinite = smallest(|value| value.coupling_base.abs())?.is_some();
                let mut couplings: Vec<_> = group
                    .edges
                    .iter()
                    .map(|edge| self.bindings.mutual.pairs[edge.pair].coupling)
                    .collect();
                couplings.sort_unstable();
                couplings.dedup();
                let names = |indices: &mut dyn Iterator<Item = usize>| {
                    indices
                        .map(|index| self.devices[index].name().to_owned())
                        .collect::<Vec<_>>()
                        .join(" ")
                };
                let inductor_names = names(&mut group.inductors.iter().copied());
                let coupling_names = names(&mut couplings.iter().copied());
                let location = couplings.first().and_then(|index| {
                    self.devices[*index]
                        .mutual_coupling()
                        .and_then(|coupling| coupling.location.cloned())
                });
                let cause = if c_indefinite {
                    "a coupling with |k| > 1 or an inconsistent set of couplings stores \
                     negative energy; C only warns, see muttemp.c"
                } else {
                    "an inductor multiplicity m divides the self-inductance but not \
                     M = k sqrt(L1 L2), which C computes from INDinduct before /m; C checks \
                     that undivided matrix in muttemp.c, so it neither warns nor rejects \
                     here, and simulates the indefinite system"
                };
                return Err(SpiceError::Unsupported {
                    feature: format!(
                        "the inductive system {inductor_names} coupled by {coupling_names} is not \
                         positive semidefinite as stamped (smallest normalized eigenvalue \
                         {stamped:.6e}; {cause})"
                    ),
                    location,
                });
            }
        }
        Ok(())
    }

    /// Branch rows of the devices `device` senses (C `CKTfndBranch`, called
    /// from `CCCSsetup`/`CCVSsetup`): looked up by instance name after every
    /// device is known, so a controlling source may follow its user in the
    /// deck. The consumer selects the physical branch through
    /// [`Device::control_branch`]; expression probes can also use native
    /// storage currents.
    fn resolve_controls(
        &self,
        device: &dyn Device,
        names: &DeviceNames,
    ) -> Result<Vec<usize>, SpiceError> {
        device
            .controlling_sources()
            .iter()
            .map(|control| {
                let failure = |message: String| match &control.location {
                    Some(location) => SpiceError::parse(location.clone(), message),
                    None => SpiceError::circuit(message),
                };
                let Some((index, branch)) = names.current_reference(&self.devices, &control.name)
                else {
                    if self.is_absent_storage(&control.name) {
                        return Err(failure(format!(
                            "{}: zero-multiplicity storage {} has no physical controlling branch",
                            device.name(),
                            control.name
                        )));
                    }
                    return Err(failure(format!(
                        "{}: unknown controlling source {}",
                        device.name(),
                        control.name
                    )));
                };
                let index = self.current_control_target(index);
                let target = &self.devices[index];
                let Some(branch) = branch.or_else(|| device.control_branch(target.as_ref())) else {
                    return Err(failure(format!(
                        "{}: controlling source {} has no findable branch current for this control",
                        device.name(),
                        target.name()
                    )));
                };
                self.bindings.branch_rows[index]
                    .clone()
                    .nth(branch)
                    .ok_or_else(|| failure(format!("{}: missing branch row", target.name())))
            })
            .collect()
    }

    /// The resolved controlling-branch rows of device `index`.
    pub(super) fn controls(&self, index: usize) -> SpiceResult<&[usize]> {
        self.bindings
            .control_rows
            .get(index)
            .map(Vec::as_slice)
            .ok_or_else(|| {
                SpiceError::circuit("circuit numbering is stale; finalize after adding devices")
            })
    }

    /// Controlling-branch rows by device ordinal, after finalization (empty for
    /// devices that sense no branch current).
    ///
    /// # Errors
    /// Stale numbering, or the device's controlling source is unknown or has no
    /// findable branch current.
    pub fn control_rows(&self, index: usize) -> SpiceResult<Vec<usize>> {
        self.check_numbering()?;
        self.controls(index).map(<[usize]>::to_vec)
    }

    /// Validates the graph and renumbers the unknowns.
    ///
    /// # Errors
    ///
    /// [`SpiceError::Circuit`] if a device refers to a node that is not in the
    /// table, or if two devices share an instance name — ngspice rejects the
    /// latter too, in `INP2dot`/`CKTcrtElt`. A controlling source (F/H) that
    /// names no device, or a device without a findable branch current, is a
    /// [`SpiceError::Parse`] at the reference (C: "unknown controlling source").
    pub fn finalize(&mut self) -> SpiceResult<()> {
        if self.bindings.identity.is_some() {
            return Ok(());
        }
        self.runtime = CircuitRuntime::default();
        let result = self.prepare_topology();
        if result.is_err() {
            self.bindings = TopologyBindings::default();
            self.runtime = CircuitRuntime::default();
        }
        result
    }

    pub(crate) fn prepare_native_mixed(
        &mut self,
    ) -> SpiceResult<Option<crate::analysis::digital::MixedSignal>> {
        self.finalize()?;
        self.runtime.last_digital_stats = None;
        self.bindings
            .native_mixed
            .as_ref()
            .map(crate::analysis::digital::NativeTopology::start)
            .transpose()
    }

    /// Accepted event work from the most recent successful native mixed analysis.
    #[must_use = "the returned statistics describe accepted event work from the last successful analysis"]
    pub const fn last_digital_stats(&self) -> Option<crate::analysis::digital::Stats> {
        self.runtime.last_digital_stats
    }

    pub(crate) const fn record_digital_stats(
        &mut self,
        stats: Option<crate::analysis::digital::Stats>,
    ) {
        self.runtime.last_digital_stats = stats;
    }

    fn validate_conditional_network_topology<'a>(
        devices: impl Iterator<Item = &'a ElaboratedDevice> + Clone,
        replacement: Option<(usize, &'a dyn Device)>,
        addition: Option<&'a dyn Device>,
    ) -> SpiceResult<()> {
        use super::passive_network::ConditionalNetworkSelection;
        if !devices
            .clone()
            .any(|entry| entry.origin.conditional_network_selection.is_some())
        {
            return Ok(());
        }
        let resolved = || {
            devices
                .clone()
                .enumerate()
                .map(|(index, entry)| {
                    replacement
                        .filter(|(ordinal, _)| *ordinal == index)
                        .map_or_else(|| entry.device.as_ref(), |(_, device)| device)
                })
                .chain(addition)
        };
        let controls = resolved()
            .flat_map(Device::controlling_sources)
            .map(|control| control.name.to_ascii_lowercase())
            .collect::<BTreeSet<_>>();
        let coupled = resolved()
            .filter_map(Device::mutual_coupling)
            .flat_map(|coupling| coupling.inductors)
            .map(|inductor| inductor.name.to_ascii_lowercase())
            .collect::<BTreeSet<_>>();
        for entry in devices {
            let changed = match entry.origin.conditional_network_selection {
                Some(ConditionalNetworkSelection::Voltage { referenced }) => {
                    referenced != controls.contains(&entry.name().to_ascii_lowercase())
                }
                Some(ConditionalNetworkSelection::Inductor { coupled: selected }) => {
                    selected != coupled.contains(&entry.name().to_ascii_lowercase())
                }
                None => false,
            };
            if changed {
                return Err(SpiceError::circuit(format!(
                    "electrical references to {} change its conditional network topology; re-elaborate the circuit",
                    entry.name()
                )));
            }
        }
        Ok(())
    }

    fn prepare_topology(&mut self) -> SpiceResult<()> {
        // Validate graph before any predecessor binding or numbering mutation.
        self.elaboration_limits
            .check(self.elaboration_size()?, None)?;
        let names = self.validate_topology()?;
        Self::validate_conditional_network_topology(self.devices.iter(), None, None)?;
        let mut previous = crate::devices::Waveform::Constant(0.);
        let mut previous_dc = 0.;
        for entry in self.devices.iter_mut().rev() {
            if let Some((waveform, dc)) = entry
                .device
                .bind_voltage_predecessor(&previous, previous_dc)?
            {
                previous = waveform;
                previous_dc = dc;
            }
        }
        self.bindings.current_controls = self.bind_current_controls(&names)?;
        self.bindings.derived_storage_shunts = self.bind_derived_storage_shunts(&names)?;
        let order = self.setup_order();
        self.rebuild_unknowns_in_order(&order, &names)?;
        self.bindings.reported_currents = self.bind_reported_currents(&names)?;
        for node in self.nodes.nodes() {
            self.bindings.unknowns.checked_node_row(node.id)?;
        }
        self.check_port_numbering()?;
        self.allocate_matrix(order)?;
        self.bindings.lifecycle = LifecycleBindings::new(
            &self.devices,
            &self.bindings.order,
            &self.bindings.state_rows,
        );
        self.bindings.stochastic_sources = self
            .devices
            .iter()
            .enumerate()
            .filter_map(|(ordinal, device)| device.has_stochastic_source().then_some(ordinal))
            .collect();
        self.bindings.prepared_devices = self
            .bindings
            .order
            .iter()
            .copied()
            .filter(|&index| self.devices[index].prepared_batch_key().is_some())
            .collect();
        self.bindings.native_devices = self
            .bindings
            .order
            .iter()
            .copied()
            .filter(|&index| super::osdi::batch::native(self.devices[index].as_ref()).is_some())
            .collect();
        self.bindings.native_bsim3_v32 = self
            .devices
            .iter()
            .enumerate()
            .filter_map(|(index, device)| {
                (device.as_ref() as &dyn std::any::Any)
                    .downcast_ref::<super::bsim3::device::Bsim3>()
                    .filter(|device| device.has_native_v32_history())
                    .map(|_| index)
            })
            .collect();
        self.bindings.context_devices = self
            .bindings
            .order
            .iter()
            .copied()
            .filter(|&index| self.devices[index].needs_context_preparation())
            .collect();
        self.bindings.native_mixed = crate::devices::code_model::source::mixed_topology(
            &self.devices,
            self.elaboration_limits,
        )?;
        self.bindings.names = names;
        self.bindings.identity = Some(TopologyId::allocate()?);
        Ok(())
    }

    fn current_control_target(&self, original: usize) -> usize {
        self.bindings
            .current_controls
            .get(&original)
            .copied()
            .unwrap_or(original)
    }

    /// Bind derived shunts once to the electrical primary's stable ordinal.
    fn bind_derived_storage_shunts(&self, names: &DeviceNames) -> SpiceResult<Vec<(usize, usize)>> {
        let mut bindings = Vec::new();
        for (index, device) in self.devices.iter().enumerate() {
            let Some(name) = (device.as_ref() as &dyn std::any::Any)
                .downcast_ref::<super::passive_network::DampingShunt>()
                .and_then(super::passive_network::DampingShunt::primary_name)
            else {
                continue;
            };
            let primary = names
                .get(name)
                .ok_or_else(|| SpiceError::circuit("unbound derived storage conductance"))?;
            bindings.push((index, primary));
        }
        Ok(bindings)
    }

    fn bind_current_controls(
        &self,
        names: &DeviceNames,
    ) -> SpiceResult<std::collections::BTreeMap<usize, usize>> {
        use super::{IndependentSource, passive_network::CurrentReference};
        let mut controls = std::collections::BTreeMap::new();
        for (index, device) in self.devices.iter().enumerate() {
            let Some(spec) = (device.as_ref() as &dyn std::any::Any)
                .downcast_ref::<IndependentSource>()
                .and_then(IndependentSource::current_report)
            else {
                continue;
            };
            let Some(control) = spec.control else {
                continue;
            };
            let original = names
                .get(&spec.original)
                .ok_or_else(|| SpiceError::circuit("unbound original current control"))?;
            let target = match control {
                CurrentReference::Terminal => index,
                CurrentReference::Primary => names
                    .get(&spec.primary)
                    .ok_or_else(|| SpiceError::circuit("unbound primary current control"))?,
            };
            if controls.insert(original, target).is_some() {
                return Err(SpiceError::circuit("duplicate physical current control"));
            }
        }
        Ok(controls)
    }

    fn bind_reported_currents(
        &self,
        names: &DeviceNames,
    ) -> SpiceResult<Vec<super::passive_network::BoundCurrentReport>> {
        use super::{BranchQuantity, IndependentSource, passive_network::BoundCurrentReport};
        let branch = |index: usize| {
            let device = &self.devices[index];
            self.bindings.branch_rows[index]
                .clone()
                .enumerate()
                .find_map(|(local, row)| {
                    (device.branch_quantity(local) == BranchQuantity::Current).then_some(row)
                })
        };
        let mut reports = Vec::new();
        for (index, device) in self.devices.iter().enumerate() {
            let Some(spec) = (device.as_ref() as &dyn std::any::Any)
                .downcast_ref::<IndependentSource>()
                .and_then(IndependentSource::current_report)
            else {
                continue;
            };
            if spec.reporting.is_none() {
                continue;
            }
            let original = names
                .get(&spec.original)
                .ok_or_else(|| SpiceError::circuit("unbound original current report"))?;
            let primary = names.get(&spec.primary).and_then(branch);
            let terminal =
                branch(index).ok_or_else(|| SpiceError::circuit("current probe has no branch"))?;
            let voltage = spec
                .terminals
                .map(|node| self.bindings.unknowns.node_row(node));
            let storage = spec.storage_terminals.map_or([None; 2], |nodes| {
                nodes.map(|node| self.bindings.unknowns.node_row(node))
            });
            let report =
                BoundCurrentReport::new(spec, original, terminal, primary, voltage, storage)?;
            if branch(original).is_some() && names.get(&report.intrinsic).is_some() {
                return Err(SpiceError::circuit(format!(
                    "reported-current name collision: {}",
                    report.intrinsic
                )));
            }
            reserve(&mut reports, 1, None)?;
            reports.push(report);
        }
        reports.sort_unstable_by_key(|report| report.original_device);
        if reports
            .windows(2)
            .any(|pair| pair[0].original_device == pair[1].original_device)
        {
            return Err(SpiceError::circuit(
                "duplicate current report for one instance",
            ));
        }
        Ok(reports)
    }

    pub(crate) fn reported_currents(&self) -> &[super::passive_network::BoundCurrentReport] {
        &self.bindings.reported_currents
    }

    pub(crate) fn current_report(
        &self,
        device: usize,
    ) -> Option<&super::passive_network::BoundCurrentReport> {
        let reports = self.reported_currents();
        reports
            .binary_search_by_key(&device, |report| report.original_device)
            .ok()
            .map(|index| &reports[index])
    }

    /// Device ordinals in C's `CKTsetup`/`CKTload` order.
    fn setup_order(&self) -> Vec<usize> {
        let keys: Vec<crate::devices::setup::SetupKey<'_>> = self
            .devices
            .iter()
            .enumerate()
            .map(|(index, device)| crate::devices::setup::SetupKey {
                device_type: device.c_device_type(),
                model: self.devices[index].origin.model.as_deref(),
                generated_by: self.devices[index].origin.generated_by,
            })
            .collect();
        crate::devices::setup::setup_order(&keys)
    }

    /// The matrix elements device `index` allocates in its `DEVsetup`
    /// (`TSTALLOC` order; with `pole_zero` its `DEVpzSetup`), appended to
    /// `elements`.
    fn declare_elements(
        &self,
        index: usize,
        pole_zero_setups: u32,
        elements: &mut Vec<(usize, usize)>,
    ) -> SpiceResult<bool> {
        let coupled = self
            .bindings
            .mutual
            .setup_rows
            .get(&index)
            .map_or(&[][..], Vec::as_slice);
        let mut setup = crate::devices::setup::MatrixSetup {
            unknowns: &self.bindings.unknowns,
            branches: self.bindings.branch_rows[index].clone(),
            controls: self.controls(index)?,
            coupled,
            pole_zero: pole_zero_setups > 0,
            pole_zero_setups,
            elements,
        };
        self.devices[index].setup_matrix(&mut setup)
    }

    /// The `(row, col)` matrix elements device `index` allocates in its
    /// `DEVsetup`, in `TSTALLOC` order (`.sens` replays them into its
    /// perturbation matrix, `cktsens.c`).
    ///
    /// # Errors
    /// Stale numbering or an ordinal out of range.
    pub fn setup_elements(&self, index: usize) -> SpiceResult<Vec<(usize, usize)>> {
        self.check_numbering()?;
        if index >= self.devices.len() {
            return Err(SpiceError::circuit("device ordinal out of range"));
        }
        let mut elements = Vec::new();
        self.declare_elements(index, 0, &mut elements)?;
        Ok(elements)
    }

    /// C's `CKTsetup`: orders the devices and allocates the matrix elements
    /// they declare, in that order. A pattern that already starts with the
    /// same elements is kept, so its pivot order survives re-finalization
    /// (C sets a circuit up once).
    fn allocate_matrix(&mut self, order: Vec<usize>) -> SpiceResult<()> {
        let mut elements = self.ordered_elements(&order, 0)?;
        elements.extend(
            self.prepared_node_initializations
                .keys()
                .filter_map(|&node| self.bindings.unknowns.node_row(node).map(|row| (row, row))),
        );
        if let Some(rows) = &self.bindings.regularization_nodes {
            elements.extend(rows.iter().map(|&row| (row, row)));
        }
        self.bindings.order = order;
        let n = self.unknown_count();
        let mut slot = self.runtime.pattern.borrow_mut();
        if elements.is_empty() || n == 0 {
            return Ok(());
        }
        let allocated = crate::maths::Pattern::new(n, elements)?;
        let same = slot.as_ref().is_some_and(|current| {
            current.order() == n
                && current.len() >= allocated.len()
                && current
                    .positions()
                    .take(allocated.len())
                    .eq(allocated.positions())
        });
        if !same {
            *slot = Some(std::sync::Arc::new(allocated));
        }
        Ok(())
    }

    /// The matrix elements the devices declare ([`Device::setup_matrix`]),
    /// visited in `order`: C's `CKTsetup`, or with `pole_zero` the
    /// `DEVpzSetup` pass of `CKTpzSetup` (`cktpzset.c`) on a fresh matrix.
    fn ordered_elements(
        &self,
        order: &[usize],
        pole_zero_setups: u32,
    ) -> SpiceResult<Vec<(usize, usize)>> {
        let mut elements = Vec::new();
        for &index in order {
            self.declare_elements(index, pole_zero_setups, &mut elements)?;
        }
        Ok(elements)
    }

    /// The elements `CKTpzSetup` (`cktpzset.c`) allocates on its fresh
    /// matrix before the drive, in allocation order: every device's
    /// `DEVpzSetup` (its `DEVsetup`, except that `VSRCpzSetup` adds the
    /// branch diagonal), then any element the circuit pattern learned from
    /// a load of a device that declares none. `setups` counts the
    /// `CKTpzSetup` runs, this one included (see
    /// [`crate::devices::setup::MatrixSetup::pole_zero_setups`]).
    ///
    /// The internal nodes of a device that declares its `DEVpzSetup`
    /// elements are its own: only its declaration places them, so a learned
    /// position on one of them (from the circuit's `DEVsetup` pattern) is not
    /// added. A `DEVpzSetup` that drops an internal node (`b4set.c` re-run)
    /// therefore leaves no row for it, as SPARSE creates rows only for
    /// referenced nodes.
    /// # Errors
    /// Mismatched numbering or missing bindings.
    pub fn pole_zero_elements(&self, setups: u32) -> SpiceResult<Vec<(usize, usize)>> {
        self.check_numbering()?;
        let setups = setups.max(1);
        let mut elements = Vec::new();
        let mut private = BTreeSet::new();
        for index in self.load_order() {
            if self.declare_elements(index, setups, &mut elements)? {
                private.extend(
                    self.devices[index]
                        .origin
                        .internal_nodes
                        .iter()
                        .filter_map(|&node| self.bindings.unknowns.node_row(node)),
                );
            }
        }
        if let Some(pattern) = self.matrix_pattern() {
            let known: BTreeSet<(usize, usize)> = elements.iter().copied().collect();
            for position in pattern.positions() {
                if !known.contains(&position)
                    && !private.contains(&position.0)
                    && !private.contains(&position.1)
                {
                    elements.push(position);
                }
            }
        }
        Ok(elements)
    }

    /// C `CKTconvTest`: every device's convergence test, in `CKTload` order,
    /// after a Newton pass whose iterate converged; `true` at the first
    /// device that has not converged.
    ///
    /// # Errors
    /// Mismatched numbering or a device evaluation failure.
    pub fn convergence_test(&self, request: &ConvergenceRequest<'_>) -> SpiceResult<bool> {
        self.prepare_run().convergence_test(request)
    }

    fn convergence_prepared(
        &self,
        run: &PreparedRun<'_>,
        request: &ConvergenceRequest<'_>,
    ) -> SpiceResult<bool> {
        self.validate_history(request.history)?;
        request.history.check_trial(request.trial)?;
        let n = self.unknown_count();
        if request.solution.len() != n
            || request.previous.len() != n
            || request.trial.values().len() != self.bindings.state_len
        {
            return Err(SpiceError::circuit(
                "convergence test does not match the circuit numbering",
            ));
        }
        let point = run.point(request.model_context)?;
        let order = point
            .convergence
            .as_deref()
            .unwrap_or(&self.bindings.lifecycle.convergence);
        for &index in order {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.convergence_visits += 1);
            let context = crate::devices::traits::ConvergenceContext {
                unknowns: &self.bindings.unknowns,
                solution: request.solution,
                previous: request.previous,
                controls: self.controls(index)?,
                branch: self.bindings.branch_rows[index].clone().next(),
                integration: request.integration,
                states: &request.trial.values()[self.bindings.state_rows[index].clone()],
                history: request.history,
                state_range: self.bindings.state_rows[index].clone(),
                phase: request.trial.phase(),
                model_context: request.model_context,
                time: request.time,
                reltol: request.reltol,
                abstol: request.abstol,
                vntol: request.vntol,
            };
            let hook = point
                .device(self, index)
                .convergence_hook()
                .ok_or_else(|| {
                    SpiceError::circuit(
                        "finalized convergence capability changed without rebinding",
                    )
                })?;
            if hook.convergence_test(&context)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Device ordinals in finalized `CKTload` order.
    pub(crate) fn load_order(&self) -> impl Iterator<Item = usize> + '_ {
        self.bindings.order.iter().copied()
    }

    /// `vsrctemp.c` (`VSRCtemp`, run before every analysis): the RF port
    /// numbers must be exactly `1..=N` for `N` ports. A number above `N` is
    /// "incorrect port ordering" (a gap or an out-of-range index), a repeated
    /// one a "duplicate port Index"; both are fatal in C.
    fn check_port_numbering(&self) -> SpiceResult<()> {
        let ports: Vec<_> = self
            .devices
            .iter()
            .filter_map(|device| device.rf_port().map(|port| (device.name(), port.number)))
            .collect();
        let mut seen = BTreeSet::new();
        for (name, number) in &ports {
            if *number > ports.len() {
                return Err(SpiceError::circuit(format!(
                    "{name}: incorrect port ordering (portnum {number} with {} port(s); \
                     ports must be numbered 1..=N)",
                    ports.len()
                )));
            }
            if !seen.insert(*number) {
                return Err(SpiceError::circuit(format!(
                    "{name}: duplicate port Index {number}"
                )));
            }
        }
        Ok(())
    }

    /// Borrow the validated incidence of the current circuit. Device
    /// terminals already follow `CKTbindNode` order; no redundant adjacency
    /// snapshot is needed. A borrow cannot survive a topology edit.
    ///
    /// # Errors
    /// Dangling terminals or duplicate device names, as in
    /// [`Circuit::finalize`]. No circuit state is changed on failure.
    pub fn incidence(&self) -> SpiceResult<CircuitIncidence<'_>> {
        if self.bindings.identity.is_none() {
            self.validate_topology()?;
        }
        Ok(CircuitIncidence {
            nodes: self.nodes.len(),
            devices: &self.devices,
        })
    }

    /// Validate exactly the incidence constraints enforced by `incidence()`,
    /// without constructing a graph just to discard it. Build the lookup index
    /// in the same pass. Keep the existing Unicode duplicate-name rule as
    /// well as ASCII case-insensitive reference resolution.
    fn validate_topology(&self) -> SpiceResult<DeviceNames> {
        let mut names = DeviceNames::default();
        let mut unicode = self
            .devices
            .iter()
            .any(|d| !d.name().is_ascii())
            .then(BTreeSet::new);
        for (index, device) in self.devices.iter().enumerate() {
            for terminal in device.terminals() {
                if self.nodes.node(*terminal).is_none() {
                    return Err(SpiceError::circuit(format!(
                        "device {} refers to {terminal}, which is not in the node table",
                        device.name()
                    )));
                }
            }
            let duplicate = unicode.as_mut().map_or_else(
                || names.get(device.name()).is_some(),
                |seen| !seen.insert(device.name().to_lowercase()),
            );
            if duplicate || self.is_absent_storage(device.name()) {
                return Err(SpiceError::circuit(format!(
                    "duplicate instance name '{}'",
                    device.name()
                )));
            }
            names.insert(device.name(), index);
        }
        for name in names.0.keys() {
            if let Some((base, branch)) = winding_reference(name)
                && let Some(index) = names.get(base)
                && branch < self.devices[index].branch_currents()
                && self.devices[index].branch_quantity(branch)
                    == super::BranchQuantity::WindingCurrent(branch)
            {
                return Err(SpiceError::circuit(format!(
                    "instance name '{name}' collides with a winding current"
                )));
            }
        }
        Ok(names)
    }

    /// Adds a device, checking that its terminals are already in the node table
    /// and that its name is not taken.
    ///
    /// # Errors
    ///
    /// [`SpiceError::Circuit`] on a dangling terminal or a duplicate name.
    pub fn add_device(&mut self, device: Box<dyn Device>) -> SpiceResult<()> {
        for terminal in device.terminals() {
            if self.nodes.node(*terminal).is_none() {
                return Err(SpiceError::circuit(format!(
                    "device {} refers to {terminal}, which is not in the node table",
                    device.name()
                )));
            }
        }
        if self.device(device.name()).is_some() || self.is_absent_storage(device.name()) {
            return Err(SpiceError::circuit(format!(
                "duplicate instance name '{}'",
                device.name()
            )));
        }
        let size = self
            .elaboration_size()?
            .checked_add(ElaborationSize::new(1, 0, device.state_count()), None)?;
        self.elaboration_limits.check(size, None)?;
        Self::validate_conditional_network_topology(
            self.devices.iter(),
            None,
            Some(device.as_ref()),
        )?;
        self.devices
            .try_reserve(1)
            .map_err(|error| resource_error(None, format!("cannot reserve device: {error}")))?;
        let internal = device
            .terminals()
            .iter()
            .copied()
            .filter(|&node| {
                self.nodes
                    .node(node)
                    .is_some_and(|node| node.kind == NodeKind::Internal)
            })
            .collect();
        self.invalidate_topology();
        self.devices.push(ElaboratedDevice {
            device,
            origin: DeviceOrigin {
                internal_nodes: internal,
                ..DeviceOrigin::default()
            },
        });
        Ok(())
    }

    /// Append an already budgeted device graph without synthesizing a netlist.
    /// Node ownership is assigned once, to the first device in the graph.
    pub(super) fn add_prepared_devices(
        &mut self,
        size: ElaborationSize,
        build: impl FnOnce(&mut crate::primitives::NodeAppend<'_>) -> SpiceResult<Vec<Box<dyn Device>>>,
    ) -> SpiceResult<()> {
        let existing = self.elaboration_size()?;
        self.elaboration_limits
            .check(existing.checked_add(size, None)?, None)?;
        let mut seen: BTreeSet<_> = self
            .devices
            .iter()
            .map(|d| d.name().to_lowercase())
            .chain(self.absent_storage.names.iter().cloned())
            .collect();
        let devices = &mut self.devices;
        let staged = self.nodes.transaction(|nodes| {
            let mark = nodes.len();
            let generated = build(nodes)?;
            self.absent_storage.validate_voltage_binding(nodes)?;
            let mut staged = Vec::new();
            reserve(&mut staged, generated.len(), None)?;
            for device in generated {
                if !seen.insert(device.name().to_lowercase()) {
                    return Err(SpiceError::circuit(format!(
                        "duplicate instance name '{}'",
                        device.name()
                    )));
                }
                if device
                    .terminals()
                    .iter()
                    .any(|&id| nodes.node(id).is_none())
                {
                    return Err(SpiceError::circuit(
                        "prepared device refers to an unknown node",
                    ));
                }
                let model = super::osdi::batch::native(device.as_ref())
                    .and_then(Device::model_name)
                    .map(str::to_ascii_lowercase);
                staged.push(ElaboratedDevice {
                    device,
                    origin: DeviceOrigin {
                        model,
                        ..DeviceOrigin::default()
                    },
                });
            }
            let actual = ElaborationSize::new(
                staged.len(),
                nodes.len() - mark,
                Self::declared_state_slots(&staged, None)?,
            );
            if actual != size {
                return Err(SpiceError::circuit(
                    "prepared graph differs from its elaboration budget",
                ));
            }
            if let Some(first) = staged.first_mut() {
                first.origin.internal_nodes = nodes.nodes()[mark..]
                    .iter()
                    .filter(|node| {
                        matches!(node.kind, NodeKind::Internal | NodeKind::BranchCurrent)
                    })
                    .map(|node| node.id)
                    .collect();
            }
            Self::validate_conditional_network_topology(
                devices.iter().chain(staged.iter()),
                None,
                None,
            )?;
            reserve(devices, staged.len(), None)?;
            Ok(staged)
        })?;
        self.invalidate_topology();
        self.devices.extend(staged);
        Ok(())
    }

    /// Branch rows by device ordinal, after finalization.
    pub fn branch_rows(&self, index: usize) -> Option<std::ops::Range<usize>> {
        self.bindings.identity.as_ref()?;
        self.bindings.branch_rows.get(index).cloned()
    }

    pub(crate) fn convergence_kinds(&self) -> &[crate::devices::ConvergenceKind] {
        &self.bindings.convergence_kinds
    }

    pub(crate) const fn continuation_diagonal(&self) -> Real {
        self.runtime.continuation_diagonal.get()
    }

    pub(crate) fn set_continuation_diagonal(&self, value: Real) {
        self.runtime.continuation_diagonal.set(value);
    }

    pub(crate) fn regularization_nodes(&self) -> Option<&[usize]> {
        self.bindings.regularization_nodes.as_deref()
    }

    /// Stamp the requested conductance only on original electrical KCL rows.
    pub(crate) fn stamp_nodal_regularization(
        &self,
        matrix: &mut SparseMatrix,
        conductance: Real,
    ) -> SpiceResult<()> {
        if let Some(rows) = self.regularization_nodes()
            && conductance > 0.
        {
            for &row in rows {
                matrix.add(row, row, conductance)?;
            }
        }
        Ok(())
    }

    pub(crate) fn private_storage_rows(&self) -> &[(usize, usize)] {
        &self.bindings.private_storage_rows
    }

    /// The name of every unknown by matrix row, as ngspice names them
    /// (`CKTnodName`): the node name, or `<device>#branch` for a branch
    /// current (`CKTmkCur`; a device's further branches add their ordinal).
    /// Solver diagnostics use them (`singular matrix:  check node X`).
    pub fn unknown_names(&self) -> crate::maths::UnknownNames {
        let n = self.unknown_count();
        if let Some(names) = &*self.runtime.unknown_names.borrow()
            && names.len() == n
        {
            return std::sync::Arc::clone(names);
        }
        let mut names: Vec<String> = (0..n).map(|row| format!("row {row}")).collect();
        for node in self.nodes.nodes() {
            if let Some(row) = self.bindings.unknowns.node_row(node.id)
                && let Some(name) = names.get_mut(row)
            {
                name.clone_from(&node.name);
            }
        }
        for (device, range) in self.devices.iter().zip(&self.bindings.branch_rows) {
            for (k, row) in range.clone().enumerate() {
                if let Some(name) = names.get_mut(row) {
                    *name = if k == 0 {
                        format!("{}#branch", device.name())
                    } else {
                        format!("{}#branch{}", device.name(), k + 1)
                    };
                }
            }
        }
        let names: crate::maths::UnknownNames = names.into();
        *self.runtime.unknown_names.borrow_mut() = Some(std::sync::Arc::clone(&names));
        names
    }

    /// State slots by device ordinal, after finalization. Slots are not
    /// matrix rows.
    pub fn state_rows(&self, index: usize) -> Option<std::ops::Range<usize>> {
        self.bindings.identity.as_ref()?;
        self.bindings.state_rows.get(index).cloned()
    }

    /// Total number of state slots, after finalization.
    #[must_use = "the state length determines the required device history storage"]
    pub const fn state_len(&self) -> usize {
        self.bindings.state_len
    }

    /// Create an empty history bound to the finalized circuit.
    ///
    /// Identical fresh histories share the immutable initial revision.
    ///
    /// # Errors
    /// The circuit has no validated topology.
    pub fn state_history(&self) -> SpiceResult<StateHistory> {
        self.make_state_history(true)
    }

    /// A physical trial history without analysis-to-analysis carry state.
    pub(crate) fn independent_state_history(&self) -> SpiceResult<StateHistory> {
        self.make_state_history(false)
    }

    fn make_state_history(&self, carry: bool) -> SpiceResult<StateHistory> {
        Ok(StateHistory::bound(
            self.topology_id()?,
            Arc::clone(&self.bindings.state_rows),
            self.bindings.state_len,
            Arc::clone(&self.runtime.initial_revision.borrow()),
            self.runtime
                .carried_state
                .borrow()
                .as_ref()
                .filter(|snapshot| carry && self.snapshot_matches(snapshot))
                .map(|snapshot| Arc::clone(&snapshot.values)),
            DelayHistories::new(
                self.bindings.lifecycle.delay_layout.clone(),
                self.bindings
                    .lifecycle
                    .delays
                    .iter()
                    .map(|&index| {
                        self.devices[index]
                            .delay_line()
                            .map(super::delay::DelayLine::new_history)
                            .ok_or_else(|| {
                                SpiceError::circuit(
                                    "finalized delay capability changed without rebinding",
                                )
                            })
                    })
                    .collect::<SpiceResult<Vec<_>>>()?,
            ),
        ))
    }

    pub(super) fn validate_history(&self, history: &StateHistory) -> SpiceResult<()> {
        if !history.matches_topology(self.topology_id()?) {
            return Err(SpiceError::circuit(
                "state history belongs to a different finalized topology",
            ));
        }
        Ok(())
    }

    /// Whether any device has a delay history (a transmission line).
    #[must_use = "the presence of delay lines determines whether delay history must be maintained"]
    pub fn has_delay_lines(&self) -> bool {
        if self.bindings.identity.is_some() {
            !self.bindings.lifecycle.delays.is_empty()
        } else {
            self.devices
                .iter()
                .any(|device| device.delay_line().is_some())
        }
    }

    /// C's `MODEINITSMSIG` load at the operating point `bias` (`acan.c`,
    /// `distoan.c`, `noisean.c`, `pzan.c`) as far as it outlives the
    /// analysis: the state slots devices write there and later analyses read
    /// ([`Device::small_signal_state`]), recorded into the state vector this
    /// circuit carries forward.
    ///
    /// # Errors
    /// Stale numbering, a bias of the wrong size, or device physics errors.
    pub fn record_small_signal_state(
        &self,
        context: &ModelContext,
        bias: &crate::maths::Vector,
    ) -> SpiceResult<()> {
        self.prepare_run().record_small_signal_state(context, bias)
    }

    fn record_small_signal_state_prepared(
        &self,
        run: &PreparedRun<'_>,
        context: &ModelContext,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.check_numbering()?;
        if bias.len() != self.unknown_count() {
            return Err(SpiceError::circuit("small-signal state bias dimensions"));
        }
        let mut state = self
            .runtime
            .carried_state
            .borrow()
            .as_ref()
            .filter(|snapshot| self.snapshot_matches(snapshot))
            .map_or_else(
                || vec![0.; self.bindings.state_len],
                |snapshot| snapshot.values.to_vec(),
            );
        self.small_signal_slots(run, context, bias, &mut state)?;
        let snapshot = self.bind_state(state)?;
        *self.runtime.carried_state.borrow_mut() = Some(snapshot);
        self.runtime.initial_revision.replace(Arc::new(()));
        Ok(())
    }

    fn small_signal_slots(
        &self,
        run: &PreparedRun<'_>,
        context: &ModelContext,
        bias: &Vector,
        state: &mut [Real],
    ) -> SpiceResult<()> {
        let operating = crate::devices::distortion::DistortionContext::new(
            context,
            &self.bindings.unknowns,
            bias,
        )?;
        let point = run.point(context)?;
        for index in 0..self.devices.len() {
            let rows = self.bindings.state_rows[index].clone();
            if let Some(slots) = state.get_mut(rows) {
                point
                    .device(self, index)
                    .small_signal_state(&operating, slots)?;
            }
        }
        Ok(())
    }

    /// Mix the accepted reference state with converged trial slots of devices
    /// whose explicit constitutive law uses the solved bias instead.
    pub(crate) fn bias_small_signal_snapshot(
        &self,
        trial: &TrialState,
    ) -> SpiceResult<StateSnapshot> {
        let history = self.state_history()?;
        let mut values = history
            .accepted(1)
            .map_or_else(|| vec![0.; history.len()], <[Real]>::to_vec);
        for (index, device) in self.devices.iter().enumerate() {
            if device.small_signal_uses_trial_state() {
                let range = self.bindings.state_rows[index].clone();
                let source = trial
                    .slice(range.clone())
                    .ok_or_else(|| SpiceError::circuit("missing solved device state"))?;
                values
                    .get_mut(range)
                    .ok_or_else(|| SpiceError::circuit("invalid small-signal device state"))?
                    .copy_from_slice(source);
            }
        }
        self.bind_state(values)
    }

    /// Keeps the final accepted transient load's device state for later
    /// analyses (`dctran.c`: instance fields outlive the transient). Called
    /// only after the whole transient succeeds, never on a rejected trial.
    ///
    /// # Errors
    /// Stale numbering, a mismatched history, or no accepted point.
    pub(crate) fn record_final_transient_state(&self, history: &StateHistory) -> SpiceResult<()> {
        self.check_numbering()?;
        self.validate_history(history)?;
        let state = history.accepted_snapshot(1).ok_or_else(|| {
            SpiceError::circuit("a completed transient has no accepted device state")
        })?;
        let snapshot = self.bind_state(state)?;
        *self.runtime.final_transient.borrow_mut() = Some(snapshot);
        Ok(())
    }

    /// Explicitly bind supplied finite state values to this finalized circuit.
    ///
    /// # Errors
    /// Stale topology, incorrect length or nonfinite values.
    pub fn bind_state(&self, values: impl Into<Arc<[Real]>>) -> SpiceResult<StateSnapshot> {
        let topology = self.topology_id()?;
        let values = values.into();
        if values.len() != self.bindings.state_len || values.iter().any(|value| !value.is_finite())
        {
            return Err(SpiceError::circuit(
                "invalid state snapshot dimensions/values",
            ));
        }
        Ok(StateSnapshot { values, topology })
    }

    fn snapshot_matches(&self, snapshot: &StateSnapshot) -> bool {
        self.bindings.identity == Some(snapshot.topology)
    }

    pub(super) fn snapshot_values<'a>(
        &self,
        state: Option<&'a StateSnapshot>,
    ) -> SpiceResult<Option<&'a [Real]>> {
        self.check_numbering()?;
        if state.is_some_and(|snapshot| !self.snapshot_matches(snapshot)) {
            return Err(SpiceError::circuit(
                "state snapshot belongs to a different finalized topology",
            ));
        }
        Ok(state.map(StateSnapshot::values))
    }

    /// A snapshot of the last successful transient's final load state, in
    /// [`Self::state_rows`] order. Unlike the final solution, this retains
    /// the actual load's limited voltages and derived instance quantities.
    /// [`Self::inherit_from`] carries it to the next analysis. A changed
    /// device/state layout invalidates it; re-finalizing the same circuit
    /// preserves it. It is not an integration history.
    #[must_use = "the returned transient state is required to inspect or reuse the final solution"]
    pub fn final_transient_state(&self) -> Option<Vec<Real>> {
        self.runtime
            .final_transient
            .borrow()
            .as_ref()
            .filter(|state| self.snapshot_matches(state))
            .map(|state| state.values.to_vec())
    }

    pub(crate) fn topology_id(&self) -> SpiceResult<TopologyId> {
        self.bindings
            .identity
            .ok_or_else(|| SpiceError::circuit("circuit topology is stale or not finalized"))
    }

    pub(super) fn intrinsic_current_device_index(&self, name: &str) -> Option<usize> {
        let original = name.strip_suffix("#intrinsic")?;
        let index = self.bindings.names.get(original)?;
        let report = self.current_report(index)?;
        (report.intrinsic == name && self.devices[index].expression_current_branch().is_some())
            .then_some(index)
    }

    /// Bind an ordinary instance or an explicitly named physical winding.
    pub(crate) fn current_reference(&self, name: &str) -> Option<(usize, Option<usize>)> {
        self.bindings.names.current_reference(&self.devices, name)
    }

    pub(super) fn observation_device_index(&self, name: &str) -> Option<usize> {
        self.bindings.names.get(name)
    }

    pub(super) fn check_numbering(&self) -> SpiceResult<()> {
        self.topology_id().map(drop)
    }

    /// The resistor named `name` (case-insensitive) and its device ordinal,
    /// identified by [`Device::resistor_metadata`], never by the name's first
    /// letter.
    #[must_use = "the returned index and metadata identify the resistor and its parameters"]
    pub fn resistor(&self, name: &str) -> Option<(usize, ResistorMetadata)> {
        let index = self.device_index(name)?;
        self.devices[index]
            .resistor_metadata()
            .map(|metadata| (index, metadata))
    }

    /// An immutable per-point override of resistor `name`'s supplied scalar.
    /// Carry it in a [`ModelContext`] ([`ModelContext::with_resistor_override`]);
    /// no device changes. See [`crate::devices::sweep`] for supplied-versus-effective
    /// semantics.
    ///
    /// # Errors
    /// [`SpiceError::Circuit`] if `name` is not a resistor, or `supplied` is
    /// nonfinite, zero, or has a nonfinite conductance.
    pub fn resistor_override(&self, name: &str, supplied: Real) -> SpiceResult<ResistorOverride> {
        self.bind_resistor_target(name)?.at_resistance(supplied)
    }

    /// The effective resistance (ohms) `target` stamps under `context`'s
    /// temperatures: the supplied scalar with the device's own temperature, TC,
    /// scale and multiplicity laws applied. Nothing is mutated.
    ///
    /// # Errors
    /// A stale override, an invalid context, or an invalid derived value.
    pub fn effective_resistance(
        &self,
        target: &ResistorOverride,
        context: &ModelContext,
    ) -> SpiceResult<Real> {
        if target.topology() != self.topology_id()? {
            return Err(SpiceError::circuit("foreign or stale resistor override"));
        }
        let device = self
            .devices
            .get(target.device())
            .ok_or_else(|| SpiceError::circuit("stale resistor override"))?;
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        device.resistor_effective(target.supplied(), context)
    }

    /// The device named `name` (case-insensitive) and its ordinal, with the
    /// canonical keyword of its swept instance parameter `keyword`
    /// ([`Device::instance_parameter`]), the target of `.dc @name[keyword]`.
    ///
    /// # Errors
    /// [`SpiceError::Unsupported`] when no device is named `name` or C has no
    /// settable real instance parameter `keyword` on it (C `dctrcurv.c`
    /// rejects both); [`SpiceError::NotYetPorted`] when C sweeps it but this
    /// port does not yet.
    pub fn instance_parameter(
        &self,
        name: &str,
        keyword: &str,
    ) -> SpiceResult<(usize, ParameterKey)> {
        let Some(index) = self.device_index(name) else {
            return Err(SpiceError::Unsupported {
                feature: format!("DC sweep parameter target: no instance named {name}"),
                location: None,
            });
        };
        let device = &self.devices[index];
        if device.origin.prepared_network == Some(PreparedNetworkRole::StoragePrimary)
            && !super::passive::contextual_primary_parameter(device.as_ref(), keyword)
        {
            return Err(SpiceError::Unsupported {
                feature: format!(
                    "prepared storage network {name}: re-elaborate the source occurrence to change {keyword}"
                ),
                location: None,
            });
        }
        if let Some(parameter) = device.bind_numeric_parameter(keyword) {
            return Ok((index, parameter));
        }
        if crate::devices::sweep::c_instance_parameter_known(device.designator(), keyword) {
            return Err(SpiceError::not_yet_ported(
                format!(
                    "DC sweep of instance parameter {keyword} of {}",
                    device.name()
                ),
                "src/spicelib/analysis/dctrcurv.c (DCTfindInstParam, DCTsetInstParam)",
            ));
        }
        Err(SpiceError::Unsupported {
            feature: format!(
                "DC sweep parameter target: {} has no settable real instance parameter {keyword}",
                device.name()
            ),
            location: None,
        })
    }

    /// An immutable per-point override giving instance `name`'s parameter
    /// `keyword` the value `value` (`.dc @name[keyword]`). Carry it in a
    /// [`ModelContext`] ([`ModelContext::with_instance_override`]); no device
    /// changes. The value is validated by building the replacement once at
    /// `context`.
    ///
    /// # Errors
    /// As [`Self::instance_parameter`], or an invalid value.
    pub fn instance_override(
        &self,
        name: &str,
        keyword: &str,
        value: Real,
        context: &ModelContext,
    ) -> SpiceResult<InstanceOverride> {
        let target = self
            .bind_instance_target(name, keyword)?
            .at_source(value, context.geometry_scale)?;
        self.devices[target.device()].with_bound_parameter(
            target.parameter(),
            target.value(),
            context,
        )?;
        Ok(target)
    }

    /// Bind the device's canonical numeric setter to this finalized topology.
    /// No trial value or throwaway device construction is needed.
    ///
    /// # Errors
    /// Unfinalized topology, unknown device or unsupported parameter.
    pub fn bind_instance_target(&self, name: &str, keyword: &str) -> SpiceResult<InstanceTarget> {
        let (index, parameter) = self.instance_parameter(name, keyword)?;
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.bindings += 1);
        Ok(InstanceTarget::new(
            self.topology_id()?,
            index,
            parameter,
            self.devices[index].parameter_geometry_scale(parameter),
        ))
    }

    /// Bind a resistor's supplied (not effective) resistance via its metadata.
    ///
    /// # Errors
    /// Unfinalized topology or target is not a resistor.
    pub fn bind_resistor_target(&self, name: &str) -> SpiceResult<InstanceTarget> {
        let (index, _) = self
            .resistor(name)
            .ok_or_else(|| SpiceError::circuit(format!("{name} is not a resistor")))?;
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.bindings += 1);
        Ok(InstanceTarget::new(
            self.topology_id()?,
            index,
            ParameterKey::Native("resistance"),
            GeometryScale::Identity,
        ))
    }

    /// A DC value override of the independent V or I source `name`, as
    /// `dctrcurv.c` applies it to the swept source (`dcValue`, `dcGiven`).
    ///
    /// # Errors
    /// An unknown name, a device that is not an independent source, or a
    /// nonfinite value.
    pub fn source_override(
        &self,
        name: &str,
        value: Real,
        context: &ModelContext,
    ) -> SpiceResult<InstanceOverride> {
        let target = self.bind_source_override(name, value)?;
        self.devices[target.device()].with_instance_parameter("dc", value, context)?;
        Ok(target)
    }

    /// Bind an independent V/I source's DC setter without a trial value.
    ///
    /// # Errors
    /// Unfinalized topology, unknown name or non-source device.
    pub fn bind_source_target(&self, name: &str) -> SpiceResult<InstanceTarget> {
        let index = self
            .device_index(name)
            .filter(|&i| self.devices[i].input_source().is_some())
            .ok_or_else(|| SpiceError::circuit("invalid or unknown DC source override"))?;
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.bindings += 1);
        Ok(InstanceTarget::new(
            self.topology_id()?,
            index,
            ParameterKey::Native("dc"),
            GeometryScale::Identity,
        ))
    }

    pub(crate) fn bind_source_override(
        &self,
        name: &str,
        value: Real,
    ) -> SpiceResult<InstanceOverride> {
        self.bind_source_target(name)?.at(value)
    }

    /// The Newton load of the single device at ordinal `index`, with `device`
    /// (the circuit's own or a stand-in with the same terminals, branch rows
    /// and state layout) in its place: C's `DEVload` of one isolated instance,
    /// as `.sens` performs it (`cktsens.c`). Contributions are added to
    /// `matrix` and `rhs`; mutual-inductance terms are those of the circuit's
    /// own devices.
    ///
    /// # Errors
    /// Stale numbering, an ordinal out of range, mismatched dimensions or a
    /// device failure.
    pub fn load_device(
        &self,
        index: usize,
        device: &dyn Device,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        trial: &mut TrialState,
    ) -> SpiceResult<()> {
        self.validate_history(request.history)?;
        request.history.check_trial(trial)?;
        self.check_matrix_pattern(matrix)?;
        let n = self.unknown_count();
        if index >= self.devices.len()
            || matrix.rows() != n
            || matrix.cols() != n
            || rhs.len() != n
            || request.solution.len() != n
            || request.history.len() != self.bindings.state_len
            || trial.values().len() != self.bindings.state_len
        {
            return Err(SpiceError::circuit(
                "single-device load does not match the circuit numbering",
            ));
        }
        let mutual = self.prepared_mutual_terms(request.model_context)?;
        self.stamp_isolated(
            index,
            device,
            request,
            matrix,
            StampRhs::dense(rhs),
            request.history.device_of(trial, index)?,
            &mutual,
            None,
        )
    }

    /// A checked isolated load's shared stamping path. Observations reuse the
    /// point's already prepared coupling terms for every isolated device.
    #[expect(
        clippy::too_many_arguments,
        reason = "explicit isolated load and its prepared coupling inputs"
    )]
    pub(super) fn stamp_isolated(
        &self,
        index: usize,
        device: &dyn Device,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: StampRhs<'_>,
        states: DeviceState<'_>,
        mutual: &[Vec<MutualTerm>],
        ltra: Option<&mut LtraWorkspace>,
    ) -> SpiceResult<()> {
        let states = states.with_ltra(ltra, request.history, index);
        device.stamp(&mut StampContext {
            matrix,
            rhs,
            unknowns: &self.bindings.unknowns,
            nodes: &self.nodes,
            solution: request.solution,
            temperature: request.model_context.temperature,
            nominal_temperature: request.model_context.nominal_temperature,
            gmin: request.model_context.gmin,
            configured_gmin: request.model_context.configured_gmin,
            reltol: request.model_context.reltol,
            frequency: request.model_context.frequency,
            mode: request.mode,
            analysis_kind: request.model_context.analysis_kind,
            bias_analysis: request.model_context.bias_analysis,
            branches: self.bindings.branch_rows[index].clone(),
            controls: self.controls(index)?,
            mutual: mutual.get(index).map_or(&[], Vec::as_slice),
            integration: request.integration,
            states,
            forcing: request.forcing,
            source_factor: request.model_context.source_factor,
            // An isolated load has no preceding voltage source.
            voltage_source_value: &mut 0.,
        })
    }

    /// The small-signal assembly of the single device at ordinal `index`, with
    /// the selected AC sensitivity load in its place, added to `system` (C's `DEVacLoad` of one
    /// isolated instance, as `.sens` performs it). An inductor stamps no
    /// mutual-inductance terms: `.sens` loads each K's `MUTacLoad` as a device
    /// of its own. `bias` and `state` are as for
    /// [`Self::small_signal_system_at`].
    ///
    /// # Errors
    /// Stale numbering, an ordinal out of range, mismatched dimensions or
    /// unsupported device physics.
    pub fn assemble_sensitivity_ac(
        &self,
        index: usize,
        load: &crate::devices::sensitivity::AcSensitivityLoad,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
        system: &mut crate::devices::linear::LinearSystem,
    ) -> SpiceResult<()> {
        let state = self.snapshot_values(state)?;
        let n = self.unknown_count();
        if index >= self.devices.len()
            || bias.len() != n
            || system.a.rows() != n
            || system.e.rows() != n
            || state.is_some_and(|state| state.len() != self.bindings.state_len)
        {
            return Err(SpiceError::circuit(
                "single-device small-signal assembly does not match the circuit numbering",
            ));
        }
        let range = &self.bindings.branch_rows[index];
        let mut linear = crate::devices::linear::LinearContext {
            model_context: context,
            system,
            unknowns: &self.bindings.unknowns,
            branch: (!range.is_empty()).then_some(range.start),
            controls: self.controls(index)?,
            mutual: &[],
            states: match state {
                Some(state) => Some(
                    state
                        .get(self.bindings.state_rows[index].clone())
                        .ok_or_else(|| SpiceError::circuit("bias state is too short"))?,
                ),
                None => None,
            },
            pole_zero_statements: None,
            pole_zero_setups: 0,
        };
        load.assemble(&mut linear, bias)
    }

    /// Disposable devices carrying the context's resistor and instance-parameter
    /// overrides, as `(device ordinal, replacement)`. The circuit's own devices
    /// are untouched; callers stamp the replacement instead of the original for
    /// that ordinal. Several instance overrides of one device are applied in
    /// slot order to the same replacement.
    /// Rebind stochastic source streams to the caller's candidate identity.
    /// The replacement preserves terminals, branch rows and device state
    /// layout so finalized topology and symbolic matrices remain valid.
    pub(crate) fn reseed_stochastic_sources(&mut self, identity: u64) {
        if !self.bindings.stochastic_sources.is_empty() {
            self.invalidate_prepared_context();
        }
        for &ordinal in &self.bindings.stochastic_sources {
            if let Some(source) = self.devices.get_mut(ordinal)
                && let Some(replacement) = source.device.with_stochastic_candidate(identity)
            {
                source.device = replacement;
            }
        }
    }

    fn invalidate_prepared_context(&mut self) {
        if let Some(point) = self.runtime.prepared_idle.get_mut() {
            point.context_valid = false;
        }
    }

    /// Start one native task, including its accepted setup and temperature pass.
    /// Elaboration has already staged the first pass; a changed first-task
    /// context replaces that projection instead of advancing it twice.
    pub(crate) fn begin_native_task(&self, context: &ModelContext) -> SpiceResult<()> {
        use super::bsim3::device::{Bsim3, NativeSetupEvent};
        let event = if self.native_task_started.get() {
            NativeSetupEvent::NextTask
        } else {
            NativeSetupEvent::FirstTask
        };
        Bsim3::advance_native_v32(
            &self.devices,
            &self.bindings.native_bsim3_v32,
            context,
            event,
        )?;
        self.native_task_started.set(true);
        Ok(())
    }

    /// Restore the source-native setup projection before the next task.
    pub(crate) fn reset_native_task(&self, context: &ModelContext) -> SpiceResult<()> {
        use super::bsim3::device::{Bsim3, NativeSetupEvent};
        Bsim3::advance_native_v32(
            &self.devices,
            &self.bindings.native_bsim3_v32,
            context,
            NativeSetupEvent::Reset,
        )?;
        self.native_task_started.set(false);
        Ok(())
    }

    /// One real native temperature event; does not apply LMLT.
    pub(crate) fn native_temperature_pass(&self, context: &ModelContext) -> SpiceResult<()> {
        use super::bsim3::device::{Bsim3, NativeSetupEvent};
        Bsim3::advance_native_v32(
            &self.devices,
            &self.bindings.native_bsim3_v32,
            context,
            NativeSetupEvent::Temperature,
        )
    }

    /// Clear analysis-scoped accepted/trial state when an optimizer session
    /// changes its candidate. Preserve finalized bindings, sparse pattern and
    /// prepared names; only independent simulation state is invalidated.
    pub(crate) fn clear_candidate_analysis_state(&mut self) {
        self.runtime.continuation_diagonal.set(0.);
        self.runtime.completed.clear();
        self.runtime.carried_state.get_mut().take();
        self.runtime.final_transient.get_mut().take();
        self.runtime.fixed_stamps.get_mut().forget();
        self.runtime.mutual_evaluation.get_mut().take();
        *self.runtime.initial_revision.get_mut() = Arc::new(());
    }

    /// Prepare a complete proposed overlay before changing the published
    /// override list. Ordinary replacements and mutual terms validate first;
    /// the prepared plan then stages all physical lanes as one transaction.
    fn prepare_candidate_overrides(
        &self,
        context: &ModelContext,
        overrides: &[CandidateNumericOverride],
    ) -> SpiceResult<()> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.replacement_validations += 1);
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        let run = self.prepare_run();
        let (staged, mutual) = {
            let previous = run.point.borrow();
            let previous = previous.as_ref();
            let staged = self.replacements_with_overrides(context, overrides, previous)?;
            let mutual = self
                .mutual_terms_with_devices(context, |index| staged.device(self, previous, index))?;
            let inputs = PreparedRun::dc_device_context(context);
            for index in staged
                .devices
                .iter()
                .map(|(index, _)| *index)
                .chain(staged.retained.iter().copied())
            {
                let device = staged.device(self, previous, index);
                if device.prepared_batch_key().is_none() {
                    device.validate_dc_inputs(&inputs)?;
                }
            }
            (staged, mutual)
        };
        run.install_point(context, staged, std::cell::OnceCell::from(mutual))
    }

    /// Validate and publish an optimizer candidate in one transaction.
    /// The next analysis leases the physical preparation used by validation,
    /// rather than preparing an independent copy of changed instances.
    pub(crate) fn commit_candidate_overrides(
        &mut self,
        context: &ModelContext,
        overrides: Vec<CandidateNumericOverride>,
    ) -> SpiceResult<()> {
        self.prepare_candidate_overrides(context, &overrides)?;
        self.runtime.candidate_overrides = overrides;
        self.runtime.control_overrides.clear();
        self.clear_candidate_analysis_state();
        Ok(())
    }

    /// Discard the baseline overlay when a structural candidate becomes active.
    pub(crate) fn reset_candidate_overrides(&mut self) {
        self.invalidate_prepared_context();
        self.runtime.candidate_overrides.clear();
        self.runtime.control_overrides.clear();
        self.clear_candidate_analysis_state();
    }

    /// Validate and publish persistent script edits over the current candidate.
    /// A script edit does not consume the fixed DC sweep slots. The original
    /// candidate and its immutable device recipes remain available for reset.
    pub(crate) fn set_control_overrides(
        &mut self,
        context: &ModelContext,
        edits: &[InstanceOverride],
    ) -> SpiceResult<()> {
        if edits.is_empty() {
            self.invalidate_prepared_context();
            self.runtime.control_overrides.clear();
            self.clear_candidate_analysis_state();
            return Ok(());
        }
        let base = assemble_numeric_targets(
            context,
            &self.runtime.candidate_overrides,
            self.runtime.candidate_overrides.len()
                + context.resistor_overrides.len()
                + context.instance_overrides.len(),
        )?;
        let combined = ordered_control_targets(
            base.into_iter().chain(
                edits
                    .iter()
                    .copied()
                    .map(CandidateNumericOverride::Instance),
            ),
        )?;
        let mut context = *context;
        context.resistor_overrides.fill(None);
        context.instance_overrides.fill(None);
        self.prepare_candidate_overrides(&context, &combined)?;
        self.runtime.control_overrides = combined;
        self.clear_candidate_analysis_state();
        Ok(())
    }

    fn replacements(
        &self,
        context: &ModelContext,
        previous: Option<&PreparedPoint>,
    ) -> SpiceResult<StagedOverlay> {
        if self.runtime.control_overrides.is_empty() {
            return self.replacements_with_overrides(
                context,
                &self.runtime.candidate_overrides,
                previous,
            );
        }
        if context.resistor_overrides.iter().all(Option::is_none)
            && context.instance_overrides.iter().all(Option::is_none)
        {
            return self.replacements_with_overrides(
                context,
                &self.runtime.control_overrides,
                previous,
            );
        }
        // The control list already contains the underlying candidate's
        // sites. Context slots now belong only to the particular analysis
        // point, not the candidate. Overlay them last.
        let point = assemble_numeric_targets(
            context,
            &[],
            context.resistor_overrides.len() + context.instance_overrides.len(),
        )?;
        let combined =
            ordered_control_targets(self.runtime.control_overrides.iter().copied().chain(point))?;
        let mut context = *context;
        context.resistor_overrides.fill(None);
        context.instance_overrides.fill(None);
        self.replacements_with_overrides(&context, &combined, previous)
    }

    fn replacements_with_overrides(
        &self,
        context: &ModelContext,
        overrides: &[CandidateNumericOverride],
        previous: Option<&PreparedPoint>,
    ) -> SpiceResult<StagedOverlay> {
        let mut staged = self.ordinary_replacements(context, overrides, previous)?;
        if self.bindings.derived_storage_shunts.is_empty() {
            return Ok(staged);
        }
        let mut dependent = Vec::with_capacity(self.bindings.derived_storage_shunts.len());
        for &(index, primary) in &self.bindings.derived_storage_shunts {
            let shunt = (self.devices[index].as_ref() as &dyn std::any::Any)
                .downcast_ref::<super::passive_network::DampingShunt>()
                .ok_or_else(|| SpiceError::circuit("stale derived conductance binding"))?;
            let device = shunt.bind_storage(staged.device(self, previous, primary), context)?;
            if staged
                .devices
                .binary_search_by_key(&index, |(ordinal, _)| *ordinal)
                .is_ok()
                || staged.retained.binary_search(&index).is_ok()
            {
                return Err(SpiceError::circuit(
                    "derived shunt cannot be overridden independently",
                ));
            }
            dependent.push((index, device));
        }
        staged.devices.extend(dependent);
        staged.devices.sort_unstable_by_key(|(ordinal, _)| *ordinal);
        Ok(staged)
    }

    fn ordinary_replacements(
        &self,
        context: &ModelContext,
        overrides: &[CandidateNumericOverride],
        previous: Option<&PreparedPoint>,
    ) -> SpiceResult<StagedOverlay> {
        let count = context.resistor_overrides.iter().flatten().count()
            + context.instance_overrides.iter().flatten().count()
            + overrides.len();
        if count == 0 {
            return Ok(StagedOverlay::default());
        }

        let mut targets = assemble_numeric_targets(context, overrides, count)?;
        let topology = self.topology_id()?;
        // Independent devices may be grouped, but a device's setter order is
        // part of its recipe. Stable grouping avoids per-site tree nodes and
        // produces the sorted overlay directly.
        if !targets.is_sorted_by_key(|target| target.device()) {
            targets.sort_by_key(|target| target.device());
        }
        let groups = targets.chunk_by(|a, b| a.device() == b.device());
        let mut replacements = Vec::new();
        let mut retained = Vec::new();
        let previous = previous.filter(|point| point.context_valid);
        let same_context = previous.is_some_and(|point| {
            point
                .context
                .same_preparation(context, PreparationDependencies::ALL)
        });
        let mut old_targets = previous.map_or(&[][..], |point| point.targets.as_slice());
        let group_count = groups.clone().count();
        reserve(&mut replacements, group_count, None)?;
        if previous.is_some() {
            reserve(&mut retained, group_count, None)?;
        }
        let mut sites = Vec::new();
        for group in groups {
            let ordinal = group[0].device();
            let original = self
                .devices
                .get(ordinal)
                .ok_or_else(|| SpiceError::circuit("stale candidate device override"))?;
            // Merge the ordered site streams. Exact identity includes the
            // topology and every setter bit; context checks use the union of
            // original and effective dependencies. The group's own setters
            // are always compared; custom devices may also read other slots.
            while let Some((head, tail)) = old_targets.split_first() {
                if head.device() >= ordinal {
                    break;
                }
                old_targets = tail;
            }
            let old_count = old_targets
                .iter()
                .take_while(|target| target.device() == ordinal)
                .count();
            let (old_group, remainder) = old_targets.split_at(old_count);
            old_targets = remainder;
            if let Some(previous) = previous
                && old_group.len() == group.len()
                && old_group
                    .iter()
                    .zip(group)
                    .all(|(&old, &new)| old.same_recipe(new))
                && previous.overlay.get(ordinal).is_some_and(Option::is_some)
                && (same_context
                    || previous.context.same_preparation(
                        context,
                        original
                            .preparation_dependencies()
                            .union(previous.device(self, ordinal).preparation_dependencies()),
                    ))
            {
                retained.push(ordinal);
                continue;
            }
            let device = Self::stage_candidate_group(
                original.as_ref(),
                group,
                topology,
                context,
                &mut sites,
            )?;
            replacements.push((ordinal, device));
        }
        self.validate_replacements(&replacements)?;
        Ok(StagedOverlay {
            targets,
            devices: replacements,
            retained,
        })
    }

    fn stage_candidate_group(
        original: &dyn Device,
        group: &[CandidateNumericOverride],
        topology: TopologyId,
        context: &ModelContext,
        sites: &mut Vec<ParameterKey>,
    ) -> SpiceResult<Box<dyn Device>> {
        match group[0] {
            CandidateNumericOverride::Resistor(value) => {
                if value.topology() != topology {
                    return Err(SpiceError::circuit("foreign or stale resistor override"));
                }
                if original.terminals().len() != 2 || original.resistor_metadata().is_none() {
                    return Err(SpiceError::circuit(format!(
                        "resistor override targets {}, which is not a two-terminal resistor",
                        original.name()
                    )));
                }
                if group[1..]
                    .iter()
                    .any(|target| matches!(target, CandidateNumericOverride::Instance(_)))
                {
                    return Err(SpiceError::circuit(format!(
                        "{} has both a resistor and an instance parameter override",
                        original.name()
                    )));
                }
                if group.len() != 1 {
                    return Err(SpiceError::circuit("duplicate resistor override"));
                }
                #[cfg(test)]
                preparation_metrics::record(|counts| counts.setters += 1);
                original.with_instance_parameter("resistance", value.supplied(), context)
            }
            CandidateNumericOverride::Instance(_) => {
                // Validate unique sites with one reusable contiguous buffer
                // only for multi-setter devices. Sorting keys must not
                // reorder the actual setters.
                if group.len() > 1 {
                    sites.clear();
                    reserve(sites, group.len(), None)?;
                    for target in group {
                        let CandidateNumericOverride::Instance(value) = target else {
                            return Err(SpiceError::circuit(format!(
                                "{} has both a resistor and an instance parameter override",
                                original.name()
                            )));
                        };
                        sites.push(value.parameter());
                    }
                    sites.sort_unstable();
                    if sites.windows(2).any(|pair| pair[0] == pair[1]) {
                        return Err(SpiceError::circuit("duplicate instance parameter override"));
                    }
                }
                let mut staged: Option<Box<dyn Device>> = None;
                for target in group {
                    let CandidateNumericOverride::Instance(value) = target else {
                        return Err(SpiceError::circuit("mixed candidate override group"));
                    };
                    if value.topology() != topology {
                        return Err(SpiceError::circuit("foreign or stale instance override"));
                    }
                    #[cfg(test)]
                    preparation_metrics::record(|counts| counts.setters += 1);
                    let previous = staged.as_deref().unwrap_or(original);
                    staged = Some(previous.stage_bound_parameter(
                        value.parameter(),
                        value.value(),
                        context,
                    )?);
                }
                staged.ok_or_else(|| SpiceError::circuit("empty candidate override group"))
            }
        }
    }

    fn validate_replacements(&self, replacements: &[(usize, Box<dyn Device>)]) -> SpiceResult<()> {
        for (index, replacement) in replacements {
            let original = &self.devices[*index];
            if original.name() != replacement.name()
                || original.c_device_type() != replacement.c_device_type()
                || original.designator() != replacement.designator()
                || original.terminals() != replacement.terminals()
                || original.constitutive_nodes() != replacement.constitutive_nodes()
                || original.non_voltage_nodes() != replacement.non_voltage_nodes()
                || original.branch_currents() != replacement.branch_currents()
                || (0..original.branch_currents()).any(|row| {
                    original.branch_convergence(row) != replacement.branch_convergence(row)
                        || original.branch_quantity(row) != replacement.branch_quantity(row)
                })
                || original.state_count() != replacement.state_count()
                || original.findable_branch() != replacement.findable_branch()
                || original.expression_current_branch() != replacement.expression_current_branch()
                || original
                    .initial_expression_storage()
                    .map(|s| (s.equation, s.gauge, s.policy))
                    != replacement
                        .initial_expression_storage()
                        .map(|s| (s.equation, s.gauge, s.policy))
                || !original
                    .controlling_sources()
                    .iter()
                    .map(|c| &c.name)
                    .eq(replacement.controlling_sources().iter().map(|c| &c.name))
                || original.rf_port().map(|p| (p.number, p.internal))
                    != replacement.rf_port().map(|p| (p.number, p.internal))
                || original.mutual_coupling().map(|c| c.inductors)
                    != replacement.mutual_coupling().map(|c| c.inductors)
                || original.delay_line().is_some() != replacement.delay_line().is_some()
            {
                return Err(SpiceError::circuit(format!(
                    "{}: parameter override changed finalized topology",
                    original.name()
                )));
            }
        }
        Ok(())
    }

    fn check_matrix_pattern(&self, matrix: &SparseMatrix) -> SpiceResult<()> {
        if let Some((bound, _)) = matrix.overflow()
            && !self
                .runtime
                .pattern
                .borrow()
                .as_ref()
                .is_some_and(|pattern| pattern.same_namespace(bound))
        {
            return Err(SpiceError::circuit(
                "matrix belongs to a different finalized pattern",
            ));
        }
        Ok(())
    }

    /// Loads every device for one trial into `matrix`, `rhs` and `trial`.
    ///
    /// The accepted history is read-only here. Resistors and instance
    /// parameters named by the model context's overrides stamp their per-point
    /// replacement; no device is modified. On error, `matrix`, `rhs` and
    /// `trial` hold a partial load and must be discarded; nothing the circuit
    /// or history owns has changed.
    ///
    /// # Errors
    ///
    /// Stale numbering, mismatched dimensions/nonfinite solution, device
    /// failures, or an invalid resistor or instance-parameter override.
    pub fn load(
        &self,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        trial: &mut TrialState,
    ) -> SpiceResult<()> {
        self.prepare_run().load(request, matrix, rhs, trial)
    }

    fn load_prepared(
        &self,
        run: &PreparedRun<'_>,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        trial: &mut TrialState,
        ltra: Option<&mut LtraWorkspace>,
    ) -> SpiceResult<()> {
        self.validate_history(request.history)?;
        let mut windows = request.history.load_windows(trial)?;
        self.check_matrix_pattern(matrix)?;
        let n = self.unknown_count();
        if matrix.rows() != n
            || matrix.cols() != n
            || rhs.len() != n
            || request.solution.len() != n
            || !request.solution.is_finite()
            || request.history.len() != self.bindings.state_len
        {
            return Err(SpiceError::circuit(
                "load dimensions do not match the circuit numbering",
            ));
        }
        let point = run.point(request.model_context)?;
        matrix.set_pivot_tolerances(request.model_context.pivot);
        matrix.set_unknown_names(Some(self.unknown_names()));
        let mutual = point.mutual(self)?;
        let mut voltage_source_value = 0.;
        let unlent = matrix.lend_fixed(self.runtime.fixed_stamps.take(), self.devices.len())?;
        let stamped = self.stamp_devices(
            request,
            matrix,
            rhs,
            &mut windows,
            &point,
            &mutual,
            &mut voltage_source_value,
            ltra,
        );
        self.runtime
            .fixed_stamps
            .replace(unlent.unwrap_or_else(|| matrix.return_fixed()));
        stamped?;
        if request.mode.is_bias()
            && let Some(analysis) = request.model_context.bias_analysis
        {
            for (&node, policy) in &self.prepared_node_initializations {
                let row = self
                    .bindings
                    .unknowns
                    .checked_node_row(node)?
                    .ok_or_else(|| SpiceError::circuit("prepared node bias has no physical row"))?;
                policy.stamp(analysis, row, matrix, rhs)?;
                matrix.capture_bias_group(rhs, request.solution)?;
            }
        }
        self.learn_pattern(matrix)?;
        matrix.record_trace()?;
        Ok(())
    }

    /// [`Circuit::load`]'s device loop: each device stamps in load order.
    #[expect(
        clippy::too_many_arguments,
        reason = "keeps the positional interface explicit at the reference solver or device boundary"
    )]
    fn stamp_devices(
        &self,
        request: &LoadRequest<'_>,
        matrix: &mut SparseMatrix,
        rhs: &mut Vector,
        windows: &mut LoadWindows<'_>,
        point: &PreparedPoint,
        mutual: &[Vec<MutualTerm>],
        voltage_source_value: &mut Real,
        mut ltra: Option<&mut LtraWorkspace>,
    ) -> SpiceResult<()> {
        point.native_batches.evaluate(|index| {
            let device = super::osdi::batch::native(point.device(self, index))
                .ok_or_else(|| SpiceError::circuit("native OSDI batch device changed"))?;
            let states = windows.device(index)?;
            device.prepare_real(
                request.model_context,
                request.mode,
                request.integration,
                self.continuation_diagonal(),
                &states,
                |node| {
                    self.bindings
                        .unknowns
                        .node_row(node)
                        .and_then(|row| request.solution.get(row))
                        .unwrap_or(0.)
                },
            )
        })?;
        let mut batches = point.batches()?;
        batches.begin();
        for (position, index) in self.load_order().enumerate() {
            let device = point.device(self, index);
            let output = batches.point(index, request.solution, |ordinal, coordinates| {
                let mut states = windows.device(ordinal)?;
                point
                    .device(self, ordinal)
                    .linearize_prepared(&mut states, coordinates)
            })?;
            let states =
                windows
                    .device(index)?
                    .with_ltra(ltra.as_deref_mut(), request.history, index);
            matrix.begin_device(position)?;
            let mut context = StampContext {
                matrix: &mut *matrix,
                rhs: StampRhs::dense(rhs),
                unknowns: &self.bindings.unknowns,
                nodes: &self.nodes,
                solution: request.solution,
                temperature: request.model_context.temperature,
                nominal_temperature: request.model_context.nominal_temperature,
                gmin: request.model_context.gmin,
                configured_gmin: request.model_context.configured_gmin,
                reltol: request.model_context.reltol,
                frequency: request.model_context.frequency,
                mode: request.mode,
                analysis_kind: request.model_context.analysis_kind,
                bias_analysis: request.model_context.bias_analysis,
                branches: self.bindings.branch_rows[index].clone(),
                controls: &self.bindings.control_rows[index],
                mutual: mutual.get(index).map_or(&[], Vec::as_slice),
                integration: request.integration,
                states,
                forcing: request.forcing,
                source_factor: request.model_context.source_factor,
                voltage_source_value: &mut *voltage_source_value,
            };
            if let Some(native) = super::osdi::batch::native(device) {
                native.stamp_evaluated(&mut context)?;
            } else if let Some(output) = output {
                device.stamp_prepared(&mut context, &output.point, output.coordinates)?;
            } else {
                device.stamp(&mut context)?;
            }
            matrix.capture_bias_group(rhs, request.solution)?;
        }
        Ok(())
    }

    /// A zeroed MNA matrix for [`Circuit::load`]: bound to the learned element
    /// pattern (stamps accumulate by element, no triplet list or sort), or a
    /// plain triplet matrix before the first load.
    ///
    /// # Errors
    /// Bound coefficient storage cannot be allocated.
    pub fn new_matrix(&self) -> SpiceResult<SparseMatrix> {
        self.check_numbering()?;
        let n = self.unknown_count();
        match &*self.runtime.pattern.borrow() {
            Some(pattern) if pattern.order() == n => SparseMatrix::bound(pattern.clone()),
            _ => Ok(SparseMatrix::new(n, n)),
        }
    }

    // Only explicit cross-analysis inheritance compares structure. Finalization
    // and loads never duplicate or rescan a layout to establish its identity.
    fn compatible_topology(&self, previous: &Self) -> bool {
        let a = &self.bindings;
        let b = &previous.bindings;
        if a.identity.is_none() || b.identity.is_none() {
            return false;
        }
        a.identity == b.identity
            || (a.unknowns == b.unknowns
                && a.order == b.order
                && a.branch_rows == b.branch_rows
                && a.control_rows == b.control_rows
                && a.private_storage_rows == b.private_storage_rows
                && a.regularization_nodes == b.regularization_nodes
                && a.state_rows == b.state_rows
                && self.nodes.nodes() == previous.nodes.nodes()
                && self.devices.len() == previous.devices.len()
                && self
                    .devices
                    .iter()
                    .zip(&previous.devices)
                    .all(|(left, right)| {
                        left.origin == right.origin
                            && left.name() == right.name()
                            && left.as_ref().type_id() == right.as_ref().type_id()
                            && left.c_device_type() == right.c_device_type()
                            && left.designator() == right.designator()
                            && left.terminals() == right.terminals()
                            && left.constitutive_nodes() == right.constitutive_nodes()
                            && left.non_voltage_nodes() == right.non_voltage_nodes()
                            && left.findable_branch() == right.findable_branch()
                            && left.expression_current_branch() == right.expression_current_branch()
                            && (0..left.branch_currents())
                                .all(|row| left.branch_quantity(row) == right.branch_quantity(row))
                            && left.rf_port().map(|port| (port.number, port.internal))
                                == right.rf_port().map(|port| (port.number, port.internal))
                            && left.mutual_coupling().map(|coupling| coupling.inductors)
                                == right.mutual_coupling().map(|coupling| coupling.inductors)
                            && left.delay_line().is_some() == right.delay_line().is_some()
                    }))
    }

    /// Rebind the accepted DC history of a structurally rebuilt candidate
    /// only when the physical row and device state interpretation is unchanged.
    /// The caller must not carry the preceding Newton vector otherwise.
    pub(crate) fn continuation_history(
        &self,
        previous: &Self,
        history: &StateHistory,
    ) -> SpiceResult<Option<StateHistory>> {
        previous.validate_history(history)?;
        if !self.compatible_topology(previous) {
            return Ok(None);
        }
        let mut next = self.independent_state_history()?;
        next.inherit_dc_accepted(history)?;
        Ok(Some(next))
    }

    /// Reuse accepted native physical histories across a same-source
    /// control topology rebuild. Artifact row layout, not global matrix
    /// numbering, determines whether each immutable kernel remains usable.
    pub(crate) fn inherit_native_bsim3_history(&self, previous: &Self) {
        use super::bsim3::device::Bsim3;
        for &index in &self.bindings.native_bsim3_v32 {
            let entry = &self.devices[index];
            if let Some(old) = previous.device(entry.name())
                && let (Some(next), Some(old)) = (
                    (entry.as_ref() as &dyn std::any::Any).downcast_ref::<Bsim3>(),
                    (old as &dyn std::any::Any).downcast_ref::<Bsim3>(),
                )
            {
                next.inherit_native_v32(old);
            }
        }
        self.native_task_started
            .set(previous.native_task_started.get());
    }

    /// Takes over `previous`'s matrix (C's one `CKTmatrix`, with its pivot
    /// order and reorder flags), carried state vector (C's `CKTstate0`) and
    /// final transient load snapshot (instance fields such as MOS junction
    /// capacitances) for a freshly elaborated copy of the same circuit, as C runs every analysis
    /// of a deck on the matrix and state vectors set up once.
    /// The matrix is taken only when it starts with exactly the elements
    /// this circuit has allocated (the rule `finalize` applies on
    /// re-finalization); otherwise this circuit keeps its own.
    pub fn inherit_from(&mut self, previous: &Self) {
        self.runtime.continuation_diagonal.set(0.);
        self.runtime.fixed_stamps.get_mut().forget();
        self.runtime.completed.clear();
        self.runtime.final_transient.get_mut().take();
        self.runtime.carried_state.get_mut().take();
        *self.runtime.initial_revision.get_mut() = Arc::new(());
        let Some(topology) = self.bindings.identity else {
            return;
        };
        if !self.compatible_topology(previous) {
            return;
        }
        self.inherit_native_bsim3_history(previous);
        self.runtime
            .continuation_diagonal
            .set(previous.continuation_diagonal());
        self.runtime
            .completed
            .clone_from(&previous.runtime.completed);
        let inherit = |snapshot: &StateSnapshot| StateSnapshot {
            values: Arc::clone(&snapshot.values),
            topology,
        };
        *self.runtime.final_transient.get_mut() = previous
            .runtime
            .final_transient
            .borrow()
            .as_ref()
            .filter(|state| previous.snapshot_matches(state))
            .map(inherit);
        *self.runtime.carried_state.get_mut() = previous
            .runtime
            .carried_state
            .borrow()
            .as_ref()
            .filter(|state| previous.snapshot_matches(state))
            .map(inherit);
        let Some(inherited) = previous.runtime.pattern.borrow().clone() else {
            return;
        };
        let mut slot = self.runtime.pattern.borrow_mut();
        let compatible = slot.as_ref().is_none_or(|current| {
            inherited.order() == current.order()
                && inherited.len() >= current.len()
                && inherited
                    .positions()
                    .take(current.len())
                    .eq(current.positions())
        });
        if compatible {
            *slot = Some(inherited);
        }
    }

    /// Records that `kind` has run on this circuit; [`Self::inherit_from`]
    /// carries the record to the next analysis's circuit.
    pub fn note_completed(&mut self, kind: crate::primitives::AnalysisKind) {
        self.runtime.completed.push(kind);
    }

    /// The analyses already run on this circuit (and the circuits it
    /// inherited from), in order.
    #[must_use = "the completed analysis sequence identifies which results are available"]
    pub fn completed_analyses(&self) -> &[crate::primitives::AnalysisKind] {
        &self.runtime.completed
    }

    /// The circuit matrix's element pattern (C's one `CKTmatrix`), once
    /// `finalize` or a load has created it for the present numbering.
    #[must_use = "the returned pattern determines the reusable sparse matrix structure"]
    pub fn matrix_pattern(&self) -> Option<std::sync::Arc<crate::maths::Pattern>> {
        self.bindings.identity.as_ref()?;
        self.runtime
            .pattern
            .borrow()
            .as_ref()
            .filter(|pattern| pattern.order() == self.unknown_count())
            .cloned()
    }

    /// Records the positions a load stamped: the first load defines the
    /// pattern in stamp order; positions outside it are appended (which, as a
    /// new SPARSE element does, forces the next factorization to reorder).
    fn learn_pattern(&self, matrix: &SparseMatrix) -> SpiceResult<()> {
        let n = self.unknown_count();
        let mut slot = self.runtime.pattern.borrow_mut();
        let current = slot.as_ref().filter(|pattern| pattern.order() == n);
        let next = if let Some((bound, mut extra)) = matrix.overflow() {
            let mut extra = extra.by_ref().peekable();
            if extra.peek().is_none() {
                return Ok(());
            }
            match current {
                Some(pattern) if std::sync::Arc::ptr_eq(pattern, bound) => {
                    pattern.extended(extra)?
                }
                _ => return Ok(()),
            }
        } else {
            let positions = matrix.triplets().iter().map(|t| (t.row, t.col));
            match current {
                None => crate::maths::Pattern::new(n, positions)?,
                Some(pattern) => {
                    let mut missing = positions
                        .filter(|&(row, col)| pattern.find(row, col).is_none())
                        .peekable();
                    if missing.peek().is_none() {
                        return Ok(());
                    }
                    pattern.extended(missing)?
                }
            }
        };
        *slot = Some(std::sync::Arc::new(next));
        Ok(())
    }

    fn validate_accept_point(&self, solution: &Vector, time: Option<Real>) -> SpiceResult<()> {
        self.check_numbering()?;
        if solution.len() != self.unknown_count() || !solution.is_finite() {
            return Err(SpiceError::circuit(
                "accepted solution does not match the circuit numbering or is nonfinite",
            ));
        }
        if time.is_some_and(|t| !t.is_finite()) {
            return Err(SpiceError::circuit("accepted time is nonfinite"));
        }
        Ok(())
    }

    pub(crate) fn truncation_bindings(&self) -> &[TruncationBinding] {
        &self.bindings.lifecycle.truncation
    }

    fn run_accept_hooks(
        &self,
        solution: &Vector,
        time: Option<Real>,
        trial: Option<&TrialState>,
    ) -> SpiceResult<()> {
        // All fallible device-specific checks precede any notifications.
        // The caller has validated the trial against the finalized state layout.
        let context = |index: usize| AcceptContext {
            solution,
            time,
            branches: &self.bindings.branch_rows[index],
            states: trial.map(|trial| &trial.values()[self.bindings.state_rows[index].clone()]),
        };
        for &index in &self.bindings.lifecycle.accept_validators {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.accept_validation_visits += 1);
            let hook = self.devices[index].accept_validator().ok_or_else(|| {
                SpiceError::circuit(
                    "finalized acceptance validation capability changed without rebinding",
                )
            })?;
            hook.validate_accept(&context(index))?;
        }
        // Bind all notification hooks before the first infallible notification.
        // The capability is immutable for a finalized device; check that
        // contract before dispatch, so a failed binding cannot partially notify.
        let notifications = self.bindings.lifecycle.accept_notifiers.iter().map(|&index| {
            self.devices[index].accept_notifier().map(|hook| (index, hook)).ok_or_else(|| {
                SpiceError::circuit("finalized acceptance notification capability changed without rebinding")
            })
        }).collect::<SpiceResult<Vec<_>>>()?;
        for (index, hook) in notifications {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.accept_notification_visits += 1);
            hook.accept(&context(index));
        }
        Ok(())
    }

    /// Accepts a point whose trial state is committed into `history`.
    ///
    /// Validation and every [`crate::devices::DeviceAcceptNotification::accept`] hook run first; the history
    /// changes only if all of them succeed, so a failure is atomic.
    ///
    /// # Errors
    ///
    /// Invalid solution/time, an uncommittable trial, or a hook failure.
    pub fn accept_point(
        &self,
        solution: &Vector,
        time: Option<Real>,
        history: &mut StateHistory,
        trial: TrialState,
    ) -> SpiceResult<()> {
        self.validate_history(history)?;
        self.validate_accept_point(solution, time)?;
        history
            .accept_transaction(
                trial,
                HistoryPublication::Rotate,
                |_, _| Ok(Vec::new()),
                |trial| self.run_accept_hooks(solution, time, Some(trial)),
            )
            .map(drop)
    }

    /// Accepts a companion-transient point: [`Self::accept_point`] plus the
    /// delay histories of transmission lines ([`crate::devices::delay`]).
    ///
    /// With `delay.start` (the `t = 0` point), the initial state fills the
    /// integration history and every delay line initializes
    /// its history ([`crate::devices::delay::DelayLine::start`]); otherwise it
    /// records the accepted sample ([`crate::devices::delay::DelayLine::accept`]).
    /// Every update is computed and validated first, then the hooks run, the
    /// fixed state is committed and the delay updates are applied, so a
    /// failure leaves the history unchanged. Returns the breakpoints the
    /// devices request (C `CKTsetBreak` from `DEVaccept`), in C's load order;
    /// a circuit without delay lines behaves exactly as
    /// [`Self::accept_point`] and returns none.
    ///
    /// # Errors
    ///
    /// As [`Self::accept_point`], and delay-line failures or invalid updates.
    pub fn accept_transient_point(
        &self,
        solution: &Vector,
        time: Real,
        history: &mut StateHistory,
        trial: TrialState,
        delay: &DelayAcceptance,
    ) -> SpiceResult<Vec<Real>> {
        self.validate_history(history)?;
        self.validate_accept_point(solution, Some(time))?;
        let publication = if delay.start {
            if time != 0. {
                return Err(SpiceError::circuit(
                    "transient initial point must be at t = 0",
                ));
            }
            HistoryPublication::Initialize
        } else {
            if history.accepted(1).is_none() {
                return Err(SpiceError::circuit(
                    "transient step requires initial accepted history",
                ));
            }
            HistoryPublication::Rotate
        };
        history.accept_transaction(
            trial,
            publication,
            |history, trial| self.delay_updates(solution, time, history, trial, delay),
            |trial| self.run_accept_hooks(solution, Some(time), Some(trial)),
        )
    }

    /// Compute delay updates in C's load order without modifying history.
    fn delay_updates(
        &self,
        solution: &Vector,
        time: Real,
        history: &StateHistory,
        trial: &TrialState,
        delay: &DelayAcceptance,
    ) -> SpiceResult<Vec<(usize, crate::devices::delay::DelayUpdate)>> {
        let mut updates = Vec::with_capacity(self.bindings.lifecycle.delay_load_order.len());
        // TRAaccept walks C's model/instance lists: the load order.
        for &index in &self.bindings.lifecycle.delay_load_order {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.delay_update_visits += 1);
            let device = &self.devices[index];
            let line = device.delay_line().ok_or_else(|| {
                SpiceError::circuit("finalized delay capability changed without rebinding")
            })?;
            let samples = history.delay(index).ok_or_else(|| {
                SpiceError::circuit(format!(
                    "{}: the state history has no delay history (use Circuit::state_history)",
                    device.name()
                ))
            })?;
            let context = crate::devices::delay::DelayContext {
                solution,
                unknowns: &self.bindings.unknowns,
                time,
                steps: delay.steps,
                min_break: delay.min_break,
                reltol: delay.reltol,
                abstol: delay.abstol,
                initial_conditions: trial.initial_conditions(),
                branches: self.branch_rows(index).unwrap_or(0..0),
            };
            let update = if delay.start {
                let update = line.start(&context)?;
                if !update.is_reset() {
                    return Err(SpiceError::circuit(format!(
                        "{}: a delay-line start must reset its history",
                        device.name()
                    )));
                }
                update
            } else {
                if samples.is_empty() {
                    return Err(SpiceError::circuit(format!(
                        "{}: delay history used before the transient start",
                        device.name()
                    )));
                }
                line.accept(samples, &context)?
            };
            updates.push((index, update));
        }
        Ok(updates)
    }

    /// The tightest step bound of every delay line for a converged transient
    /// trial at `time` (C `DEVtrunc` of `TRA`), or `None` without delay lines.
    ///
    /// # Errors
    ///
    /// A missing delay history or a device failure.
    pub fn delay_timestep_limit(
        &self,
        history: &StateHistory,
        solution: &Vector,
        time: Real,
        delay: &DelayAcceptance,
    ) -> SpiceResult<Option<Real>> {
        self.validate_history(history)?;
        let mut limit: Option<Real> = None;
        for &index in &self.bindings.lifecycle.delays {
            #[cfg(test)]
            preparation_metrics::record(|counts| counts.delay_limit_visits += 1);
            let device = &self.devices[index];
            let line = device.delay_line().ok_or_else(|| {
                SpiceError::circuit("finalized delay capability changed without rebinding")
            })?;
            let samples = history
                .delay(index)
                .filter(|h| !h.is_empty())
                .ok_or_else(|| {
                    SpiceError::circuit(format!(
                        "{}: delay history used before the transient start",
                        device.name()
                    ))
                })?;
            let context = crate::devices::delay::DelayContext {
                solution,
                unknowns: &self.bindings.unknowns,
                time,
                steps: delay.steps,
                min_break: delay.min_break,
                reltol: delay.reltol,
                abstol: delay.abstol,
                initial_conditions: false,
                branches: self.branch_rows(index).unwrap_or(0..0),
            };
            if let Some(bound) = line.timestep_limit(samples, &context)? {
                if bound.is_nan() {
                    return Err(SpiceError::circuit(format!(
                        "{}: NaN timestep limit",
                        device.name()
                    )));
                }
                limit = Some(limit.map_or(bound, |l| l.min(bound)));
            }
        }
        Ok(limit)
    }

    /// Accepts a point of an analysis that tracks no device state (linear
    /// DC/AC). Hooks see `states: None`.
    ///
    /// # Errors
    ///
    /// Invalid solution/time or a hook failure.
    pub fn accept_solution(&self, solution: &Vector, time: Option<Real>) -> SpiceResult<()> {
        self.validate_accept_point(solution, time)?;
        self.run_accept_hooks(solution, time, None)
    }

    /// Assemble at the default circuit/nominal temperature (27 Celsius).
    /// # Errors
    /// Invalid topology, model derivation or unsupported equations.
    pub fn linear_system(&mut self) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.linear_system_with_context(&crate::devices::models::ModelContext::default())
    }

    /// Assembles immutable equations at explicit circuit/nominal temperatures.
    /// Model recipes are reevaluated without cumulative value/state changes.
    /// # Errors
    /// Invalid context/topology, model arithmetic or unsupported equations.
    pub fn linear_system_with_context(
        &mut self,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        self.finalize()?;
        let run = self.prepare_run();
        self.assemble_linear_devices(&run, context, false)
    }

    fn assemble_linear_devices(
        &self,
        run: &PreparedRun<'_>,
        context: &ModelContext,
        skip_nonlinear: bool,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        let point = run.point(context)?;
        let mutual = point.mutual(self)?;
        let mut system = crate::devices::linear::LinearSystem::new(self.unknown_count());
        // Source collection size comes from finalized source identities.
        // Pre-size once per assembly, preserving the device load order.
        let source_count = self
            .devices
            .iter()
            .filter(|device| device.input_source().is_some())
            .count();
        system.sources.try_reserve(source_count).map_err(|error| {
            SpiceError::circuit(format!("independent source collection allocation: {error}"))
        })?;
        system.a.set_pivot_tolerances(context.pivot);
        system.a.set_unknown_names(Some(self.unknown_names()));
        for index in self.load_order() {
            let device = point.device(self, index);
            if skip_nonlinear && device.is_nonlinear() {
                continue;
            }
            let range = &self.bindings.branch_rows[index];
            device.assemble_linear(&mut crate::devices::linear::LinearContext {
                model_context: context,
                system: &mut system,
                unknowns: &self.bindings.unknowns,
                branch: (!range.is_empty()).then_some(range.start),
                controls: self.controls(index)?,
                mutual: mutual.get(index).map_or(&[], Vec::as_slice),
                states: None,
                pole_zero_statements: None,
                pole_zero_setups: 0,
            })?;
        }
        system.a.fold_duplicates();
        // E stays unfolded: `CKTacLoad` scales every device term by
        // `omega` before adding it (`xc = cap * omega`), so the complex
        // assembly must scale each contribution, not their sum.
        Ok(system)
    }

    /// Assemble `G(bias)` and `dQ/dx(bias)` for nonlinear small-signal analysis.
    /// This is deliberately separate from immutable linear/BDF assembly.
    /// # Errors
    /// Invalid bias/context, stale numbering, or unsupported device physics.
    pub fn small_signal_system(
        &self,
        context: &ModelContext,
        bias: &Vector,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.small_signal_system_at(context, bias, None)
    }

    /// [`Self::small_signal_system`] with a full state vector (C's
    /// `CKTstate0` at `MODEINITSMSIG`) that devices with discrete state
    /// (switches) read through [`crate::devices::LinearContext::states`].
    /// # Errors
    /// As [`Self::small_signal_system`], or a state of the wrong length.
    pub fn small_signal_system_at(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.prepare_run()
            .small_signal_system_at(context, bias, state)
    }

    /// The pole-zero pencil `A + s E` at a solved bias point: every device's
    /// [`Device::assemble_pole_zero`] (C `CKTpzLoad` without the drive and
    /// column operations, which belong to the analysis). The same bias and
    /// state rules as [`Self::small_signal_system_at`] apply; no source
    /// forcing is assembled.
    /// # Errors
    /// As [`Self::small_signal_system_at`], and an explicit error for any
    /// device without a pole-zero load.
    pub fn pole_zero_system_at(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        self.bias_linearized_system(&self.prepare_run(), context, bias, state, 1, None)
    }

    /// The pole-zero load as `CKTpzLoad` adds it: every device's
    /// [`Device::assemble_pole_zero`] contributions in load order, one
    /// [`crate::maths::pencil::PencilTerm`] per device and element. A
    /// device's static stamps at one element are summed into its `g` and
    /// its dynamic stamps into its `c` (one [`crate::maths::DynamicGroup`]
    /// as `scale * (x1 + x2 + ...)`), as the C loads add `g + c * s`
    /// (`diopzld.c` adds `geq + gspr + xceq * s->real`).
    /// # Errors
    /// As [`Self::pole_zero_system_at`].
    pub fn pole_zero_terms_at(
        &self,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
        setups: u32,
    ) -> SpiceResult<Vec<crate::maths::pencil::PencilTerm>> {
        let mut ranges = Vec::new();
        let system = self.bias_linearized_system(
            &self.prepare_run(),
            context,
            bias,
            state,
            setups.max(1),
            Some(&mut ranges),
        )?;
        let conductance_stamps = system.a.triplets();
        system.e_groups.validate(&system.e)?;
        let capacitance_stamps = system.e.triplets();
        let mut ordered_groups = system.e_groups.iter().peekable();
        let mut terms = Vec::new();
        for (conductance_range, capacitance_range, statements) in ranges {
            if !statements.is_empty() {
                // The device recorded its C statements in order.
                terms.extend(statements);
                continue;
            }
            let first = terms.len();
            let slot = |terms: &mut Vec<crate::maths::pencil::PencilTerm>, row, col| {
                let existing =
                    terms[first..]
                        .iter()
                        .position(|stamp: &crate::maths::pencil::PencilTerm| {
                            stamp.row == row && stamp.col == col
                        });
                existing.map_or_else(
                    || {
                        terms.push(crate::maths::pencil::PencilTerm {
                            row,
                            col,
                            conductance: None,
                            capacitance: None,
                        });
                        terms.len() - 1
                    },
                    |slot_index| first + slot_index,
                )
            };
            for stamp in &conductance_stamps[conductance_range] {
                let slot_index = slot(&mut terms, stamp.row, stamp.col);
                let conductance = &mut terms[slot_index].conductance;
                *conductance =
                    Some(conductance.map_or(stamp.value, |conductance| conductance + stamp.value));
            }
            while ordered_groups
                .peek()
                .is_some_and(|group| group.range.end <= capacitance_range.start)
            {
                ordered_groups.next();
            }
            let mut index = capacitance_range.start;
            while index < capacitance_range.end {
                let stamp = &capacitance_stamps[index];
                let (value, next) = match ordered_groups.peek() {
                    Some(group) if group.range.start == index => {
                        if group.range.end > capacitance_range.end {
                            return Err(SpiceError::circuit(
                                "dynamic group crosses pole-zero device boundary",
                            ));
                        }
                        if group.prescaled {
                            return Err(SpiceError::circuit(
                                "prescaled AC dynamic group is not an s coefficient",
                            ));
                        }
                        let mut sum = group.terms.first().copied().unwrap_or(0.);
                        for term in group.terms.iter().skip(1) {
                            sum += term;
                        }
                        let result = (group.scale * sum / group.divisor, group.range.end);
                        ordered_groups.next();
                        result
                    }
                    Some(group) if group.range.start < index => {
                        return Err(SpiceError::circuit(
                            "dynamic group crosses pole-zero stamp boundary",
                        ));
                    }
                    _ => (stamp.value, index + 1),
                };
                let slot_index = slot(&mut terms, stamp.row, stamp.col);
                let capacitance = &mut terms[slot_index].capacitance;
                *capacitance = Some(capacitance.map_or(value, |capacitance| capacitance + value));
                index = next;
            }
        }
        Ok(terms)
    }

    fn bias_linearized_system(
        &self,
        run: &PreparedRun<'_>,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
        pole_zero_setups: u32,
        ranges: Option<&mut Vec<PoleZeroRange>>,
    ) -> SpiceResult<crate::devices::linear::LinearSystem> {
        let mut system = crate::devices::linear::LinearSystem::new(self.unknown_count());
        self.bias_linearized_system_into(
            run,
            context,
            bias,
            state,
            BiasLinearizedOutput {
                system: &mut system,
                pole_zero_setups,
                ranges,
            },
        )?;
        Ok(system)
    }

    fn bias_linearized_system_into(
        &self,
        run: &PreparedRun<'_>,
        context: &ModelContext,
        bias: &Vector,
        state: Option<&StateSnapshot>,
        output: BiasLinearizedOutput<'_>,
    ) -> SpiceResult<()> {
        let BiasLinearizedOutput {
            system,
            pole_zero_setups,
            mut ranges,
        } = output;
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.small_signal_assemblies += 1);
        let state = self.snapshot_values(state)?;
        context.validate(&MODEL_CONTEXT_LOCATION)?;
        if bias.len() != self.unknown_count() || !bias.is_finite() {
            return Err(SpiceError::circuit(
                "invalid small-signal bias dimensions/values",
            ));
        }
        let point = run.point(context)?;
        let mutual = point.mutual(self)?;
        let n = self.unknown_count();
        if [
            system.a.rows(),
            system.a.cols(),
            system.e.rows(),
            system.e.cols(),
        ] != [n; 4]
        {
            return Err(SpiceError::circuit(
                "invalid reusable linearized operator dimensions",
            ));
        }
        system.clear();
        // Pre-size on the first load. Thereafter the source arena retains
        // capacity; changed source counts are handled by ordinary stamping.
        if system.sources.capacity() == 0 {
            let source_count = self
                .devices
                .iter()
                .filter(|device| device.input_source().is_some())
                .count();
            system.sources.try_reserve(source_count).map_err(|error| {
                SpiceError::circuit(format!("independent source collection allocation: {error}"))
            })?;
        }
        system.a.set_pivot_tolerances(context.pivot);
        system.a.set_unknown_names(Some(self.unknown_names()));
        let mut load = BiasLinearizedLoad {
            circuit: self,
            point: &point,
            context,
            bias,
            state,
            mutual,
            batches: point.batches()?,
        };
        load.prepare_native()?;
        load.batches.begin();
        for index in self.load_order() {
            let start = (system.a.triplets().len(), system.e.triplets().len());
            let mut statements = Vec::new();
            load.stamp(
                index,
                system,
                pole_zero_setups,
                ranges.is_some().then_some(&mut statements),
            )?;
            if let Some(ranges) = ranges.as_deref_mut() {
                ranges.push((
                    start.0..system.a.triplets().len(),
                    start.1..system.e.triplets().len(),
                    statements,
                ));
            }
        }
        if ranges.is_some() {
            // The caller reads the unfolded stamps.
            return Ok(());
        }
        system.a.fold_duplicates();
        // E stays unfolded: `CKTacLoad` scales every device term by
        // `omega` before adding it (`xc = cap * omega`), so the complex
        // assembly must scale each contribution, not their sum.
        Ok(())
    }

    /// Elaborate one AST instance atomically with explicit model context.
    /// Model lookup/schema validation happens before a factory; unavailable
    /// model-backed/nonlinear factories remain explicit errors. As with
    /// [`Circuit::add_device`], finalize after successful additions to renumber.
    ///
    /// # Errors
    /// Duplicate names, missing/wrong-family models, invalid setters/selectors
    /// or unavailable factories. Nodes, devices and branch rows are unchanged
    /// on failure, including construction/validation failures.
    pub fn add_instance(
        &mut self,
        instance: &crate::netlist::ast::DeviceInstance,
        models: &crate::devices::models::ModelResolver<'_>,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<()> {
        self.add_instances(std::slice::from_ref(instance), models, context)
    }

    /// Elaborate several AST instances atomically, in order.
    ///
    /// Builtin factories extend the node table under an append-only
    /// transaction. Devices and their origins are staged as pairs; the new
    /// node suffix and all devices are published only if the entire batch
    /// succeeds. A failed batch does not change existing nodes, devices or
    /// numbering. Finalize after adding instances.
    ///
    /// # Errors
    /// Aggregate resource limits, unavailable storage, a duplicate instance
    /// name (against the existing devices and within the batch), or whatever
    /// [`crate::devices::factory::instantiate_with_models`] reports.
    pub fn add_instances(
        &mut self,
        instances: &[crate::netlist::ast::DeviceInstance],
        models: &crate::devices::models::ModelResolver<'_>,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<()> {
        self.add_prepared_instances(
            instances,
            models,
            context,
            &BTreeMap::new(),
            &BTreeMap::new(),
        )
    }

    fn add_prepared_instances(
        &mut self,
        instances: &[crate::netlist::ast::DeviceInstance],
        models: &crate::devices::models::ModelResolver<'_>,
        context: &ModelContext,
        resistors: &crate::devices::pwl_resistor::BoundResistors,
        prepared_bsim3: &crate::devices::bsim3::binding::BoundOccurrences,
    ) -> SpiceResult<()> {
        let existing = self.physical_elaboration_size()?;
        let limits = self.elaboration_limits;
        let mut absent = self.absent_storage.clone();
        let (instances, validation) =
            super::behavioural::dynamic::TriggerValidation::split(instances, &self.nodes, &absent)?;
        let instances = instances.as_ref();
        let network_references =
            super::behavioural::dynamic::NetworkReferences::collect(instances, &self.devices);
        let present = absent.partition(instances, &self.nodes, &network_references)?;
        let mut seen: BTreeSet<String> = self
            .devices
            .iter()
            .map(|device| device.name().to_lowercase())
            .collect();
        if let Some(name) = absent.names.intersection(&seen).next() {
            return Err(SpiceError::circuit(format!(
                "duplicate instance name '{name}'"
            )));
        }
        limits.check(
            existing.checked_add(ElaborationSize::new(absent.names.len(), 0, 0), None)?,
            None,
        )?;
        seen.extend(absent.names.iter().cloned());
        let expansion = super::behavioural::dynamic::ExpansionInput {
            instances: present.as_ref(),
            nodes: &self.nodes,
            models,
            references: &network_references,
            capacity: limits
                .devices
                .saturating_sub(existing.devices)
                .saturating_sub(absent.names.len()),
            resistors,
            absent: &absent,
        };
        let validation = validation.compile(&expansion)?;
        let instances = super::behavioural::dynamic::expand(&expansion)?;
        let aliases = instances.probe_aliases;
        let instances = instances.instances.as_ref();
        // All generated plans are parsed and budgeted before any of them
        // create a ladder. Ordinary factories keep their existing order.
        let mut plan = PlannedBatch::prepare(
            instances,
            models,
            context,
            &self.nodes,
            existing,
            limits,
            &network_references,
        )?;
        plan.resistors = (!resistors.is_empty()).then_some(resistors);
        plan.prepared_bsim3 = (!prepared_bsim3.is_empty()).then_some(prepared_bsim3);
        plan.deck_nodes.extend(absent.terminals.iter().cloned());
        let devices = &mut self.devices;
        let staged = self.nodes.transaction(|nodes| {
            let staged =
                Self::elaborate_batch(plan, models, context, nodes, existing, limits, seen)?;
            for alias in &aliases {
                let id = nodes.get(alias).ok_or_else(|| {
                    SpiceError::circuit(format!("missing generated probe alias {alias}"))
                })?;
                nodes.set_kind(id, NodeKind::ProbeAlias)?;
            }
            validation.bind(devices.iter().chain(staged.iter()), &absent)?;
            absent.validate_voltage_binding(nodes)?;
            Self::validate_conditional_network_topology(
                devices.iter().chain(staged.iter()),
                None,
                None,
            )?;
            // Observation-only records consume the ordinary resource budget,
            // but never introduce a device, unknown, or state slot.
            limits.check(
                ElaborationSize::new(existing.devices, nodes.len() - 1, existing.states)
                    .checked_add(
                        ElaborationSize::new(
                            staged.len(),
                            0,
                            Self::declared_state_slots(&staged, None)?,
                        ),
                        None,
                    )?
                    .checked_add(
                        ElaborationSize::new(absent.names.len(), absent.isolated(nodes).count(), 0),
                        None,
                    )?,
                None,
            )?;
            // The node transaction commits only after the final device and
            // provenance vector can hold the entire staged suffix.
            devices.try_reserve(staged.len()).map_err(|error| {
                resource_error(
                    instances.last().map(|i| &i.location),
                    format!("cannot reserve final device storage: {error}"),
                )
            })?;
            Ok(staged)
        })?;
        if !staged.is_empty() || absent.names.len() != self.absent_storage.names.len() {
            self.invalidate_topology();
        }
        self.absent_storage = absent;
        self.devices.extend(staged);
        Ok(())
    }

    /// Build each prepared group and its provenance in deck order. All node
    /// mutations are append-only, as required by the surrounding transaction.
    fn elaborate_batch(
        plan: PlannedBatch<'_>,
        models: &crate::devices::models::ModelResolver<'_>,
        context: &ModelContext,
        nodes: &mut crate::primitives::NodeAppend<'_>,
        mut usage: ElaborationSize,
        limits: ElaborationLimits,
        mut seen: BTreeSet<String>,
    ) -> SpiceResult<Vec<ElaboratedDevice>> {
        let mark = nodes.len();
        let base = usage.devices;
        let mut staged = Vec::new();
        reserve(
            &mut staged,
            plan.devices,
            plan.instances.first().map(|i| &i.location),
        )?;
        let mut preparation = crate::devices::factory::Preparation::default();
        preparation.prepared_bsim3 = plan.prepared_bsim3;
        let mut expansions = plan.expansions.into_iter().peekable();
        for (ordinal, instance) in plan.instances.iter().enumerate() {
            let expansion = expansions.next_if(|prepared| prepared.ordinal == ordinal);
            let at = Some(&instance.location);
            if !seen.insert(instance.name.to_lowercase()) {
                return Err(SpiceError::circuit(format!(
                    "duplicate instance name '{}'",
                    instance.name
                )));
            }
            let first_node = nodes.len();
            let first_device = staged.len();
            let exact = expansion.is_some();
            let expected = expansion
                .as_ref()
                .map_or(Ok(ElaborationSize::new(1, 0, 0)), |prepared| {
                    prepared.size_at_bind(instance, nodes)
                })?;
            limits.check(usage.checked_add(expected, at)?, at)?;
            match expansion.map(|prepared| prepared.kind) {
                Some(ExpansionKind::Txl(crate::devices::txl::TxlPlan::Fallback(plan_txl))) => {
                    let expanded = plan_txl.bind(instance, nodes, &plan.deck_nodes)?;
                    for device in expanded {
                        if !seen.insert(device.name().to_ascii_lowercase()) {
                            return Err(SpiceError::circuit(format!(
                                "duplicate TXL generated instance {}",
                                device.name()
                            )));
                        }
                        staged.push(ElaboratedDevice {
                            device,
                            origin: DeviceOrigin::default(),
                        });
                    }
                }
                Some(ExpansionKind::Urc(plan_urc)) => {
                    let expanded = plan_urc.bind(instance, nodes, context, &plan.deck_nodes)?;
                    let line = base + staged.len();
                    Self::stage_urc(
                        instance,
                        nodes,
                        expanded,
                        first_node,
                        line,
                        &mut seen,
                        &mut staged,
                    )?;
                }
                Some(ExpansionKind::Network(network)) => {
                    Self::stage_network(
                        instance,
                        nodes,
                        &network,
                        first_node,
                        &mut seen,
                        &mut staged,
                    )?;
                }
                None => {
                    let device = if let Some(resistor) =
                        plan.resistors.and_then(|laws| laws.get(&instance.name))
                    {
                        resistor.bind(instance, nodes)?
                    } else {
                        crate::devices::factory::instantiate_with_models(
                            instance,
                            nodes,
                            models,
                            context,
                            &mut preparation,
                        )?
                    };
                    Self::stage_single(instance, nodes, device, first_node, &mut staged)?;
                }
                Some(ExpansionKind::Txl(crate::devices::txl::TxlPlan::Native(native))) => {
                    let device = native.bind(instance, nodes)?;
                    Self::stage_single(instance, nodes, device, first_node, &mut staged)?;
                }
            }
            let actual = ElaborationSize::new(
                staged.len() - first_device,
                nodes.len() - first_node,
                Self::declared_state_slots(&staged[first_device..], at)?,
            );
            Self::check_expansion_size(instance, exact, expected, actual)?;
            usage = usage.checked_add(actual, at)?;
            limits.check(usage, at)?;
        }
        Self::check_private_nodes(nodes, mark, &plan.deck_nodes)?;
        Ok(staged)
    }

    fn check_expansion_size(
        instance: &crate::netlist::ast::DeviceInstance,
        exact: bool,
        expected: ElaborationSize,
        actual: ElaborationSize,
    ) -> SpiceResult<()> {
        if exact && actual != expected {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!(
                    "{}: prepared expansion size {expected:?} differs from materialized {actual:?}",
                    instance.name
                ),
            ));
        }
        Ok(())
    }

    fn check_private_nodes(
        nodes: &crate::primitives::NodeAppend<'_>,
        mark: usize,
        deck_nodes: &BTreeSet<String>,
    ) -> SpiceResult<()> {
        // Factories already reject existing names. Check private nodes which
        // were created before a later parsed card could introduce its name.
        if let Some(collision) = nodes.nodes()[mark..].iter().find(|node| {
            matches!(node.kind, NodeKind::Internal | NodeKind::ProbeAlias)
                && deck_nodes.contains(&node.name)
        }) {
            return Err(SpiceError::circuit(format!(
                "internal-node name collision: {}",
                collision.name
            )));
        }
        Ok(())
    }

    fn stage_network(
        instance: &crate::netlist::ast::DeviceInstance,
        nodes: &mut crate::primitives::NodeAppend<'_>,
        network: &super::passive_network::NetworkPlan,
        first_node: usize,
        seen: &mut BTreeSet<String>,
        staged: &mut Vec<ElaboratedDevice>,
    ) -> SpiceResult<()> {
        let first_device = staged.len();
        let expanded = network.build(instance, nodes)?;
        for device in expanded {
            if !device.name().eq_ignore_ascii_case(&instance.name)
                && !seen.insert(device.name().to_ascii_lowercase())
            {
                return Err(SpiceError::circuit(format!(
                    "duplicate network instance {}",
                    device.name()
                )));
            }
            let prepared_network = Some(
                if matches!(instance.designator, 'c' | 'l')
                    && device.name().eq_ignore_ascii_case(&instance.name)
                {
                    PreparedNetworkRole::StoragePrimary
                } else {
                    PreparedNetworkRole::Member
                },
            );
            let conditional_network_selection =
                if device.name().eq_ignore_ascii_case(&instance.name) {
                    network.conditional_selection()
                } else {
                    None
                };
            staged.push(ElaboratedDevice {
                device,
                origin: DeviceOrigin {
                    prepared_network,
                    conditional_network_selection,
                    ..DeviceOrigin::default()
                },
            });
        }
        if let Some(first) = staged.get_mut(first_device) {
            first.origin.internal_nodes = nodes.nodes()[first_node..]
                .iter()
                .filter(|node| node.kind == NodeKind::Internal)
                .map(|node| node.id)
                .collect();
        }
        Ok(())
    }

    fn stage_single(
        instance: &crate::netlist::ast::DeviceInstance,
        nodes: &NodeTable,
        device: Box<dyn Device>,
        first: usize,
        staged: &mut Vec<ElaboratedDevice>,
    ) -> SpiceResult<()> {
        let mut internal_nodes = Vec::new();
        let internal = nodes.nodes()[first..]
            .iter()
            .filter(|node| node.kind == NodeKind::Internal);
        reserve(
            &mut internal_nodes,
            internal.clone().count(),
            Some(&instance.location),
        )?;
        internal_nodes.extend(internal.map(|node| node.id));
        staged.push(ElaboratedDevice {
            device,
            origin: DeviceOrigin {
                internal_nodes,
                model: instance.model.as_ref().map(|m| m.to_ascii_lowercase()),
                generated_by: None,
                ..DeviceOrigin::default()
            },
        });
        Ok(())
    }

    // Preserve ownership and insertion order of a URC's generated devices.
    fn stage_urc(
        instance: &crate::netlist::ast::DeviceInstance,
        nodes: &NodeTable,
        expanded: Vec<Box<dyn Device>>,
        first: usize,
        line: usize,
        seen: &mut BTreeSet<String>,
        staged: &mut Vec<ElaboratedDevice>,
    ) -> SpiceResult<()> {
        let parsed_terminals: BTreeSet<_> = instance
            .nodes
            .iter()
            .filter_map(|name| nodes.get(name))
            .collect();
        let lower = instance.name.to_lowercase();
        for device in expanded {
            let is_line = device.name().eq_ignore_ascii_case(&instance.name);
            if !is_line && !seen.insert(device.name().to_lowercase()) {
                return Err(SpiceError::circuit(format!(
                    "duplicate instance name '{}' generated by URC {}",
                    device.name(),
                    instance.name
                )));
            }
            let origin = if is_line {
                // URCsetup's own ladder nodes: defer until the URC's setup.
                DeviceOrigin {
                    internal_nodes: {
                        let internal = nodes.nodes()[first..].iter().filter(|node| {
                            node.kind != NodeKind::Internal && !parsed_terminals.contains(&node.id)
                        });
                        let mut ids = Vec::new();
                        reserve(&mut ids, internal.clone().count(), Some(&instance.location))?;
                        ids.extend(internal.map(|node| node.id));
                        ids
                    },
                    model: instance.model.as_ref().map(|m| m.to_ascii_lowercase()),
                    generated_by: None,
                    ..DeviceOrigin::default()
                }
            } else {
                // The generated diode's prime node belongs to diosetup.
                let internal_nodes = device
                    .terminals()
                    .iter()
                    .copied()
                    .filter(|id| {
                        id.index() >= first
                            && !parsed_terminals.contains(id)
                            && nodes
                                .node(*id)
                                .is_some_and(|node| node.kind == NodeKind::Internal)
                    })
                    .collect();
                let suffix = match device.c_device_type() {
                    crate::devices::setup::CDeviceType::Res => "resmod",
                    crate::devices::setup::CDeviceType::Cap => "capmod",
                    _ => "diodemod",
                };
                DeviceOrigin {
                    internal_nodes,
                    model: Some(format!("{lower}#{suffix}")),
                    generated_by: Some(line),
                    ..DeviceOrigin::default()
                }
            };
            staged.push(ElaboratedDevice { device, origin });
        }
        Ok(())
    }

    /// Elaborate literal (or top-level `.param`/`{expr}`-literalized) R/C/L/V/I and
    /// bounded model-backed R/C/L at 27 Celsius.
    ///
    /// A deck with `.option` cards is rejected here: this entry point would
    /// silently apply default temperatures. Resolve the options with
    /// `crate::analysis::RunConfig` and elaborate with
    /// [`Self::from_netlist_with_context`] (or `RunConfig::circuit`).
    /// # Errors
    /// Unsupported elaboration constructs, `.option` cards, models or invalid
    /// parameters.
    pub fn from_netlist(netlist: &crate::netlist::ast::Netlist) -> SpiceResult<Self> {
        if !netlist.options.is_empty()
            || netlist
                .subcircuits
                .iter()
                .any(|sub| !sub.options.is_empty())
        {
            return Err(SpiceError::Unsupported {
                feature: ".option cards require RunConfig::from_netlist to resolve them; \
                          Circuit::from_netlist would apply default temperatures"
                    .into(),
                location: netlist.options.first().map(|card| card.location.clone()),
            });
        }
        Self::from_netlist_with_context(netlist, &crate::devices::models::ModelContext::default())
    }

    /// Elaborate with explicit validation temperatures; the immutable model recipe
    /// is retained and later assemblies use their own explicit context.
    /// `.option` cards are the caller's responsibility: the supplied context must
    /// come from resolving them (`crate::analysis::RunConfig`). Top-level
    /// `.global` cards name nodes that stay global through subcircuit expansion
    /// (see [`crate::devices::subckt`]); everything else keeps the deck's names.
    /// # Errors
    /// Invalid context, unsupported constructs/models, invalid parameters or a
    /// failing subcircuit expansion ([`crate::devices::subckt::expand_subcircuits`]).
    /// Nothing is added to the returned circuit; a failed deck yields `Err`.
    pub fn from_netlist_with_context(
        netlist: &crate::netlist::ast::Netlist,
        context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Self> {
        Self::from_netlist_with_mutual_limits(netlist, context, MutualLimits::default())
    }

    /// Elaborate with explicit K-card construction and validation limits.
    ///
    /// # Errors
    /// The same errors as [`Self::from_netlist_with_context`], including any
    /// exceeded mutual-inductor budget before allocating an oversized system.
    pub fn from_netlist_with_mutual_limits(
        netlist: &crate::netlist::ast::Netlist,
        context: &ModelContext,
        mutual_limits: MutualLimits,
    ) -> SpiceResult<Self> {
        Self::from_netlist_with_limits(
            netlist,
            context,
            mutual_limits,
            ElaborationLimits::default(),
        )
    }

    /// Elaborate with both mutual-inductor and aggregate materialized-device
    /// resource limits. The latter also bounds input subcircuit expansion.
    /// # Errors
    /// Invalid deck/context, failed factory or expansion, or exceeded resource limits.
    pub fn from_netlist_with_limits(
        netlist: &crate::netlist::ast::Netlist,
        context: &ModelContext,
        mutual_limits: MutualLimits,
        elaboration_limits: ElaborationLimits,
    ) -> SpiceResult<Self> {
        Self::from_netlist_with_scoped_limits(
            netlist,
            context,
            mutual_limits,
            elaboration_limits,
            None,
        )
    }

    /// Instantiate candidate parameters from the existing evaluated scope.
    /// The same validated lowering, expansion and factory path as ordinary
    /// elaboration is used, including model-bin and topology-dependent logic.
    pub(crate) fn from_netlist_with_scoped_limits(
        netlist: &crate::netlist::ast::Netlist,
        context: &ModelContext,
        mutual_limits: MutualLimits,
        elaboration_limits: ElaborationLimits,
        scope: Option<std::sync::Arc<crate::netlist::eval::ParamScope>>,
    ) -> SpiceResult<Self> {
        Self::from_prepared_netlist_with_limits(
            netlist,
            context,
            mutual_limits,
            elaboration_limits,
            scope,
            crate::devices::subckt::PreparedDeclarations::default(),
        )
    }

    /// Elaborate a prepared electrical artifact with its explicit waveform
    /// declarations. An optional immutable root scope binds a parameter
    /// candidate; every subcircuit occurrence resolves its own coefficients.
    /// # Errors
    /// Invalid deck, identity, waveform, parameter scope, or resource limits.
    pub fn from_prepared_netlist_with_limits(
        netlist: &crate::netlist::ast::Netlist,
        context: &ModelContext,
        mutual_limits: MutualLimits,
        elaboration_limits: ElaborationLimits,
        scope: Option<std::sync::Arc<crate::netlist::eval::ParamScope>>,
        declarations: crate::devices::subckt::PreparedDeclarations<'_>,
    ) -> SpiceResult<Self> {
        Self::from_prepared_netlist_with_edits(
            netlist,
            context,
            mutual_limits,
            elaboration_limits,
            scope,
            crate::devices::subckt::ExpansionBindings {
                declarations,
                dependencies: &crate::netlist::SubcircuitDependencies::new(netlist),
            },
            &[],
        )
    }

    pub(crate) fn from_prepared_netlist_with_edits(
        netlist: &crate::netlist::ast::Netlist,
        context: &ModelContext,
        mutual_limits: MutualLimits,
        elaboration_limits: ElaborationLimits,
        scope: Option<std::sync::Arc<crate::netlist::eval::ParamScope>>,
        bindings: crate::devices::subckt::ExpansionBindings<'_>,
        edits: &[CandidateEdit<'_>],
    ) -> SpiceResult<Self> {
        let edited = candidate::edit_models(netlist, edits)?;
        let netlist = edited.as_ref();
        context.validate(&netlist.location)?;
        // The nonlinear E/G/F/H forms become B sources and generated XSPICE
        // instances first, as inpcom.c rewrites them before numparam and
        // subcircuit expansion (#79).
        let lowered = crate::netlist::behavioural::lower_nonlinear_sources(netlist)?;
        // Top-level `.param` values and `{expr}` sites are evaluated into a
        // literal copy before any factory sees them (#15).
        let elaborated = if let Some(scope) = scope {
            crate::netlist::elaborate::literalize_with(
                &lowered,
                scope,
                &mut crate::netlist::eval::EvalBudget::default(),
            )?
        } else {
            crate::netlist::elaborate::literalize(&lowered)?
        };
        let netlist = &elaborated.netlist;
        // `X` instances are expanded into a fresh device/model list before any
        // device is built, so a deck that fails to elaborate never leaves a
        // partial circuit behind (#18).
        let mut expanded = crate::devices::subckt::expand_prepared(
            netlist,
            &elaborated.scope,
            crate::devices::subckt::SubcircuitLimits {
                max_devices: elaboration_limits.devices,
                ..Default::default()
            },
            bindings,
        )?;
        let sources = candidate::edit_instances(&mut expanded, edits)?;
        let models = crate::devices::models::ModelResolver::new(&expanded.models)?
            .with_bin_options(crate::devices::binning::BinOptions {
                scale: context.geometry_scale,
                ..Default::default()
            });
        let mut circuit = Self {
            nodes: NodeTable::with_auto_gnd(netlist.auto_gnd),
            mutual_limits,
            elaboration_limits,
            ..Self::default()
        };
        // `b4set.c` reads the task's analysis list (`noiseAnalGiven`).
        let mut setup = *context;
        setup.noise_analysis = netlist
            .analyses
            .iter()
            .any(|card| card.kind == crate::primitives::AnalysisKind::Noise)
            || expanded
                .prepared_initialization
                .analyses
                .as_ref()
                .is_some_and(|analyses| {
                    analyses.contains(&(crate::primitives::AnalysisKind::Noise, false))
                });
        let prepared_bsim3 = crate::devices::bsim3::binding::compile(
            bindings.declarations.bsim3,
            &expanded,
            &elaborated.scope,
            &setup,
            &netlist.location,
        )?;
        circuit.add_prepared_instances(
            &expanded.devices,
            &models,
            &setup,
            &expanded.prepared_resistors,
            &prepared_bsim3,
        )?;
        let binned_deck = BinnedDeck::capture(
            &expanded.devices,
            &expanded.models,
            &models,
            setup.noise_analysis,
            &expanded.prepared_initialization,
            &expanded.prepared_waveforms,
            (&expanded.prepared_resistors, &prepared_bsim3),
        )
        .map(Arc::new);
        circuit.apply_prepared_waveforms(expanded.prepared_waveforms)?;
        circuit.apply_prepared_initializations(expanded.prepared_initialization)?;
        circuit.add_topology_shunts(setup.shunts)?;
        let referenced: BTreeSet<_> = expanded
            .devices
            .iter()
            .filter_map(|instance| instance.model.as_ref())
            // A binned reference uses its whole `<name>.<n>` set (C's
            // `mark_all_binned`), not only the selected bin.
            .flat_map(|name| models.declarations_for(name))
            .map(|card| card.name.to_ascii_lowercase())
            .collect();
        if let Some(model) = netlist.models.iter().find(|model| {
            let name = model.name.to_ascii_lowercase();
            !referenced.contains(&name) && !expanded.statistical_model_origins.contains(&name)
        }) {
            // First-declaration duplicate policy remains explicit; unused
            // declarations cannot silently discard unsupported physics. A root
            // model shadowed only inside a subcircuit body is unused by this
            // rule and is reported, not dropped silently.
            return Err(SpiceError::Unsupported {
                feature: "unused model declarations in scalar linear elaboration".into(),
                location: Some(model.location.clone()),
            });
        }
        circuit.finalize()?;
        // Reject an invalid inductive system (K coupling) before any analysis.
        circuit.prepared_mutual_terms(context)?;
        circuit.binned_deck = binned_deck;
        candidate::apply_sources(&mut circuit, context, &sources)?;
        Ok(circuit)
    }

    pub(crate) fn binned_deck(&self) -> Option<&BinnedDeck> {
        self.binned_deck.as_deref()
    }

    /// Electrical voltage nodes, excluding probe aliases and solver-owned signals.
    ///
    /// A generated differentiator signal is a matrix coordinate, but its
    /// row contains a constitutive equation rather than a physical KCL.
    /// Its values also need not have voltage units.
    pub(crate) fn physical_voltage_nodes(&self) -> impl Iterator<Item = &crate::primitives::Node> {
        use crate::devices::InitialStorageRow;
        let signals: BTreeSet<_> = self
            .devices
            .iter()
            .filter_map(|device| device.initial_expression_storage())
            .filter_map(|storage| match storage.gauge {
                InitialStorageRow::Signal(node) => Some(node),
                InitialStorageRow::Branch(_) => None,
            })
            .collect();
        let non_voltage: BTreeSet<_> = self
            .devices
            .iter()
            .flat_map(|device| device.non_voltage_nodes().iter().copied())
            .collect();
        self.nodes.nodes().iter().filter(move |node| {
            matches!(node.kind, NodeKind::Terminal | NodeKind::Internal)
                && !signals.contains(&node.id)
                && !non_voltage.contains(&node.id)
        })
    }

    /// C `INPpas4` adds capacitors to parsed voltage nodes before device
    /// setup; `CKTsetup`'s rshunt adds noiseless conductance to all voltage
    /// nodes after setup. Branch-current, automatic probe aliases and private storage coordinates
    /// are never physical shunt targets. Materialize real device equations
    /// so all analysis paths see the same topology and charge states.
    fn add_topology_shunts(
        &mut self,
        shunts: crate::devices::models::TopologyShunts,
    ) -> SpiceResult<()> {
        use crate::devices::{Capacitor, Resistor, ResistorNoise};
        if shunts == crate::devices::models::TopologyShunts::default() {
            return Ok(());
        }
        let mut names: BTreeSet<_> = self
            .devices
            .iter()
            .map(|device| device.name().to_ascii_lowercase())
            .chain(self.absent_storage.names.iter().cloned())
            .collect();
        let nodes: Vec<_> = self.physical_voltage_nodes().collect();
        let resistors = if shunts.resistance.is_some() {
            nodes.len()
        } else {
            0
        };
        let capacitors = if shunts.capacitance > 0. {
            nodes
                .iter()
                .filter(|node| node.kind == NodeKind::Terminal)
                .count()
        } else {
            0
        };
        let size = ElaborationSize::new(resistors, 0, 0).checked_add(
            ElaborationSize::new(
                capacitors,
                0,
                capacitors
                    .checked_mul(crate::devices::rlc::REACTIVE_STATE_COUNT)
                    .ok_or_else(|| resource_error(None, "shunt charge state count overflows"))?,
            ),
            None,
        )?;
        self.elaboration_limits
            .check(self.elaboration_size()?.checked_add(size, None)?, None)?;
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, size.devices, None)?;
        let mut unique = |base: String| {
            let mut name = base.clone();
            let mut suffix = 0_usize;
            while !names.insert(name.to_ascii_lowercase()) {
                suffix += 1;
                name = format!("{base}_{suffix}");
            }
            name
        };
        for node in nodes {
            let terminals = [node.id, NodeId::GROUND];
            if let Some(resistance) = shunts.resistance {
                devices.push(Box::new(
                    Resistor::new(
                        unique(format!("r__rshunt_{}", node.id.index())),
                        terminals,
                        resistance,
                    )?
                    .with_noise(ResistorNoise {
                        noisy: false,
                        ..Default::default()
                    }),
                ));
            }
            if shunts.capacitance > 0. && node.kind == NodeKind::Terminal {
                devices.push(Box::new(Capacitor::new(
                    unique(format!("capac{}shunt", node.id.index())),
                    terminals,
                    shunts.capacitance,
                    None,
                )?));
            }
        }
        self.add_prepared_devices(size, |_| Ok(devices))
    }

    /// Looks up a device by instance name, case-insensitively.
    #[must_use = "the returned device is needed to inspect the named instance"]
    pub fn device(&self, name: &str) -> Option<&dyn Device> {
        self.device_index(name)
            .map(|index| self.devices[index].as_ref())
    }

    // The finalized names are already indexed. During construction, callers
    // such as add_device still need to inspect the unfinalized device list.
    fn device_index(&self, name: &str) -> Option<usize> {
        #[cfg(test)]
        preparation_metrics::record(|counts| counts.name_lookups += 1);
        if self.bindings.identity.is_some() {
            self.bindings.names.get(name)
        } else {
            self.devices
                .iter()
                .position(|device| device.name().eq_ignore_ascii_case(name))
        }
    }
}

/// One device's stamps in a pole-zero term collection: its A and E triplet
/// ranges and any C statements it recorded in order
/// ([`crate::devices::linear::LinearContext::pole_zero_statements`]).
type PoleZeroRange = (
    std::ops::Range<usize>,
    std::ops::Range<usize>,
    Vec<crate::maths::pencil::PencilTerm>,
);

#[cfg(test)]
mod tests {
    use super::Circuit;
    use crate::devices::traits::Device;
    use crate::primitives::{NodeId, SpiceError, SpiceResult};

    #[test]
    fn transient_lifecycle_visits_only_bound_devices() {
        use crate::analysis::{AnalysisContext, AnalysisInput, companion_transient};
        use crate::netlist::{Parser, source::parse_deck_text};
        use crate::primitives::AnalysisKind;
        use std::{fmt::Write as _, path::Path};

        let mut deck = String::from(
            "lifecycle\nv1 in 0 pulse(0 1 0 2n 2n 100n 200n)\nr1 in out 1k\nc1 out 0 1p\nb1 out 0 i=1u*v(out)*v(out)\nt1 in 0 line 0 z0=50 td=8n\nrl line 0 50\n",
        );
        for index in 0..256 {
            writeln!(deck, "ri{index} in 0 1meg").unwrap();
        }
        deck.push_str(".end\n");
        let netlist = Parser::new()
            .parse_deck(&parse_deck_text(Path::new("lifecycle.cir"), &deck))
            .unwrap();
        let mut circuit = Circuit::from_netlist(&netlist).unwrap();
        let plan =
            AnalysisInput::with_arguments(AnalysisKind::Transient, ["2n", "200n", "0", "2n"])
                .resolve()
                .unwrap();
        let _ = super::preparation_metrics::take();
        let (_, stats) =
            companion_transient(&mut circuit, &plan, &AnalysisContext::default()).unwrap();
        let counts = super::preparation_metrics::take();
        assert_eq!(circuit.bindings.lifecycle.convergence.len(), 1);
        assert_eq!(circuit.bindings.lifecycle.truncation.len(), 1);
        assert_eq!(circuit.bindings.lifecycle.delays.len(), 1);
        assert_eq!(counts.delay_update_visits, stats.accepted + 1);
        assert_eq!(counts.accept_validation_visits, 0);
        assert_eq!(counts.accept_notification_visits, 0);
        assert!(counts.convergence_visits > 0);
        assert!(counts.delay_limit_visits > 0);
        assert_eq!(counts.delay_limit_visits, counts.truncation_visits);
        assert!(counts.convergence_visits < circuit.devices().len() * stats.accepted);
        eprintln!(
            "lifecycle visits: {counts:?}; accepted/rejected: {}/{}",
            stats.accepted, stats.rejected
        );

        // A topology edit must invalidate ordinal-based history and rebind
        // delay and convergence capabilities to their new ordinals.
        let old_history = circuit.state_history().unwrap();
        let delay = circuit.bindings.lifecycle.delays[0];
        let inactive = circuit.devices().len() - 1;
        circuit.swap_devices(delay, inactive).unwrap();
        circuit.finalize().unwrap();
        assert_eq!(circuit.bindings.lifecycle.delays, [inactive]);
        assert!(circuit.validate_history(&old_history).is_err());
        let history = circuit.state_history().unwrap();
        assert!(history.delay(delay).is_none());
        assert!(history.delay(inactive).is_some());
    }

    fn initialize_ltra_history(
        circuit: &Circuit,
        history: &mut crate::devices::StateHistory,
        scale: crate::primitives::Real,
    ) {
        use crate::devices::{
            delay::{DelayUpdate, WaveformUpdate},
            state::HistoryPublication,
        };
        use crate::primitives::Real;
        let updates = circuit
            .devices()
            .iter()
            .enumerate()
            .map(|(ordinal, device)| {
                let middle = if device.name() == "o3" { 0.75 } else { 1. };
                let factor = scale * Real::from(u32::try_from(ordinal + 1).unwrap());
                (
                    ordinal,
                    DelayUpdate::Waveform(WaveformUpdate {
                        reset: Some(
                            [0., middle, 2.]
                                .into_iter()
                                .map(|time| {
                                    (
                                        time,
                                        vec![
                                            factor * time,
                                            0.5 * factor * time,
                                            -factor * time * time,
                                            -0.25 * factor * time,
                                        ],
                                    )
                                })
                                .collect(),
                        ),
                        ..WaveformUpdate::default()
                    }),
                )
            })
            .collect::<Vec<_>>();
        let trial = history.trial();
        history
            .accept_transaction(
                trial,
                HistoryPublication::Initialize,
                |_, _| Ok(updates),
                |_| Ok(()),
            )
            .unwrap();
    }

    fn compare_ltra_attempt(
        run: &super::PreparedRun<'_>,
        history: &crate::devices::StateHistory,
        time: crate::primitives::Real,
        context: &super::ModelContext,
        coefficients: &crate::maths::Coefficients,
        forcing: crate::devices::Forcing,
    ) -> Vec<u64> {
        use super::LoadRequest;
        use crate::maths::{SparseMatrix, Vector};
        use crate::primitives::Real;
        let n = run.circuit().unknown_count();
        let before = run.ltra_work();
        let mut attempt = run
            .transient_attempt(history, context, time, coefficients, forcing)
            .unwrap();
        assert!(
            run.transient_attempt(history, context, time, coefficients, forcing)
                .is_err()
        );
        let mut result = Vec::new();
        for iteration in 0..3_u32 {
            let x = Vector::from_slice(
                &(0..n)
                    .map(|row| {
                        0.01f64.mul_add(
                            Real::from(u32::try_from(row).unwrap()),
                            Real::from(iteration),
                        )
                    })
                    .collect::<Vec<_>>(),
            );
            let request: LoadRequest<'_> = attempt.request(&x);
            let mut expected = SparseMatrix::new(n, n);
            let mut actual = SparseMatrix::new(n, n);
            let mut rhs_expected = Vector::zeros(n);
            let mut rhs_actual = Vector::zeros(n);
            let mut trial_expected = history.trial();
            let mut trial_actual = history.trial();
            run.load(
                &request,
                &mut expected,
                &mut rhs_expected,
                &mut trial_expected,
            )
            .unwrap();
            attempt
                .load(&x, &mut actual, &mut rhs_actual, &mut trial_actual)
                .unwrap();
            let signatures = |matrix: &SparseMatrix| {
                matrix
                    .triplets()
                    .iter()
                    .map(|t| (t.row, t.col, t.value.to_bits()))
                    .collect::<Vec<_>>()
            };
            assert_eq!(signatures(&actual), signatures(&expected));
            let bits = |rhs: &Vector| {
                rhs.as_slice()
                    .iter()
                    .map(|value| value.to_bits())
                    .collect::<Vec<_>>()
            };
            assert_eq!(bits(&rhs_actual), bits(&rhs_expected));
            assert_eq!(trial_actual, trial_expected);
            let expected_obs = run
                .observe_real(&request, &[], Some((time, forcing)), Some(&trial_expected))
                .unwrap();
            let actual_obs = attempt.observe(&x, &trial_actual).unwrap();
            let obs_bits = |values: &[crate::primitives::Complex]| {
                values
                    .iter()
                    .map(|value| (value.re.to_bits(), value.im.to_bits()))
                    .collect::<Vec<_>>()
            };
            assert_eq!(obs_bits(&actual_obs), obs_bits(&expected_obs));
            result = bits(&rhs_actual);
        }
        drop(attempt);
        let after = run.ltra_work();
        assert_eq!(after.attempts - before.attempts, 1);
        assert_eq!(after.newton_loads - before.newton_loads, 3);
        assert_eq!(after.line_loads - before.line_loads, 24); // 6 transient lines × 3, plus 2 isolated observations × 3
        assert_eq!(
            after.convolution_evaluations - before.convolution_evaluations,
            6
        );
        assert_eq!(
            after.coefficient_preparations - before.coefficient_preparations,
            4
        );
        result
    }

    fn check_empty_ltra_history(
        circuit: &Circuit,
        run: &super::PreparedRun<'_>,
        model: &super::ModelContext,
        coefficients: &crate::maths::Coefficients,
        forcing: crate::devices::Forcing,
    ) {
        use crate::maths::{SparseMatrix, Vector};
        let n = circuit.unknown_count();
        // Merely opening an attempt performs no device work. Empty histories
        // still fail when stamping, just as with a direct one-off load.
        let empty = circuit.state_history().unwrap();
        let before = run.ltra_work();
        let mut proposal = run
            .transient_attempt(&empty, model, 2.25, coefficients, forcing)
            .unwrap();
        let x = Vector::zeros(n);
        let mut matrix = SparseMatrix::new(n, n);
        let mut rhs = Vector::zeros(n);
        let mut trial = empty.trial();
        let expected = run
            .load(&proposal.request(&x), &mut matrix, &mut rhs, &mut trial)
            .unwrap_err();
        let actual = proposal
            .load(&x, &mut matrix, &mut rhs, &mut trial)
            .unwrap_err();
        assert_eq!(actual.to_string(), expected.to_string());
        drop(proposal);
        let after = run.ltra_work();
        assert_eq!(
            after.coefficient_preparations,
            before.coefficient_preparations
        );
        assert_eq!(
            after.convolution_evaluations,
            before.convolution_evaluations
        );
    }

    // Compare the actual production load and observation paths, not just a
    // synthetic cache lookup. Synthetic accepted histories intentionally
    // include equal-length timelines with different interior knots.
    #[test]
    fn ltra_attempts_preserve_stamps_and_separate_histories() {
        use super::ModelContext;
        use crate::devices::{
            Forcing, Limit, StateHistory, TransientTiming,
            delay::{DelayUpdate, WaveformUpdate},
            state::HistoryPublication,
        };
        use crate::maths::{IntegrationMethod, StepHistory};
        use crate::netlist::{Parser, source::parse_deck_text};
        use crate::primitives::Real;
        use std::path::Path;

        let deck = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("attempts.cir"),
                "LTRA preparations
o1 a 0 b 0 rc
o2 c 0 d 0 rc
o3 e 0 f 0 rc
o4 g 0 h 0 rc2
o5 i 0 j 0 rlc
o6 k 0 l 0 lc
o7 m 0 n 0 rg
.model rc ltra r=1 c=1 len=1
.model rc2 ltra r=1 c=1 len=1
.model rlc ltra r=0.1 l=1 c=1 len=1
.model lc ltra l=1 c=1 len=1
.model rg ltra r=1 g=1 len=1
.end
",
            ))
            .unwrap();
        let mut circuit = Circuit::from_netlist(&deck).unwrap();
        circuit.finalize().unwrap();
        circuit
            .set_observations(&["i(o1)".into(), "i(o2)".into()])
            .unwrap();
        let mut history = circuit.state_history().unwrap();
        initialize_ltra_history(&circuit, &mut history, 1.);
        let original = history.clone();
        let run = circuit.prepare_run();
        let forcing = Forcing {
            limit: Limit::Right,
            timing: TransientTiming::new(0.25, 4., 0.25).unwrap(),
        };
        let coefficients = StepHistory::with_fill(0.25)
            .trial(IntegrationMethod::Trapezoidal, 1, 0.25, 0.5)
            .unwrap();
        let model = ModelContext::default();
        let changed_gmin = model.with_gmin(1e-6);

        let compare = |history: &StateHistory, time: Real, context: &ModelContext| {
            compare_ltra_attempt(&run, history, time, context, &coefficients, forcing)
        };
        let a = compare(&history, 2.25, &model);
        let b = compare(&history, 2.5, &model);
        assert_ne!(a, b);
        assert_eq!(a, compare(&history, 2.25, &model));
        assert_eq!(history, original);
        // Same times and same length, different accepted waveform contents.
        // A failed/rejected trial has not modified the original/fork.
        let mut fork = history.clone();
        fork.clear();
        initialize_ltra_history(&circuit, &mut fork, 3.);
        assert_ne!(a, compare(&fork, 2.25, &model));
        assert_eq!(a, compare(&history, 2.25, &model));
        // Context changes must not retain a stale numeric stamp. The LTRA
        // inputs are unchanged by gmin, which is read by the stamp itself.
        compare(&history, 2.25, &changed_gmin);
        history.clear();
        initialize_ltra_history(&circuit, &mut history, 2.);
        assert_ne!(a, compare(&history, 2.25, &model));
        assert_eq!(a, compare(&original, 2.25, &model));

        // A successful acceptance rotates the revision and extends the
        // waveform; the next proposal must evaluate the extended history.
        let mut advanced = original.clone();
        let updates = circuit
            .devices()
            .iter()
            .enumerate()
            .map(|(ordinal, _)| {
                (
                    ordinal,
                    DelayUpdate::Waveform(WaveformUpdate {
                        append: Some((2.125, vec![3.5, 1.5, -4.5, -2.5])),
                        ..WaveformUpdate::default()
                    }),
                )
            })
            .collect::<Vec<_>>();
        let trial = advanced.trial();
        advanced
            .accept_transaction(
                trial,
                HistoryPublication::Rotate,
                |_, _| Ok(updates),
                |_| Ok(()),
            )
            .unwrap();
        assert_ne!(a, compare(&advanced, 2.25, &model));

        check_empty_ltra_history(&circuit, &run, &model, &coefficients, forcing);
        assert_eq!(a, compare(&original, 2.25, &model));
    }

    #[test]
    fn mutual_pair_and_payload_arithmetic_are_checked() {
        assert_eq!(super::pair_count(0), Some(0));
        assert_eq!(super::pair_count(1), Some(0));
        assert_eq!(super::pair_count(10_000), Some(49_995_000));
        assert_eq!(super::pair_count(usize::MAX), None);
        assert_eq!(super::mutual_storage_bytes(usize::MAX, 0, 0, 0), None);
        assert_eq!(super::mutual_storage_bytes(0, usize::MAX, 0, 0), None);
    }

    #[test]
    #[ignore = "manual coupling setup scaling measurement"]
    fn mutual_setup_scaling() {
        use crate::devices::{ModelContext, MutualLimits};
        use crate::netlist::{Parser, source::parse_deck_text};
        use std::{fmt::Write, path::Path, time::Instant};

        for (clique, nodes) in [
            (false, 1_000),
            (false, 10_000),
            (true, 100),
            (true, 300),
            (true, 1_000),
        ] {
            let mut deck = String::from("coupling benchmark\n");
            for i in 0..nodes {
                writeln!(deck, "l{i} n{i} 0 1").unwrap();
            }
            let (pairs, references, cards) = if clique {
                deck.push_str("k1");
                for i in 0..nodes {
                    write!(deck, " l{i}").unwrap();
                }
                deck.push_str(" 0.0005\n");
                (super::pair_count(nodes).unwrap(), nodes, 1)
            } else {
                for i in 1..nodes {
                    writeln!(deck, "k{i} l{} l{i} 0.5", i - 1).unwrap();
                }
                (nodes - 1, 2 * (nodes - 1), nodes - 1)
            };
            deck.push_str(".end\n");
            let netlist = Parser::new()
                .parse_deck(&parse_deck_text(Path::new("bench.cir"), &deck))
                .unwrap();
            let start = Instant::now();
            let circuit = Circuit::from_netlist_with_mutual_limits(
                &netlist,
                &ModelContext::default(),
                MutualLimits {
                    dense_bytes: 0,
                    ..MutualLimits::default()
                },
            )
            .unwrap();
            let elapsed = start.elapsed();
            assert_eq!(circuit.bindings.mutual.pairs.len(), pairs);
            let accounted =
                super::mutual_storage_bytes(pairs, references, cards, nodes + cards).unwrap();
            let dense_bytes = crate::maths::dense::symmetric_eigenvalue_cost(nodes)
                .unwrap()
                .0;
            eprintln!(
                "{} n={nodes} pairs={pairs} elapsed={elapsed:?} accounted_payload={accounted} dense_payload_avoided={dense_bytes}",
                if clique { "clique" } else { "chain" }
            );
        }
    }

    /// A test double with arbitrary terminals that never stamps.
    #[derive(Debug)]
    struct Stub {
        name: String,
        terminals: Vec<NodeId>,
        branch_currents: usize,
    }

    impl Device for Stub {
        fn name(&self) -> &str {
            &self.name
        }

        fn designator(&self) -> char {
            'r'
        }

        fn terminals(&self) -> &[NodeId] {
            &self.terminals
        }

        fn branch_currents(&self) -> usize {
            self.branch_currents
        }

        fn stamp(
            &self,
            _context: &mut crate::devices::traits::StampContext<'_>,
        ) -> SpiceResult<()> {
            Err(SpiceError::not_yet_ported("test stub", "tests"))
        }
    }

    fn stub(circuit: &mut Circuit, name: &str, a: &str, b: &str, branch_currents: usize) -> Stub {
        let first = circuit.add_node(a).unwrap();
        let second = circuit.add_node(b).unwrap();
        Stub {
            name: name.to_owned(),
            terminals: vec![first, second],
            branch_currents,
        }
    }

    #[test]
    fn coupling_cache_reuses_only_bitwise_identical_validated_values() {
        use crate::devices::ModelContext;
        use crate::netlist::{Parser, source::parse_deck_text};
        use std::{path::Path, sync::Arc};
        let deck = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("coupling.cir"),
                "coupling\nl1 a 0 1m ic=0\nl2 b 0 4m\nk1 l1 l2 0.5\n.end\n",
            ))
            .unwrap();
        let context = ModelContext::default();
        let mut c = Circuit::from_netlist(&deck).unwrap();
        let first = c.prepared_mutual_terms(&context).unwrap();
        let same = c
            .prepared_mutual_terms(&ModelContext::new(57., 27.))
            .unwrap();
        assert!(Arc::ptr_eq(
            first.0.as_ref().unwrap(),
            same.0.as_ref().unwrap()
        ));
        let override_k = |value| {
            context
                .with_instance_override(c.instance_override("k1", "k", value, &context).unwrap())
                .unwrap()
        };
        let invalid = override_k(1.5);
        assert!(c.prepared_mutual_terms(&invalid).is_err());
        let retained = c.prepared_mutual_terms(&context).unwrap();
        assert!(Arc::ptr_eq(
            first.0.as_ref().unwrap(),
            retained.0.as_ref().unwrap()
        ));
        let changed = c.prepared_mutual_terms(&override_k(0.25)).unwrap();
        assert!(!Arc::ptr_eq(
            first.0.as_ref().unwrap(),
            changed.0.as_ref().unwrap()
        ));
        assert_ne!(&*first, &*changed);
        let zero = c.prepared_mutual_terms(&override_k(0.)).unwrap();
        let negative_zero = c.prepared_mutual_terms(&override_k(-0.)).unwrap();
        assert!(!Arc::ptr_eq(
            zero.0.as_ref().unwrap(),
            negative_zero.0.as_ref().unwrap()
        ));
        let repeated = c.prepared_mutual_terms(&context).unwrap();
        assert_eq!(&*repeated, &*first);
        c.finalize().unwrap();
        let rebuilt = c.prepared_mutual_terms(&context).unwrap();
        assert!(Arc::ptr_eq(
            repeated.0.as_ref().unwrap(),
            rebuilt.0.as_ref().unwrap()
        ));
    }

    #[test]
    fn inherited_state_checks_node_identity_and_shares_compatible_snapshots() {
        use crate::devices::ModelContext;
        use crate::maths::Vector;
        use std::sync::Arc;
        // A real capacitor supplies two state slots. A programmatic caller
        // can have an equal-size layout whose node IDs mean other nodes.
        let build = |name: &str| {
            let mut circuit = Circuit::new();
            let node = circuit.add_node(name).unwrap();
            circuit
                .add_device(Box::new(
                    crate::devices::Capacitor::new("c1", [node, NodeId::GROUND], 1., None).unwrap(),
                ))
                .unwrap();
            circuit.finalize().unwrap();
            circuit
        };
        let original = build("a");
        original
            .record_small_signal_state(&ModelContext::default(), &Vector::zeros(1))
            .unwrap();
        let mut history = original.state_history().unwrap();
        let mut trial = history.trial();
        let mut state = history.device_of(&mut trial, 0).unwrap();
        state.set(0, 1.).unwrap();
        state.set(1, 2.).unwrap();
        history.commit(trial).unwrap();
        original.record_final_transient_state(&history).unwrap();
        let snapshot = original.runtime.final_transient.borrow();
        let snapshot = snapshot.as_ref().unwrap();
        assert!(Arc::ptr_eq(
            &snapshot.values,
            &history.accepted_snapshot(1).unwrap()
        ));
        assert_eq!(
            snapshot.topology,
            original
                .runtime
                .carried_state
                .borrow()
                .as_ref()
                .unwrap()
                .topology
        );

        let mut compatible = build("a");
        compatible.inherit_from(&original);
        assert_eq!(compatible.final_transient_state(), Some(vec![1., 2.]));
        assert!(Arc::ptr_eq(
            &compatible
                .runtime
                .carried_state
                .borrow()
                .as_ref()
                .unwrap()
                .values,
            &original
                .runtime
                .carried_state
                .borrow()
                .as_ref()
                .unwrap()
                .values
        ));
        let mut foreign = build("different");
        foreign.inherit_from(&original);
        assert!(foreign.final_transient_state().is_none());
        assert!(foreign.runtime.carried_state.borrow().is_none());
        // Device mutation can invalidate a snapshot before re-finalization.
        compatible
            .replace_device(
                0,
                Box::new(
                    crate::devices::Capacitor::new(
                        "other",
                        [NodeId::new(1), NodeId::GROUND],
                        1.,
                        None,
                    )
                    .unwrap(),
                ),
            )
            .unwrap();
        assert!(compatible.final_transient_state().is_none());
        assert!(compatible.state_history().is_err());
        compatible.finalize().unwrap();
        let history = compatible.state_history().unwrap();
        let mut trial = history.trial();
        assert_eq!(history.device_of(&mut trial, 0).unwrap().carried(0), None);
    }

    #[test]
    fn unknowns_are_renumbered_after_every_device_is_added() {
        let mut circuit = Circuit::new();
        let device = stub(&mut circuit, "r1", "in", "out", 0);
        circuit.add_device(Box::new(device)).unwrap();
        let source = stub(&mut circuit, "v1", "in", "0", 1);
        circuit.add_device(Box::new(source)).unwrap();

        circuit.finalize().unwrap();
        // Two nodes plus one branch current.
        assert_eq!(circuit.unknown_count(), 3);
        assert_eq!(circuit.device_count(), 2);
        assert_eq!(circuit.device("R1").map(Device::name), Some("r1"));
    }

    #[test]
    fn duplicate_names_are_rejected() {
        let mut circuit = Circuit::new();
        let first = stub(&mut circuit, "r1", "a", "b", 0);
        circuit.add_device(Box::new(first)).unwrap();
        let second = stub(&mut circuit, "R1", "a", "b", 0);
        let error = circuit.add_device(Box::new(second)).unwrap_err();
        assert!(error.to_string().contains("duplicate instance name"));
    }

    #[test]
    fn dangling_terminals_are_rejected() {
        let mut circuit = Circuit::new();
        let known = circuit.add_node("a").unwrap();
        let dangling = NodeId::new(99);
        let device = Stub {
            name: "r1".to_owned(),
            terminals: vec![known, dangling],
            branch_currents: 0,
        };
        let error = circuit.add_device(Box::new(device)).unwrap_err();
        assert!(error.to_string().contains("not in the node table"));
    }

    #[test]
    fn finalize_catches_devices_added_behind_its_back() {
        let mut circuit = Circuit::new();
        let device = stub(&mut circuit, "r1", "a", "b", 0);
        circuit.add_device(Box::new(device)).unwrap();
        circuit.finalize().unwrap();
        assert_eq!(circuit.unknown_count(), 2);

        // A node added afterwards shifts nothing until the next rebuild.
        circuit.add_node("late").unwrap();
        circuit.finalize().unwrap();
        assert_eq!(circuit.unknown_count(), 3);
    }

    #[test]
    fn debug_output_lists_device_names() {
        let mut circuit = Circuit::new();
        let device = stub(&mut circuit, "r1", "a", "b", 0);
        circuit.add_device(Box::new(device)).unwrap();
        let text = format!("{circuit:?}");
        assert!(text.contains("r1"), "{text}");
        assert!(text.contains("nodes: 3"), "{text}");
    }

    #[test]
    fn topology_keeps_ground_and_unused_nodes() {
        let mut circuit = Circuit::new();
        let empty = circuit.incidence().unwrap();
        assert_eq!(empty.node_count(), 1);
        assert_eq!(empty.device_count(), 0);
        assert_eq!(empty.components().unwrap().nodes(), [0]);
        let unused = circuit.add_node("unused").unwrap();
        let incidence = circuit.incidence().unwrap();
        assert_eq!(incidence.node_count(), 2);
        let components = incidence.components().unwrap();
        assert_eq!(components.count(), 2);
        assert_ne!(
            components.nodes()[NodeId::GROUND.index()],
            components.nodes()[unused.index()]
        );
        // Connectivity alone is not grounds for rejecting a circuit here.
        circuit.finalize().unwrap();
        assert_eq!(circuit.unknown_count(), 1);
    }

    #[test]
    fn topology_distinguishes_node_ids_device_ordinals_and_mna_rows() {
        let mut circuit = Circuit::new();
        let resistor = stub(&mut circuit, "r1", "in", "out", 0);
        let [input, output] = [resistor.terminals[0], resistor.terminals[1]];
        circuit.add_device(Box::new(resistor)).unwrap();
        let source = stub(&mut circuit, "v1", "in", "GND", 1);
        circuit.add_device(Box::new(source)).unwrap();
        circuit.finalize().unwrap();
        let incidence = circuit.incidence().unwrap();
        assert_eq!(incidence.node_count(), 3);
        assert_eq!(incidence.device_count(), 2);
        let components = incidence.components().unwrap();
        assert_eq!(components.nodes(), [0, 0, 0]);
        assert_eq!(components.devices(), [0, 0]);
        assert_eq!(components.count(), 1);
        assert_eq!(incidence.terminals(0).unwrap(), [input, output]);
        assert_eq!(incidence.terminals(1).unwrap(), [input, NodeId::GROUND]);
        assert_eq!(incidence.terminals(2), None);
        assert_eq!(circuit.unknowns().node_row(input), Some(0));
        assert_eq!(circuit.unknowns().node_row(NodeId::GROUND), None);
        assert_eq!(circuit.unknown_count(), 3);
    }

    #[test]
    fn multiport_and_repeated_terminals_keep_parallel_ports_and_ordinals() {
        let mut circuit = Circuit::new();
        let output = circuit.add_node("out").unwrap();
        let ground = circuit.add_node("gnd").unwrap();
        circuit
            .add_device(Box::new(Stub {
                name: "m1".to_owned(),
                terminals: vec![ground, output, output, ground],
                branch_currents: 0,
            }))
            .unwrap();
        let incidence = circuit.incidence().unwrap();
        assert_eq!(incidence.node_count(), 2);
        assert_eq!(incidence.device_count(), 1);
        assert_eq!(
            incidence.terminals(0).unwrap(),
            [ground, output, output, ground]
        );
        assert_eq!(incidence.components().unwrap().count(), 1);
    }

    #[test]
    fn incidence_finds_structurally_separate_circuit_blocks() {
        let mut circuit = Circuit::new();
        let grounded = stub(&mut circuit, "c1", "out", "0", 0);
        let output = grounded.terminals[0];
        circuit.add_device(Box::new(grounded)).unwrap();
        let isolated = stub(&mut circuit, "r2", "a", "b", 0);
        let island = isolated.terminals[0];
        circuit.add_device(Box::new(isolated)).unwrap();
        let components = circuit.incidence().unwrap().components().unwrap();
        let ground = components.nodes()[NodeId::GROUND.index()];
        assert_eq!(components.count(), 2);
        assert_eq!(ground, components.nodes()[output.index()]);
        assert_ne!(ground, components.nodes()[island.index()]);
        assert_eq!(
            components.devices(),
            [ground, components.nodes()[island.index()]]
        );
        circuit.finalize().unwrap(); // structural islands are not numerical diagnostics
    }

    #[test]
    fn zero_port_devices_are_kept_without_inventing_matrix_row_vertices() {
        let mut circuit = Circuit::new();
        circuit
            .add_device(Box::new(Stub {
                name: "internal".to_owned(),
                terminals: vec![],
                branch_currents: 2,
            }))
            .unwrap();
        circuit.finalize().unwrap();
        let incidence = circuit.incidence().unwrap();
        assert_eq!(incidence.node_count(), 1); // ground, not its branch rows
        assert_eq!(incidence.device_count(), 1);
        assert_eq!(incidence.terminals(0).unwrap(), []);
        let components = incidence.components().unwrap();
        assert_eq!(components.count(), 2);
        assert_ne!(components.nodes()[0], components.devices()[0]);
        assert_eq!(circuit.unknown_count(), 2);
    }

    #[test]
    fn topology_is_rebuilt_after_node_and_device_mutation() {
        let mut circuit = Circuit::new();
        let device = stub(&mut circuit, "r1", "a", "0", 0);
        let a = device.terminals[0];
        circuit.add_device(Box::new(device)).unwrap();
        let before = circuit.incidence().unwrap().components().unwrap();
        circuit.add_node("late").unwrap();
        circuit
            .replace_device(
                0,
                Box::new(Stub {
                    name: "r1".to_owned(),
                    terminals: vec![a, a],
                    branch_currents: 0,
                }),
            )
            .unwrap();
        let incidence = circuit.incidence().unwrap();
        let after = incidence.components().unwrap();
        assert_eq!(before.count(), 1);
        assert_eq!(after.count(), 3);
        assert_eq!(before.nodes(), [0, 0]);
        assert_eq!(before.devices(), [0]);
        assert_eq!(after.nodes(), [0, 1, 2]);
        assert_eq!(after.devices(), [1]);
        assert_eq!(incidence.terminals(0).unwrap(), [a, a]);
    }

    #[test]
    fn mutated_duplicate_names_fail_without_changing_numbering() {
        let mut circuit = Circuit::new();
        let first = stub(&mut circuit, "r1", "a", "0", 1);
        circuit.add_device(Box::new(first)).unwrap();
        let second = stub(&mut circuit, "r2", "b", "0", 1);
        let b = second.terminals[0];
        circuit.add_device(Box::new(second)).unwrap();
        circuit.finalize().unwrap();
        circuit.add_node("late").unwrap();
        circuit
            .replace_device(
                1,
                Box::new(Stub {
                    name: "R1".to_owned(),
                    terminals: vec![b, NodeId::GROUND],
                    branch_currents: 5,
                }),
            )
            .unwrap();
        assert!(
            circuit
                .incidence()
                .unwrap_err()
                .to_string()
                .contains("duplicate instance name")
        );
        assert!(
            circuit
                .finalize()
                .unwrap_err()
                .to_string()
                .contains("duplicate instance name")
        );
        assert!(circuit.new_matrix().is_err());
        assert!(circuit.state_history().is_err());
        assert_eq!(circuit.unknown_count(), 0);
    }

    #[test]
    fn mutated_dangling_terminals_fail_without_changing_numbering() {
        let mut circuit = Circuit::new();
        let device = stub(&mut circuit, "r1", "a", "0", 0);
        let a = device.terminals[0];
        circuit.add_device(Box::new(device)).unwrap();
        circuit.finalize().unwrap();
        circuit
            .replace_device(
                0,
                Box::new(Stub {
                    name: "bad".to_owned(),
                    terminals: vec![a, NodeId::new(99)],
                    branch_currents: 5,
                }),
            )
            .unwrap();
        let error = circuit.incidence().unwrap_err();
        assert!(matches!(error, SpiceError::Circuit { .. }));
        assert!(error.to_string().contains("node 99"));
        assert!(
            circuit
                .finalize()
                .unwrap_err()
                .to_string()
                .contains("not in the node table")
        );
        assert!(circuit.new_matrix().is_err());
        assert!(circuit.state_history().is_err());
        assert_eq!(circuit.unknown_count(), 0);
    }

    #[test]
    fn topology_preserves_deck_order_and_is_deterministic() {
        let mut circuit = Circuit::new();
        for name in ["z1", "a1"] {
            let device = stub(&mut circuit, name, "a", "b", 0);
            circuit.add_device(Box::new(device)).unwrap();
        }
        let a = circuit.nodes().get("a").unwrap();
        let b = circuit.nodes().get("b").unwrap();
        let first = circuit.incidence().unwrap();
        let second = circuit.incidence().unwrap();
        assert_eq!(first.node_count(), 3);
        assert_eq!(first.device_count(), 2);
        assert_eq!(
            circuit
                .nodes()
                .nodes()
                .iter()
                .map(|node| node.id)
                .collect::<Vec<_>>(),
            [NodeId::GROUND, a, b]
        );
        assert_eq!(first.components().unwrap(), second.components().unwrap());
        for device in 0..2 {
            assert_eq!(first.terminals(device).unwrap(), [a, b]);
            assert_eq!(first.terminals(device), second.terminals(device));
        }
        assert_eq!(circuit.devices()[0].name(), "z1");
        assert_eq!(circuit.devices()[1].name(), "a1");
    }
}
