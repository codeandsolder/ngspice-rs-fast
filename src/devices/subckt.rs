//! Subcircuit instance expansion (GitHub #18).
//!
//! This is the device-side half of `X` elaboration: it turns the parsed
//! [`Netlist`] into a deck in which every `X` instance has been replaced by its
//! definition's body, with ports bound, node/device identities made unique and
//! every body `{...}` site literalized against that instance's parameter scope.
//! [`crate::devices::Circuit::from_netlist_with_context`] runs it before any device is
//! built, so an unsupported or inconsistent deck never leaves a partial circuit
//! behind.
//!
//! The C equivalent is `src/frontend/subckt.c` (`inp_subcktexpand()`,
//! `translate()`, `gettrans()`, `collect_global_nodes()`), with the parameter
//! environment from `src/frontend/numparam/spicenum.c`.
//!
//! # Naming (C: `translate_node_name`, `translate_inst_name`)
//!
//! Ground `0` and every `.global` node keep their top-level name. Every other
//! node inside an instance is renamed `<instance-path>.<node>`, where the path
//! is the dotted chain of instance names from the root (`xout`, then
//! `xout.x1`). Devices are renamed `<designator>.<instance-path>.<name>`
//! (`r.xout.r2`, `r.xout.x1.r1`); an `X` instance's own name drops the
//! duplicated designator. Lexically nested definitions introduce a new
//! expansion stage, repeating the device designator (for example
//! `r.xout.r.x1.r1`) and separating model names with colons. An F/H
//! controlling-source reference is renamed the
//! same way (`vin` inside `x1` becomes `v.x1.vin`), so it always names a device
//! of the same instance, as in C. Two instances of the same definition therefore never
//! share a node, a device or a branch current, whatever the values of their
//! internal nodes.
//!
//! # Precedence (C: numparam)
//!
//! Highest first: an instance override (`x1 in out div rval=3k`), then a body
//! `.param`, then the formal default on the `.subckt` line. Duplicate setters
//! are applied in written order, so the last one wins. A formal default is
//! evaluated in the body's own scope, so it may reference a body `.param`, and
//! it sees the caller's scope through the parent link.
//!
//! # Not ported
//!
//! Unresolved source directives
//! and analysis cards inside a body are rejected explicitly rather than ignored.
//! Resolved includes already contribute their materialized cards in source order.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::devices::binning::{DeclarationIndex, bin_base};
use crate::netlist::SubcircuitDependencies;
use crate::netlist::ast::{
    CodePortKind, DeviceInstance, FourierCard, MeasureCard, ModelCard, Netlist, NodeHintCard,
    OptionCard, OutputCards, ParamAssignment, ParamCard, ParameterAssignment, ParameterKind,
    PrintCard, RequestedVector, SaveCard, ScopeEntry, ScopeView, ScopedCardKind, Subcircuit,
    VectorRequest,
};
use crate::netlist::bexpr::BExprKind;
use crate::netlist::eval::{EvalBudget, FunctionScope, ParamBinding, ParamScope};
use crate::netlist::expr::{Expr, ExprKind, ParameterExpression, SourceSpan};
use crate::primitives::{NodeTable, Real, SourceLoc, SpiceError, SpiceResult};

/// The C reference for expansion used in diagnostics.
pub const C_REFERENCE: &str =
    "src/frontend/subckt.c (inp_subcktexpand, translate, collect_global_nodes)";

/// Bounds on one expansion.
///
/// Recursive definitions are rejected up front ([`expand_subcircuits`] builds
/// the definition graph and reports the cycle), so these bounds are the backstop
/// against a legal but exploding deck: a depth limit that a chain of distinct
/// definitions cannot exceed unnoticed, and a device budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SubcircuitLimits {
    /// Maximum number of nested instance frames.
    pub max_depth: usize,
    /// Maximum number of devices the expansion may produce.
    pub max_devices: usize,
}

impl Default for SubcircuitLimits {
    fn default() -> Self {
        Self {
            max_depth: 32,
            max_devices: 250_000,
        }
    }
}

/// Borrowed typed declarations accompanying one prepared electrical artifact set.
#[derive(Clone, Copy, Default)]
pub struct PreparedDeclarations<'a> {
    /// Explicit source waveforms.
    pub waveforms: &'a [model_normalize_ngspice::waveform::PreparedWaveform],
    /// Exact piecewise-linear resistor laws and advisory segment hints.
    pub pwl_resistors: &'a [model_normalize_ngspice::pwl_resistor::PreparedPwlResistor],
    /// Occurrence-bound physical MOS recipes accompanying prepared model anchors.
    pub bsim3: Option<&'a model_prepare_mos::HspiceMosDeck>,
}

/// Lexical topology and electrical declarations for an immutable source deck.
/// Numeric lowering and candidate edits preserve declaration ordinals and X targets.
#[derive(Clone, Copy)]
pub(crate) struct ExpansionBindings<'a> {
    pub(crate) declarations: PreparedDeclarations<'a>,
    pub(crate) dependencies: &'a SubcircuitDependencies,
}

/// An evaluated source and its matching declaration-demand plan.
pub(crate) struct ExpansionInput<'a> {
    netlist: &'a Netlist,
    root: &'a Arc<ParamScope>,
    demand: &'a ModelDemandPlan,
}

impl<'a> From<&'a crate::netlist::elaborate::ElaboratedNetlist> for ExpansionInput<'a> {
    fn from(literal: &'a crate::netlist::elaborate::ElaboratedNetlist) -> Self {
        Self {
            netlist: &literal.netlist,
            root: &literal.scope,
            demand: &literal.model_demand,
        }
    }
}

/// A deck with every `X` instance replaced by its definition's body.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpandedNetlist {
    /// Source-prepared, occurrence-bound passive initialization equations.
    pub prepared_initialization: crate::netlist::prepared_initialization::BoundInitializations,
    /// Top-level devices in deck order, `X` instances expanded in place.
    pub devices: Vec<DeviceInstance>,
    pub(super) transistor_candidates: BTreeMap<usize, TransistorCandidates>,
    /// Explicit prepared forcing resolved in each flattened instance scope.
    pub prepared_waveforms: Vec<(String, super::prepared_waveform::PreparedForcing)>,
    pub(super) prepared_resistors: super::pwl_resistor::BoundResistors,
    pub(super) prepared_bsim3_instances: BTreeMap<String, String>,
    /// Retained ordinary models in expanded source order, plus occurrence-bound
    /// statistical material. The original source deck retains the full catalog.
    pub models: Vec<ModelCard>,
    /// Instantiated options in expanded card order, with local expressions resolved.
    pub options: Vec<OptionCard>,
    /// Renamed, literalized initial conditions in expanded card order.
    pub initial_conditions: Vec<NodeHintCard>,
    /// Renamed, literalized operating-point hints in expanded card order.
    pub nodesets: Vec<NodeHintCard>,
    /// Expanded save/print requests.
    pub output: OutputCards,
    /// Instantiated measurements (C does not rename their operands).
    pub measurements: Vec<MeasureCard>,
    /// Fourier cards hoisted once per used definition, without operand renaming.
    pub fourier: Vec<FourierCard>,
}

/// Expanded alternatives retain the source order until the full model
/// catalog (including forward-generated declarations) is available.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct TransistorCandidates {
    alternatives: Vec<ExpandedTransistorBoundary>,
    projection_len: usize,
}

#[derive(Debug, Clone, PartialEq)]
struct ExpandedTransistorBoundary {
    nodes: Vec<String>,
    model: String,
    parameters: SpiceResult<Vec<ParameterAssignment>>,
    geometry: SpiceResult<Vec<ParameterAssignment>>,
}

impl TransistorCandidates {
    pub(super) fn bind(
        &self,
        source: &DeviceInstance,
        resolver: &super::models::ModelResolver<'_>,
    ) -> SpiceResult<DeviceInstance> {
        let edits = &source.parameters[self.projection_len..];
        for alternative in &self.alternatives {
            let mut probe = source.clone();
            probe.model = Some(alternative.model.clone());
            if resolver.model(&alternative.model).is_none() {
                if source.designator != 'm'
                    || resolver.bin_candidates(&alternative.model).next().is_none()
                {
                    continue;
                }
                probe.parameters = alternative.geometry.clone()?;
                probe.parameters.extend_from_slice(edits);
            }
            if resolver.probe_transistor(&probe)? {
                probe.nodes.clone_from(&alternative.nodes);
                // The physical model wins before its setter tail is parsed.
                // All supported MOS backends require four external nodes;
                // supported bipolar backends accept an optional substrate.
                // Resolve the winning declaration before reporting arity.
                resolver.resolve(&probe)?;
                match (probe.designator, probe.nodes.len()) {
                    ('m', 4) | ('q', 3 | 4) => {}
                    ('m', 3) => {
                        return Err(SpiceError::parse(
                            probe.location.clone(),
                            "MOS model requires four terminals: drain, gate, source, bulk",
                        ));
                    }
                    (designator, _) => {
                        let reference = if designator == 'q' {
                            "src/spicelib/parser/inp2q.c"
                        } else {
                            "src/spicelib/parser/inp2m.c"
                        };
                        return Err(SpiceError::not_yet_ported(
                            format!(
                                "{}: extra transistor terminals (including thermal ports)",
                                probe.location
                            ),
                            reference,
                        ));
                    }
                }
                probe.parameters = alternative.parameters.clone()?;
                probe.parameters.extend_from_slice(edits);
                return Ok(probe);
            }
        }
        // Keep the ordinary missing-model/bin diagnostic when no boundary
        // matches. The factory still validates the full backend contract.
        resolver.resolve(source)?;
        Ok(source.clone())
    }

    pub(super) fn has_bins(&self, resolver: &super::models::ModelResolver<'_>) -> bool {
        self.alternatives.iter().any(|alternative| {
            resolver.model(&alternative.model).is_none()
                && resolver.bin_candidates(&alternative.model).next().is_some()
        })
    }
}

/// A subcircuit actual connection may be used in either domain. Do not
/// canonicalize digital names as analog ground or .global nodes.
#[derive(Default)]
struct HierarchyBindings {
    analog: BTreeMap<String, String>,
    digital: BTreeMap<String, String>,
}

/// Expand every subcircuit instance in `netlist`.
///
/// `root` is the deck's resolved top-level parameter scope; `netlist`'s
/// top-level `{...}` sites must already be literalized against it (see
/// [`crate::netlist::elaborate::literalize`]). Body sites are evaluated here, in
/// each instance's own scope. The inputs are never modified: everything is
/// returned in [`ExpandedNetlist`], so a failing deck leaves the caller's
/// circuit, node table and AST untouched.
///
/// # Errors
/// Unknown subcircuit names, arity mismatches, circular definitions,
/// unresolved includes/body analysis cards, non-literal parameter values,
/// parameter evaluation failures and exceeded [`SubcircuitLimits`]. Each error
/// carries the location of the card that caused it, which for a body device is
/// the location inside the definition.
pub fn expand_subcircuits(
    netlist: &Netlist,
    root: &Arc<ParamScope>,
    limits: SubcircuitLimits,
) -> SpiceResult<ExpandedNetlist> {
    expand_with_output(netlist, root, limits, &OutputCards::default(), &[], &[])
}

/// Expand circuit and front-end cards together in source order.
///
/// C `translate` renames `.save`, `.ic`, and `.nodeset`; `.measure` and
/// `.four` remain unchanged. `inp_spsource` hoists `.four` before expansion
/// and extracts `.measure` afterwards.
///
/// # Errors
/// The same expansion and expression errors as [`expand_subcircuits`].
pub fn expand_with_output(
    netlist: &Netlist,
    root: &Arc<ParamScope>,
    limits: SubcircuitLimits,
    output: &OutputCards,
    measurements: &[MeasureCard],
    fourier: &[FourierCard],
) -> SpiceResult<ExpandedNetlist> {
    let dependencies = SubcircuitDependencies::new(netlist);
    let demand = ModelDemandPlan::with_dependencies(netlist, &dependencies);
    expand_with_prepared_output(
        ExpansionInput {
            netlist,
            root,
            demand: &demand,
        },
        limits,
        output,
        measurements,
        fourier,
        ExpansionBindings {
            declarations: PreparedDeclarations::default(),
            dependencies: &dependencies,
        },
    )
}

/// Expand a deck with typed prepared source declarations, binding each in its
/// actual lexical occurrence scope before constructing the physical device.
/// # Errors
/// Invalid, duplicate or unbound source identity, scope or waveform.
pub(crate) fn expand_prepared(
    input: ExpansionInput<'_>,
    limits: SubcircuitLimits,
    bindings: ExpansionBindings<'_>,
) -> SpiceResult<ExpandedNetlist> {
    expand_with_prepared_output(input, limits, &OutputCards::default(), &[], &[], bindings)
}

pub(crate) fn expand_with_prepared_output(
    ExpansionInput {
        netlist,
        root,
        demand,
    }: ExpansionInput<'_>,
    limits: SubcircuitLimits,
    output: &OutputCards,
    measurements: &[MeasureCard],
    fourier: &[FourierCard],
    ExpansionBindings {
        declarations,
        dependencies,
    }: ExpansionBindings<'_>,
) -> SpiceResult<ExpandedNetlist> {
    let waveforms = PreparedIndex::new(netlist, dependencies, declarations.waveforms)?;
    let resistors =
        super::pwl_resistor::Index::new(netlist, dependencies, declarations.pwl_resistors)?;
    let sequence = expansion_plan(ScopeView::from(netlist), output, measurements)?;
    check_acyclic(netlist, dependencies)?;
    let global_nodes = netlist
        .global_node_names_for(dependencies)
        .into_iter()
        .map(str::to_ascii_lowercase)
        .chain(["0".to_owned()])
        .collect();
    let mut hoisted_fourier = Vec::new();
    let root_view = ScopeView::from(netlist);
    for card in &netlist.cards {
        let entry = root_view
            .entry(card.kind)
            .map_err(|error| SpiceError::parse(card.source.location.clone(), error.to_string()))?;
        match (card.kind, entry) {
            (_, ScopeEntry::Fourier(index)) => {
                hoisted_fourier.extend(side_card(fourier, index, &card.source.location)?.cloned());
            }
            (ScopedCardKind::Subcircuit(index), ScopeEntry::Subcircuit(definition))
                if dependencies.root_retained(index) =>
            {
                hoist_definition_fourier(definition, &mut hoisted_fourier);
            }
            _ => {}
        }
    }
    if netlist.cards.is_empty() {
        hoisted_fourier.extend_from_slice(fourier);
        for (index, definition) in netlist.subcircuits.iter().enumerate() {
            if dependencies.root_retained(index) {
                hoist_definition_fourier(definition, &mut hoisted_fourier);
            }
        }
    }
    let mut budget = EvalBudget::default();
    let binder = crate::netlist::prepared_initialization::Binder::new(netlist, root, &mut budget)?;
    let mut expander = Expander {
        binder,
        netlist,
        dependencies,
        model_demand: demand,
        limits,
        budget,
        devices: Vec::new(),
        transistor_candidates: BTreeMap::new(),
        waveforms,
        prepared_waveforms: Vec::new(),
        resistors,
        prepared_resistors: BTreeMap::new(),
        bsim3: super::bsim3::binding::OccurrenceIndex::new(declarations.bsim3),
        models: Vec::new(),
        frontend_cards: 0,
        frontend: Frontend {
            fourier: hoisted_fourier,
            ..Frontend::default()
        },
        global_nodes,
        root_functions: root.functions().cloned(),
        plans: BTreeMap::new(),
        descendant_indices: RefCell::default(),
    };
    let path = OccurrencePath::default();
    let mut locals = vec![LocalModels::new(
        netlist.models.clone(),
        &demand.root.retained,
        &path,
        root,
    )];
    let directives = Directives {
        lexical_scope: &[],
        devices: &netlist.devices,
        sequence: &sequence,
        initial_conditions: &netlist.initial_conditions,
        nodesets: &netlist.nodesets,
    };
    expander.expand_body(
        &path,
        &HierarchyBindings::default(),
        root,
        &mut locals,
        &directives,
    )?;
    Ok(ExpandedNetlist {
        prepared_initialization: expander
            .binder
            .map_or_else(Default::default, |binder| binder.bound),
        devices: expander.devices,
        transistor_candidates: expander.transistor_candidates,
        prepared_waveforms: expander.prepared_waveforms,
        prepared_resistors: expander.prepared_resistors,
        prepared_bsim3_instances: expander.bsim3.into_names(),
        models: expander.models,
        options: expander.frontend.options,
        initial_conditions: expander.frontend.initial_conditions,
        nodesets: expander.frontend.nodesets,
        output: expander.frontend.output,
        measurements: expander.frontend.measurements,
        fourier: expander.frontend.fourier,
    })
}

fn hoist_definition_fourier(definition: &Subcircuit, output: &mut Vec<FourierCard>) {
    if definition.cards.is_empty() {
        output.extend(definition.fourier.iter().cloned());
        for child in &definition.subcircuits {
            hoist_definition_fourier(child, output);
        }
        return;
    }
    for card in &definition.cards {
        match card.kind {
            ScopedCardKind::Fourier(index) => output.extend(definition.fourier.get(index).cloned()),
            ScopedCardKind::Subcircuit(index) => {
                if let Some(child) = definition.subcircuits.get(index) {
                    hoist_definition_fourier(child, output);
                }
            }
            _ => {}
        }
    }
}

/// A declaration is matched once against physical artifact provenance and
/// lexical definition identity. Multiple occurrences then bind independently.
type WaveformKey = (String, Vec<String>, String);
struct PreparedIndex<'a>(
    BTreeMap<WaveformKey, &'a model_normalize_ngspice::waveform::PreparedWaveform>,
);

impl<'a> PreparedIndex<'a> {
    fn key(device: &DeviceInstance, definition: &[String]) -> Option<WaveformKey> {
        let artifact = device.location.path().file_name()?.to_str()?;
        Some((
            artifact.to_owned(),
            definition
                .iter()
                .map(|name| name.to_ascii_lowercase())
                .collect(),
            device.name.to_ascii_lowercase(),
        ))
    }

    fn new(
        netlist: &Netlist,
        dependencies: &SubcircuitDependencies,
        declarations: &'a [model_normalize_ngspice::waveform::PreparedWaveform],
    ) -> SpiceResult<Self> {
        let mut index = BTreeMap::new();
        if declarations.is_empty() {
            return Ok(Self(index));
        }
        let mut identities = BTreeMap::<WaveformKey, usize>::new();
        for (definition, devices) in dependencies.device_scopes(netlist) {
            for device in devices
                .iter()
                .filter(|device| matches!(device.designator, 'v' | 'i'))
            {
                if let Some(key) = Self::key(device, definition) {
                    *identities.entry(key).or_default() += 1;
                }
            }
        }
        for declaration in declarations {
            let key = (
                declaration.artifact.clone(),
                declaration
                    .scope
                    .iter()
                    .map(|name| name.to_ascii_lowercase())
                    .collect(),
                declaration.source.to_ascii_lowercase(),
            );
            if identities.get(&key) != Some(&1) || index.insert(key, declaration).is_some() {
                return Err(SpiceError::circuit(format!(
                    "ambiguous, duplicate or missing prepared source {} in {}",
                    declaration.source, declaration.artifact
                )));
            }
        }
        Ok(Self(index))
    }

    fn get(
        &self,
        device: &DeviceInstance,
        definition: &[String],
    ) -> Option<&'a model_normalize_ngspice::waveform::PreparedWaveform> {
        if self.0.is_empty() || !matches!(device.designator, 'v' | 'i') {
            return None;
        }
        self.0.get(&Self::key(device, definition)?).copied()
    }
}

/// Source-level retention is not physical selection. C's
/// `inp_rem_unused_models` retains all matching declarations of a referenced
/// name, including duplicates and bins, before `INPmakeMod` selects the first
/// exact name or `INPgetModBin` selects a geometry-specific bin.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct DeclarationDemand {
    pub(crate) retained: Vec<bool>,
    pub(crate) bound: Vec<bool>,
}

impl DeclarationDemand {
    fn new(count: usize) -> Self {
        Self {
            retained: vec![false; count],
            bound: vec![false; count],
        }
    }

    fn retain(&mut self, declarations: &[usize]) {
        for &index in declarations {
            self.retained[index] = true;
        }
    }

    fn bind(&mut self, declarations: &[usize]) {
        if let Some(&first) = declarations.first() {
            self.bound[first] = true;
        }
    }
}

/// Source-level lexical retention and physically bound declarations are
/// independent: unused nested syntax can retain an outer model, while only
/// instantiated bodies contribute physical occurrences.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ModelDemandPlan {
    pub(crate) root: DeclarationDemand,
    definitions: Vec<DeclarationDemand>,
}

impl ModelDemandPlan {
    pub(crate) fn new(netlist: &Netlist) -> Self {
        Self::with_dependencies(netlist, &SubcircuitDependencies::new(netlist))
    }

    fn with_dependencies(netlist: &Netlist, dependencies: &SubcircuitDependencies) -> Self {
        let mut frames = Vec::with_capacity(dependencies.len() + 1);
        frames.push(ModelDemandFrame::new(&netlist.models));
        frames.extend(
            (0..dependencies.len())
                .map(|id| ModelDemandFrame::new(&dependencies.definition(netlist, id).models)),
        );
        // The source pruner keeps nested syntax inside retained top-level
        // definitions, even when no instance expands that nested syntax.
        for (scope, devices, cards) in
            model_reference_scopes(netlist, dependencies, dependencies.retained())
        {
            let mut seen = BTreeSet::new();
            for name in source_model_references(devices, cards) {
                if !seen.insert(name.clone()) {
                    continue;
                }
                for id in lexical_model_frames(dependencies, scope) {
                    if frames[id].retain(&name) {
                        break;
                    }
                }
            }
        }
        // Physical lookup may ignore bins for non-M devices, but cannot
        // resurrect declarations removed by source retention.
        for (scope, devices, _) in
            model_reference_scopes(netlist, dependencies, dependencies.active())
        {
            let mut seen = BTreeSet::new();
            for (name, mos) in devices
                .iter()
                .filter_map(|device| {
                    model_reference(device).map(|name| (name, device.designator == 'm'))
                })
                .filter(|reference| seen.insert(*reference))
            {
                for id in lexical_model_frames(dependencies, scope) {
                    if frames[id].bind(name, mos) {
                        break;
                    }
                }
            }
        }
        let mut demands = frames.into_iter().map(|frame| frame.demand);
        Self {
            root: demands.next().unwrap_or_else(|| DeclarationDemand::new(0)),
            definitions: demands.collect(),
        }
    }
}

fn model_reference(device: &DeviceInstance) -> Option<&str> {
    if device.designator == 'x' {
        None
    } else {
        device.model.as_deref()
    }
}

fn lexical_model_frames(
    dependencies: &SubcircuitDependencies,
    scope: Option<usize>,
) -> impl Iterator<Item = usize> + '_ {
    std::iter::successors(Some(scope), move |id| id.map(|id| dependencies.owner(id)))
        .map(|id| id.map_or(0, |id| id + 1))
}

fn source_model_references(
    devices: &[DeviceInstance],
    cards: &[crate::netlist::ast::ScopedCard],
) -> Vec<String> {
    let mut raw = vec![None; devices.len()];
    for card in cards {
        if let ScopedCardKind::Device(index) = card.kind
            && let Some(slot) = raw.get_mut(index)
        {
            *slot = Some(card.source.as_ref());
        }
    }
    devices
        .iter()
        .zip(raw)
        .filter_map(|(device, source)| {
            if matches!(device.designator, 'q' | 'm' | 'r' | 'c' | 'l')
                && let Some(source) = source
            {
                source.model_retention_reference()
            } else {
                model_reference(device).map(str::to_owned)
            }
        })
        .collect()
}

fn model_reference_scopes<'a>(
    netlist: &'a Netlist,
    dependencies: &'a SubcircuitDependencies,
    ids: impl Iterator<Item = usize> + 'a,
) -> impl Iterator<
    Item = (
        Option<usize>,
        &'a [DeviceInstance],
        &'a [crate::netlist::ast::ScopedCard],
    ),
> + 'a {
    std::iter::once((None, netlist.devices.as_slice(), netlist.cards.as_slice())).chain(ids.map(
        move |id| {
            let definition = dependencies.definition(netlist, id);
            (
                Some(id),
                definition.devices.as_slice(),
                definition.cards.as_slice(),
            )
        },
    ))
}

struct ModelDemandFrame {
    declarations: DeclarationIndex<Vec<usize>>,
    demand: DeclarationDemand,
}

impl ModelDemandFrame {
    fn new(cards: &[ModelCard]) -> Self {
        let mut declarations = DeclarationIndex::new();
        for (index, card) in cards.iter().enumerate() {
            declarations
                .get_or_insert_with(&card.name, Vec::new)
                .push(index);
        }
        Self {
            declarations,
            demand: DeclarationDemand::new(cards.len()),
        }
    }

    fn retain(&mut self, name: &str) -> bool {
        let mut found = if let Some(declarations) = self.declarations.get(name) {
            self.demand.retain(declarations);
            true
        } else {
            false
        };
        for declarations in self.declarations.bins(name) {
            self.demand.retain(declarations);
            found = true;
        }
        found
    }

    fn bind(&mut self, name: &str, mos: bool) -> bool {
        let retained = |declarations: &[usize]| self.demand.retained[declarations[0]];
        if let Some(declarations) = self.declarations.get(name).filter(|ids| retained(ids)) {
            self.demand.bind(declarations);
            return true;
        }
        if !mos {
            return false;
        }
        let mut found = false;
        for declarations in self.declarations.bins(name) {
            if self.demand.retained[declarations[0]] {
                self.demand.bind(declarations);
                found = true;
            }
        }
        found
    }
}

/// A retained source model with its flattened native identity. Statistical
/// material is realized per physical use in its defining parameter scope.
#[derive(Debug)]
struct LocalModel {
    name: String,
    card: ModelCard,
    statistical_owner: Option<Arc<ParamScope>>,
}

impl LocalModel {
    const fn statistical(&self) -> bool {
        self.statistical_owner.is_some()
    }
}

/// Declaration lookup is independent of emission order. Retained ordinary
/// cards (including duplicate names) are emitted at their source card
/// positions; occurrence-local statistical material is emitted on demand.
struct LocalModels {
    declarations: DeclarationIndex<LocalModel>,
    cards: Vec<Option<ModelCard>>,
}

impl LocalModels {
    fn new(
        cards: Vec<ModelCard>,
        retained: &[bool],
        path: &OccurrencePath,
        scope: &Arc<ParamScope>,
    ) -> Self {
        let mut declarations = DeclarationIndex::new();
        let cards = cards
            .into_iter()
            .zip(retained)
            .map(|(card, &retained)| {
                if !retained {
                    return None;
                }
                let name = path.model_name(&card.name);
                let statistical = crate::netlist::elaborate::model_uses_statistics(&card, scope);
                declarations.get_or_insert_with(&card.name, || LocalModel {
                    name: name.clone(),
                    card: card.clone(),
                    statistical_owner: statistical.then(|| Arc::clone(scope)),
                });
                if statistical {
                    None
                } else {
                    let mut card = card;
                    card.name = name;
                    Some(card)
                }
            })
            .collect();
        Self {
            declarations,
            cards,
        }
    }
}

#[derive(Default)]
struct Frontend {
    options: Vec<OptionCard>,
    initial_conditions: Vec<NodeHintCard>,
    nodesets: Vec<NodeHintCard>,
    output: OutputCards,
    measurements: Vec<MeasureCard>,
    fourier: Vec<FourierCard>,
}

/// A lexical expansion stage ends at the invocation of its definition.
/// Other intervening calls belong to that same dotted stage. Each nested
/// source definition contributes another stage, independently of call depth.
#[derive(Clone, Copy)]
struct OccurrenceStage {
    definition: usize,
    end: usize,
    frame: usize,
}

#[derive(Clone, Default)]
struct OccurrencePath {
    nodes: String,
    stages: Vec<OccurrenceStage>,
    depth: usize,
}

impl OccurrencePath {
    fn definition(&self) -> Option<usize> {
        self.stages.last().map(|stage| stage.definition)
    }

    fn child(
        &self,
        dependencies: &SubcircuitDependencies,
        target: usize,
        name: &str,
    ) -> Option<Self> {
        let keep = match dependencies.owner(target) {
            None => 0,
            Some(owner) => {
                self.stages
                    .iter()
                    .position(|stage| stage.definition == owner)?
                    + 1
            }
        };
        let mut nodes = self.nodes.clone();
        if !nodes.is_empty() {
            nodes.push('.');
        }
        nodes.push_str(name);
        let mut stages = self.stages[..keep].to_vec();
        let depth = self.depth + 1;
        stages.push(OccurrenceStage {
            definition: target,
            end: nodes.len(),
            frame: depth,
        });
        Some(Self {
            nodes,
            stages,
            depth,
        })
    }

    fn lexical_frames(&self) -> impl Iterator<Item = usize> + '_ {
        self.stages
            .iter()
            .rev()
            .map(|stage| stage.frame)
            .chain(std::iter::once(0))
    }

    fn stage_names(&self) -> impl Iterator<Item = &str> {
        let mut start = 0;
        self.stages.iter().map(move |stage| {
            let name = &self.nodes[start..stage.end];
            start = stage.end + 1;
            name
        })
    }

    fn device_name(&self, name: &str, designator: char) -> String {
        if designator == 'x' {
            return if self.nodes.is_empty() {
                name.to_owned()
            } else {
                format!("{}.{name}", self.nodes)
            };
        }
        let mut result = String::new();
        for stage in self.stage_names() {
            result.push(designator);
            result.push('.');
            result.push_str(stage);
            result.push('.');
        }
        result.push_str(name);
        result
    }

    fn model_name(&self, name: &str) -> String {
        let mut result = String::new();
        for stage in self.stage_names() {
            result.push_str(stage);
            result.push(':');
        }
        result.push_str(name);
        result
    }
}

struct Directives<'a> {
    /// Declaration identity, not the chain of invoking X instances. The
    lexical_scope: &'a [String],
    devices: &'a [DeviceInstance],
    sequence: &'a [ExpansionItem<'a>],
    initial_conditions: &'a [NodeHintCard],
    nodesets: &'a [NodeHintCard],
}

#[derive(Clone, Copy)]
enum ExpansionItem<'a> {
    Device(usize, Option<&'a crate::netlist::card::RawCard>),
    Model(usize),
    Frontend {
        location: &'a SourceLoc,
        action: FrontendAction<'a>,
    },
}

#[derive(Clone, Copy)]
enum FrontendAction<'a> {
    Options(&'a OptionCard),
    InitialCondition(usize),
    Nodeset(usize),
    Save(&'a SaveCard),
    Print(&'a PrintCard),
    Measure(&'a MeasureCard),
    NoOutput,
}

fn side_card<'a, T>(
    cards: &'a [T],
    index: usize,
    location: &SourceLoc,
) -> SpiceResult<Option<&'a T>> {
    if cards.is_empty() {
        return Ok(None);
    }
    cards
        .get(index)
        .map(Some)
        .ok_or_else(|| SpiceError::parse(location.clone(), "invalid frontend side-card index"))
}

/// Compile immutable lexical order once. Indexed entries are validated at
/// the boundary; output side channels follow their original occurrence order
/// rather than matching physical source locations.
fn expansion_plan<'a>(
    scope: ScopeView<'a>,
    output: &'a OutputCards,
    measurements: &'a [MeasureCard],
) -> SpiceResult<Vec<ExpansionItem<'a>>> {
    // File admission splices the selected source cards into this very
    // scope. Keep directives as provenance, not as deferred execution.
    // Syntax-only/programmatic decks with unresolved source references
    // must still fail rather than silently omit their contents.
    if let Some(include) = scope.includes.iter().find(|include| {
        include.resolved_path.is_none()
            || (include.section.is_some() && include.selected_section.is_none())
    }) {
        return Err(SpiceError::parse(
            include.location.clone(),
            format!(
                "unresolved source directive '{}' requires file admission",
                include.path
            ),
        ));
    }
    if scope.cards.is_empty() {
        // Programmatically constructed decks may have no source cards.
        return Ok((0..scope.models.len())
            .map(ExpansionItem::Model)
            .chain((0..scope.devices.len()).map(|index| ExpansionItem::Device(index, None)))
            .collect());
    }
    scope
        .validate_order()
        .map_err(|error| SpiceError::circuit(error.to_string()))?;
    let mut sequence = Vec::new();
    for card in scope.cards {
        let location = &card.source.location;
        let entry = scope
            .entry(card.kind)
            .map_err(|error| SpiceError::parse(location.clone(), error.to_string()))?;
        let action = match (card.kind, entry) {
            (ScopedCardKind::Device(index), _) => {
                sequence.push(ExpansionItem::Device(index, Some(&card.source)));
                continue;
            }
            (ScopedCardKind::Model(index), _) => {
                sequence.push(ExpansionItem::Model(index));
                continue;
            }
            (_, ScopeEntry::Options(option)) => FrontendAction::Options(option),
            (ScopedCardKind::InitialCondition(index), _) => FrontendAction::InitialCondition(index),
            (ScopedCardKind::Nodeset(index), _) => FrontendAction::Nodeset(index),
            (_, ScopeEntry::Save(index)) => side_card(&output.saves, index, location)?
                .map_or(FrontendAction::NoOutput, FrontendAction::Save),
            (_, ScopeEntry::Print(index)) => side_card(&output.prints, index, location)?
                .map_or(FrontendAction::NoOutput, FrontendAction::Print),
            (_, ScopeEntry::Measure(index)) => side_card(measurements, index, location)?
                .map_or(FrontendAction::NoOutput, FrontendAction::Measure),
            (_, ScopeEntry::Control) => FrontendAction::NoOutput,
            _ => continue,
        };
        sequence.push(ExpansionItem::Frontend { location, action });
    }
    Ok(sequence)
}

struct DefinitionPlan<'a> {
    sequence: Vec<ExpansionItem<'a>>,
    parameters: Vec<ParamCard>,
    functions: Option<Arc<FunctionScope>>,
}

type DescendantIndex<'a> = BTreeMap<&'a str, Option<&'a DeviceInstance>>;

struct Expander<'a> {
    binder: Option<crate::netlist::prepared_initialization::Binder<'a>>,
    netlist: &'a Netlist,
    dependencies: &'a SubcircuitDependencies,
    model_demand: &'a ModelDemandPlan,
    limits: SubcircuitLimits,
    budget: EvalBudget,
    devices: Vec<DeviceInstance>,
    transistor_candidates: BTreeMap<usize, TransistorCandidates>,
    waveforms: PreparedIndex<'a>,
    resistors: super::pwl_resistor::Index,
    prepared_resistors: super::pwl_resistor::BoundResistors,
    bsim3: super::bsim3::binding::OccurrenceIndex<'a>,
    prepared_waveforms: Vec<(String, super::prepared_waveform::PreparedForcing)>,
    models: Vec<ModelCard>,
    frontend: Frontend,
    frontend_cards: usize,
    global_nodes: BTreeSet<String>,
    /// The deck's top-level `.func` definitions.
    root_functions: Option<Arc<FunctionScope>>,
    /// Lexical declarations are independent of an instance's bound values.
    plans: BTreeMap<usize, Arc<DefinitionPlan<'a>>>,
    /// Lazy lexical occurrence indices, used only for explicit descendant paths.
    descendant_indices: RefCell<BTreeMap<Option<usize>, DescendantIndex<'a>>>,
}

/// Definition lookup: first declaration wins, like `ModelResolver` and C's
/// `INPmakeMod`-style duplicate policy. Names are case-insensitive.
/// Reject recursion only in definitions reachable from a root instance.
fn check_acyclic(netlist: &Netlist, dependencies: &SubcircuitDependencies) -> SpiceResult<()> {
    let Some(path) = dependencies.cycle() else {
        return Ok(());
    };
    let chain: Vec<String> = path
        .iter()
        .map(|&index| format!("'{}'", dependencies.names(index).join("::")))
        .collect();
    Err(SpiceError::parse(
        dependencies.definition(netlist, path[0]).location.clone(),
        format!(
            "circular subcircuit definition: {}; expansion would not terminate",
            chain.join(" -> ")
        ),
    ))
}

impl<'a> Expander<'a> {
    /// Index a lexical device scope lazily. Ambiguous source instance names
    /// cannot resolve an explicit path, even if they would flatten to a valid
    /// unrelated branch name.
    fn descendant_instance(
        &self,
        definition: Option<usize>,
        name: &str,
    ) -> Option<&'a DeviceInstance> {
        let devices = definition.map_or(self.netlist.devices.as_slice(), |id| {
            self.dependencies
                .definition(self.netlist, id)
                .devices
                .as_slice()
        });
        let mut indices = self.descendant_indices.borrow_mut();
        indices
            .entry(definition)
            .or_insert_with(|| {
                let mut index = DescendantIndex::new();
                for device in devices {
                    index
                        .entry(device.name.as_str())
                        .and_modify(|entry| *entry = None)
                        .or_insert(Some(device));
                }
                index
            })
            .get(name)
            .copied()
            .flatten()
    }

    /// Bind an explicit descendant path through actual X declarations before
    /// translating to the native flattened identity. Ordinary native names
    /// preserve their existing translation rules.
    fn device_reference(
        &self,
        name: &str,
        path: &OccurrencePath,
        at: &SourceLoc,
    ) -> SpiceResult<String> {
        let designator = |name: &str| name.chars().next().unwrap_or_default().to_ascii_lowercase();
        if !name.contains("::") {
            return Ok(path.device_name(name, designator(name)));
        }
        let invalid = || {
            SpiceError::parse(
                at.clone(),
                format!("unresolved or ambiguous descendant device reference '{name}'"),
            )
        };
        let (ancestors, leaf) = name.rsplit_once("::").ok_or_else(invalid)?;
        let mut occurrence = path.clone();
        for component in ancestors.split("::") {
            let instance = self
                .descendant_instance(occurrence.definition(), component)
                .filter(|device| device.designator == 'x')
                .ok_or_else(invalid)?;
            let target = instance
                .model
                .as_deref()
                .and_then(|name| self.dependencies.resolve(occurrence.definition(), name))
                .ok_or_else(invalid)?;
            occurrence = occurrence
                .child(self.dependencies, target, &instance.name)
                .ok_or_else(invalid)?;
        }
        let (device, winding) =
            if let Some(device) = self.descendant_instance(occurrence.definition(), leaf) {
                (device, None)
            } else {
                let (base, branch) = super::traits::winding_reference(leaf).ok_or_else(invalid)?;
                (
                    self.descendant_instance(occurrence.definition(), base)
                        .ok_or_else(invalid)?,
                    Some(branch),
                )
            };
        if device.designator == 'x' {
            return Err(invalid());
        }
        let mut name = occurrence.device_name(&device.name, device.designator);
        if let Some(branch) = winding {
            use std::fmt::Write as _;
            write!(name, ":winding{branch}").map_err(|_| invalid())?;
        }
        Ok(name)
    }

    fn directive(
        &mut self,
        location: &SourceLoc,
        action: FrontendAction<'_>,
        directives: &Directives<'_>,
        terminals: &BTreeMap<String, String>,
        path: &OccurrencePath,
        scope: &Arc<ParamScope>,
    ) -> SpiceResult<()> {
        self.frontend_cards += 1;
        if self.frontend_cards > self.limits.max_devices {
            return Err(SpiceError::parse(
                location.clone(),
                format!(
                    "subcircuit expansion exceeds the front-end card budget ({})",
                    self.limits.max_devices
                ),
            ));
        }
        match action {
            FrontendAction::Options(option) => {
                let mut option = option.clone();
                for setting in &mut option.settings {
                    if let Some(expression) = setting.expression.take() {
                        let value = scope.evaluate(&expression, &mut self.budget)?;
                        setting.value = Some(crate::netlist::ast::PositionedValue {
                            text: crate::netlist::elaborate::format_evaluated(&expression, value),
                            location: setting.location.clone(),
                        });
                    }
                }
                self.frontend.options.push(option);
            }
            FrontendAction::InitialCondition(index) | FrontendAction::Nodeset(index) => {
                let initial = matches!(action, FrontendAction::InitialCondition(_));
                let cards = if initial {
                    directives.initial_conditions
                } else {
                    directives.nodesets
                };
                let mut hint = cards[index].clone();
                for entry in &mut hint.entries {
                    entry.node = self.rewrite_node(&entry.node, terminals, &path.nodes);
                }
                if initial {
                    self.frontend.initial_conditions.push(hint);
                } else {
                    self.frontend.nodesets.push(hint);
                }
            }
            FrontendAction::Save(save) => {
                self.output_directive(save, terminals, path)?;
            }
            FrontendAction::Print(print) => {
                let mut print = print.clone();
                for request in &mut print.requests {
                    self.rewrite_output_device(request, path, false)?;
                }
                self.frontend.output.prints.push(print);
            }
            FrontendAction::Measure(measure) => self.frontend.measurements.push(measure.clone()),
            FrontendAction::NoOutput => {}
        }
        Ok(())
    }

    /// Rename saved vectors at this instance while retaining print cards'
    /// reference behavior and order.
    fn output_directive(
        &mut self,
        save: &SaveCard,
        terminals: &BTreeMap<String, String>,
        path: &OccurrencePath,
    ) -> SpiceResult<()> {
        let mut save = save.clone();
        for request in &mut save.requests {
            match &mut request.vector {
                RequestedVector::Voltage { positive, negative }
                | RequestedVector::Component {
                    positive, negative, ..
                } => {
                    *positive = self.rewrite_node(positive, terminals, &path.nodes);
                    if let Some(negative) = negative {
                        *negative = self.rewrite_node(negative, terminals, &path.nodes);
                    }
                }
                _ => self.rewrite_output_device(request, path, true)?,
            }
        }
        self.frontend.output.saves.push(save);
        Ok(())
    }

    fn rewrite_output_device(
        &self,
        request: &mut VectorRequest,
        path: &OccurrencePath,
        rewrite_local: bool,
    ) -> SpiceResult<()> {
        match &mut request.vector {
            RequestedVector::Current { device } if rewrite_local || device.contains("::") => {
                *device = self.device_reference(device, path, &request.location)?;
            }
            RequestedVector::Named { name, .. } if name.starts_with('@') => {
                if let Some((device, parameter)) = name[1..].split_once('[')
                    && (rewrite_local || device.contains("::"))
                {
                    *name = format!(
                        "@{}[{parameter}",
                        self.device_reference(device, path, &request.location)?
                    );
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// Expand one scope level: top-level devices at the root, a definition's
    /// body inside an instance.
    fn expand_body(
        &mut self,
        path: &OccurrencePath,
        terminals: &HierarchyBindings,
        scope: &Arc<ParamScope>,
        locals: &mut Vec<LocalModels>,
        directives: &Directives<'_>,
    ) -> SpiceResult<()> {
        if let Some(binder) = &mut self.binder {
            binder.nodes(
                directives.lexical_scope,
                scope,
                |node| rewrite_node(&self.global_nodes, node, &terminals.analog, &path.nodes),
                &mut self.budget,
            )?;
        }
        let devices = directives.devices;
        for &item in directives.sequence {
            let (index, source) = match item {
                ExpansionItem::Device(index, source) => (index, source),
                ExpansionItem::Model(index) => {
                    let card = locals
                        .last_mut()
                        .and_then(|frame| frame.cards.get_mut(index))
                        .ok_or_else(|| {
                            SpiceError::circuit("invalid model card index during expansion")
                        })?
                        .take();
                    if let Some(card) = card {
                        self.emit_card(card)?;
                    }
                    continue;
                }
                ExpansionItem::Frontend { location, action } => {
                    self.directive(location, action, directives, &terminals.analog, path, scope)?;
                    continue;
                }
            };
            let original = devices.get(index).ok_or_else(|| {
                SpiceError::parse(
                    self.netlist.location.clone(),
                    "invalid device card index during expansion",
                )
            })?;
            let mut instance = original.clone();
            if instance.designator == 'x' {
                let target = instance
                    .model
                    .as_deref()
                    .unwrap_or_default()
                    .to_ascii_lowercase();
                let Some(definition) = self.dependencies.resolve(path.definition(), &target) else {
                    return Err(SpiceError::parse(
                        instance.location.clone(),
                        format!(
                            "unknown subcircuit '{}' instantiated by {}",
                            instance.model.as_deref().unwrap_or_default(),
                            instance.name
                        ),
                    ));
                };
                self.expand_instance(definition, &instance, (path, terminals), scope, locals)?;
                continue;
            }
            for node in &mut instance.nodes {
                *node = self.rewrite_node(node, &terminals.analog, &path.nodes);
            }
            self.rewrite_code_ports(&mut instance, terminals, path)?;
            if self.devices.len() >= self.limits.max_devices {
                return Err(SpiceError::parse(
                    instance.location.clone(),
                    format!(
                        "subcircuit expansion produced more than {} devices",
                        self.limits.max_devices
                    ),
                ));
            }
            self.rewrite_model(&mut instance, scope, locals, path)?;
            instance.name = path.device_name(&instance.name, instance.designator);
            self.bind_prepared_waveform(original, directives.lexical_scope, &mut instance, scope)?;
            self.rewrite_parameter_references(&mut instance, &terminals.analog, path)?;
            self.bsim3.bind(original, &instance)?;
            if let Some(resistor) = self.resistors.get(original, directives.lexical_scope)
                && self
                    .prepared_resistors
                    .insert(instance.name.clone(), resistor)
                    .is_some()
            {
                return Err(SpiceError::circuit("duplicate expanded prepared resistor"));
            }
            if let Some(binder) = &mut self.binder {
                binder.device(
                    original,
                    &instance.name,
                    directives.lexical_scope,
                    scope,
                    &mut self.budget,
                )?;
            }
            if let Some(card) = source
                && matches!(original.designator, 'q' | 'm')
            {
                let candidates = self.transistor_candidates(card, original, &instance, scope);
                self.transistor_candidates
                    .insert(self.devices.len(), candidates);
            }
            self.devices.push(instance);
        }
        Ok(())
    }

    fn transistor_candidates(
        &mut self,
        card: &crate::netlist::card::RawCard,
        source: &DeviceInstance,
        expanded: &DeviceInstance,
        scope: &ParamScope,
    ) -> TransistorCandidates {
        let mut words = card
            .arguments()
            .iter()
            .map(|token| token.text.to_ascii_lowercase())
            .collect::<Vec<_>>();
        let source_ports = source.nodes.len();
        for ((word, original), node) in words.iter_mut().zip(&source.nodes).zip(&expanded.nodes) {
            if original != node {
                word.clone_from(node);
            }
        }
        if let Some((word, model)) = words.get_mut(source_ports).zip(expanded.model.as_ref()) {
            word.clone_from(model);
        }
        let mut alternatives = Vec::new();
        for boundary in crate::netlist::parser::transistor_boundaries(
            card,
            source.designator,
            self.netlist.auto_gnd,
        ) {
            let projection = boundary.ports == source_ports;
            let evaluate = |mut parameters: Vec<ParameterAssignment>, budget: &mut EvalBudget| {
                crate::netlist::elaborate::literalize_transistor_tail(
                    &mut parameters,
                    source,
                    scope,
                    budget,
                )?;
                Ok(parameters)
            };
            let parameters = if projection {
                Ok(expanded.parameters.clone())
            } else {
                boundary
                    .parameters
                    .and_then(|parameters| evaluate(parameters, &mut self.budget))
            };
            let geometry = boundary
                .geometry
                .and_then(|parameters| evaluate(parameters, &mut self.budget));
            alternatives.push(ExpandedTransistorBoundary {
                nodes: words[..boundary.ports]
                    .iter()
                    .map(|name| NodeTable::canonical_name(name, self.netlist.auto_gnd))
                    .collect(),
                model: words[boundary.ports].clone(),
                parameters,
                geometry,
            });
        }
        TransistorCandidates {
            alternatives,
            projection_len: expanded.parameters.len(),
        }
    }

    /// Rewrite instance-local device and node references in parameters.
    fn rewrite_parameter_references(
        &self,
        instance: &mut DeviceInstance,
        terminals: &BTreeMap<String, String>,
        path: &OccurrencePath,
    ) -> SpiceResult<()> {
        // F/H controlling sources are translated like instance names
        // (`translate()` calls `translate_inst_name` for them), so they
        // always name a device of the same instance.
        for parameter in &mut instance.parameters {
            if let ParameterKind::Behavioural(expression) = &mut parameter.kind {
                // Node and source names inside a behavioural expression are
                // translated like the card's own (C expands the B line
                // text, `translate()` renaming v(...)/i(...) operands).
                let mut result = Ok(());
                expression.root.visit_mut(&mut |node| {
                    if result.is_err() {
                        return;
                    }
                    match &mut node.kind {
                        BExprKind::Voltage { positive, negative } => {
                            *positive = self.rewrite_node(positive, terminals, &path.nodes);
                            if let Some(negative) = negative {
                                *negative = self.rewrite_node(negative, terminals, &path.nodes);
                            }
                        }
                        BExprKind::Current(source) => {
                            match self.device_reference(source, path, &node.span.start) {
                                Ok(name) => *source = name,
                                Err(error) => result = Err(error),
                            }
                        }
                        _ => {}
                    }
                });
                result?;
                continue;
            }
            if parameter.kind == ParameterKind::Instance {
                parameter.value =
                    self.device_reference(&parameter.value, path, &parameter.location)?;
            }
        }
        Ok(())
    }

    /// Bind a resolved waveform to the flattened source occurrence.
    fn bind_prepared_waveform(
        &mut self,
        original: &DeviceInstance,
        definition: &[String],
        instance: &mut DeviceInstance,
        scope: &Arc<ParamScope>,
    ) -> SpiceResult<()> {
        if let Some(declaration) = self.waveforms.get(original, definition) {
            let mut ordinal = 0_u64;
            let site = scope
                .statistical_site(b"device", &original.name)
                .map(|site| site.field(b"prepared_waveform"));
            let resolved = declaration
                .resolve(|text| {
                    let text = text.trim();
                    let expression = crate::netlist::parser::parse_parameter_expression(
                        text.strip_prefix('{')
                            .and_then(|text| text.strip_suffix('}'))
                            .unwrap_or(text),
                        &original.location,
                    )?;
                    let field = site.map(|site| site.field(&ordinal.to_le_bytes()));
                    ordinal += 1;
                    Ok(scope.evaluate_at(&expression, field, &mut self.budget)?)
                })
                .map_err(|error| {
                    SpiceError::parse(
                        original.location.clone(),
                        format!("prepared source {}: {error}", instance.name),
                    )
                })?;
            let forcing = super::prepared_waveform::PreparedForcing::new(resolved)?;
            if let Some(control) = forcing.trigger_control() {
                let parser = crate::netlist::Parser::with_auto_gnd(self.netlist.auto_gnd);
                let mut clauses = control.expressions().enumerate().peekable();
                while let Some((ordinal, text)) = clauses.next() {
                    let active = clauses.peek().is_none();
                    let tree =
                        parser.parse_behavioural_expression(text, &original.location, false)?;
                    let field = site.map(|site| {
                        if active {
                            site.field(b"trigger_control")
                        } else {
                            site.field(b"trigger_validation")
                                .field(&(ordinal as u64).to_le_bytes())
                        }
                    });
                    let expression = crate::netlist::behavioural::resolve_expression_at(
                        &tree,
                        scope,
                        &mut self.budget,
                        field,
                    )?;
                    // Both kinds use the ordinary lexical/electrical rewrite.
                    // Only the final clause survives into runtime lowering.
                    instance
                        .parameters
                        .push(crate::netlist::ast::ParameterAssignment {
                            name: if active {
                                super::sources::TRIGGER_CONTROL
                            } else {
                                super::sources::TRIGGER_VALIDATION
                            }
                            .to_owned(),
                            value: text.to_owned(),
                            kind: ParameterKind::Behavioural(Box::new(expression)),
                            location: original.location.clone(),
                        });
                }
            }
            self.prepared_waveforms
                .push((instance.name.clone(), forcing));
        }
        Ok(())
    }

    /// Expand one `X` card: bind ports, build the instance's parameter scope,
    /// literalize its body and recurse.
    fn expand_instance(
        &mut self,
        definition_index: usize,
        instance: &DeviceInstance,
        frame: (&OccurrencePath, &HierarchyBindings),
        parent: &Arc<ParamScope>,
        locals: &mut Vec<LocalModels>,
    ) -> SpiceResult<()> {
        let definition = self.dependencies.definition(self.netlist, definition_index);
        let (path, parent_terminals) = frame;
        if path.depth + 1 > self.limits.max_depth {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!(
                    "subcircuit nesting deeper than {} levels at {}",
                    self.limits.max_depth, instance.name
                ),
            ));
        }
        if definition.terminals.len() != instance.nodes.len() {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!(
                    "subcircuit '{}' has {} terminal(s), but {} supplies {}",
                    definition.name,
                    definition.terminals.len(),
                    instance.name,
                    instance.nodes.len()
                ),
            ));
        }
        if let Some(card) = definition.analyses.first() {
            return Err(SpiceError::not_yet_ported(
                format!(
                    "{}: analysis card inside .subckt '{}'",
                    card.location, definition.name
                ),
                C_REFERENCE,
            ));
        }
        let mut terminals = HierarchyBindings::default();
        for (formal, actual) in definition.terminals.iter().zip(&instance.nodes) {
            let analog_formal = NodeTable::canonical_name(formal, self.netlist.auto_gnd);
            let analog_actual = NodeTable::canonical_name(actual, self.netlist.auto_gnd);
            terminals.analog.insert(
                analog_formal,
                self.rewrite_node(&analog_actual, &parent_terminals.analog, &path.nodes),
            );
            terminals.digital.insert(
                formal.clone(),
                Self::rewrite_digital_node(actual, &parent_terminals.digital, &path.nodes),
            );
        }
        let (scope, plan) = self.instance_scope(definition_index, instance, parent)?;
        let child_path = path
            .child(self.dependencies, definition_index, &instance.name)
            .ok_or_else(|| {
                SpiceError::parse(
                    instance.location.clone(),
                    "missing lexical owner occurrence",
                )
            })?;
        let body = crate::netlist::elaborate::literalize_body(
            definition,
            &scope,
            &self.model_demand.definitions[definition_index].retained,
            &mut self.budget,
        )?;
        locals.push(LocalModels::new(
            body.models,
            &self.model_demand.definitions[definition_index].retained,
            &child_path,
            &scope,
        ));
        let result = self.expand_body(
            &child_path,
            &terminals,
            &scope,
            locals,
            &Directives {
                lexical_scope: self.dependencies.names(definition_index),
                devices: &body.devices,
                sequence: &plan.sequence,
                initial_conditions: &body.initial_conditions,
                nodesets: &body.nodesets,
            },
        );
        locals.pop();
        result
    }

    /// The instance's parameter scope: overrides as bound values, formal
    /// defaults as the first `.param` card, body `.param` cards after them.
    fn instance_scope(
        &mut self,
        definition_index: usize,
        instance: &DeviceInstance,
        parent: &Arc<ParamScope>,
    ) -> SpiceResult<(Arc<ParamScope>, Arc<DefinitionPlan<'a>>)> {
        let definition = self.dependencies.definition(self.netlist, definition_index);
        for setting in definition.options.iter().flat_map(|card| &card.settings) {
            if matches!(setting.name.as_str(), "seed" | "rndseed") {
                return Err(SpiceError::parse(
                    setting.location.clone(),
                    "statistical seed belongs to the top-level deck, not a subcircuit",
                ));
            }
        }
        let mut bindings = Vec::with_capacity(instance.parameters.len());
        for parameter in &instance.parameters {
            bindings.push(ParamBinding {
                name: parameter.name.clone(),
                value: self.parameter_value(parameter, parent)?,
                location: parameter.location.clone(),
            });
        }
        let plan = self.definition_plan(definition_index)?;
        let scope = Arc::new(ParamScope::resolve_instance_scoped(
            Some(Arc::clone(parent)),
            &instance.name,
            plan.functions.clone(),
            &bindings,
            &plan.parameters,
            &mut self.budget,
        )?);
        Ok((scope, plan))
    }

    /// Cache only immutable lexical syntax. Formal defaults and body
    /// parameters are still evaluated with each caller's bindings and budget.
    fn definition_plan(&mut self, key: usize) -> SpiceResult<Arc<DefinitionPlan<'a>>> {
        if let Some(plan) = self.plans.get(&key) {
            return Ok(Arc::clone(plan));
        }
        let definition = self.dependencies.definition(self.netlist, key);
        let mut parameters = Vec::new();
        if !definition.parameters.is_empty() {
            let assignments = definition
                .parameters
                .iter()
                .map(formal_assignment)
                .collect::<SpiceResult<_>>()?;
            parameters.push(ParamCard {
                assignments,
                location: definition.location.clone(),
            });
        }
        parameters.extend(definition.params.iter().cloned());
        // Functions see their lexical definition and root, not the caller's local functions.
        let parent_functions = match self.dependencies.owner(key) {
            Some(owner) => self.definition_plan(owner)?.functions.clone(),
            None => self.root_functions.clone(),
        };
        let functions = if definition.functions.is_empty() {
            parent_functions
        } else {
            Some(Arc::new(FunctionScope::new(
                parent_functions,
                &definition.functions,
                &self.budget,
            )?))
        };
        let sequence = expansion_plan(
            ScopeView::from(definition),
            &definition.output,
            &definition.measurements,
        )?;
        let plan = Arc::new(DefinitionPlan {
            sequence,
            parameters,
            functions,
        });
        self.plans.insert(key, Arc::clone(&plan));
        Ok(plan)
    }

    /// One instance parameter's value, evaluated at the call site.
    fn parameter_value(
        &mut self,
        parameter: &ParameterAssignment,
        scope: &ParamScope,
    ) -> SpiceResult<Real> {
        match &parameter.kind {
            ParameterKind::Scalar => finite_number(parameter),
            ParameterKind::Expression(expression) => scope.evaluate(expression, &mut self.budget),
            _ => Err(SpiceError::not_yet_ported(
                format!(
                    "{}: subcircuit instance parameter '{}' = {}",
                    parameter.location, parameter.name, parameter.value
                ),
                "src/frontend/numparam/spicenum.c",
            )),
        }
    }

    /// Rename a body node. Ground and `.global` nodes are exempt; a formal
    /// terminal is replaced by the actual node it was bound to; anything else is
    /// prefixed with the instance path.
    fn rewrite_code_ports(
        &self,
        instance: &mut DeviceInstance,
        terminals: &HierarchyBindings,
        path: &OccurrencePath,
    ) -> SpiceResult<()> {
        for terminal in instance
            .code_ports
            .iter_mut()
            .flat_map(|port| &mut port.terminals)
        {
            let rewrite = |name: &str| -> SpiceResult<String> {
                if terminal.kind == CodePortKind::Digital {
                    Ok(Self::rewrite_digital_node(
                        name,
                        &terminals.digital,
                        &path.nodes,
                    ))
                } else if terminal.kind == CodePortKind::BranchCurrent {
                    self.device_reference(name, path, &instance.location)
                } else {
                    Ok(self.rewrite_node(name, &terminals.analog, &path.nodes))
                }
            };
            terminal.positive = rewrite(&terminal.positive)?;
            if let Some(negative) = &mut terminal.negative {
                *negative = rewrite(negative)?;
            }
        }
        Ok(())
    }

    fn rewrite_digital_node(
        name: &str,
        terminals: &BTreeMap<String, String>,
        path: &str,
    ) -> String {
        terminals.get(name).cloned().unwrap_or_else(|| {
            if path.is_empty() {
                name.to_owned()
            } else {
                format!("{path}.{name}")
            }
        })
    }

    fn rewrite_node(&self, name: &str, terminals: &BTreeMap<String, String>, path: &str) -> String {
        rewrite_node(&self.global_nodes, name, terminals, path)
    }

    /// Rewrite one model reference to the flattened name of the declaration it
    /// resolves to. Only statistical material is emitted on demand.
    /// An unresolved reference keeps its name; the model resolver reports it
    /// with the instance location.
    fn rewrite_model(
        &mut self,
        instance: &mut DeviceInstance,
        scope: &ParamScope,
        locals: &[LocalModels],
        path: &OccurrencePath,
    ) -> SpiceResult<()> {
        let Some(reference) = instance.model.as_deref() else {
            return Ok(());
        };
        let occurrence = || {
            scope
                .statistical_site(b"device", &instance.name)
                .ok_or_else(|| {
                    SpiceError::parse(
                        instance.location.clone(),
                        "statistical device has no physical occurrence",
                    )
                })
        };
        for frame in path.lexical_frames() {
            let frame = &locals[frame].declarations;
            if let Some(local) = frame.get(reference) {
                let name = if local.statistical() {
                    let site = occurrence()?;
                    let name = format!("{}.__stat_{}", local.name, occurrence_suffix(site));
                    self.emit_statistical_model(local, &name, site)?;
                    name
                } else {
                    local.name.clone()
                };
                instance.model = Some(name);
                return Ok(());
            }
            // A frame declaring only `<name>.<digits>` bins also captures
            // MOS model names. Each group is already in declaration order.
            if instance.designator.eq_ignore_ascii_case(&'m')
                && let Some(base) = self.rewrite_binned(reference, frame, &occurrence)?
            {
                instance.model = Some(base);
                return Ok(());
            }
        }
        Ok(())
    }

    fn emit_card(&mut self, card: ModelCard) -> SpiceResult<()> {
        if self.models.len() >= self.limits.max_devices {
            return Err(SpiceError::parse(
                card.location,
                "subcircuit expansion exceeds model declaration budget",
            ));
        }
        self.models.push(card);
        Ok(())
    }

    fn emit_statistical_model(
        &mut self,
        local: &LocalModel,
        name: &str,
        site: crate::netlist::eval::statistics::PreparedSite,
    ) -> SpiceResult<()> {
        let mut card = if let Some(owner) = &local.statistical_owner {
            crate::netlist::elaborate::realize_model(&local.card, owner, site, &mut self.budget)?
        } else {
            local.card.clone()
        };
        name.clone_into(&mut card.name);
        self.emit_card(card)?;
        Ok(())
    }

    /// Bind an M reference to a lexical bin family. Geometry selection uses
    /// the retained declarations in expanded source order.
    fn rewrite_binned(
        &mut self,
        key: &str,
        frame: &DeclarationIndex<LocalModel>,
        occurrence: &impl Fn() -> SpiceResult<crate::netlist::eval::statistics::PreparedSite>,
    ) -> SpiceResult<Option<String>> {
        let Some(first) = frame.bins(key).next() else {
            return Ok(None);
        };
        let Some(base) = bin_base(&first.name).map(str::to_owned) else {
            return Ok(None);
        };
        if frame.bins(key).any(LocalModel::statistical) {
            let site = occurrence()?;
            let sampled_base = format!("{base}.__stat_{}", occurrence_suffix(site));
            for local in frame.bins(key) {
                let (_, suffix) = local
                    .name
                    .rsplit_once('.')
                    .ok_or_else(|| SpiceError::circuit("invalid model bin identity"))?;
                self.emit_statistical_model(local, &format!("{sampled_base}.{suffix}"), site)?;
            }
            return Ok(Some(sampled_base));
        }
        Ok(Some(base))
    }
}

fn occurrence_suffix(site: crate::netlist::eval::statistics::PreparedSite) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut suffix = String::with_capacity(64);
    for byte in site.occurrence.bytes() {
        suffix.push(char::from(HEX[usize::from(byte >> 4)]));
        suffix.push(char::from(HEX[usize::from(byte & 15)]));
    }
    suffix
}

fn rewrite_node(
    global_nodes: &BTreeSet<String>,
    name: &str,
    terminals: &BTreeMap<String, String>,
    path: &str,
) -> String {
    if global_nodes.contains(&name.to_ascii_lowercase()) {
        return name.to_owned();
    }
    if let Some(actual) = terminals.get(name) {
        return actual.clone();
    }
    if path.is_empty() {
        return name.to_owned();
    }
    format!("{path}.{name}")
}

/// One formal default as a `.param` assignment, so that evaluation orders it
/// with the body's own `.param` cards (C: numparam's shared environment).
fn formal_assignment(formal: &ParameterAssignment) -> SpiceResult<ParamAssignment> {
    let expression = match &formal.kind {
        ParameterKind::Expression(expression) => (**expression).clone(),
        ParameterKind::Scalar => {
            literal_expression(&formal.value, finite_number(formal)?, &formal.location)
        }
        _ => {
            return Err(SpiceError::not_yet_ported(
                format!(
                    "{}: subcircuit formal '{}' = {}",
                    formal.location, formal.name, formal.value
                ),
                "src/frontend/numparam/spicenum.c",
            ));
        }
    };
    Ok(ParamAssignment {
        name: formal.name.clone(),
        name_span: SourceSpan {
            start: formal.location.clone(),
            end: formal
                .location
                .at_column(formal.location.column + byte_len(&formal.name)),
            logical: 0..formal.name.len(),
        },
        expression,
    })
}

/// A finite scalar parameter value, read as numparam reads subcircuit call
/// and `params:` values (`fetchnumber()`: `%lG` times the unit); anything
/// else is rejected explicitly.
fn finite_number(parameter: &ParameterAssignment) -> SpiceResult<Real> {
    crate::primitives::parse_numparam_number(&parameter.value)
        .filter(|value| value.is_finite())
        .ok_or_else(|| {
            SpiceError::parse(
                parameter.location.clone(),
                format!(
                    "parameter '{}' = {} is not a finite number",
                    parameter.name, parameter.value
                ),
            )
        })
}

/// Wrap a literal scalar as an expression node, for uniform evaluation.
fn literal_expression(text: &str, value: Real, start: &SourceLoc) -> ParameterExpression {
    let span = SourceSpan {
        start: start.clone(),
        end: start.at_column(start.column + byte_len(text)),
        logical: 0..text.len(),
    };
    ParameterExpression {
        text: text.to_owned(),
        braced: false,
        quoted: false,
        behavioural_alternative: None,
        span: span.clone(),
        root: Expr {
            kind: ExprKind::Number {
                value,
                spelling: text.to_owned(),
            },
            span,
        },
    }
}

const fn byte_len(text: &str) -> usize {
    text.len()
}
