//! Solver-owned dynamic expression lowering and signed storage integration.
//! The expression compiler never owns mutable time history.

use crate::devices::nonlinear::charge::ChargeBranch;
use crate::devices::traits::{AnalysisMode, StampContext};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// History-only source and present-quantity coefficient for the current
/// trial. A rejected trial leaves accepted history unchanged.
pub(super) fn integrate(
    context: &mut StampContext<'_>,
    quantity: Real,
) -> SpiceResult<(Real, Real)> {
    let storage = ChargeBranch::new(0, quantity, 1.);
    let result = if let AnalysisMode::Transient { dt, .. } = context.mode {
        let coefficients = context.integration.ok_or_else(|| {
            SpiceError::circuit("dynamic residual requires integration coefficients")
        })?;
        if coefficients.dt().to_bits() != dt.to_bits() {
            return Err(SpiceError::circuit("dynamic residual timestep mismatch"));
        }
        let companion = storage.integrate(&mut context.states, coefficients)?;
        (companion.current, companion.conductance)
    } else {
        storage.zero_derivative(&mut context.states)?;
        (0., 0.)
    };
    storage.store(&mut context.states)?;
    Ok(result)
}

use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet},
};

use crate::netlist::ast::{CodePortKind, DeviceInstance, ParameterAssignment, ParameterKind};
use crate::netlist::bexpr::{
    BExpr, BExprKind, BehaviouralExpression, CurrentPolicy, DynamicOperator,
};
use crate::primitives::{NodeTable, SourceLoc};

pub(super) const DERIVATIVE: &str = "__dynamic_derivative";
const SAMPLED_CURRENT: &str = "__dynamic_sampled_current";

/// The private operator kind is the single source of truth for factory
/// dispatch and exclusion from source-declared node identities.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::devices) enum GeneratedOperator {
    Derivative,
    SampledCurrent,
}

pub(in crate::devices) fn generated_operator(
    instance: &DeviceInstance,
) -> Option<GeneratedOperator> {
    if instance.designator != 'b' {
        return None;
    }
    let [parameter] = instance.parameters.as_slice() else {
        return None;
    };
    match (parameter.name.as_str(), &parameter.kind) {
        (DERIVATIVE, ParameterKind::Behavioural(_)) => Some(GeneratedOperator::Derivative),
        (SAMPLED_CURRENT, ParameterKind::Instance) => Some(GeneratedOperator::SampledCurrent),
        _ => None,
    }
}

fn expressions(instance: &DeviceInstance) -> impl Iterator<Item = &BehaviouralExpression> {
    instance
        .parameters
        .iter()
        .filter_map(|parameter| match &parameter.kind {
            ParameterKind::Behavioural(expression) => Some(expression.as_ref()),
            _ => None,
        })
}

fn dynamic_operator(expr: &BExpr) -> Option<DynamicOperator> {
    match &expr.kind {
        BExprKind::Call { name, .. } => DynamicOperator::from_name(name),
        _ => None,
    }
}

pub(in crate::devices) struct NetworkReferences<'a> {
    existing: &'a [crate::devices::ElaboratedDevice],
    behavioural: BTreeMap<String, SourceLoc>,
    pub current: BTreeSet<String>,
    pub coupled: BTreeSet<String>,
}

#[derive(Default)]
struct CurrentTargets {
    probes: BTreeSet<usize>,
    zero: BTreeSet<String>,
    instantaneous: BTreeSet<String>,
}

/// A genuine voltage-imposing or winding branch, not merely an internal
/// constitutive row or an artificial observation probe. This selection is
/// intentionally independent of the factory's current-coordinate allocation.
const fn is_instantaneous_branch(designator: char, voltage_output: bool) -> bool {
    matches!(designator, 'v' | 'e' | 'h' | 'l') || (designator == 'b' && voltage_output)
}

/// A physical output current coordinate supplied by the selected factory.
fn has_native_current(
    instance: &DeviceInstance,
    models: &crate::devices::models::ModelResolver<'_>,
) -> SpiceResult<bool> {
    Ok(match instance.designator {
        'v' | 'e' | 'h' | 'l' => true,
        'c' if instance.parameters.iter().any(|p| p.name == "pn_control") => true,
        'r' => expressions(instance).next().is_some(),
        'c' => {
            expressions(instance).next().is_some()
                || models.resolve(instance)?.is_some_and(|model| {
                    model.family() == crate::devices::ModelFamily::PolynomialCapacitor
                })
        }
        'b' => instance
            .parameters
            .iter()
            .any(|parameter| parameter.name == "v"),
        'a' => {
            models.resolve(instance)?.is_some_and(|model| {
                matches!(
                    model.levels().backend,
                    crate::devices::models::ModelBackend::RationalTransfer
                        | crate::devices::models::ModelBackend::FrequencyTransfer
                        | crate::devices::models::ModelBackend::Transformer
                )
            }) || instance
                .parameters
                .iter()
                .any(|parameter| parameter.name == "v")
        }
        _ => false,
    })
}

fn current_reads<'a>(
    expressions: impl Iterator<Item = &'a BehaviouralExpression>,
) -> BTreeMap<String, SourceLoc> {
    let mut reads = BTreeMap::new();
    for expression in expressions {
        expression.root.visit(&mut |node| {
            if let BExprKind::Current(name) = &node.kind {
                reads
                    .entry(name.to_ascii_lowercase())
                    .or_insert_with(|| node.span.start.clone());
            }
        });
    }
    reads
}

impl<'a> NetworkReferences<'a> {
    /// Electrical consumers before absent partition, dynamic lowering or
    /// numerical simplification. Zero-copy storage has only scalar parameters;
    /// absent partition never changes current reads in surviving expressions.
    pub(in crate::devices) fn collect(
        instances: &[DeviceInstance],
        existing: &'a [crate::devices::ElaboratedDevice],
    ) -> Self {
        let behavioural = current_reads(instances.iter().flat_map(expressions));
        let current = behavioural
            .keys()
            .cloned()
            .chain(
                instances
                    .iter()
                    .flat_map(|instance| instance.parameters.iter())
                    .filter(|parameter| {
                        parameter.name == "control" && parameter.kind == ParameterKind::Instance
                    })
                    .map(|parameter| parameter.value.to_ascii_lowercase()),
            )
            .chain(
                instances
                    .iter()
                    .flat_map(|instance| &instance.code_ports)
                    .flat_map(|port| &port.terminals)
                    .filter(|terminal| terminal.kind == CodePortKind::BranchCurrent)
                    .map(|terminal| terminal.positive.to_ascii_lowercase()),
            )
            .chain(
                existing
                    .iter()
                    .flat_map(|device| device.controlling_sources())
                    .map(|control| control.name.to_ascii_lowercase()),
            )
            .collect();
        let coupled = instances
            .iter()
            .filter(|instance| instance.designator == 'k')
            .flat_map(|instance| &instance.parameters)
            .filter(|parameter| parameter.kind == ParameterKind::Instance)
            .map(|parameter| parameter.value.to_ascii_lowercase())
            .chain(
                existing
                    .iter()
                    .filter_map(|device| device.mutual_coupling())
                    .flat_map(|coupling| coupling.inductors)
                    .map(|inductor| inductor.name.to_ascii_lowercase()),
            )
            .collect();
        Self {
            existing,
            behavioural,
            current,
            coupled,
        }
    }
}

/// Index winding reads by their physical instance, not by the full branch
/// spelling. This preserves linear source traversal even for large winding sets.
fn winding_reads(reads: &BTreeMap<String, SourceLoc>) -> BTreeMap<&str, Vec<(&str, usize)>> {
    let mut by_device: BTreeMap<&str, Vec<(&str, usize)>> = BTreeMap::new();
    for name in reads.keys() {
        if let Some((base, winding)) = crate::devices::traits::winding_reference(name) {
            by_device.entry(base).or_default().push((name, winding));
        }
    }
    by_device
}

fn native_transformer(
    instance: &DeviceInstance,
    models: &crate::devices::models::ModelResolver<'_>,
) -> SpiceResult<bool> {
    Ok(instance.designator == 'a'
        && models
            .resolve(instance)?
            .is_some_and(|model| model.family() == crate::devices::ModelFamily::Transformer))
}

fn measured_targets(
    instances: &[DeviceInstance],
    models: &crate::devices::models::ModelResolver<'_>,
    resistors: &crate::devices::pwl_resistor::BoundResistors,
    references: &NetworkReferences<'_>,
    absent: &crate::devices::passive_network::AbsentStorage,
) -> SpiceResult<CurrentTargets> {
    let reads = &references.behavioural;
    let mut targets = CurrentTargets::default();
    if reads.is_empty() {
        return Ok(targets);
    }
    for name in reads.keys() {
        if absent.names.contains(name) {
            targets.zero.insert(name.clone());
        }
        if absent.windings.contains(name) {
            targets.instantaneous.insert(name.clone());
        }
    }
    let winding_reads = winding_reads(reads);
    for device in references.existing {
        let name = device.name().to_ascii_lowercase();
        let transformer = device.branch_currents() > 1
            && device.branch_quantity(1) == crate::devices::BranchQuantity::WindingCurrent(1);
        if transformer && let Some(windings) = winding_reads.get(name.as_str()) {
            for &(reference, branch) in windings {
                if branch < device.branch_currents() {
                    targets.instantaneous.insert(reference.to_owned());
                }
            }
        }
        if reads.contains_key(&name)
            && (transformer
                || is_instantaneous_branch(device.designator(), device.findable_branch().is_some()))
        {
            targets.instantaneous.insert(name);
        }
    }
    for (index, instance) in instances.iter().enumerate() {
        let name = instance.name.to_ascii_lowercase();
        let location = reads.get(&name);
        let windings = winding_reads.get(name.as_str());
        if location.is_none() && windings.is_none() {
            continue;
        }
        let transformer = native_transformer(instance, models)?;
        if transformer && let Some(windings) = windings {
            for &(reference, _) in windings {
                // Invalid indices still fail at finalized control binding.
                targets.instantaneous.insert(reference.to_owned());
            }
        }
        let Some(location) = location else {
            continue;
        };
        if transformer
            || is_instantaneous_branch(
                instance.designator,
                instance.parameters.iter().any(|p| p.name == "v"),
            )
        {
            targets.instantaneous.insert(name.clone());
        }
        if !transformer
            && !resistors.contains_key(&instance.name)
            && !has_native_current(instance, models)?
        {
            // A series probe reads the first physical terminal. A terminal-less
            // object or a collapsed/unknown port cannot be sensed this way.
            if instance.nodes.is_empty() || (instance.designator == 'a' && instance.model.is_some())
            {
                return Err(SpiceError::parse(
                    location.clone(),
                    format!(
                        "{} has no analog current measurement terminal",
                        instance.name
                    ),
                ));
            }
            targets.probes.insert(index);
        }
    }
    Ok(targets)
}

/// Extract dynamic operators once, after lexical resolution and hierarchy
/// expansion. Their outputs are solver-owned internal nodes; the original
/// expression becomes a static program reading these coordinates.
/// The common non-dynamic path borrows the input without cloning it.
pub(in crate::devices) struct ExpandedInstances<'a> {
    pub instances: Cow<'a, [DeviceInstance]>,
    pub probe_aliases: Vec<String>,
}

/// The same physical occurrence inventory and dynamic operator policy are
/// used for runtime lowering and validation-only trigger clauses.
pub(in crate::devices) struct ExpansionInput<'a, 'context> {
    pub instances: &'a [DeviceInstance],
    pub nodes: &'context NodeTable,
    pub models: &'context crate::devices::models::ModelResolver<'context>,
    pub references: &'context NetworkReferences<'context>,
    pub capacity: usize,
    pub resistors: &'context crate::devices::pwl_resistor::BoundResistors,
    pub absent: &'context crate::devices::passive_network::AbsentStorage,
}

pub(in crate::devices) fn expand<'a>(
    input: &ExpansionInput<'a, '_>,
) -> SpiceResult<ExpandedInstances<'a>> {
    let instances = input.instances;
    let capacity = input.capacity;
    let count = dynamic_count(instances.iter().flat_map(expressions));
    let CurrentTargets {
        probes: measured,
        zero,
        instantaneous,
    } = input.targets(input.references)?;
    if count == 0 && measured.is_empty() && zero.is_empty() {
        return Ok(ExpandedInstances {
            instances: Cow::Borrowed(instances),
            probe_aliases: Vec::new(),
        });
    }
    // Selection may remove wrappers, zero-copy reads become constants, and
    // stateless samples of a single control row share one signal. Reserve an
    // upper bound but enforce the device budget on actual materialization.
    let total = instances
        .len()
        .saturating_add(count)
        .saturating_add(measured.len())
        .min(capacity);
    let mut expansion = Expansion::new(input, zero, instantaneous);
    expansion
        .output
        .try_reserve_exact(total)
        .map_err(|error| SpiceError::circuit(format!("dynamic expression allocation: {error}")))?;
    let mut probe_aliases = Vec::new();
    probe_aliases
        .try_reserve_exact(measured.len())
        .map_err(|error| SpiceError::circuit(format!("current probe allocation: {error}")))?;
    let mut senses = BTreeMap::new();
    for index in measured {
        let (node, source) = expansion.names("sense", 'v')?;
        probe_aliases.push(node.clone());
        let original = &instances[index];
        expansion
            .renames
            .insert(original.name.to_ascii_lowercase(), source.clone());
        senses.insert(
            index,
            DeviceInstance {
                code_ports: Vec::new(),
                name: source,
                designator: 'v',
                nodes: vec![original.nodes[0].clone(), node],
                model: None,
                parameters: vec![ParameterAssignment {
                    name: "dc".to_owned(),
                    value: "0".to_owned(),
                    kind: ParameterKind::Scalar,
                    location: original.location.clone(),
                }],
                location: original.location.clone(),
            },
        );
    }
    for (index, instance) in instances.iter().enumerate() {
        let mut instance = instance.clone();
        for parameter in &mut instance.parameters {
            if let ParameterKind::Behavioural(expression) = &mut parameter.kind {
                expansion.extract(&mut expression.root)?;
            }
        }
        if let Some(sense) = senses.remove(&index) {
            instance.nodes[0].clone_from(&sense.nodes[1]);
            expansion.push(sense)?;
        }
        expansion.push(instance)?;
    }
    Ok(ExpandedInstances {
        instances: Cow::Owned(expansion.output),
        probe_aliases,
    })
}

/// Reserve names used by the input and all resolved expressions before generating nodes.
fn occupied_names<'n>(
    instances: &[DeviceInstance],
    nodes: &NodeTable,
    existing_names: impl Iterator<Item = &'n str>,
) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut occupied_nodes: BTreeSet<String> =
        nodes.nodes().iter().map(|node| node.name.clone()).collect();
    let mut occupied_devices: BTreeSet<String> =
        existing_names.map(str::to_ascii_lowercase).collect();
    for instance in instances {
        occupied_devices.insert(instance.name.to_ascii_lowercase());
        occupied_devices.extend(
            instance
                .parameters
                .iter()
                .filter(|parameter| matches!(parameter.kind, ParameterKind::Instance))
                .map(|parameter| parameter.value.to_ascii_lowercase()),
        );
        occupied_nodes.extend(instance.nodes.iter().map(|name| name.to_ascii_lowercase()));
        for expression in expressions(instance) {
            expression.root.visit(&mut |expr| match &expr.kind {
                BExprKind::Voltage { positive, negative } => {
                    occupied_nodes.insert(positive.to_ascii_lowercase());
                    if let Some(negative) = negative {
                        occupied_nodes.insert(negative.to_ascii_lowercase());
                    }
                }
                BExprKind::Current(name) => {
                    occupied_devices.insert(name.to_ascii_lowercase());
                }
                _ => {}
            });
        }
    }
    (occupied_nodes, occupied_devices)
}

/// Canonical written analog terminals before expression-created nodes.
pub(in crate::devices) fn declared_nodes(
    instances: &[DeviceInstance],
    nodes: &NodeTable,
) -> BTreeSet<String> {
    instances
        .iter()
        .filter(|instance| generated_operator(instance).is_none())
        .flat_map(|instance| {
            instance.nodes.iter().chain(
                instance
                    .code_ports
                    .iter()
                    .flat_map(|port| &port.terminals)
                    .filter(|terminal| {
                        !matches!(
                            terminal.kind,
                            CodePortKind::Digital | CodePortKind::BranchCurrent
                        )
                    })
                    .flat_map(|terminal| {
                        std::iter::once(&terminal.positive).chain(terminal.negative.iter())
                    }),
            )
        })
        .map(|name| NodeTable::canonical_name(name, nodes.auto_gnd()))
        .collect()
}

/// Validation-only clauses survive lexical resolution and hierarchy rewriting,
/// but must not be inputs to the runtime topology or event graph.
pub(in crate::devices) struct TriggerValidation<'a> {
    clauses: Vec<&'a BehaviouralExpression>,
}

impl<'a> TriggerValidation<'a> {
    pub(in crate::devices) fn split(
        instances: &'a [DeviceInstance],
        nodes: &NodeTable,
        absent: &crate::devices::passive_network::AbsentStorage,
    ) -> SpiceResult<(Cow<'a, [DeviceInstance]>, Self)> {
        use crate::devices::sources::{TRIGGER_CONTROL, TRIGGER_VALIDATION};
        let mut clauses = Vec::new();
        let mut declared = None;
        for parameter in instances.iter().flat_map(|instance| &instance.parameters) {
            if !matches!(
                parameter.name.as_str(),
                TRIGGER_CONTROL | TRIGGER_VALIDATION
            ) {
                continue;
            }
            let ParameterKind::Behavioural(expression) = &parameter.kind else {
                return Err(SpiceError::parse(
                    parameter.location.clone(),
                    "invalid prepared trigger clause",
                ));
            };
            let written = declared.get_or_insert_with(|| declared_nodes(instances, nodes));
            for name in expression.root.node_references() {
                let canonical = NodeTable::canonical_name(name, nodes.auto_gnd());
                if nodes.get(name).is_none()
                    && !written.contains(&canonical)
                    && !absent.terminals.contains(&canonical)
                {
                    return Err(SpiceError::parse(
                        expression.span.start.clone(),
                        format!("unknown trigger voltage node {name}"),
                    ));
                }
            }
            if parameter.name == TRIGGER_VALIDATION {
                clauses.push(expression.as_ref());
            }
        }
        let mut runtime = Cow::Borrowed(instances);
        if !clauses.is_empty() {
            for instance in runtime.to_mut() {
                instance
                    .parameters
                    .retain(|parameter| parameter.name != TRIGGER_VALIDATION);
            }
        }
        Ok((runtime, Self { clauses }))
    }

    /// Apply exactly the ordinary dynamic grammar and expression compiler,
    /// using disposable syntax objects rather than electrical devices.
    pub(in crate::devices) fn compile(
        self,
        input: &ExpansionInput<'_, '_>,
    ) -> SpiceResult<ValidationCurrents> {
        if self.clauses.is_empty() {
            return Ok(ValidationCurrents::default());
        }
        let reads = current_reads(self.clauses.iter().copied());
        let references = NetworkReferences {
            existing: input.references.existing,
            current: reads.keys().cloned().collect(),
            behavioural: reads,
            coupled: BTreeSet::new(),
        };
        let targets = input.targets(&references)?;
        let probeable = targets
            .probes
            .iter()
            .map(|&index| input.instances[index].name.to_ascii_lowercase())
            .collect();
        let mut expansion = Expansion::new(input, targets.zero, targets.instantaneous);
        // Each dynamic operator can emit at most one disposable syntax object.
        // These are not materialized devices and cannot consume the circuit limit.
        expansion.capacity = dynamic_count(self.clauses.iter().copied());
        for expression in self.clauses {
            let mut root = expression.root.clone();
            expansion.extract(&mut root)?;
            super::program::Program::compile(&root)?;
        }
        for expression in expansion.output.iter().flat_map(expressions) {
            super::program::Program::compile(&expression.root)?;
        }
        Ok(ValidationCurrents {
            references: references.behavioural,
            probeable,
        })
    }
}

/// Deferred name/branch checks use the actual elaborated topology, including
/// windings and native current ownership, without adding observation probes.
#[derive(Default)]
pub(in crate::devices) struct ValidationCurrents {
    references: BTreeMap<String, SourceLoc>,
    probeable: BTreeSet<String>,
}

impl ValidationCurrents {
    pub(in crate::devices) fn bind<'a>(
        &self,
        devices: impl Iterator<Item = &'a crate::devices::ElaboratedDevice>,
        absent: &crate::devices::passive_network::AbsentStorage,
    ) -> SpiceResult<()> {
        if self.references.is_empty() {
            return Ok(());
        }
        let names = devices
            .map(|device| (device.name().to_ascii_lowercase(), device))
            .collect::<BTreeMap<_, _>>();
        for (name, location) in &self.references {
            if absent.contains(name) {
                continue;
            }
            let valid = names.get(name).map_or_else(
                || {
                    crate::devices::traits::winding_reference(name).is_some_and(
                        |(base, winding)| {
                            names.get(base).is_some_and(|device| {
                                winding < device.branch_currents()
                                    && device.branch_quantity(winding)
                                        == crate::devices::BranchQuantity::WindingCurrent(winding)
                            })
                        },
                    )
                },
                |device| {
                    device.expression_current_branch().is_some() || self.probeable.contains(name)
                },
            );
            if !valid {
                return Err(SpiceError::parse(
                    location.clone(),
                    format!("unknown or unmeasurable trigger current reference {name}"),
                ));
            }
        }
        Ok(())
    }
}

fn dynamic_count<'a>(expressions: impl Iterator<Item = &'a BehaviouralExpression>) -> usize {
    let mut count = 0usize;
    for expression in expressions {
        expression.root.visit(&mut |expr| {
            if dynamic_operator(expr).is_some() {
                count = count.saturating_add(1);
            }
        });
    }
    count
}

struct Expansion {
    nodes: BTreeSet<String>,
    devices: BTreeSet<String>,
    zero_currents: BTreeSet<String>,
    instantaneous: BTreeSet<String>,
    renames: BTreeMap<String, String>,
    sampled_nodes: BTreeMap<String, String>,
    capacity: usize,
    serial: usize,
    output: Vec<DeviceInstance>,
}

impl ExpansionInput<'_, '_> {
    fn targets(&self, references: &NetworkReferences<'_>) -> SpiceResult<CurrentTargets> {
        measured_targets(
            self.instances,
            self.models,
            self.resistors,
            references,
            self.absent,
        )
    }
}

impl Expansion {
    fn new(
        input: &ExpansionInput<'_, '_>,
        zero_currents: BTreeSet<String>,
        instantaneous: BTreeSet<String>,
    ) -> Self {
        let (mut nodes, devices) = occupied_names(
            input.instances,
            input.nodes,
            input
                .references
                .existing
                .iter()
                .map(|device| device.name())
                .chain(input.absent.names.iter().map(String::as_str)),
        );
        nodes.extend(input.absent.terminals.iter().cloned());
        Self {
            nodes,
            devices,
            zero_currents,
            instantaneous,
            renames: BTreeMap::new(),
            sampled_nodes: BTreeMap::new(),
            capacity: input.capacity,
            serial: 0,
            output: Vec::new(),
        }
    }

    fn push(&mut self, device: DeviceInstance) -> SpiceResult<()> {
        if self.output.len() >= self.capacity {
            return Err(SpiceError::circuit(
                "dynamic expression exceeds device elaboration limit",
            ));
        }
        self.output.try_reserve(1).map_err(|error| {
            SpiceError::circuit(format!("dynamic expression allocation: {error}"))
        })?;
        self.output.push(device);
        Ok(())
    }

    fn names(&mut self, prefix: &str, designator: char) -> SpiceResult<(String, String)> {
        loop {
            let serial = self.serial;
            self.serial = serial
                .checked_add(1)
                .ok_or_else(|| SpiceError::circuit("dynamic expression name overflow"))?;
            let node = format!("__{prefix}_{serial}");
            let device = format!("{designator}__{prefix}_{serial}");
            if !self.nodes.contains(&node) && !self.devices.contains(&device) {
                self.nodes.insert(node.clone());
                self.devices.insert(device.clone());
                return Ok((node, device));
            }
        }
    }

    fn extract(&mut self, root: &mut BExpr) -> SpiceResult<()> {
        let mut result = Ok(());
        root.visit_mut(&mut |expr| {
            if result.is_err() {
                return;
            }
            match dynamic_operator(expr) {
                Some(DynamicOperator::Derivative) => result = self.extract_derivative(expr),
                Some(DynamicOperator::Current(policy)) => {
                    result = self.extract_sample(expr, policy);
                }
                None => {
                    if let BExprKind::Current(name) = &mut expr.kind {
                        let key = name.to_ascii_lowercase();
                        if self.zero_currents.contains(&key) {
                            expr.kind = zero_current();
                        } else if let Some(source) = self.renames.get(&key) {
                            name.clone_from(source);
                        }
                    }
                }
            }
        });
        result
    }

    fn extract_sample(&mut self, expr: &mut BExpr, policy: CurrentPolicy) -> SpiceResult<()> {
        let invalid = || {
            SpiceError::parse(
                expr.span.start.clone(),
                "current sampling takes one physical current reference i(instance)",
            )
        };
        let BExprKind::Call { arguments, .. } = &expr.kind else {
            return Err(invalid());
        };
        let [argument] = arguments.as_slice() else {
            return Err(invalid());
        };
        let mut argument = argument;
        while let BExprKind::Group(inner) = &argument.kind {
            argument = inner;
        }
        let BExprKind::Current(name) = &argument.kind else {
            return Err(invalid());
        };
        let key = name.to_ascii_lowercase();
        let requires_branch =
            policy == CurrentPolicy::BranchOrSampled && self.instantaneous.contains(&key);
        if self.zero_currents.contains(&key) {
            if requires_branch {
                return Err(SpiceError::parse(
                    expr.span.start.clone(),
                    format!("{name}: required physical branch is absent (zero multiplicity)"),
                ));
            }
            expr.kind = zero_current();
            return Ok(());
        }
        if requires_branch {
            // Classification preceded sensing aliases: an observation-only
            // source cannot acquire a voltage-imposing branch policy.
            expr.kind = BExprKind::Current(self.renames.get(&key).cloned().unwrap_or(key));
            return Ok(());
        }
        let name = self.renames.get(&key).cloned().unwrap_or(key);
        let node = if let Some(node) = self.sampled_nodes.get(&name) {
            node.clone()
        } else {
            let (node, device) = self.names("sampled_current", 'b')?;
            let location = expr.span.start.clone();
            self.push(DeviceInstance {
                code_ports: Vec::new(),
                name: device,
                designator: 'b',
                nodes: vec![node.clone()],
                model: None,
                parameters: vec![ParameterAssignment {
                    name: SAMPLED_CURRENT.to_owned(),
                    value: name.clone(),
                    kind: ParameterKind::Instance,
                    location: location.clone(),
                }],
                location,
            })?;
            self.sampled_nodes.insert(name, node.clone());
            node
        };
        expr.kind = BExprKind::Voltage {
            positive: node,
            negative: None,
        };
        Ok(())
    }

    fn extract_derivative(&mut self, expr: &mut BExpr) -> SpiceResult<()> {
        let BExprKind::Call { arguments, .. } = &mut expr.kind else {
            return Err(SpiceError::circuit("invalid dynamic expression"));
        };
        if arguments.len() != 1 {
            return Err(SpiceError::parse(
                expr.span.start.clone(),
                "ddt takes exactly one argument",
            ));
        }
        let mut input = arguments
            .pop()
            .ok_or_else(|| SpiceError::circuit("missing derivative input"))?;
        // Inner operators are emitted first. Each occurrence gets its own
        // accepted-state history, regardless of structural equality.
        self.extract(&mut input)?;
        let (node, device) = self.names("dynamic", 'b')?;
        let location = expr.span.start.clone();
        let span = input.span.clone();
        self.push(DeviceInstance {
            code_ports: Vec::new(),
            name: device,
            designator: 'b',
            nodes: vec![node.clone(), "0".to_owned()],
            model: None,
            parameters: vec![ParameterAssignment {
                name: DERIVATIVE.to_owned(),
                value: String::new(),
                kind: ParameterKind::Behavioural(Box::new(BehaviouralExpression {
                    text: String::new(),
                    span,
                    verbatim: true,
                    scalar_alternative: None,
                    root: input,
                })),
                location: location.clone(),
            }],
            location,
        })?;
        expr.kind = BExprKind::Voltage {
            positive: node,
            negative: None,
        };
        Ok(())
    }
}

fn zero_current() -> BExprKind {
    BExprKind::Number {
        value: 0.,
        spelling: "0".to_owned(),
    }
}
