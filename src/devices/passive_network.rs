//! Physical two-terminal storage networks, bound to ordinary native RLC
//! devices.
//!
//! Source-dependent defaults and current observation conventions are
//! resolved separately; the winding, storage and terminal identities are
//! intentionally distinct.

mod absent;
mod bias;
mod damping;
pub(super) use absent::AbsentStorage;
mod report;
use bias::TerminalBias;
pub(super) use damping::DampingShunt;
use damping::StorageDampingLaw;
pub(in crate::devices) use damping::StorageDampingSpec;
pub use damping::{AnalysisDamping, ConductanceLaw};
pub(super) use report::CurrentReportSpec;
pub use report::{CurrentReference, CurrentReporting, CurrentReportingLaw};

use crate::devices::{
    Capacitor, Circuit, Device, IndependentSource, Inductor, Resistor, ResistorNoise, StorageKind,
    ThermalConductance,
    elaboration::{ElaborationSize, reserve},
    passive::{
        PassiveParameters,
        physics::{StoragePolynomial, StorageTemperatureLaw},
    },
    passive_bias::PassiveInitialization,
    rlc::REACTIVE_STATE_COUNT,
    sources::{SourceExcitation, SourceInputs},
};
use std::sync::Arc;

use crate::primitives::{Complex, NodeAppend, NodeId, NodeKind, Real, SpiceError, SpiceResult};

/// Resolved physical coefficients of one parallel copy of a storage network.
///
/// The main storage is in series with the series resistance and auxiliary
/// inductance. Shunts may span the auxiliary inductance, the main storage or
/// the entire terminal pair. A zero series coefficient collapses its edge
/// exactly; an absent shunt is an open circuit, not a large resistance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PassiveNetworkCoefficients {
    /// Main storage family.
    pub kind: StorageKind,
    /// Main capacitance or inductance.
    pub value: Real,
    /// Series resistance in ohms (zero means no series resistor).
    pub series_resistance: Real,
    /// Additional series inductance in henries.
    pub series_inductance: Real,
    /// Resistance across the additional series inductance, if present.
    pub series_inductance_shunt: Option<Real>,
    /// Analysis-dependent damping directly across the series inductance.
    pub series_inductance_damping: Option<AnalysisDamping>,
    /// Resistance directly across the main storage, if present.
    pub storage_shunt: Option<Real>,
    /// Resistance across the external terminal pair, if present.
    pub parallel_resistance: Option<Real>,
    /// Capacitance across the external terminal pair.
    pub parallel_capacitance: Real,
    /// Number of identical parallel copies; zero removes the network.
    pub multiplicity: Real,
    /// Resolved resistor noise temperature in Celsius, or circuit temperature.
    pub temperature: Option<Real>,
    /// Analysis-dependent damping directly across the main storage.
    pub storage_damping: Option<AnalysisDamping>,
    /// Analysis-dependent damping across the external terminal pair.
    pub terminal_damping: Option<AnalysisDamping>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    SeriesResistance,
    SeriesInductance,
    SeriesInductanceShunt,
    SeriesInductanceDamping,
    Primary,
    StorageShunt,
    ParallelResistance,
    ParallelCapacitance,
    StorageDamping,
    TerminalDamping,
    ContextualTerminalDamping,
}

impl Role {
    fn name(self, primary: &str) -> String {
        match self {
            Self::SeriesResistance => format!("r{primary}#series"),
            Self::SeriesInductance => format!("l{primary}#series"),
            Self::SeriesInductanceShunt => format!("r{primary}#series_shunt"),
            Self::SeriesInductanceDamping => format!("r{primary}#series_damping"),
            Self::Primary => primary.to_owned(),
            Self::StorageShunt => format!("r{primary}#storage_shunt"),
            Self::ParallelResistance => format!("r{primary}#parallel"),
            Self::ParallelCapacitance => format!("c{primary}#parallel"),
            Self::StorageDamping => format!("r{primary}#storage_damping"),
            Self::TerminalDamping => format!("r{primary}#terminal_damping"),
            Self::ContextualTerminalDamping => format!("r{primary}#storage_derived_damping"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Element {
    Resistance(Real),
    Storage(StorageKind, Real),
    Damping(AnalysisDamping),
    DerivedDamping(StorageDampingLaw),
}

impl Element {
    const fn state_slots(self) -> usize {
        match self {
            Self::Resistance(_) | Self::Damping(_) | Self::DerivedDamping(_) => 0,
            Self::Storage(..) => REACTIVE_STATE_COUNT,
        }
    }

    fn scaled(self, multiplicity: Real) -> SpiceResult<Self> {
        let (original, scaled) = match self {
            Self::Resistance(r) => (r, Self::Resistance(r / multiplicity)),
            Self::Damping(damping) => return damping.scaled(multiplicity).map(Self::Damping),
            Self::DerivedDamping(_) => return Ok(self),
            Self::Storage(kind, v) => (
                v,
                Self::Storage(
                    kind,
                    match kind {
                        StorageKind::Capacitor => v * multiplicity,
                        StorageKind::Inductor => v / multiplicity,
                    },
                ),
            ),
        };
        let value = match scaled {
            Self::Resistance(r) | Self::Storage(_, r) => r,
            Self::Damping(_) | Self::DerivedDamping(_) => {
                return Err(SpiceError::circuit("unexpected scalar damping"));
            }
        };
        if !original.is_finite()
            || !value.is_finite()
            || (original != 0. && value == 0.)
            || matches!(scaled, Self::Resistance(r) if r == 0. || !(1. / r).is_finite())
        {
            return Err(SpiceError::circuit(
                "invalid scaled passive network coefficient",
            ));
        }
        Ok(scaled)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Edge {
    role: Role,
    element: Element,
    // Local nodes 0 and 1 are the sensed positive and external negative
    // terminals, respectively. All other nodes are physical series junctions.
    nodes: [usize; 2],
}

/// Resolve one contextual storage recipe after copy scaling, without
/// reinterpreting source parameters during load.
struct ContextualNetworkPolicy {
    storage: Option<StorageTemperatureLaw>,
    derived_damping: Option<StorageDampingLaw>,
}

impl ContextualNetworkPolicy {
    fn parse(
        input: &PassiveNetworkCoefficients,
        values: &std::collections::BTreeMap<&str, Real>,
        coefficients: Option<Vec<Real>>,
        location: &crate::primitives::SourceLoc,
    ) -> SpiceResult<Self> {
        let nominal_temperature = values.get("pn_storage_tnom").copied();
        if let Some(nominal) = nominal_temperature {
            super::schema::temperature_kelvin(nominal, location)?;
        }
        let nominal_coupling = match values.get("pn_coupling_nominal").copied().unwrap_or(0.) {
            0. => false,
            1. if input.kind == StorageKind::Inductor => true,
            _ => {
                return Err(SpiceError::parse(
                    location.clone(),
                    "pn_coupling_nominal requires a Boolean inductor selector",
                ));
            }
        };
        let derived_damping = StorageDampingLaw::parse(values);
        let storage = if coefficients.is_some()
            || nominal_temperature.is_some()
            || nominal_coupling
            || derived_damping.is_some()
        {
            Some(StorageTemperatureLaw {
                polynomial: StoragePolynomial::new(coefficients.unwrap_or_default())?,
                nominal_temperature,
                nominal_coupling,
            })
        } else {
            None
        };
        Ok(Self {
            storage,
            derived_damping,
        })
    }

    fn apply(
        self,
        network: &mut PreparedPassiveNetwork,
        location: &crate::primitives::SourceLoc,
    ) -> SpiceResult<()> {
        if let Some(law) = self.storage {
            let (kind, value) = network
                .edges
                .iter()
                .find_map(|edge| match edge.element {
                    Element::Storage(kind, value) if edge.role == Role::Primary => {
                        Some((kind, value))
                    }
                    _ => None,
                })
                .ok_or_else(|| SpiceError::circuit("missing primary storage coefficient"))?;
            network.contextual = Some(Arc::new(PassiveParameters::explicit_storage(
                kind,
                value,
                network.temperature,
                law,
            )?));
        }
        if let Some(law) = self.derived_damping {
            reserve(&mut network.edges, 1, Some(location))?;
            network.edges.push(Edge {
                role: Role::ContextualTerminalDamping,
                element: Element::DerivedDamping(law),
                nodes: [0, 1],
            });
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TerminalDampingBias {
    Excluded,
    Retained,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StorageShuntBias {
    Retained,
    Excluded,
}

/// Independent thermal-generator policies for the physical loss sites.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PassiveNetworkNoise {
    /// Suppress all thermal generators without changing electrical loading.
    pub noiseless: bool,
    /// Series resistor.
    pub series_resistance: ThermalConductance,
    /// Resistive shunt across the auxiliary series winding.
    pub series_inductance_shunt: ThermalConductance,
    /// Analysis-dependent damping across the auxiliary winding.
    pub series_inductance_damping: ThermalConductance,
    /// Resistive shunt across primary storage.
    pub storage_shunt: ThermalConductance,
    /// Analysis-dependent damping across primary storage.
    pub storage_damping: ThermalConductance,
    /// External parallel resistor.
    pub parallel_resistance: ThermalConductance,
    /// Analysis-dependent terminal damping.
    pub terminal_damping: ThermalConductance,
    /// Storage-derived terminal damping.
    pub derived_terminal_damping: ThermalConductance,
    /// Whether storage-derived damping is an explicit thermal generator.
    pub derived_noisy: bool,
}

impl Default for PassiveNetworkNoise {
    fn default() -> Self {
        Self {
            noiseless: false,
            series_resistance: ThermalConductance::Nonnegative,
            series_inductance_shunt: ThermalConductance::Nonnegative,
            series_inductance_damping: ThermalConductance::Nonnegative,
            storage_shunt: ThermalConductance::Nonnegative,
            storage_damping: ThermalConductance::Nonnegative,
            parallel_resistance: ThermalConductance::Nonnegative,
            terminal_damping: ThermalConductance::Nonnegative,
            derived_terminal_damping: ThermalConductance::Nonnegative,
            derived_noisy: false,
        }
    }
}

impl PassiveNetworkNoise {
    fn parse(values: &std::collections::BTreeMap<&str, Real>) -> SpiceResult<Self> {
        let magnitude = |key| {
            boolean_coefficient(values, key).map(|select| {
                if select {
                    ThermalConductance::Magnitude
                } else {
                    ThermalConductance::Nonnegative
                }
            })
        };
        Ok(Self {
            noiseless: boolean_coefficient(values, "pn_noiseless")?,
            series_resistance: magnitude("pn_rseries_noise_abs")?,
            series_inductance_shunt: magnitude("pn_rseries_shunt_noise_abs")?,
            series_inductance_damping: magnitude("pn_gseries_noise_abs")?,
            storage_shunt: magnitude("pn_rstorage_shunt_noise_abs")?,
            storage_damping: magnitude("pn_gstorage_noise_abs")?,
            parallel_resistance: magnitude("pn_rparallel_noise_abs")?,
            terminal_damping: magnitude("pn_gterminal_noise_abs")?,
            derived_terminal_damping: magnitude("pn_gterminal_derived_noise_abs")?,
            derived_noisy: boolean_coefficient(values, "pn_gterminal_derived_noise")?,
        })
    }

    const fn thermal(self, role: Role) -> ThermalConductance {
        match role {
            Role::SeriesResistance => self.series_resistance,
            Role::SeriesInductanceShunt => self.series_inductance_shunt,
            Role::SeriesInductanceDamping => self.series_inductance_damping,
            Role::StorageShunt => self.storage_shunt,
            Role::StorageDamping => self.storage_damping,
            Role::ParallelResistance => self.parallel_resistance,
            Role::TerminalDamping => self.terminal_damping,
            Role::ContextualTerminalDamping => self.derived_terminal_damping,
            _ => ThermalConductance::Nonnegative,
        }
    }
}

fn boolean_coefficient(
    values: &std::collections::BTreeMap<&str, Real>,
    key: &str,
) -> SpiceResult<bool> {
    match values.get(key).copied().unwrap_or(0.) {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(SpiceError::circuit(format!("{key} must be 0 or 1"))),
    }
}

/// Validated, occurrence-specific network. No source parsing or graph
/// construction is required during analysis or device loading.
#[derive(Debug, Clone, PartialEq)]
pub struct PreparedPassiveNetwork {
    edges: Vec<Edge>,
    nodes: usize,
    temperature: Option<Real>,
    contextual: Option<Arc<PassiveParameters>>,
    terminal_damping_bias: TerminalDampingBias,
    storage_shunt_bias: StorageShuntBias,
    noise: PassiveNetworkNoise,
    initialization: Option<PassiveInitialization>,
    parallel_initialization: Option<PassiveInitialization>,
    reporting: Option<CurrentReporting>,
    control: Option<CurrentReference>,
    primary_probe: bool,
    conditional_selection: Option<ConditionalNetworkSelection>,
}

/// Stable names for the independently observable currents of a bound network.
///
/// The primary device keeps the original name, including for K coupling to
/// an inductor. The terminal probe measures the sum of all parallel paths.
/// Source-specific observation policy must select the appropriate identity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PassiveNetworkBinding {
    /// Main charge/flux device identity.
    pub primary: String,
    /// Zero-voltage port probe, oriented into the positive external terminal.
    pub terminal_probe: String,
}

impl PreparedPassiveNetwork {
    /// Resolve multiplicity, remove zero series elements and build the
    /// immutable native topology. The optional initialization is already in
    /// aggregate physical coordinates (e.g. total winding current).
    ///
    /// # Errors
    /// Invalid physical coefficients, temperature, multiplicity, scaled
    /// values, or a startup constraint incompatible with the storage family.
    pub fn prepare(
        input: &PassiveNetworkCoefficients,
        initialization: Option<PassiveInitialization>,
    ) -> SpiceResult<Option<Self>> {
        Self::validate(input, initialization.as_ref())?;
        if input.multiplicity == 0. {
            return Ok(None);
        }

        let mut edges = Vec::new();
        reserve(&mut edges, 10, None)?;
        let mut append = |role, element: Element, nodes| -> SpiceResult<()> {
            edges.push(Edge {
                role,
                element: element.scaled(input.multiplicity)?,
                nodes,
            });
            Ok(())
        };
        let mut nodes = 2;
        let mut positive = 0;
        if input.series_resistance != 0. {
            append(
                Role::SeriesResistance,
                Element::Resistance(input.series_resistance),
                [positive, nodes],
            )?;
            positive = nodes;
            nodes += 1;
        }
        if input.series_inductance != 0. {
            append(
                Role::SeriesInductance,
                Element::Storage(StorageKind::Inductor, input.series_inductance),
                [positive, nodes],
            )?;
            if let Some(r) = input.series_inductance_shunt {
                append(
                    Role::SeriesInductanceShunt,
                    Element::Resistance(r),
                    [positive, nodes],
                )?;
            }
            if let Some(damping) = input.series_inductance_damping {
                append(
                    Role::SeriesInductanceDamping,
                    Element::Damping(damping),
                    [positive, nodes],
                )?;
            }
            positive = nodes;
            nodes += 1;
        }
        append(
            Role::Primary,
            Element::Storage(input.kind, input.value),
            [positive, 1],
        )?;
        if let Some(r) = input.storage_shunt {
            append(Role::StorageShunt, Element::Resistance(r), [positive, 1])?;
        }
        if let Some(damping) = input.storage_damping {
            append(
                Role::StorageDamping,
                Element::Damping(damping),
                [positive, 1],
            )?;
        }
        if let Some(damping) = input.terminal_damping {
            append(Role::TerminalDamping, Element::Damping(damping), [0, 1])?;
        }
        if let Some(r) = input.parallel_resistance {
            append(Role::ParallelResistance, Element::Resistance(r), [0, 1])?;
        }
        if input.parallel_capacitance != 0. {
            append(
                Role::ParallelCapacitance,
                Element::Storage(StorageKind::Capacitor, input.parallel_capacitance),
                [0, 1],
            )?;
        }
        Ok(Some(Self {
            edges,
            nodes,
            temperature: input.temperature,
            contextual: None,
            terminal_damping_bias: TerminalDampingBias::Excluded,
            storage_shunt_bias: StorageShuntBias::Retained,
            noise: PassiveNetworkNoise::default(),
            initialization,
            parallel_initialization: None,
            reporting: None,
            control: None,
            primary_probe: false,
            conditional_selection: None,
        }))
    }

    /// Prescribe independent initial voltage of the external parallel capacitance.
    /// A zero capacitance removes that storage, including its initial voltage.
    ///
    /// # Errors
    /// The voltage is nonfinite.
    pub fn with_parallel_initial_voltage(mut self, voltage: Real) -> SpiceResult<Self> {
        let policy = PassiveInitialization::new(StorageKind::Capacitor, Some(voltage), [])?
            .with_exact_history()?;
        if self
            .edges
            .iter()
            .any(|edge| edge.role == Role::ParallelCapacitance)
        {
            self.parallel_initialization = Some(policy);
        }
        Ok(self)
    }

    fn terminal_bias(&self) -> Option<&PassiveInitialization> {
        self.initialization
            .as_ref()
            .filter(|policy| policy.terminal_bias() && policy.has_constraints())
    }

    fn validate(
        input: &PassiveNetworkCoefficients,
        initialization: Option<&PassiveInitialization>,
    ) -> SpiceResult<()> {
        if !input.multiplicity.is_finite()
            || input
                .temperature
                .is_some_and(|t| !t.is_finite() || t <= -273.15)
            || [
                input.value,
                input.series_resistance,
                input.series_inductance,
                input.parallel_capacitance,
            ]
            .iter()
            .any(|v| !v.is_finite())
            || [
                input.series_inductance_shunt,
                input.storage_shunt,
                input.parallel_resistance,
            ]
            .into_iter()
            .flatten()
            .any(|r| !r.is_finite() || r == 0. || !(1. / r).is_finite())
        {
            return Err(SpiceError::circuit("invalid passive network coefficients"));
        }
        if let Some(policy) = initialization {
            policy.check_kind(input.kind)?;
        }
        Ok(())
    }

    /// Select thermal generator policy independently of electrical stamping.
    #[must_use = "the returned network carries the selected thermal noise policy"]
    pub const fn with_noise_policy(mut self, noise: PassiveNetworkNoise) -> Self {
        self.noise = noise;
        self
    }

    fn resistor_noise(&self, role: Role, noisy: bool) -> ResistorNoise {
        ResistorNoise {
            noisy: noisy && !self.noise.noiseless,
            temperature: self.temperature,
            thermal_conductance: self.noise.thermal(role),
            ..Default::default()
        }
    }

    /// Install an explicit current-reporting policy without changing the
    /// network's electrical equations.
    ///
    /// # Errors
    /// Nonfinite reporting coefficients.
    pub fn with_reporting(mut self, reporting: CurrentReporting) -> SpiceResult<Self> {
        self.reporting = Some(reporting.validate()?);
        self.update_primary_probe();
        Ok(self)
    }

    /// Select the physical branch used by controlling-current references.
    #[must_use = "the returned network carries the selected current-control branch"]
    pub fn with_current_control(mut self, reference: CurrentReference) -> Self {
        self.control = Some(reference);
        self.update_primary_probe();
        self
    }

    fn update_primary_probe(&mut self) {
        self.primary_probe = (self.reporting.is_some_and(CurrentReporting::needs_primary)
            || self.control == Some(CurrentReference::Primary))
            && self.edges.iter().any(|edge| {
                edge.role == Role::Primary
                    && matches!(edge.element, Element::Storage(StorageKind::Capacitor, _))
            });
    }

    /// Atomically materialize the validated network and its separate current
    /// identities using the simulator's native charge, flux and noise devices.
    /// The zero-voltage probe introduces an alias node, not an additional
    /// physical shunt site.
    ///
    /// # Errors
    /// Invalid terminals, duplicate identities or exhausted elaboration limits.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        terminals: [NodeId; 2],
    ) -> SpiceResult<PassiveNetworkBinding> {
        if name.is_empty()
            || terminals
                .iter()
                .any(|&id| circuit.nodes().node(id).is_none())
        {
            return Err(SpiceError::circuit("invalid passive network binding"));
        }
        let binding = PassiveNetworkBinding {
            primary: name.to_owned(),
            terminal_probe: format!("v{name}#port"),
        };
        circuit
            .add_prepared_devices(self.size(), |nodes| self.build(nodes, &binding, terminals))?;
        Ok(binding)
    }

    pub(super) fn size(&self) -> ElaborationSize {
        ElaborationSize::new(
            self.edges.len()
                + 1
                + usize::from(self.primary_probe)
                + usize::from(self.terminal_bias().is_some()),
            self.nodes - 1 + usize::from(self.primary_probe),
            self.edges
                .iter()
                .map(|edge| edge.element.state_slots())
                .sum(),
        )
    }

    pub(super) fn build(
        &self,
        nodes: &mut NodeAppend<'_>,
        binding: &PassiveNetworkBinding,
        terminals: [NodeId; 2],
    ) -> SpiceResult<Vec<Box<dyn Device>>> {
        let [positive, negative] = terminals;
        let mut ids = Vec::new();
        reserve(&mut ids, self.nodes, None)?;
        let alias = new_node(nodes, &binding.primary, 0, NodeKind::ProbeAlias)?;
        ids.extend([alias, negative]);
        for index in 2..self.nodes {
            ids.push(new_node(
                nodes,
                &binding.primary,
                index,
                NodeKind::Internal,
            )?);
        }
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, self.size().devices, None)?;
        let primary = if self.primary_probe {
            format!("v{}#primary", binding.primary)
        } else {
            binding.primary.clone()
        };
        let storage_terminals = self
            .edges
            .iter()
            .find(|edge| edge.role == Role::Primary)
            .map(|edge| edge.nodes.map(|index| ids[index]));
        let report =
            (self.reporting.is_some() || self.control.is_some()).then(|| CurrentReportSpec {
                original: binding.primary.clone(),
                primary: primary.clone(),
                terminals,
                storage_terminals,
                reporting: self.reporting,
                control: self.control,
            });
        devices.push(Box::new(IndependentSource::current_probe(
            &binding.terminal_probe,
            [positive, alias],
            report,
        )?));
        let bias = self
            .initialization
            .as_ref()
            .map(|policy| Arc::new(policy.clone()));
        if let Some(policy) = bias
            .as_ref()
            .filter(|policy| policy.terminal_bias() && policy.has_constraints())
        {
            devices.push(Box::new(TerminalBias {
                name: format!("{}#terminal_bias", binding.primary),
                terminals: [alias, negative],
                policy: Arc::clone(policy),
            }));
        }
        let derived = self.edges.iter().find_map(|edge| match edge.element {
            Element::DerivedDamping(law) => Some(Arc::new(StorageDampingSpec {
                terminals: edge.nodes.map(|index| ids[index]),
                law,
                excluded_bias: self.excluded_bias(edge.role, bias.as_ref()),
            })),
            _ => None,
        });
        for edge in &self.edges {
            let mut terminals = edge.nodes.map(|index| ids[index]);
            if self.primary_probe && edge.role == Role::Primary {
                let sense = new_node(nodes, &binding.primary, self.nodes, NodeKind::ProbeAlias)?;
                devices.push(Box::new(IndependentSource::current_probe(
                    &primary,
                    [terminals[0], sense],
                    None,
                )?));
                terminals[0] = sense;
            }
            devices.push(self.build_edge(
                edge,
                &binding.primary,
                terminals,
                bias.as_ref(),
                derived.as_ref(),
            )?);
        }
        Ok(devices)
    }

    fn excluded_bias(
        &self,
        role: Role,
        bias: Option<&Arc<PassiveInitialization>>,
    ) -> Option<Arc<PassiveInitialization>> {
        bias.filter(|policy| {
            if policy.terminal_bias() {
                role != Role::SeriesResistance
                    && !(self.terminal_damping_bias == TerminalDampingBias::Retained
                        && matches!(
                            role,
                            Role::TerminalDamping | Role::ContextualTerminalDamping
                        ))
            } else {
                self.storage_shunt_bias == StorageShuntBias::Excluded
                    && matches!(role, Role::StorageShunt | Role::StorageDamping)
            }
        })
        .cloned()
    }

    fn build_edge(
        &self,
        edge: &Edge,
        primary: &str,
        terminals: [NodeId; 2],
        bias: Option<&Arc<PassiveInitialization>>,
        derived: Option<&Arc<StorageDampingSpec>>,
    ) -> SpiceResult<Box<dyn Device>> {
        let name = edge.role.name(primary);
        let excluded = self.excluded_bias(edge.role, bias);
        let mut device: Box<dyn Device> = match edge.element {
            Element::Resistance(r) if excluded.is_some() => Box::new(DampingShunt::resistive(
                name,
                terminals,
                r,
                self.resistor_noise(edge.role, true),
                excluded,
            )),
            Element::Resistance(r) => Box::new(
                Resistor::new(name, terminals, r)?.with_noise(self.resistor_noise(edge.role, true)),
            ),
            Element::Damping(damping) => Box::new(DampingShunt {
                name,
                terminals,
                damping,
                noise: self.resistor_noise(edge.role, damping.noisy),
                excluded_bias: excluded,
                derived: None,
            }),
            Element::DerivedDamping(_) => Box::new(DampingShunt::derived(
                name,
                primary.to_owned(),
                self.contextual
                    .clone()
                    .ok_or_else(|| SpiceError::circuit("missing derived storage recipe"))?,
                derived
                    .cloned()
                    .ok_or_else(|| SpiceError::circuit("missing derived conductance binding"))?,
                self.resistor_noise(edge.role, self.noise.derived_noisy),
            )),
            Element::Storage(..) if edge.role == Role::Primary && self.contextual.is_some() => {
                super::passive::contextual_storage(
                    name,
                    terminals,
                    self.contextual
                        .clone()
                        .ok_or_else(|| SpiceError::circuit("missing primary recipe"))?,
                    derived.cloned(),
                )
            }
            Element::Storage(StorageKind::Capacitor, c) => {
                Box::new(Capacitor::new(name, terminals, c, None)?)
            }
            Element::Storage(StorageKind::Inductor, l) => {
                Box::new(Inductor::new(name, terminals, l, None)?)
            }
        };
        if edge.role == Role::Primary
            && let Some(policy) = &self.initialization
        {
            device.bind_passive_initialization(policy.primary_policy())?;
        } else if edge.role == Role::ParallelCapacitance
            && let Some(policy) = &self.parallel_initialization
        {
            device.bind_passive_initialization(policy.clone())?;
        }
        Ok(device)
    }
}

fn new_node(
    nodes: &mut NodeAppend<'_>,
    primary: &str,
    index: usize,
    kind: NodeKind,
) -> SpiceResult<NodeId> {
    let name = format!("{primary}#passive{index}");
    if nodes.get(&name).is_some() {
        return Err(SpiceError::circuit(format!(
            "passive network node collision: {name}"
        )));
    }
    let id = nodes.intern(&name)?;
    nodes.set_kind(id, kind)?;
    Ok(id)
}

/// Explicit physical output impedance of an independent voltage source.
///
/// The shunt capacitance is internal to the terminal current probe; the
/// series impedance carries both the load and capacitive currents.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VoltageNetworkCoefficients {
    /// Signed series resistance in ohms (zero denotes an exact wire).
    pub series_resistance: Real,
    /// Capacitance across the output pair, before the terminal current probe.
    pub parallel_capacitance: Real,
    /// Additional capacitance directly across the series resistance.
    pub series_shunt_capacitance: Real,
    /// Resolved series-resistor noise temperature, in Celsius.
    pub temperature: Option<Real>,
}

/// Prepared independent voltage source and its physical output impedance.
///
/// The excitation identity is unchanged for sweeps and input-referred noise;
/// the separately named probe gives current into the external positive port.
#[derive(Debug, Clone)]
pub struct PreparedVoltageNetwork {
    coefficients: VoltageNetworkCoefficients,
    excitation: SourceExcitation,
    reporting: Option<CurrentReporting>,
    control: Option<CurrentReference>,
    conditional_selection: Option<ConditionalNetworkSelection>,
}

/// Identities for voltage forcing and external current reporting.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VoltageNetworkBinding {
    /// Ideal voltage excitation and its internal branch current.
    pub excitation: String,
    /// External terminal current (excluding the internal shunt capacitance).
    pub terminal_probe: String,
}

impl PreparedVoltageNetwork {
    /// Resolve voltage excitation and physical output coefficients.
    ///
    /// # Errors
    /// Invalid excitation, nonfinite coefficients or temperature, or a nonzero resistance with nonfinite reciprocal.
    pub fn prepare(
        coefficients: VoltageNetworkCoefficients,
        inputs: SourceInputs,
    ) -> SpiceResult<Self> {
        if !coefficients.series_resistance.is_finite()
            || (coefficients.series_resistance != 0.
                && !(1. / coefficients.series_resistance).is_finite())
            || !coefficients.parallel_capacitance.is_finite()
            || !coefficients.series_shunt_capacitance.is_finite()
            || coefficients
                .temperature
                .is_some_and(|t| !t.is_finite() || t <= -273.15)
        {
            return Err(SpiceError::circuit(
                "invalid voltage output network coefficients",
            ));
        }
        Ok(Self {
            coefficients,
            excitation: SourceExcitation::from_inputs(true, inputs)?,
            reporting: None,
            control: None,
            conditional_selection: None,
        })
    }

    /// Install an explicit current-reporting law, preserving forcing identity.
    ///
    /// # Errors
    /// Nonfinite reporting coefficients.
    pub fn with_reporting(mut self, reporting: CurrentReporting) -> SpiceResult<Self> {
        self.reporting = Some(reporting.validate()?);
        Ok(self)
    }

    /// Select the physical branch used by controlling-current references.
    #[must_use = "the returned network carries the selected current-control branch"]
    pub const fn with_current_control(mut self, reference: CurrentReference) -> Self {
        self.control = Some(reference);
        self
    }

    /// Atomically bind the voltage source and its output impedance.
    ///
    /// # Errors
    /// Unknown terminals, duplicate names or exhausted elaboration limits.
    pub fn bind(
        &self,
        circuit: &mut Circuit,
        name: &str,
        terminals: [NodeId; 2],
    ) -> SpiceResult<VoltageNetworkBinding> {
        if name.is_empty()
            || terminals
                .iter()
                .any(|&id| circuit.nodes().node(id).is_none())
        {
            return Err(SpiceError::circuit("invalid voltage network binding"));
        }
        let binding = VoltageNetworkBinding {
            excitation: name.to_owned(),
            terminal_probe: format!("v{name}#port"),
        };
        circuit
            .add_prepared_devices(self.size(), |nodes| self.build(nodes, &binding, terminals))?;
        Ok(binding)
    }

    pub(super) fn size(&self) -> ElaborationSize {
        let series = usize::from(self.coefficients.series_resistance != 0.);
        let shunt = usize::from(self.coefficients.parallel_capacitance != 0.)
            + usize::from(series != 0 && self.coefficients.series_shunt_capacitance != 0.);
        ElaborationSize::new(2 + series + shunt, 1 + series, shunt * REACTIVE_STATE_COUNT)
    }

    pub(super) fn build(
        &self,
        nodes: &mut NodeAppend<'_>,
        binding: &VoltageNetworkBinding,
        [positive, negative]: [NodeId; 2],
    ) -> SpiceResult<Vec<Box<dyn Device>>> {
        let name = &binding.excitation;
        let output = new_node(nodes, name, 0, NodeKind::ProbeAlias)?;
        let series = self.coefficients.series_resistance;
        let source = if series == 0. {
            output
        } else {
            new_node(nodes, name, 1, NodeKind::Internal)?
        };
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, self.size().devices, None)?;
        devices.push(Box::new(
            self.excitation.clone().bind(name, [source, negative]),
        ));
        let report =
            (self.reporting.is_some() || self.control.is_some()).then(|| CurrentReportSpec {
                original: name.clone(),
                primary: name.clone(),
                terminals: [positive, negative],
                storage_terminals: None,
                reporting: self.reporting,
                control: self.control,
            });
        devices.push(Box::new(IndependentSource::current_probe(
            &binding.terminal_probe,
            [positive, output],
            report,
        )?));
        if series != 0. {
            devices.push(Box::new(
                Resistor::new(Role::SeriesResistance.name(name), [source, output], series)?
                    .with_noise(ResistorNoise {
                        temperature: self.coefficients.temperature,
                        thermal_conductance: ThermalConductance::Magnitude,
                        ..Default::default()
                    }),
            ));
        }
        if series != 0. && self.coefficients.series_shunt_capacitance != 0. {
            devices.push(Box::new(Capacitor::new(
                format!("c{name}#series_shunt"),
                [source, output],
                self.coefficients.series_shunt_capacitance,
                None,
            )?));
        }
        if self.coefficients.parallel_capacitance != 0. {
            devices.push(Box::new(Capacitor::new(
                Role::ParallelCapacitance.name(name),
                [output, negative],
                self.coefficients.parallel_capacitance,
                None,
            )?));
        }
        Ok(devices)
    }
}

/// Occurrence-level choices that must remain valid during graph edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ConditionalNetworkSelection {
    Voltage { referenced: bool },
    Inductor { coupled: bool },
}

/// Parsed explicit network after lexical expansion and numeric literalization.
/// A removed storage instance still reserves its written instance identity,
/// but contributes no devices or private nodes.
pub(super) enum NetworkPlan {
    Storage(Option<Box<PreparedPassiveNetwork>>),
    Voltage(Box<PreparedVoltageNetwork>),
}

struct StorageInput {
    kind: StorageKind,
    value: Real,
    temperature: Option<Real>,
    multiplicity: Real,
    initial: Option<Real>,
}

impl StorageInput {
    fn parse(instance: &crate::netlist::ast::DeviceInstance) -> SpiceResult<Self> {
        use crate::netlist::ast::ParameterKind;

        let invalid = |message| SpiceError::parse(instance.location.clone(), message);
        let (kind, primary) = match instance.designator {
            'c' => (StorageKind::Capacitor, "capacitance"),
            'l' => (StorageKind::Inductor, "inductance"),
            _ => return Err(invalid("invalid physical storage family")),
        };
        let mut value = None;
        let mut temperature = None;
        let mut multiplicity = 1.;
        let mut initial = None;
        for p in &instance.parameters {
            if p.kind != ParameterKind::Scalar {
                return Err(SpiceError::parse(
                    p.location.clone(),
                    "physical network requires resolved scalar storage",
                ));
            }
            let scalar = super::factory::scalar_number(p)?;
            match p.name.as_str() {
                name if name == primary => value = Some(scalar),
                "m" => multiplicity = scalar,
                "temp" => temperature = Some(scalar),
                "ic" => initial = Some(scalar),
                _ => {
                    return Err(SpiceError::parse(
                        p.location.clone(),
                        format!("unresolved physical network setter {}", p.name),
                    ));
                }
            }
        }
        let value = value.ok_or_else(|| invalid("physical network requires main storage value"))?;
        Ok(Self {
            kind,
            value,
            temperature,
            multiplicity,
            initial,
        })
    }
}

impl NetworkPlan {
    pub(super) fn conditional_selection(&self) -> Option<ConditionalNetworkSelection> {
        match self {
            Self::Voltage(network) => network.conditional_selection,
            Self::Storage(Some(network)) => network.conditional_selection,
            Self::Storage(None) => None,
        }
    }

    /// Detect a resolved zero-copy prepared network before dynamic expansion.
    pub(super) fn is_removed(
        instance: &crate::netlist::ast::DeviceInstance,
        references: &super::behavioural::dynamic::NetworkReferences<'_>,
    ) -> SpiceResult<bool> {
        if !matches!(instance.designator, 'c' | 'l')
            || !instance
                .parameters
                .iter()
                .any(|p| crate::netlist::network_parameter(instance.designator, &p.name))
        {
            return Ok(false);
        }
        let Some(m) = instance.parameters.iter().rfind(|p| p.name == "m") else {
            return Ok(false);
        };
        if super::factory::scalar_number(m)? != 0. {
            return Ok(false);
        }
        Ok(matches!(
            Self::prepare(
                instance,
                false,
                instance.designator == 'l'
                    && references
                        .coupled
                        .contains(&instance.name.to_ascii_lowercase())
            )?,
            Some(Self::Storage(None))
        ))
    }

    pub(super) fn prepare(
        instance: &crate::netlist::ast::DeviceInstance,
        electrically_referenced: bool,
        coupled: bool,
    ) -> SpiceResult<Option<Self>> {
        use crate::netlist::ast::ParameterKind;

        if !instance
            .parameters
            .iter()
            .any(|p| crate::netlist::network_parameter(instance.designator, &p.name))
        {
            return Ok(None);
        }
        let invalid = |message| SpiceError::parse(instance.location.clone(), message);
        if instance.model.is_some() || instance.nodes.len() != 2 {
            return Err(invalid(
                "physical network requires a resolved two-terminal instance",
            ));
        }

        // Network setters are resolved coefficients after occurrence expansion.
        // Duplicate setters (including a complete vector) keep last-wins order.
        let mut storage_coefficients = None;
        let mut values = std::collections::BTreeMap::new();
        let mut ordinary = instance.clone();
        ordinary.parameters.clear();
        for p in &instance.parameters {
            if p.name == "pn_storage_tc" && matches!(instance.designator, 'c' | 'l') {
                let ParameterKind::NumericVector(entries) = &p.kind else {
                    return Err(SpiceError::parse(
                        p.location.clone(),
                        "storage temperature coefficients require a resolved numeric vector",
                    ));
                };
                storage_coefficients = Some(
                    entries
                        .iter()
                        .map(|entry| super::factory::field(entry, &p.name))
                        .collect::<SpiceResult<Vec<_>>>()?,
                );
            } else if crate::netlist::network_parameter(instance.designator, &p.name) {
                if p.kind != ParameterKind::Scalar {
                    return Err(SpiceError::parse(
                        p.location.clone(),
                        "physical network requires a resolved scalar coefficient",
                    ));
                }
                values.insert(p.name.as_str(), super::factory::scalar_number(p)?);
            } else {
                ordinary.parameters.push(p.clone());
            }
        }
        let get = |key| values.get(key).copied();
        let zero = |key| get(key).unwrap_or(0.);
        if instance.designator == 'v' {
            // An optional source-neutral capacitance is placed once, before
            // resource accounting. The independent current reporting/control
            // policy does not determine its physical location.
            if get("pn_ccontrol").is_some()
                && (get("pn_cparallel").is_some() || get("pn_cseries_shunt").is_some())
            {
                return Err(invalid(
                    "pn_ccontrol conflicts with explicit capacitance placement",
                ));
            }
            let conditional = zero("pn_ccontrol");
            let (output_extra, series_extra) = if electrically_referenced {
                (0., conditional)
            } else {
                (conditional, 0.)
            };
            let mut network = PreparedVoltageNetwork::prepare(
                VoltageNetworkCoefficients {
                    series_resistance: zero("pn_rseries"),
                    parallel_capacitance: zero("pn_cparallel") + output_extra,
                    series_shunt_capacitance: zero("pn_cseries_shunt") + series_extra,
                    temperature: get("pn_temp"),
                },
                super::factory::voltage_network_inputs(&ordinary)?,
            )?;
            network.conditional_selection =
                (conditional != 0.).then_some(ConditionalNetworkSelection::Voltage {
                    referenced: electrically_referenced,
                });
            if let Some(reporting) = report::parse(&values, 0., 0.)? {
                network = network.with_reporting(reporting)?;
            }
            if let Some(control) = report::parse_control(&values)? {
                network = network.with_current_control(control);
            }
            return Ok(Some(Self::Voltage(Box::new(network))));
        }

        Self::storage(&ordinary, &values, storage_coefficients, coupled).map(Some)
    }

    fn storage(
        instance: &crate::netlist::ast::DeviceInstance,
        values: &std::collections::BTreeMap<&str, Real>,
        storage_coefficients: Option<Vec<Real>>,
        coupled: bool,
    ) -> SpiceResult<Self> {
        let invalid = |message| SpiceError::parse(instance.location.clone(), message);
        let get = |key| values.get(key).copied();
        let zero = |key| get(key).unwrap_or(0.);
        let StorageInput {
            kind,
            value,
            temperature,
            multiplicity,
            initial,
        } = StorageInput::parse(instance)?;
        let uncoupled = get("pn_rseries_uncoupled");
        if uncoupled.is_some() && get("pn_rseries").is_some() {
            return Err(invalid("pn_rseries_uncoupled conflicts with pn_rseries"));
        }
        let series_resistance =
            uncoupled.map_or_else(|| zero("pn_rseries"), |r| if coupled { 0. } else { r });
        let coefficients = PassiveNetworkCoefficients {
            kind,
            value,
            series_resistance,
            series_inductance: zero("pn_lseries"),
            series_inductance_shunt: get("pn_rseries_shunt").filter(|r| *r != 0.),
            series_inductance_damping: Self::damping(values, "series")?,
            storage_shunt: get("pn_rstorage_shunt").filter(|r| *r != 0.),
            parallel_resistance: get("pn_rparallel").filter(|r| *r != 0.),
            parallel_capacitance: zero("pn_cparallel"),
            multiplicity,
            temperature,
            storage_damping: Self::damping(values, "storage")?,
            terminal_damping: Self::damping(values, "terminal")?,
        };
        let contextual = ContextualNetworkPolicy::parse(
            &coefficients,
            values,
            storage_coefficients,
            &instance.location,
        )?;
        let terminal_damping_bias = if boolean_coefficient(values, "pn_gterminal_during_bias")? {
            TerminalDampingBias::Retained
        } else {
            TerminalDampingBias::Excluded
        };
        let exclude_storage = boolean_coefficient(values, "pn_storage_bias_exclude_shunt")?;
        let noise = PassiveNetworkNoise::parse(values)?;
        let initialization =
            Self::initialization(kind, initial, multiplicity, series_resistance, values)?;
        let Some(mut network) = PreparedPassiveNetwork::prepare(&coefficients, initialization)?
        else {
            report::parse(values, 0., 0.)?;
            report::parse_control(values)?;
            return Ok(Self::Storage(None));
        };
        contextual.apply(&mut network, &instance.location)?;
        network.terminal_damping_bias = terminal_damping_bias;
        network.storage_shunt_bias = if exclude_storage {
            StorageShuntBias::Excluded
        } else {
            StorageShuntBias::Retained
        };
        network.conditional_selection = uncoupled
            .filter(|r| *r != 0.)
            .map(|_| ConditionalNetworkSelection::Inductor { coupled });
        network = network.with_noise_policy(noise);
        if let Some(voltage) = get("pn_parallel_ic") {
            network = network.with_parallel_initial_voltage(voltage)?;
        }
        let conductance = |role| {
            network
                .edges
                .iter()
                .find_map(|edge| match edge.element {
                    Element::Resistance(r) if edge.role == role => Some(1. / r),
                    _ => None,
                })
                .unwrap_or(0.)
        };
        if let Some(reporting) = report::parse(
            values,
            conductance(Role::ParallelResistance),
            conductance(Role::StorageShunt),
        )? {
            network = network.with_reporting(reporting)?;
        }
        if let Some(control) = report::parse_control(values)? {
            network = network.with_current_control(control);
        }
        Ok(Self::Storage(Some(Box::new(network))))
    }

    fn damping(
        coefficients: &std::collections::BTreeMap<&str, Real>,
        site: &str,
    ) -> SpiceResult<Option<AnalysisDamping>> {
        let get = |kind: &str, suffix: &str| {
            coefficients
                .get(format!("pn_g{site}_{kind}{suffix}").as_str())
                .copied()
        };
        let law = |kind| ConductanceLaw {
            constant: get(kind, "").unwrap_or(0.),
            gmin_scale: get(kind, "_gmin").unwrap_or(0.),
        };
        let noisy = get("noise", "").unwrap_or(0.);
        if noisy != 0. && noisy.to_bits() != 1_f64.to_bits() {
            return Err(SpiceError::circuit("damping noise selector must be 0 or 1"));
        }
        let damping = AnalysisDamping {
            steady: law("dc"),
            small_signal: law("ac"),
            noise: (get("noise", "_g").is_some() || get("noise", "_gmin").is_some()).then(|| {
                ConductanceLaw {
                    constant: get("noise", "_g").unwrap_or(0.),
                    gmin_scale: get("noise", "_gmin").unwrap_or(0.),
                }
            }),
            transient: law("tran"),
            noisy: noisy != 0.,
        };
        Ok((damping != AnalysisDamping::default()).then_some(damping))
    }

    fn aggregate_bias(
        terminal: bool,
        coefficients: &std::collections::BTreeMap<&str, Real>,
    ) -> SpiceResult<bool> {
        Ok(
            match coefficients
                .get("pn_storage_bias_aggregate")
                .copied()
                .unwrap_or(0.)
            {
                0. => terminal,
                1. if !terminal => true,
                1. => {
                    return Err(SpiceError::circuit(
                        "aggregate storage bias conflicts with terminal bias",
                    ));
                }
                _ => {
                    return Err(SpiceError::circuit(
                        "aggregate storage bias selector must be 0 or 1",
                    ));
                }
            },
        )
    }

    fn winding_bias_resistance(
        kind: StorageKind,
        multiplicity: Real,
        series_resistance: Real,
        coefficients: &std::collections::BTreeMap<&str, Real>,
    ) -> SpiceResult<Option<[Real; 2]>> {
        let constant = coefficients.get("pn_bias_rseries").copied().unwrap_or(0.);
        let scale = coefficients
            .get("pn_bias_rseries_gmin")
            .copied()
            .unwrap_or(0.);
        if !constant.is_finite() || !scale.is_finite() {
            return Err(SpiceError::circuit("invalid winding bias resistance"));
        }
        Ok((kind == StorageKind::Inductor
            && multiplicity != 0.
            && series_resistance == 0.
            && (constant != 0. || scale != 0.))
            .then_some([constant, scale]))
    }

    fn initialization(
        kind: StorageKind,
        initial: Option<Real>,
        multiplicity: Real,
        series_resistance: Real,
        coefficients: &std::collections::BTreeMap<&str, Real>,
    ) -> SpiceResult<Option<PassiveInitialization>> {
        use super::passive_bias::PassiveBias;
        use crate::primitives::AnalysisKind;
        let mut constraints = Vec::new();
        let terminal = ["op", "dc", "ac", "noise", "tran"]
            .into_iter()
            .any(|phase| coefficients.contains_key(format!("pn_terminal_bias_{phase}").as_str()));
        let aggregate = Self::aggregate_bias(terminal, coefficients)?;
        let zero_series = coefficients.get("pn_terminal_bias_zero_series").copied();
        if zero_series.is_some() && !terminal {
            return Err(SpiceError::circuit(
                "pn_terminal_bias_zero_series requires a terminal bias equation",
            ));
        }
        let bias_addition = if series_resistance == 0. {
            zero_series.unwrap_or(0.)
        } else {
            0.
        };
        // Terminal bias uses aggregate physical coordinates. Ordinary
        // storage IC and local bias continue to use per-copy winding current.
        let initial = initial.map(|value| {
            if kind == StorageKind::Inductor && !aggregate {
                value * multiplicity
            } else {
                value
            }
        });
        let exact = match coefficients.get("pn_exact_ic").copied().unwrap_or(0.) {
            0. => false,
            1. => true,
            _ => {
                return Err(SpiceError::circuit(
                    "exact startup history selector must be 0 or 1",
                ));
            }
        };
        for (analysis, phase) in [
            (AnalysisKind::OperatingPoint, "op"),
            (AnalysisKind::DcSweep, "dc"),
            (AnalysisKind::Ac, "ac"),
            (AnalysisKind::Noise, "noise"),
            (AnalysisKind::Transient, "tran"),
        ] {
            let storage = coefficients.get(format!("pn_bias_{phase}").as_str());
            let external = coefficients.get(format!("pn_terminal_bias_{phase}").as_str());
            if terminal && storage.is_some() {
                return Err(SpiceError::circuit(
                    "cannot mix storage and terminal bias equations",
                ));
            }
            let Some(&g) = storage.or(external) else {
                continue;
            };
            let g = if external.is_some() {
                g + bias_addition
            } else {
                g
            };
            let target = initial.ok_or_else(|| {
                SpiceError::circuit("physical bias requires an explicit storage IC")
            })?;
            if !g.is_finite() {
                return Err(SpiceError::circuit("invalid physical bias conductance"));
            }
            let conductance = if aggregate { g } else { g * multiplicity };
            let bias = match kind {
                StorageKind::Capacitor => PassiveBias::Voltage {
                    voltage: target,
                    conductance: (g != 0.).then_some(conductance),
                },
                StorageKind::Inductor => PassiveBias::Current {
                    current: target,
                    conductance,
                },
            };
            if multiplicity != 0. {
                constraints.push((analysis, bias));
            }
        }
        let winding =
            Self::winding_bias_resistance(kind, multiplicity, series_resistance, coefficients)?;
        if initial.is_none() && constraints.is_empty() && !exact && winding.is_none() {
            return Ok(None);
        }
        let mut policy = PassiveInitialization::new(kind, initial, constraints)?;
        if let Some([constant, scale]) = winding {
            policy = policy.with_winding_bias_resistance(constant, scale)?;
        }
        if terminal {
            policy = policy.with_terminal_bias();
        }
        if exact {
            policy = policy.with_exact_history()?;
        }
        Ok(Some(policy))
    }

    pub(super) fn size(&self) -> ElaborationSize {
        match self {
            Self::Storage(Some(network)) => network.size(),
            Self::Storage(None) => ElaborationSize::default(),
            Self::Voltage(network) => network.size(),
        }
    }

    pub(super) fn build(
        &self,
        instance: &crate::netlist::ast::DeviceInstance,
        nodes: &mut NodeAppend<'_>,
    ) -> SpiceResult<Vec<Box<dyn Device>>> {
        if matches!(self, Self::Storage(None)) {
            return Err(SpiceError::circuit(
                "absent storage reached physical expansion",
            ));
        }
        let terminals = nodes.intern_array::<2>(&instance.nodes)?;
        let name = &instance.name;
        match self {
            Self::Storage(Some(network)) => network.build(
                nodes,
                &PassiveNetworkBinding {
                    primary: name.clone(),
                    terminal_probe: format!("v{name}#port"),
                },
                terminals,
            ),
            Self::Storage(None) => Err(SpiceError::circuit(
                "absent storage reached physical expansion",
            )),
            Self::Voltage(network) => network.build(
                nodes,
                &VoltageNetworkBinding {
                    excitation: name.clone(),
                    terminal_probe: format!("v{name}#port"),
                },
                terminals,
            ),
        }
    }
}

/// The output phase is not the enclosing bias analysis: the retained bias
/// plot of an AC run uses the steady reporting convention.
#[derive(Debug, Clone, Copy)]
pub(crate) enum ReportPhase {
    Steady,
    SmallSignal,
    Transient { startup: bool },
}

/// One affine current observation over the physical solution coordinates.
#[derive(Debug, Clone, Copy)]
pub(crate) struct AffineCurrent {
    row: Option<usize>,
    voltage_rows: [Option<usize>; 2],
    storage_rows: [Option<usize>; 2],
    conductance: Real,
    storage_conductance: Real,
}

impl AffineCurrent {
    fn evaluate(self, mut value: impl FnMut(usize) -> Complex) -> Complex {
        let mut current = self.row.map_or(Complex::ZERO, &mut value);
        for (rows, g) in [
            (self.voltage_rows, self.conductance),
            (self.storage_rows, self.storage_conductance),
        ] {
            if g != 0. {
                let [p, n] = rows.map(|row| row.map_or(Complex::ZERO, &mut value));
                current = current + (p - n) * Complex::real(g);
            }
        }
        current
    }
}

/// Bound output projection, independent of the solver's unknown layout.
#[derive(Debug, Clone, Copy)]
pub(crate) enum OutputProjection {
    /// An observation-only value with no physical MNA coordinate.
    Zero,
    /// Ordinary affine observation and optional transient-startup override.
    Current {
        ordinary: AffineCurrent,
        initial: Option<AffineCurrent>,
    },
}

impl OutputProjection {
    pub(crate) fn evaluate(
        self,
        scale: Option<Real>,
        value: impl FnMut(usize) -> Complex,
    ) -> Complex {
        match self {
            Self::Zero => Complex::ZERO,
            Self::Current { ordinary, initial } => if scale == Some(0.) {
                initial.unwrap_or(ordinary)
            } else {
                ordinary
            }
            .evaluate(value),
        }
    }
}

/// All phase-specific projections and the original physical device identity.
#[derive(Debug)]
pub(crate) struct BoundCurrentReport {
    pub(crate) original_device: usize,
    pub(crate) original: String,
    pub(crate) intrinsic: String,
    terminal_row: usize,
    primary_row: Option<usize>,
    voltage_rows: [Option<usize>; 2],
    storage_rows: [Option<usize>; 2],
    reporting: CurrentReporting,
}

impl BoundCurrentReport {
    pub(in crate::devices) fn new(
        spec: &CurrentReportSpec,
        original_device: usize,
        terminal_row: usize,
        primary_row: Option<usize>,
        voltage_rows: [Option<usize>; 2],
        storage_rows: [Option<usize>; 2],
    ) -> SpiceResult<Self> {
        let reporting = spec
            .reporting
            .ok_or_else(|| SpiceError::circuit("missing current reporting law"))?;
        if primary_row.is_none() && reporting.needs_primary() {
            return Err(SpiceError::circuit(
                "reported current has no primary branch",
            ));
        }
        Ok(Self {
            original_device,
            original: spec.original.clone(),
            intrinsic: format!("{}#intrinsic", spec.original),
            terminal_row,
            primary_row,
            voltage_rows,
            storage_rows,
            reporting,
        })
    }

    fn affine(&self, law: CurrentReportingLaw) -> SpiceResult<AffineCurrent> {
        let row = match law.reference {
            None => None,
            Some(CurrentReference::Terminal) => Some(self.terminal_row),
            Some(CurrentReference::Primary) => Some(
                self.primary_row
                    .ok_or_else(|| SpiceError::circuit("unbound primary current"))?,
            ),
        };
        Ok(AffineCurrent {
            row,
            voltage_rows: self.voltage_rows,
            storage_rows: self.storage_rows,
            conductance: law.voltage_conductance,
            storage_conductance: law.storage_voltage_conductance,
        })
    }

    pub(crate) fn law(&self, phase: ReportPhase) -> SpiceResult<OutputProjection> {
        let law = match phase {
            ReportPhase::Steady => self.reporting.steady,
            ReportPhase::SmallSignal => self.reporting.small_signal,
            ReportPhase::Transient { .. } => self.reporting.transient,
        };
        let initial = if matches!(phase, ReportPhase::Transient { startup: true }) {
            self.reporting
                .initial
                .map(|law| self.affine(law))
                .transpose()?
        } else {
            None
        };
        Ok(OutputProjection::Current {
            ordinary: self.affine(law)?,
            initial,
        })
    }
}
