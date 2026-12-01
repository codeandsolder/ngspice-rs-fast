//! Contextual input wrapper delegates effective values to existing R/C/L stamps.
use super::{PassiveKind, PassiveParameters, physics::StorageValues};
use crate::devices::models::{ModelContext, ResolvedModel};
use crate::devices::noise::{DeviceNoise, NoiseContext, NoiseSource};
use crate::devices::rlc::{
    QUANTITY, REACTIVE_STATE_COUNT, ReactiveLoad, assemble_capacitor_ac, assemble_conductance,
    assemble_inductor_ac, resistor_noise, stamp_conductance,
};
use crate::devices::{
    Capacitor, Device, InductanceValue, Inductor, LinearContext, Resistor, ResistorMetadata,
    ResistorNoise, ResistorOrigin, StampContext, StorageElement, StorageKind,
};
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use std::sync::Arc;

#[derive(Debug, Clone)]
struct ModelPassive {
    name: String,
    /// The model card's name, for C's `.noise` visiting order.
    model: Option<String>,
    // Programmatic literal resistors may carry an independent noise recipe.
    literal_noise: Option<Box<ResistorNoise>>,
    terminals: [NodeId; 2],
    parameters: Arc<PassiveParameters>,
    derived_damping: Option<Arc<crate::devices::passive_network::StorageDampingSpec>>,
    bias: Option<Box<crate::devices::passive_bias::PassiveInitialization>>,
}

impl ModelPassive {
    fn initial_condition(&self) -> Option<Real> {
        crate::devices::passive_bias::initial_value(
            self.bias.as_deref(),
            self.parameters.initial_condition(),
        )
    }
    fn storage_kind(&self) -> Option<StorageKind> {
        match self.parameters.kind {
            PassiveKind::Capacitor => Some(StorageKind::Capacitor),
            PassiveKind::Inductor => Some(StorageKind::Inductor),
            PassiveKind::Resistor => None,
        }
    }
    fn reactive_load(&self, value: Real) -> ReactiveLoad<'_> {
        ReactiveLoad {
            slot: 0,
            name: &self.name,
            terminals: self.terminals,
            value,
            initial: self.initial_condition(),
            bias: self.bias.as_deref(),
        }
    }
}
impl Device for ModelPassive {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        crate::devices::models::PreparationDependencies::THERMAL
    }

    fn bind_passive_initialization(
        &mut self,
        policy: crate::devices::passive_bias::PassiveInitialization,
    ) -> SpiceResult<()> {
        let kind = self.storage_kind().ok_or_else(|| {
            SpiceError::circuit("prepared initialization requires reactive storage")
        })?;
        crate::devices::passive_bias::bind(&mut self.bias, kind, policy)
    }

    fn passive_initialization(
        &self,
    ) -> Option<&crate::devices::passive_bias::PassiveInitialization> {
        self.bias.as_deref()
    }

    fn validate_dc_inputs(&self, context: &crate::devices::ModelContext) -> SpiceResult<()> {
        match self.parameters.kind {
            PassiveKind::Resistor => self
                .parameters
                .resistor_conductance(context, false)
                .map(|_| ()),
            PassiveKind::Capacitor | PassiveKind::Inductor => {
                self.parameters.effective_value(context).map(|_| ())
            }
        }
    }

    /// `ressetup.c`, `capsetup.c` or `indsetup.c` by family.
    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        let [positive, negative] = self.terminals;
        match self.parameters.kind {
            PassiveKind::Resistor | PassiveKind::Capacitor => {
                setup.conductance(positive, negative);
                if crate::devices::passive_bias::needs_branch(self.bias.as_deref()) {
                    setup.inductor(positive, negative, setup.branch(0)?);
                }
            }
            PassiveKind::Inductor => {
                let branch = setup.branch(0)?;
                setup.inductor(positive, negative, branch);
            }
        }
        Ok(true)
    }
    fn observation_parameter(
        &self,
        keyword: &str,
        context: &ModelContext,
    ) -> SpiceResult<Option<Real>> {
        let p = &self.parameters;
        Ok(match keyword {
            "r" | "resistance" if p.kind == PassiveKind::Resistor => Some(p.scaled_value(context)?),
            "g" | "conductance" if p.kind == PassiveKind::Resistor => {
                Some(p.resistor_conductance(context, false)?)
            }
            "c" | "cap" | "capacitance" if p.kind == PassiveKind::Capacitor => {
                Some(p.effective_value(context)?)
            }
            "l" | "inductance" if p.kind == PassiveKind::Inductor => {
                Some(if p.storage_polynomial.is_some() {
                    p.effective_value(context)?
                } else {
                    p.checked_scaled(context)?
                })
            }
            "m" => Some(p.multiplicity),
            "scale" => Some(p.scale),
            "temp" => Some(p.temperature.unwrap_or(context.temperature)),
            "tc1" => Some(p.coefficients.linear),
            "tc2" => Some(p.coefficients.quadratic),
            "dtemp" => Some(p.delta_temperature.unwrap_or(0.)),
            "ic" if p.kind != PassiveKind::Resistor => Some(p.initial_condition.unwrap_or(0.)),
            _ => p.instance_values.get(keyword).map(|v| v.value),
        })
    }
    fn parameter_geometry_scale(
        &self,
        key: crate::devices::sweep::ParameterKey,
    ) -> crate::devices::sweep::GeometryScale {
        use crate::devices::sweep::{GeometryScale, ParameterKey};
        if matches!(
            self.parameters.kind,
            PassiveKind::Resistor | PassiveKind::Capacitor
        ) && matches!(key, ParameterKey::Native("l" | "w"))
        {
            GeometryScale::Length
        } else {
            GeometryScale::Identity
        }
    }

    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        let keyword = super::instance_parameter(self.parameters.kind, keyword)?;
        if self.parameters.storage_polynomial.is_some()
            && ![
                self.parameters.kind.principal().name,
                "temp",
                "ic",
                "m",
                "scale",
            ]
            .contains(&keyword)
        {
            return None;
        }
        Some(keyword)
    }

    fn with_instance_parameter(
        &self,
        parameter: &str,
        value: Real,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        let mut replacement = self.clone();
        replacement.parameters = Arc::new(self.parameters.swept(parameter, value, context)?);
        if let Some(noise) = replacement.literal_noise.as_deref_mut() {
            match parameter {
                "temp" => noise.temperature = Some(value),
                "m" => noise.multiplicity = value,
                _ => {}
            }
        }
        Ok(Box::new(replacement))
    }

    /// Linear in `.disto`: C gives this device no distortion routine
    /// (`DEVdisto = NULL`, `res`/`cap`/`ind` `*init.c`), so it enters only through its
    /// small-signal matrix.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> crate::primitives::SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        self.parameters.family().designator()
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn branch_currents(&self) -> usize {
        usize::from(
            self.parameters.kind == PassiveKind::Inductor
                || crate::devices::passive_bias::needs_branch(self.bias.as_deref()),
        )
    }
    fn branch_quantity(&self, _branch: usize) -> crate::devices::BranchQuantity {
        if self.parameters.kind == PassiveKind::Capacitor {
            crate::devices::BranchQuantity::BiasCurrent
        } else {
            crate::devices::BranchQuantity::Current
        }
    }
    fn expression_current_branch(&self) -> Option<usize> {
        (self.parameters.kind == PassiveKind::Inductor).then_some(0)
    }
    fn state_count(&self) -> usize {
        match self.parameters.kind {
            PassiveKind::Capacitor | PassiveKind::Inductor => REACTIVE_STATE_COUNT,
            PassiveKind::Resistor => 0,
        }
    }
    /// The scalar capacitor/inductor's charge/flux slot (`captrunc.c`,
    /// `indtrunc.c`): the state layout is the delegated scalar device's.
    fn truncation_slot(&self) -> Option<usize> {
        self.storage_kind().map(|_| QUANTITY)
    }
    /// The effective (temperature/TC/scale/`m`-adjusted) value and the
    /// instance `ic=`, so `uic` seeds model-backed C/L exactly as literal ones.
    fn storage_element(&self, context: &ModelContext) -> Option<SpiceResult<StorageElement>> {
        let kind = self.storage_kind()?;
        Some(
            self.parameters
                .effective_value(context)
                .map(|value| StorageElement {
                    kind,
                    value,
                    initial: self.initial_condition(),
                }),
        )
    }
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let model = ModelContext::new(context.temperature, context.nominal_temperature);
        match self.parameters.kind {
            PassiveKind::Resistor => stamp_conductance(
                self.terminals,
                self.parameters.resistor_conductance(&model, false)?,
                context,
            ),
            PassiveKind::Capacitor => self
                .reactive_load(self.parameters.effective_value(&model)?)
                .stamp_capacitor(context),
            PassiveKind::Inductor => self
                .reactive_load(self.parameters.effective_value(&model)?)
                .stamp_inductor(context),
        }
    }

    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        match self.parameters.kind {
            PassiveKind::Resistor => assemble_conductance(
                self.terminals,
                self.parameters
                    .resistor_conductance(context.model_context, false)?,
                context,
            ),
            PassiveKind::Capacitor => self
                .reactive_load(self.parameters.effective_value(context.model_context)?)
                .assemble_capacitor(context),
            PassiveKind::Inductor => self
                .reactive_load(self.parameters.effective_value(context.model_context)?)
                .assemble_inductor(context),
        }
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        _bias: &crate::maths::Vector,
    ) -> SpiceResult<()> {
        let p = &self.parameters;
        match p.kind {
            PassiveKind::Resistor => assemble_conductance(
                self.terminals,
                p.resistor_conductance(context.model_context, true)?,
                context,
            ),
            PassiveKind::Capacitor => {
                let value = p.checked_scaled(context.model_context)?;
                context.system.has_initial_conditions |= self.initial_condition().is_some();
                if let Some(bias) = &self.bias {
                    bias.release_capacitor(context)?;
                }
                assemble_capacitor_ac(self.terminals, value, p.multiplicity, context)
            }
            PassiveKind::Inductor => {
                let value = p.checked_scaled(context.model_context)?;
                context.system.has_initial_conditions |= self.initial_condition().is_some();
                assemble_inductor_ac(self.terminals, value, p.multiplicity, context)
            }
        }
    }
    /// `resnoise.c` for a resistor (including geometry, multiplier and temp);
    /// C and L have no noise generators. Validate the effective value in
    /// every family, as for stamps and linear assembly.
    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        self.parameters.effective_value(context.model_context)?;
        if self.parameters.kind == PassiveKind::Resistor {
            let conductance = self
                .parameters
                .resistor_conductance(context.model_context, false)?;
            let temperature = self
                .parameters
                .temperature_point(context.model_context)?
                .effective();
            let model = self.model.as_deref().or_else(|| {
                self.literal_noise
                    .as_deref()
                    .and_then(|noise| noise.model.as_deref())
            });
            let mut evaluate = |noise: &ResistorNoise| {
                resistor_noise(
                    self.terminals,
                    conductance,
                    noise,
                    model,
                    context,
                    if self.literal_noise.is_some()
                        && self.parameters.temperature.is_none()
                        && self.parameters.delta_temperature.is_none()
                    {
                        None
                    } else {
                        Some(temperature)
                    },
                    sources,
                )
            };
            match self.literal_noise.as_deref() {
                Some(noise) => evaluate(noise),
                None => evaluate(&self.parameters.resistor_noise_parameters()),
            }
        } else {
            Ok(DeviceNoise::Noiseless)
        }
    }
    fn inductance(&self, context: &ModelContext) -> Option<SpiceResult<InductanceValue>> {
        (self.parameters.kind == PassiveKind::Inductor).then(|| {
            Ok(InductanceValue {
                effective: self.parameters.effective_value(context)?,
                coupling_base: self.parameters.coupling_value(context)?,
                initial: self.initial_condition().unwrap_or(0.),
                exact_startup: self.exact_startup_storage(),
            })
        })
    }
    fn resistor_metadata(&self) -> Option<ResistorMetadata> {
        (self.parameters.kind == PassiveKind::Resistor).then(|| ResistorMetadata {
            origin: if self.model.is_some() {
                ResistorOrigin::ModelBacked
            } else {
                ResistorOrigin::Literal
            },
            supplied: self.parameters.nominal_value(),
            multiplicity: self.parameters.multiplicity(),
        })
    }
    fn resistor_effective(&self, supplied: Real, context: &ModelContext) -> SpiceResult<Real> {
        if self.parameters.kind != PassiveKind::Resistor {
            return Err(SpiceError::circuit(format!(
                "{} is not a resistor",
                self.name
            )));
        }
        self.parameters
            .effective_value_with_nominal(supplied, context)
    }

    /// `.sens`: C's passive records from the card's model and instance
    /// setters ([`crate::devices::sensitivity`]).
    fn sensitivity(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        use crate::devices::sensitivity::{
            PassiveInputs, ReactiveKind, ReactiveSensitivity, ResistorSensitivity,
        };
        let inputs = PassiveInputs::Validated {
            name: self.model.as_deref(),
            model: self.parameters.model_values(),
            instance: self.parameters.instance_values(),
        };
        match self.parameters.kind {
            PassiveKind::Resistor => Ok(Box::new(ResistorSensitivity::new(
                &self.name,
                self.terminals,
                inputs,
                context,
            ))),
            kind @ (PassiveKind::Capacitor | PassiveKind::Inductor) => {
                let kind = if kind == PassiveKind::Capacitor {
                    ReactiveKind::Capacitor
                } else {
                    ReactiveKind::Inductor
                };
                Ok(Box::new(
                    ReactiveSensitivity::new(
                        kind,
                        &self.name,
                        self.terminals,
                        inputs,
                        context,
                        crate::devices::passive_bias::needs_branch(self.bias.as_deref()),
                    )
                    .with_storage_polynomial(
                        self.parameters.storage_polynomial.as_ref(),
                        self.parameters.nominal_temperature,
                        self.parameters.nominal_coupling,
                        self.derived_damping.as_ref(),
                    ),
                ))
            }
        }
    }

    /// Pole-zero load: C `respzld.c`, `cappzld.c`, `indpzld.c` equals the AC load with `s` for `j omega`.
    fn assemble_pole_zero(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> crate::primitives::SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }
}

pub(in crate::devices) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let parameters = model.passive_parameters(instance, context.geometry_scale)?;
    bind(
        instance,
        nodes,
        parameters,
        Some(model.card().name.clone()),
        context,
    )
}

pub(in crate::devices) fn instantiate_without_model(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    kind: PassiveKind,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let parameters = PassiveParameters::without_model(kind, instance, context.geometry_scale)?;
    bind(instance, nodes, parameters, None, context)
}

fn bind(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    parameters: PassiveParameters,
    model: Option<String>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    parameters.validate_effective(context)?;
    let terminals = nodes.intern_array(&instance.nodes)?;
    // Only the primary-only model-less card can discard the validated recipe:
    // no written contextual or initial-condition setters, and default noise.
    if model.is_none()
        && instance
            .parameters
            .iter()
            .all(|p| p.name == parameters.kind.principal().name)
    {
        let value = parameters.nominal_value();
        return match parameters.kind {
            PassiveKind::Resistor => Resistor::new(&instance.name, terminals, value)
                .map(|d| Box::new(d) as Box<dyn Device>),
            PassiveKind::Capacitor => Capacitor::new(&instance.name, terminals, value, None)
                .map(|d| Box::new(d) as Box<dyn Device>),
            PassiveKind::Inductor => Inductor::new(&instance.name, terminals, value, None)
                .map(|d| Box::new(d) as Box<dyn Device>),
        };
    }
    Ok(Box::new(ModelPassive {
        name: instance.name.clone(),
        model,
        literal_noise: None,
        bias: None,
        terminals,
        parameters: Arc::new(parameters),
        derived_damping: None,
    }))
}

/// Build the main element of a physical network. Its aggregate nominal
/// value has already been scaled by the network's copy multiplicity.
pub(in crate::devices) fn contextual_storage(
    name: String,
    terminals: [NodeId; 2],
    parameters: Arc<PassiveParameters>,
    derived_damping: Option<Arc<crate::devices::passive_network::StorageDampingSpec>>,
) -> Box<dyn Device> {
    Box::new(ModelPassive {
        name,
        model: None,
        literal_noise: None,
        terminals,
        parameters,
        derived_damping,
        bias: None,
    })
}

/// Identify a topology-preserving native aggregate-primary edit.
///
/// Source occurrence setters may also change parasitics or copy count and
/// therefore still require source re-elaboration.
pub(in crate::devices) fn contextual_primary_parameter(device: &dyn Device, keyword: &str) -> bool {
    (device as &dyn std::any::Any)
        .downcast_ref::<ModelPassive>()
        .is_some_and(|passive| {
            passive.parameters.storage_polynomial.is_some()
                && passive.instance_parameter(keyword).is_some_and(|key| {
                    key == passive.parameters.kind.principal().name || key == "scale"
                })
        })
}

/// Read the primary's actual storage after its candidate setters have run.
pub(in crate::devices) fn contextual_storage_values(
    device: &dyn Device,
    context: &ModelContext,
) -> SpiceResult<StorageValues> {
    let primary = (device as &dyn std::any::Any)
        .downcast_ref::<ModelPassive>()
        .ok_or_else(|| SpiceError::circuit("invalid bound primary storage device"))?;
    primary.parameters.storage_values(context)
}

/// Per-point literal R/C/L replacement, retaining temperature and multiplier setters.
pub(in crate::devices) fn swept_literal(
    name: &str,
    terminals: [NodeId; 2],
    kind: PassiveKind,
    value: Real,
    ic: Option<Real>,
    change: (&str, Real),
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    Ok(Box::new(ModelPassive {
        name: name.to_owned(),
        model: None,
        literal_noise: None,
        bias: None,
        terminals,
        derived_damping: None,
        parameters: Arc::new(
            PassiveParameters::literal(kind, value, ic)?.swept(change.0, change.1, context)?,
        ),
    }))
}

/// A literal resistor can acquire contextual setters in a sweep without
/// losing the noise description of the original device.
pub(in crate::devices) fn swept_resistor(
    resistor: &Resistor,
    change: (&str, Real),
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let [positive, negative] = resistor.terminals() else {
        return Err(SpiceError::circuit("invalid resistor terminals"));
    };
    let mut noise = resistor.noise_parameters().clone();
    match change.0 {
        "temp" => noise.temperature = Some(change.1),
        "m" => noise.multiplicity = change.1,
        _ => {}
    }
    Ok(Box::new(ModelPassive {
        name: resistor.name().to_owned(),
        model: None,
        literal_noise: Some(Box::new(noise)),
        bias: None,
        terminals: [*positive, *negative],
        derived_damping: None,
        parameters: Arc::new(
            PassiveParameters::literal(PassiveKind::Resistor, resistor.resistance(), None)?
                .swept(change.0, change.1, context)?,
        ),
    }))
}
