//! Binding the native source setters to the accepted physical producer.
//!
//! The solver owns source locations, model selection, geometry scaling and
//! native iteration/history policy. The producer owns model defaults,
//! temperature, geometry checks and the constitutive equations. Raw model
//! reals must cross this boundary before the producer's setter conversions;
//! occurrence reals are already in SI geometry units.

use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue,
    bsim3v32::OccurrenceState,
    bsim3v33::{self, InstanceSetup, ModelSetup, PreparedInstance},
};
use model_kernel_bsim::bsim3v33::{
    ChargeRequirement, CompileError, Compiled, artifact, artifact_v32,
};

use super::{Inputs, ModelParameters, NativeFamily, Value};
use crate::devices::models::{ModelContext, ResolvedModel};
use crate::devices::schema::finite_literal;
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{Real, SourceLoc, SpiceError, SpiceResult};

fn parameter_value(value: &Value) -> ParameterValue {
    match value {
        Value::Real(value) => ParameterValue::Real(*value),
        Value::Integer(value) => ParameterValue::Integer(*value),
        Value::Flag(value) => ParameterValue::Flag(*value),
        Value::String(value) => ParameterValue::Text(value.clone()),
        Value::InitialConditions(values) => ParameterValue::RealVector(values.clone()),
    }
}

/// Bind raw model-card input, after the solver's source validation but
/// before producer-owned TNOM and concentration conversions. The validated
/// setter sequence includes duplicates and aliases in source order.
pub(super) fn model_inputs(
    model: &ResolvedModel<'_>,
    validated: &Inputs,
    family: NativeFamily,
) -> SpiceResult<BoundParameters> {
    let mut source = model.card().parameters.iter().filter(|assignment| {
        !assignment.name.eq_ignore_ascii_case("level")
            && family.device().model.get(&assignment.name).is_some()
    });
    let mut values = Vec::with_capacity(validated.applied().len());
    for applied in validated.applied() {
        let original = source
            .next()
            .filter(|assignment| assignment.name.eq_ignore_ascii_case(applied.parameter.name))
            .ok_or_else(|| {
                SpiceError::parse(
                    applied.location.clone(),
                    "BSIM3 source and validated model setter order differ",
                )
            })?;
        let value = match applied.value {
            Value::Real(_) => ParameterValue::Real(finite_literal(original)?),
            _ => parameter_value(&applied.value),
        };
        values.push((applied.parameter.name, value));
    }
    if let Some(unbound) = source.next() {
        return Err(SpiceError::parse(
            unbound.location.clone(),
            "unbound BSIM3 model setter",
        ));
    }
    BoundParameters::bind(family.variant(), ParameterScope::Model, values)
        .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
}

/// Instance geometry and IC expansion were applied in source order by the
/// solver. Do not apply SCALE or expand IC a second time in the producer.
fn occurrence_inputs(
    validated: &Inputs,
    location: &SourceLoc,
    variant: ModelVariant,
) -> SpiceResult<BoundParameters> {
    let mut values: Vec<_> = validated
        .applied()
        .iter()
        .filter(|applied| !matches!(applied.value, Value::InitialConditions(_)))
        .map(|applied| (applied.parameter.name, parameter_value(&applied.value)))
        .collect();
    if variant == ModelVariant::Bsim3V32 {
        let initial = validated.initial_conditions();
        if initial[0].is_some() {
            values.push((
                "ic",
                ParameterValue::RealVector(initial.into_iter().map_while(|value| value).collect()),
            ));
        }
    }
    BoundParameters::bind(variant, ParameterScope::Instance, values)
        .map_err(|error| SpiceError::parse(location.clone(), error.to_string()))
}

pub(super) fn physical_error(error: &bsim3v33::Error, location: &SourceLoc) -> SpiceError {
    match error {
        bsim3v33::Error::Unsupported { message, reference } => {
            SpiceError::not_yet_ported(format!("{location}: {message}"), *reference)
        }
        bsim3v33::Error::Numerical { context, message } => SpiceError::Numerical {
            context: format!("{location}: {context}"),
            message: message.clone(),
        },
        _ => SpiceError::parse(location.clone(), error.to_string()),
    }
}

/// Source-ordered, model-local producer preparation. Keep one value for the
/// model's occurrence sequence; no mutable check state enters the immutable
/// declaration cache or an already compiled artifact.
#[derive(Debug, Clone)]
pub struct PhysicalModel {
    source: ModelParameters,
    setup: ModelSetup,
    scale: Real,
    gmin: Real,
}

impl PhysicalModel {
    pub(super) fn new(source: &ModelParameters, context: &ModelContext) -> SpiceResult<Self> {
        let defaults = source.model_defaults(context)?;
        let setup = ModelSetup::new(defaults, context.temperature + 273.15)
            .map_err(|error| physical_error(&error, &source.location))?;
        Ok(Self {
            source: source.clone(),
            setup,
            scale: context.geometry_scale,
            gmin: context.gmin,
        })
    }

    /// Compile one immutable native occurrence in source order.
    /// A failed occurrence does not advance the producer's model-check state.
    /// The caller supplies the identity of this physical artifact.
    ///
    /// # Errors
    /// Unsupported physical mode, invalid source geometry, or producer error.
    pub fn compile_occurrence(
        &mut self,
        instance: &DeviceInstance,
        fingerprint: [u8; 16],
    ) -> SpiceResult<Compiled> {
        let inputs = self.source.instance_parameters(instance, self.scale)?;
        self.compile_validated(&inputs, &instance.location, fingerprint)
    }

    pub(super) fn stage_occurrence(
        &self,
        inputs: &Inputs,
        location: &SourceLoc,
    ) -> SpiceResult<Option<OccurrenceState>> {
        if self.source.selected != NativeFamily::V32 {
            return Ok(None);
        }
        let bound = occurrence_inputs(inputs, location, self.source.selected.variant())?;
        OccurrenceState::from_bound(bound)
            .and_then(|state| state.next_setup(self.setup.defaults()))
            .map(Some)
            .map_err(|error| SpiceError::parse(location.clone(), error.to_string()))
    }

    pub(super) fn next_setup(&self, occurrence: &OccurrenceState) -> SpiceResult<OccurrenceState> {
        occurrence
            .next_setup(self.setup.defaults())
            .map_err(|error| SpiceError::parse(self.source.location.clone(), error.to_string()))
    }

    pub(super) fn stage_temperature(&self, context: &ModelContext) -> SpiceResult<Self> {
        let mut result = self.clone();
        result.setup = self
            .setup
            .at_temperature(context.temperature + 273.15)
            .map_err(|error| physical_error(&error, &self.source.location))?;
        result.gmin = context.gmin;
        Ok(result)
    }

    pub(super) fn stage_model_setup(&self, context: &ModelContext) -> SpiceResult<Self> {
        let mut result = self.clone();
        result.setup = self
            .setup
            .next_v32_setup(
                self.source.model_defaults(context)?,
                context.temperature + 273.15,
            )
            .map_err(|error| physical_error(&error, &self.source.location))?;
        result.gmin = context.gmin;
        Ok(result)
    }

    pub(super) fn reset_model(&self, context: &ModelContext) -> SpiceResult<Self> {
        Self::new(&self.source, context)
    }

    pub(super) fn reported_length(&self, occurrence: &OccurrenceState) -> SpiceResult<Real> {
        let factor = self
            .setup
            .defaults()
            .get("lmlt")
            .ok_or_else(|| SpiceError::circuit("missing native BSIM3 LMLT default"))?;
        Ok(occurrence.length() * factor)
    }

    pub(super) fn compile_validated(
        &mut self,
        inputs: &Inputs,
        location: &SourceLoc,
        fingerprint: [u8; 16],
    ) -> SpiceResult<Compiled> {
        let occurrence = self.stage_occurrence(inputs, location)?;
        self.compile_staged(inputs, location, fingerprint, occurrence.as_ref())
    }

    pub(super) fn compile_staged(
        &mut self,
        inputs: &Inputs,
        location: &SourceLoc,
        fingerprint: [u8; 16],
        occurrence: Option<&OccurrenceState>,
    ) -> SpiceResult<Compiled> {
        let bound = occurrence_inputs(inputs, location, self.source.selected.variant())?;
        let mut compile = |requirement| {
            if let Some(state) = occurrence {
                artifact_v32(&mut self.setup, state, self.gmin, fingerprint, requirement)
            } else {
                artifact(&mut self.setup, &bound, self.gmin, fingerprint, requirement)
            }
        };
        compile(ChargeRequirement::Dynamic)
            .or_else(|error| match error {
                CompileError::Physical(bsim3v33::Error::Unsupported { .. }) => {
                    compile(ChargeRequirement::StaticAllowed)
                }
                other => Err(other),
            })
            .map_err(|error| match error {
                CompileError::Physical(error) => physical_error(&error, location),
                CompileError::Interface(error) => {
                    SpiceError::parse(location.clone(), error.to_string())
                }
            })
    }

    /// Prepare a source occurrence without allocating solver nodes.
    /// # Errors
    /// Invalid source parameters or physical setup.
    pub fn prepare_occurrence(
        &mut self,
        instance: &DeviceInstance,
    ) -> SpiceResult<PreparedInstance> {
        let inputs = self.source.instance_parameters(instance, self.scale)?;
        let bound = occurrence_inputs(&inputs, &instance.location, self.source.selected.variant())?;
        let prepared = if self.source.selected == NativeFamily::V32 {
            let state = OccurrenceState::from_bound(bound)
                .and_then(|state| state.next_setup(self.setup.defaults()))
                .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))?;
            self.setup.prepare_v32_instance(&state)
        } else {
            self.setup.prepare_instance(&bound)
        };
        prepared.map_err(|error| physical_error(&error, &instance.location))
    }

    pub(super) fn setup_occurrence(
        &mut self,
        instance: &DeviceInstance,
    ) -> SpiceResult<InstanceSetup> {
        let mut result = self.prepare_occurrence(instance)?.setup().clone();
        let mut warnings = self.setup.temperature().warnings.clone();
        warnings.append(&mut result.warnings);
        result.warnings = warnings;
        Ok(result)
    }
}

#[cfg(test)]
mod tests;
