//! Binding the native source setters to the accepted physical producer.
//!
//! The solver owns source locations, model selection, geometry scaling and
//! native iteration/history policy. The producer owns model defaults,
//! temperature, geometry checks and the constitutive equations. Raw model
//! reals must cross this boundary before the producer's setter conversions;
//! occurrence reals are already in SI geometry units.

use std::sync::Arc;

use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v33::{self, ModelDefaults, ModelSetup},
};
use model_kernel_api::Artifact;
use model_kernel_bsim::bsim3v33::{Bsim3V33Kernel, ChargeRequirement, artifact};

use super::{DEVICE, Inputs, ModelParameters, Value};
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
    }
}

/// Bind raw model-card input, after the solver's source validation but
/// before producer-owned TNOM and concentration conversions. The validated
/// setter sequence includes duplicates and aliases in source order.
pub(super) fn model_inputs(
    model: &ResolvedModel<'_>,
    validated: &Inputs,
) -> SpiceResult<BoundParameters> {
    let mut source = model.card().parameters.iter().filter(|assignment| {
        !assignment.name.eq_ignore_ascii_case("level")
            && DEVICE.model.get(&assignment.name).is_some()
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
    BoundParameters::bind(ModelVariant::Bsim3V33, ParameterScope::Model, values)
        .map_err(|error| SpiceError::parse(model.card().location.clone(), error.to_string()))
}

/// Instance geometry and IC expansion were applied in source order by the
/// solver. Do not apply SCALE or expand IC a second time in the producer.
fn occurrence_inputs(validated: &Inputs, location: &SourceLoc) -> SpiceResult<BoundParameters> {
    BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Instance,
        validated
            .applied()
            .iter()
            .map(|applied| (applied.parameter.name, parameter_value(&applied.value))),
    )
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
#[derive(Debug)]
pub struct PhysicalModel<'a> {
    source: &'a ModelParameters,
    setup: ModelSetup,
    scale: Real,
    gmin: Real,
}

impl<'a> PhysicalModel<'a> {
    pub(super) fn new(source: &'a ModelParameters, context: &ModelContext) -> SpiceResult<Self> {
        context.validate(&source.location)?;
        let polarity = if source.polarity > 0 {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let defaults = ModelDefaults::prepare(
            &source.producer_model,
            polarity,
            context.nominal_temperature + 273.15,
        )
        .map_err(|error| physical_error(&error, &source.location))?;
        let setup = ModelSetup::new(defaults, context.temperature + 273.15)
            .map_err(|error| physical_error(&error, &source.location))?;
        Ok(Self {
            source,
            setup,
            scale: context.geometry_scale,
            gmin: context.gmin,
        })
    }

    /// Compile one immutable native quasi-static occurrence in source order.
    /// A failed occurrence does not advance the producer's model-check state.
    /// The caller supplies the identity of this physical artifact.
    ///
    /// # Errors
    /// Unsupported physical mode, invalid source geometry, or producer error.
    pub fn compile_occurrence(
        &mut self,
        instance: &DeviceInstance,
        fingerprint: [u8; 16],
    ) -> SpiceResult<Arc<Artifact<Bsim3V33Kernel>>> {
        let inputs = self.source.instance_parameters(instance, self.scale)?;
        let bound = occurrence_inputs(&inputs, &instance.location)?;
        artifact(
            &mut self.setup,
            &bound,
            self.gmin,
            fingerprint,
            ChargeRequirement::StaticAllowed,
        )
        .map_err(|error| SpiceError::parse(instance.location.clone(), error.to_string()))
    }
}

#[cfg(test)]
mod tests;
