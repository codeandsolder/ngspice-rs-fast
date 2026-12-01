//! Analysis-bound physical conductance, using the native nodal kernels.
use crate::devices::{
    AnalysisMode, Device, LinearContext, ModelContext, ResistorNoise, StampContext,
    distortion::{DeviceDistortion, DistortionContext},
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    rlc::{assemble_conductance, resistor_noise, stamp_conductance},
    setup::MatrixSetup,
};
use crate::devices::{
    passive::{PassiveParameters, physics::StorageValues},
    passive_bias::PassiveInitialization,
};
use crate::maths::Vector;
use crate::primitives::{AnalysisKind, NodeId, Real, SpiceError, SpiceResult};
use std::sync::Arc;

/// Affine physical conductance in the configured junction minimum conductance.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct ConductanceLaw {
    /// Constant physical conductance in siemens.
    pub constant: Real,
    /// Coefficient multiplying the analysis's configured gmin.
    pub gmin_scale: Real,
}

impl ConductanceLaw {
    fn scaled(self, m: Real) -> SpiceResult<Self> {
        let scaled = Self {
            constant: self.constant * m,
            gmin_scale: self.gmin_scale * m,
        };
        if [
            self.constant,
            self.gmin_scale,
            scaled.constant,
            scaled.gmin_scale,
        ]
        .into_iter()
        .any(|g| !g.is_finite())
            || (self.constant != 0. && scaled.constant == 0.)
            || (self.gmin_scale != 0. && scaled.gmin_scale == 0.)
        {
            return Err(SpiceError::circuit("invalid scaled damping conductance"));
        }
        Ok(scaled)
    }

    fn evaluate(self, gmin: Real) -> SpiceResult<Real> {
        let conductance = self.gmin_scale.mul_add(gmin, self.constant);
        if !conductance.is_finite() {
            return Err(SpiceError::circuit(
                "invalid contextual damping conductance",
            ));
        }
        Ok(conductance)
    }
}

/// Physical damping policies for equilibrium, frequency and time-domain loads.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct AnalysisDamping {
    /// Standalone DC and OP conductance.
    pub steady: ConductanceLaw,
    /// Small-signal conductance, including the corresponding bias.
    pub small_signal: ConductanceLaw,
    /// Independent noise-analysis conductance, including its operating point.
    pub noise: Option<ConductanceLaw>,
    /// Transient conductance, including startup.
    pub transient: ConductanceLaw,
    /// Whether this is a physical thermal generator rather than noiseless
    /// numerical damping.
    pub noisy: bool,
}

impl AnalysisDamping {
    pub(super) fn scaled(self, m: Real) -> SpiceResult<Self> {
        Ok(Self {
            steady: self.steady.scaled(m)?,
            small_signal: self.small_signal.scaled(m)?,
            noise: self.noise.map(|law| law.scaled(m)).transpose()?,
            transient: self.transient.scaled(m)?,
            noisy: self.noisy,
        })
    }

    const fn small_signal_for(self, analysis: Option<AnalysisKind>) -> ConductanceLaw {
        match (analysis, self.noise) {
            (Some(AnalysisKind::Noise), Some(law)) => law,
            _ => self.small_signal,
        }
    }

    const fn law(self, analysis: Option<AnalysisKind>) -> ConductanceLaw {
        match analysis {
            Some(
                AnalysisKind::Transient | AnalysisKind::PeriodicSteadyState | AnalysisKind::Fourier,
            ) => self.transient,
            Some(
                AnalysisKind::Ac
                | AnalysisKind::Noise
                | AnalysisKind::Distortion
                | AnalysisKind::PoleZero
                | AnalysisKind::SParameter
                | AnalysisKind::HarmonicBalance,
            ) => self.small_signal_for(analysis),
            _ => self.steady,
        }
    }

    const fn stamp_law(self, mode: AnalysisMode, analysis: Option<AnalysisKind>) -> ConductanceLaw {
        match mode {
            AnalysisMode::Instantaneous { .. } | AnalysisMode::Transient { .. } => self.transient,
            AnalysisMode::Ac { .. } => self.small_signal_for(analysis),
            _ => self.law(analysis),
        }
    }
}

/// Two independent source-neutral positive-storage conductance laws.
/// Coefficients multiply aggregate effective storage, or divide by positive
/// aggregate nominal storage. Neither receives another copy multiplier.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub(super) struct StorageDampingLaw {
    effective: AnalysisDamping,
    nominal_inverse: AnalysisDamping,
}

impl StorageDampingLaw {
    pub(super) fn parse(values: &std::collections::BTreeMap<&str, Real>) -> Option<Self> {
        let law = |basis: &str| {
            let coefficient = |phase: &str| ConductanceLaw {
                constant: values
                    .get(format!("pn_gterminal_{basis}_{phase}").as_str())
                    .copied()
                    .unwrap_or(0.),
                gmin_scale: 0.,
            };
            AnalysisDamping {
                steady: coefficient("dc"),
                small_signal: coefficient("ac"),
                noise: values
                    .contains_key(format!("pn_gterminal_{basis}_noise").as_str())
                    .then(|| coefficient("noise")),
                transient: coefficient("tran"),
                noisy: false,
            }
        };
        let result = Self {
            effective: law("positive_storage"),
            nominal_inverse: law("positive_nominal_inverse"),
        };
        (result != Self::default()).then_some(result)
    }

    fn evaluate(
        self,
        phase: impl Fn(AnalysisDamping) -> ConductanceLaw,
        gmin: Real,
        values: StorageValues,
    ) -> SpiceResult<Real> {
        let direct = phase(self.effective).evaluate(gmin)? * values.effective.max(0.);
        let inverse_coefficient = phase(self.nominal_inverse).evaluate(gmin)?;
        let inverse = if inverse_coefficient == 0. || values.nominal < 0. {
            0.
        } else if values.nominal == 0. {
            return Err(SpiceError::circuit(
                "inverse nominal storage conductance requires nonzero nominal storage",
            ));
        } else {
            inverse_coefficient / values.nominal
        };
        let conductance = direct + inverse;
        if !conductance.is_finite() {
            return Err(SpiceError::circuit("nonfinite storage-derived conductance"));
        }
        Ok(conductance)
    }
}

/// Physical coordinates and immutable law shared by the shunt and its
/// primary's sensitivity replay. No separate storage approximation.
#[derive(Debug, Clone)]
pub(in crate::devices) struct StorageDampingSpec {
    pub(super) terminals: [NodeId; 2],
    pub(super) law: StorageDampingLaw,
    pub(super) excluded_bias: Option<Arc<PassiveInitialization>>,
}

impl StorageDampingSpec {
    pub(in crate::devices) const fn terminals(&self) -> [NodeId; 2] {
        self.terminals
    }

    pub(in crate::devices) fn stamp(
        &self,
        context: &mut StampContext<'_>,
        values: StorageValues,
    ) -> SpiceResult<()> {
        let g = if self
            .excluded_bias
            .as_ref()
            .is_some_and(|policy| policy.active(context).is_some())
        {
            0.
        } else {
            self.law.evaluate(
                |law| law.stamp_law(context.mode, context.analysis_kind),
                context.configured_gmin,
                values,
            )?
        };
        stamp_conductance(self.terminals, g, context)
    }

    pub(in crate::devices) fn assemble(
        &self,
        context: &mut LinearContext<'_>,
        values: StorageValues,
        small_signal: bool,
    ) -> SpiceResult<()> {
        let g = self.law.evaluate(
            |law| {
                if small_signal {
                    law.small_signal_for(context.model_context.analysis_kind)
                } else {
                    law.law(context.model_context.analysis_kind)
                }
            },
            context.model_context.configured_gmin,
            values,
        )?;
        assemble_conductance(self.terminals, g, context)
    }
}

#[derive(Debug, Clone)]
pub(super) struct DerivedStorage {
    primary: String,
    recipe: Arc<PassiveParameters>,
    spec: Arc<StorageDampingSpec>,
    prepared: Option<StorageValues>,
}

impl DerivedStorage {
    fn values(&self, context: &ModelContext) -> SpiceResult<StorageValues> {
        self.prepared
            .map_or_else(|| self.recipe.storage_values(context), Ok)
    }
}

#[derive(Debug, Clone)]
pub(in crate::devices) struct DampingShunt {
    pub(super) name: String,
    pub(super) terminals: [NodeId; 2],
    pub(super) damping: AnalysisDamping,
    pub(super) noise: ResistorNoise,
    pub(super) excluded_bias: Option<Arc<PassiveInitialization>>,
    pub(super) derived: Option<DerivedStorage>,
}

impl DampingShunt {
    pub(in crate::devices) const fn new(
        name: String,
        terminals: [NodeId; 2],
        damping: AnalysisDamping,
        noise: ResistorNoise,
        excluded_bias: Option<Arc<PassiveInitialization>>,
    ) -> Self {
        Self {
            name,
            terminals,
            damping,
            noise,
            excluded_bias,
            derived: None,
        }
    }

    pub(super) fn derived(
        name: String,
        primary: String,
        recipe: Arc<PassiveParameters>,
        spec: Arc<StorageDampingSpec>,
    ) -> Self {
        Self {
            name,
            terminals: spec.terminals,
            damping: AnalysisDamping::default(),
            noise: ResistorNoise {
                noisy: false,
                ..Default::default()
            },
            excluded_bias: None,
            derived: Some(DerivedStorage {
                primary,
                recipe,
                spec,
                prepared: None,
            }),
        }
    }

    pub(in crate::devices) fn primary_name(&self) -> Option<&str> {
        self.derived
            .as_ref()
            .map(|derived| derived.primary.as_str())
    }

    pub(in crate::devices) fn bind_storage(
        &self,
        primary: &dyn Device,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        let mut shunt = self.clone();
        let derived = shunt
            .derived
            .as_mut()
            .ok_or_else(|| SpiceError::circuit("missing derived storage conductance"))?;
        derived.prepared = Some(crate::devices::passive::contextual_storage_values(
            primary, context,
        )?);
        Ok(Box::new(shunt))
    }

    fn conductance(
        &self,
        phase: impl Fn(AnalysisDamping) -> ConductanceLaw,
        context: &ModelContext,
    ) -> SpiceResult<Real> {
        if let Some(derived) = &self.derived {
            derived
                .spec
                .law
                .evaluate(phase, context.configured_gmin, derived.values(context)?)
        } else {
            phase(self.damping).evaluate(context.configured_gmin)
        }
    }

    pub(super) fn resistive(
        name: String,
        terminals: [NodeId; 2],
        resistance: Real,
        noise: ResistorNoise,
        excluded_bias: Option<Arc<PassiveInitialization>>,
    ) -> Self {
        let law = ConductanceLaw {
            constant: 1. / resistance,
            gmin_scale: 0.,
        };
        Self::new(
            name,
            terminals,
            AnalysisDamping {
                steady: law,
                small_signal: law,
                noise: None,
                transient: law,
                noisy: noise.noisy,
            },
            noise,
            excluded_bias,
        )
    }
}

impl Device for DampingShunt {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        crate::devices::models::PreparationDependencies::THERMAL
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'r'
    }

    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }

    fn requires_analysis_context(&self) -> bool {
        true
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        setup.conductance(self.terminals[0], self.terminals[1]);
        Ok(true)
    }

    fn validate_dc_inputs(&self, context: &ModelContext) -> SpiceResult<()> {
        self.conductance(|law| law.law(context.analysis_kind), context)
            .map(|_| ())
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if let Some(derived) = &self.derived {
            let values = derived.values(&context.model_context())?;
            return derived.spec.stamp(context, values);
        }
        let g = if self
            .excluded_bias
            .as_ref()
            .is_some_and(|policy| policy.active(context).is_some())
        {
            0.
        } else {
            self.conductance(
                |law| law.stamp_law(context.mode, context.analysis_kind),
                &context.model_context(),
            )?
        };
        stamp_conductance(self.terminals, g, context)
    }

    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        if let Some(derived) = &self.derived {
            return derived
                .spec
                .assemble(context, derived.values(context.model_context)?, false);
        }
        let g = self.conductance(
            |law| law.law(context.model_context.analysis_kind),
            context.model_context,
        )?;
        assemble_conductance(self.terminals, g, context)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        _bias: &Vector,
    ) -> SpiceResult<()> {
        if let Some(derived) = &self.derived {
            return derived
                .spec
                .assemble(context, derived.values(context.model_context)?, true);
        }
        let g = self.conductance(
            |law| law.small_signal_for(context.model_context.analysis_kind),
            context.model_context,
        )?;
        assemble_conductance(self.terminals, g, context)
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    fn observation_parameter(
        &self,
        keyword: &str,
        context: &ModelContext,
    ) -> SpiceResult<Option<Real>> {
        match keyword {
            "g" | "conductance" => self
                .conductance(|law| law.law(context.analysis_kind), context)
                .map(Some),
            _ => Ok(None),
        }
    }

    fn sensitivity(
        &self,
        _context: &ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        Ok(Box::new(
            crate::devices::sensitivity::FixedLinearSensitivity::new(self, self.derived.is_some()),
        ))
    }

    fn distortion(&self, _context: &DistortionContext<'_>) -> SpiceResult<DeviceDistortion> {
        Ok(DeviceDistortion::Linear)
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let g = self.conductance(
            |law| law.small_signal_for(Some(AnalysisKind::Noise)),
            context.model_context,
        )?;
        resistor_noise(self.terminals, g, &self.noise, None, context, None, sources)
    }
}
