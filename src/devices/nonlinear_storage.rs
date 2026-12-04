//! Native nonlinear charge and flux storage. Constitutive laws share the
//! implicit branch residual and transactional history integration.
mod saturation;
use model_normalize_ngspice::passive_storage::{PolynomialStorage, StoragePoint};
pub use saturation::SaturatingFlux;

use crate::devices::{
    ConvergenceContext, Device, InitialCoordinate, InitialCoordinateHistory, InitialVoltageStorage,
    ModelContext, ModelFamily, ResolvedModel, StampContext,
    linear::LinearContext,
    noise::{DeviceNoise, NoiseContext, NoiseSource},
    nonlinear::charge::ChargeBranch,
    passive_bias::{self, PassiveInitialization},
    physical_dae::TaylorContext,
    schema::{
        ScalarDomain as D, ScalarParameter, ScalarSchema, ScalarUnit as U, ScalarValues,
        temperature_kelvin,
    },
    setup::MatrixSetup,
    traits::{AnalysisMode, ChargeContext, MnaUnknowns, StorageKind, VoltageStorageHistory},
};
use crate::maths::{SparseMatrix, Vector, taylor::Jet};
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, NodeId, Real, SourceLoc, SpiceError, SpiceResult};

const fn parameter(
    name: &'static str,
    unit: U,
    domain: D,
    default: Option<Real>,
) -> ScalarParameter {
    ScalarParameter {
        name,
        unit,
        domain,
        default,
    }
}

const TC1: ScalarParameter = parameter("tc1", U::InverseKelvin, D::Finite, None);
const TC2: ScalarParameter = parameter("tc2", U::InverseKelvinSquared, D::Finite, None);
const TEMP: ScalarParameter = parameter("temp", U::Celsius, D::Temperature, None);
const DTEMP: ScalarParameter = parameter("dtemp", U::Kelvin, D::Finite, None);
const TNOM: ScalarParameter = parameter("tnom", U::Celsius, D::Temperature, None);
const M: ScalarParameter = parameter("m", U::Dimensionless, D::Positive, Some(1.));
const SCALE: ScalarParameter = parameter("scale", U::Dimensionless, D::Positive, Some(1.));
static CAP_MODEL: ScalarSchema<'static> = ScalarSchema::new(&[
    parameter("c", U::Dimensionless, D::Finite, Some(1.)),
    parameter("vc1", U::InverseVolt, D::Finite, Some(0.)),
    parameter("vc2", U::InverseVoltSquared, D::Finite, Some(0.)),
    TC1,
    TC2,
    TEMP,
    DTEMP,
    TNOM,
]);
static IND_MODEL: ScalarSchema<'static> = ScalarSchema::new(&[
    parameter("l", U::Dimensionless, D::Finite, Some(1.)),
    parameter("il1", U::InverseAmpere, D::Finite, Some(0.)),
    parameter("il2", U::InverseAmpereSquared, D::Finite, Some(0.)),
    TC1,
    TC2,
    TEMP,
    DTEMP,
    TNOM,
]);
static CAP_INSTANCE: ScalarSchema<'static> = ScalarSchema::new(&[
    parameter("capacitance", U::Farad, D::NonZero, None),
    parameter("ic", U::Volt, D::Finite, None),
    TC1,
    TC2,
    TEMP,
    DTEMP,
    M,
    SCALE,
]);
static IND_INSTANCE: ScalarSchema<'static> = ScalarSchema::new(&[
    parameter("inductance", U::Henry, D::NonZero, None),
    parameter("ic", U::Ampere, D::Finite, None),
    TC1,
    TC2,
    TEMP,
    DTEMP,
    M,
    SCALE,
]);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Capacitor,
    Inductor,
}

impl Kind {
    const fn storage_kind(self) -> StorageKind {
        match self {
            Self::Capacitor => StorageKind::Capacitor,
            Self::Inductor => StorageKind::Inductor,
        }
    }

    const fn model_schema(self) -> &'static ScalarSchema<'static> {
        match self {
            Self::Capacitor => &CAP_MODEL,
            Self::Inductor => &IND_MODEL,
        }
    }
    const fn instance_schema(self) -> &'static ScalarSchema<'static> {
        match self {
            Self::Capacitor => &CAP_INSTANCE,
            Self::Inductor => &IND_INSTANCE,
        }
    }
    const fn principal(self) -> &'static str {
        match self {
            Self::Capacitor => "capacitance",
            Self::Inductor => "inductance",
        }
    }
}

fn scalar(values: &ScalarValues, key: &str) -> Option<Real> {
    values.get(key).map(|value| value.value)
}

#[derive(Debug, Clone)]
struct Recipe {
    kind: Kind,
    model: ScalarValues,
    instance: ScalarValues,
    location: SourceLoc,
}

#[derive(Debug, Clone, Copy)]
struct Prepared {
    law: PolynomialStorage,
    // These are derivative coefficients for exact Taylor lifting of the
    // producer's scalar evaluation (not a separate scalar constitutive law).
    base: Real,
    linear: Real,
    quadratic: Real,
}

impl Prepared {
    fn at(self, x: Real) -> SpiceResult<StoragePoint> {
        self.law
            .evaluate(x)
            .map_err(|error| SpiceError::circuit(error.to_string()))
    }

    fn taylor(self, x: Jet) -> SpiceResult<(Jet, Jet)> {
        if self.base == 0. {
            return Ok((Jet::constant(x.order(), 0.), Jet::constant(x.order(), 0.)));
        }
        let center = x.value();
        let point = self.at(center)?;
        let delta = x.offset(-center);
        let square = delta.multiply(&delta);
        let cubic = square.multiply(&delta);
        let second = self.base * self.quadratic;
        let curvature = (2. * second).mul_add(center, self.base * self.linear);
        let value = Jet::constant(delta.order(), point.stored)
            .add(&delta.clone().scale(point.differential))
            .add(&square.clone().scale(curvature / 2.))
            .add(&cubic.scale(second / 3.));
        let gradient = Jet::constant(delta.order(), point.differential)
            .add(&delta.scale(curvature))
            .add(&square.scale(second));
        value.check()?;
        gradient.check()?;
        Ok((value, gradient))
    }
}

impl Recipe {
    fn setting(&self, key: &str) -> Option<Real> {
        scalar(&self.instance, key).or_else(|| scalar(&self.model, key))
    }

    fn prepare(&self, context: &ModelContext) -> SpiceResult<Prepared> {
        let (multiplier, linear, quadratic) = match self.kind {
            Kind::Capacitor => ("c", "vc1", "vc2"),
            Kind::Inductor => ("l", "il1", "il2"),
        };
        let base = scalar(&self.instance, self.kind.principal()).ok_or_else(|| {
            SpiceError::parse(
                self.location.clone(),
                "polynomial storage requires an instance value",
            )
        })?;
        let temp = self
            .setting("temp")
            .unwrap_or_else(|| context.temperature + self.setting("dtemp").unwrap_or(0.));
        let nominal = scalar(&self.model, "tnom").unwrap_or(context.nominal_temperature);
        let delta = temperature_kelvin(temp, &self.location)?
            - temperature_kelvin(nominal, &self.location)?;
        let factor = self
            .setting("tc2")
            .unwrap_or(0.)
            .mul_add(delta, self.setting("tc1").unwrap_or(0.))
            .mul_add(delta, 1.);
        let base = base
            * scalar(&self.model, multiplier).unwrap_or(1.)
            * factor
            * self.setting("scale").unwrap_or(1.);
        let m = self.setting("m").unwrap_or(1.);
        let linear = scalar(&self.model, linear).unwrap_or(0.);
        let quadratic = scalar(&self.model, quadratic).unwrap_or(0.);
        // Parallel copies share voltage; total inductor current is m times
        // the current in one copy. Transform the polynomial's argument too.
        let (base, linear, quadratic) = match self.kind {
            Kind::Capacitor => (base * m, linear, quadratic),
            Kind::Inductor => (base / m, linear / m, quadratic / m / m),
        };
        let law = PolynomialStorage::new(base, linear, quadratic)
            .map_err(|error| SpiceError::parse(self.location.clone(), error.to_string()))?;
        Ok(Prepared {
            law,
            base,
            linear,
            quadratic,
        })
    }
}

#[derive(Debug, Clone)]
struct PolynomialBinding {
    model_name: String,
    recipe: Recipe,
    prepared: Prepared,
}

#[derive(Debug, Clone)]
enum StorageBinding {
    Polynomial(Box<PolynomialBinding>),
    Saturating {
        law: SaturatingFlux,
        initial: Option<Real>,
    },
}

impl StorageBinding {
    fn polynomial(&self) -> Option<&PolynomialBinding> {
        match self {
            Self::Polynomial(binding) => Some(binding),
            Self::Saturating { .. } => None,
        }
    }

    fn kind(&self) -> Kind {
        self.polynomial()
            .map_or(Kind::Inductor, |binding| binding.recipe.kind)
    }

    fn initial(&self) -> Option<Real> {
        match self {
            Self::Polynomial(binding) => binding.recipe.setting("ic"),
            Self::Saturating { initial, .. } => *initial,
        }
    }

    fn at(&self, coordinate: Real) -> SpiceResult<StoragePoint> {
        match self {
            Self::Polynomial(binding) => binding.prepared.at(coordinate),
            Self::Saturating { law, .. } => law.at(coordinate),
        }
    }

    fn taylor(&self, coordinate: Jet) -> SpiceResult<(Jet, Jet)> {
        match self {
            Self::Polynomial(binding) => binding.prepared.taylor(coordinate),
            Self::Saturating { law, .. } => law.taylor(&coordinate),
        }
    }
}

#[derive(Debug, Clone)]
struct StorageDevice {
    name: String,
    terminals: [NodeId; 2],
    binding: StorageBinding,
    bias: Option<Box<PassiveInitialization>>,
}

impl StorageDevice {
    fn rows(&self, unknowns: &MnaUnknowns, branch: Option<usize>) -> SpiceResult<Rows> {
        Rows::bind(self.terminals, self.binding.kind(), unknowns, branch)
    }

    fn initial(&self) -> Option<Real> {
        passive_bias::initial_value(self.bias.as_deref(), self.binding.initial())
    }

    fn with_polynomial(&self, binding: PolynomialBinding) -> Self {
        Self {
            name: self.name.clone(),
            terminals: self.terminals,
            bias: self.bias.clone(),
            binding: StorageBinding::Polynomial(Box::new(binding)),
        }
    }
}

pub(super) fn saturating_inductor(
    name: String,
    terminals: [NodeId; 2],
    law: SaturatingFlux,
    initial: Option<Real>,
) -> SpiceResult<Box<dyn Device>> {
    if let Some(current) = initial {
        law.at(current)?;
    }
    Ok(Box::new(StorageDevice {
        name,
        terminals,
        binding: StorageBinding::Saturating { law, initial },
        bias: None,
    }))
}

#[derive(Clone, Copy)]
struct Rows {
    terminals: [Option<usize>; 2],
    branch: usize,
    kind: Kind,
}

impl Rows {
    fn bind(
        terminals: [NodeId; 2],
        kind: Kind,
        unknowns: &MnaUnknowns,
        branch: Option<usize>,
    ) -> SpiceResult<Self> {
        Ok(Self {
            terminals: terminals.map(|node| unknowns.node_row(node)),
            branch: branch
                .ok_or_else(|| SpiceError::circuit("missing nonlinear storage branch"))?,
            kind,
        })
    }

    const fn controls(self) -> [Option<usize>; 2] {
        match self.kind {
            Kind::Capacitor => self.terminals,
            Kind::Inductor => [Some(self.branch), None],
        }
    }

    fn coordinate(self, state: &Vector) -> SpiceResult<Real> {
        let [p, n] = self.controls();
        let value = |row: Option<usize>| {
            row.map_or(Ok(0.), |row| {
                state
                    .get(row)
                    .ok_or_else(|| SpiceError::circuit("missing storage coordinate"))
            })
        };
        Ok(value(p)? - value(n)?)
    }

    fn static_entries(self) -> [(Option<usize>, Option<usize>, Real); 5] {
        let [p, n] = self.terminals;
        let branch = Some(self.branch);
        let (v, i) = match self.kind {
            Kind::Capacitor => (0., 1.),
            Kind::Inductor => (1., 0.),
        };
        [
            (p, branch, 1.),
            (n, branch, -1.),
            (branch, p, v),
            (branch, n, -v),
            (branch, branch, i),
        ]
    }

    fn static_stamp(self, matrix: &mut SparseMatrix) -> SpiceResult<()> {
        for (row, column, value) in self.static_entries() {
            if let (Some(row), Some(column)) = (row, column)
                && value != 0.
            {
                matrix.add(row, column, value)?;
            }
        }
        Ok(())
    }

    fn dynamic_stamp(self, matrix: &mut SparseMatrix, gradient: Real) -> SpiceResult<()> {
        for (column, sign) in self.controls().into_iter().zip([-1., 1.]) {
            if let Some(column) = column {
                matrix.add(self.branch, column, sign * gradient)?;
            }
        }
        Ok(())
    }

    fn small_signal(self, context: &mut LinearContext<'_>, point: StoragePoint) -> SpiceResult<()> {
        self.static_stamp(&mut context.system.a)?;
        self.dynamic_stamp(&mut context.system.e, point.differential)
    }

    fn nonlinear_charge(
        self,
        context: &mut ChargeContext<'_>,
        point: StoragePoint,
    ) -> SpiceResult<()> {
        context.charge.add_to(self.branch, -point.stored)?;
        self.dynamic_stamp(context.jacobian, point.differential)
    }

    fn nonlinear_taylor(
        self,
        context: &mut TaylorContext<'_>,
        evaluate: impl FnOnce(Jet) -> SpiceResult<(Jet, Jet)>,
    ) -> SpiceResult<()> {
        for (row, col, value) in self.static_entries() {
            context.linear_static(row, col, value)?;
        }
        let [p, n] = self.controls();
        let coordinate = context.variable(p)?.add(&context.variable(n)?.scale(-1.));
        let (value, gradient) = evaluate(coordinate)?;
        context.branch_taylor([None, Some(self.branch)], [p, n], &value, &gradient, true)
    }
}

impl Device for StorageDevice {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        use crate::devices::models::PreparationDependencies;
        match self.binding {
            StorageBinding::Polynomial(_) => PreparationDependencies::THERMAL,
            StorageBinding::Saturating { .. } => PreparationDependencies::NONE,
        }
    }

    fn bind_passive_initialization(&mut self, policy: PassiveInitialization) -> SpiceResult<()> {
        passive_bias::bind(&mut self.bias, self.binding.kind().storage_kind(), policy)
    }

    fn passive_initialization(&self) -> Option<&PassiveInitialization> {
        self.bias.as_deref()
    }

    fn name(&self) -> &str {
        &self.name
    }
    fn model_name(&self) -> Option<&str> {
        self.binding
            .polynomial()
            .map(|binding| binding.model_name.as_str())
    }
    fn designator(&self) -> char {
        match self.binding.kind() {
            Kind::Capacitor => 'c',
            Kind::Inductor => 'l',
        }
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn branch_currents(&self) -> usize {
        1
    }
    fn expression_current_branch(&self) -> Option<usize> {
        Some(0)
    }
    fn state_count(&self) -> usize {
        2
    }
    fn truncation_slot(&self) -> Option<usize> {
        Some(0)
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn limits_voltage_steps(&self) -> bool {
        false
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        let branch = Some(setup.branch(0)?);
        let [p, n] = self.terminals.map(|node| setup.node(node));
        for (row, col) in [
            (p, branch),
            (n, branch),
            (branch, p),
            (branch, n),
            (branch, branch),
        ] {
            setup.element(row, col);
        }
        Ok(true)
    }

    fn needs_context_preparation(&self) -> bool {
        self.binding.polynomial().is_some()
    }

    fn reprepare_context(&self, context: &ModelContext) -> SpiceResult<Option<Box<dyn Device>>> {
        let Some(binding) = self.binding.polynomial() else {
            return Ok(None);
        };
        let prepared = binding.recipe.prepare(context)?;
        if prepared.law == binding.prepared.law {
            return Ok(None);
        }
        let mut next = binding.clone();
        next.prepared = prepared;
        Ok(Some(Box::new(self.with_polynomial(next))))
    }

    fn validate_dc_inputs(&self, context: &ModelContext) -> SpiceResult<()> {
        self.binding.polynomial().map_or(Ok(()), |binding| {
            binding.recipe.prepare(context).map(|_| ())
        })
    }

    fn model_candidate_setters_are_stable(&self) -> bool {
        self.binding.polynomial().is_some()
    }

    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        let kind = self.binding.polynomial()?.recipe.kind;
        let key = match (kind, keyword) {
            (Kind::Capacitor, "c" | "cap") | (Kind::Inductor, "l") => kind.principal(),
            _ => keyword,
        };
        kind.instance_schema()
            .parameters()
            .iter()
            .find(|parameter| parameter.name.eq_ignore_ascii_case(key))
            .map(|parameter| parameter.name)
    }

    fn with_instance_parameter(
        &self,
        keyword: &str,
        value: Real,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        let mut binding = self
            .binding
            .polynomial()
            .ok_or_else(|| {
                SpiceError::circuit("resolved magnetic storage requires re-elaboration")
            })?
            .clone();
        let definition = binding
            .recipe
            .kind
            .instance_schema()
            .parameters()
            .iter()
            .find(|p| p.name == keyword)
            .ok_or_else(|| SpiceError::circuit("unsupported polynomial storage setter"))?;
        if !definition.domain.accepts(value) {
            return Err(SpiceError::circuit("invalid polynomial storage setter"));
        }
        binding.recipe.instance.set(
            definition.name,
            value,
            definition.unit,
            binding.recipe.location.clone(),
        )?;
        binding.prepared = binding.recipe.prepare(context)?;
        Ok(Box::new(self.with_polynomial(binding)))
    }

    fn initial_coordinates(&self, _context: &ModelContext) -> SpiceResult<Vec<InitialCoordinate>> {
        Ok(if self.binding.kind() == Kind::Inductor {
            vec![InitialCoordinate {
                coordinate: 0,
                equation: 0,
                value: self.initial().unwrap_or(0.),
                history: InitialCoordinateHistory::EquationCharge {
                    slot: 0,
                    scale: -1.,
                },
            }]
        } else {
            Vec::new()
        })
    }

    fn initial_voltage_storage(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<Option<InitialVoltageStorage>> {
        let Some(binding) = self
            .binding
            .polynomial()
            .filter(|binding| binding.recipe.kind == Kind::Capacitor)
        else {
            return Ok(None);
        };
        Ok(Some(InitialVoltageStorage {
            voltage: self.initial(),
            slot: 0,
            history: VoltageStorageHistory::Polynomial {
                law: binding.recipe.prepare(context)?.law,
                equation_scale: -1.,
            },
            equation: Some(0),
        }))
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, Some(context.branch(0)?))?;
        let coordinate = rows.coordinate(context.solution)?;
        let x = if context.states.initial_conditions() {
            self.initial().unwrap_or(coordinate)
        } else if context.mode.is_bias()
            && context.bias_analysis == Some(crate::primitives::AnalysisKind::Transient)
        {
            self.exact_startup_storage().unwrap_or(coordinate)
        } else {
            coordinate
        };
        let point = self.binding.at(x)?;
        stamp_storage(
            rows,
            context,
            self.terminals,
            self.bias.as_deref(),
            x,
            point,
        )
    }

    fn convergence_hook(&self) -> Option<&dyn crate::devices::DeviceConvergence> {
        Some(self)
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        rows.small_signal(context, self.binding.at(rows.coordinate(bias)?)?)
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    fn assemble_nonlinear_charge(&self, context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        let point = self.binding.at(rows.coordinate(context.state)?)?;
        rows.nonlinear_charge(context, point)
    }

    fn assemble_nonlinear_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let rows = self.rows(context.unknowns, context.branch)?;
        rows.nonlinear_taylor(context, |coordinate| self.binding.taylor(coordinate))
    }

    fn noise(
        &self,
        _: &NoiseContext<'_>,
        _: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        Ok(DeviceNoise::Noiseless)
    }

    fn physical_terminal_current(&self, _: &[Real], branches: &[Real]) -> Option<Real> {
        branches.first().copied()
    }
}

impl crate::devices::DeviceConvergence for StorageDevice {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        // With no integration the owned branch equation is linear (whether
        // physical DC or an analysis-selected bias constraint). Only the
        // nonlinear storage companion requires a device Newton check.
        let Some(integration) = context.integration else {
            return Ok(false);
        };
        let rows = self.rows(context.unknowns, context.branch)?;
        let x = rows.coordinate(context.solution)?;
        let point = self.binding.at(x)?;
        storage_converges(rows, context, self.terminals, integration, point)
    }
}

fn stamp_storage(
    rows: Rows,
    context: &mut StampContext<'_>,
    terminals: [NodeId; 2],
    bias: Option<&PassiveInitialization>,
    x: Real,
    point: StoragePoint,
) -> SpiceResult<()> {
    let storage = ChargeBranch::new(0, point.stored, point.differential);
    let constrained = if let Some(bias) = bias {
        bias.stamp_owned_branch(terminals, rows.branch, context)?
    } else {
        false
    };
    if !constrained {
        if rows.kind == Kind::Capacitor {
            context.matrix.bias_equation(
                rows.branch,
                crate::maths::sparse::BiasEquationUnits::CURRENT,
                None,
            )?;
        }
        rows.static_stamp(context.matrix)?;
    }
    if let AnalysisMode::Transient { dt, .. } = context.mode {
        let integration = context
            .integration
            .ok_or_else(|| SpiceError::circuit("missing nonlinear storage integration"))?;
        if dt.to_bits() != integration.dt().to_bits() {
            return Err(SpiceError::circuit("nonlinear storage timestep mismatch"));
        }
        let companion = storage.integrate(&mut context.states, integration)?;
        rows.dynamic_stamp(context.matrix, companion.conductance)?;
        let rate = match rows.kind {
            Kind::Capacitor => context.row_value(rows.branch)?,
            Kind::Inductor => {
                context.node_voltage(terminals[0]) - context.node_voltage(terminals[1])
            }
        };
        context.states.set(1, rate)?;
        context.rhs.add_to(
            rows.branch,
            (-companion.conductance).mul_add(x, companion.derivative),
        )?;
    } else {
        storage.zero_derivative(&mut context.states)?;
    }
    storage.store(&mut context.states)
}

fn storage_converges(
    rows: Rows,
    context: &ConvergenceContext<'_>,
    terminals: [NodeId; 2],
    integration: &crate::maths::Coefficients,
    point: StoragePoint,
) -> SpiceResult<bool> {
    let actual = match rows.kind {
        Kind::Capacitor => context
            .solution
            .get(rows.branch)
            .ok_or_else(|| SpiceError::circuit("missing nonlinear storage branch current"))?,
        Kind::Inductor => context.voltage(terminals[0]) - context.voltage(terminals[1]),
    };
    let absolute = match rows.kind {
        Kind::Capacitor => context.abstol,
        Kind::Inductor => context.vntol,
    };
    let storage = ChargeBranch::new(0, point.stored, 1.);
    let companion = storage.companion(integration, |age, slot| context.accepted(age, slot))?;
    let actual = actual + context.regularization_at(rows.branch, context.solution)?;
    let expected = companion.derivative;
    let rounding = (8. * Real::EPSILON * companion.conductance.abs()).mul_add(
        point.stored.abs(),
        8. * Real::EPSILON * companion.current.abs(),
    );
    Ok((actual - expected).abs()
        > context
            .reltol
            .mul_add(actual.abs().max(expected.abs()), absolute + rounding))
}

pub(super) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
    context: &ModelContext,
) -> SpiceResult<Box<dyn Device>> {
    let kind = match model.family() {
        ModelFamily::PolynomialCapacitor => Kind::Capacitor,
        ModelFamily::PolynomialInductor => Kind::Inductor,
        _ => return Err(SpiceError::circuit("invalid polynomial storage family")),
    };
    let recipe = Recipe {
        kind,
        model: model.parameters(kind.model_schema())?,
        instance: kind
            .instance_schema()
            .validate(&instance.parameters, &instance.location)?,
        location: instance.location.clone(),
    };
    let prepared = recipe.prepare(context)?;
    Ok(Box::new(StorageDevice {
        name: instance.name.clone(),
        terminals: nodes.intern_array(&instance.nodes)?,
        binding: StorageBinding::Polynomial(Box::new(PolynomialBinding {
            model_name: model.card().name.clone(),
            recipe,
            prepared,
        })),
        bias: None,
    }))
}
