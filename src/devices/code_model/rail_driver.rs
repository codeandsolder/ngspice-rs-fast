//! Native conservative rail-current binding for shared complementary material.
//!
//! The producer supplies the constitutive law and all source-normalized
//! choices. The solver binds electrical coordinates and stamps their chain
//! derivatives. It never evaluates an alternative current limiter.
mod command;
use command::{BoundCommand, CommandPoint, MAX_TERMINALS, Point, SampleMode, Voltages};
pub use command::{CommandInput, CommandSpec, EnableInput, Multiplier};

use crate::devices::{
    ConvergenceContext, Device, DeviceConvergence, LinearContext, MnaUnknowns, StampContext,
    noise::{DeviceNoise, NoiseContext, NoiseFamily, NoiseKind, NoiseSource},
    setup::MatrixSetup,
    traits::ChargeContext,
};
use crate::maths::Vector;
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};
use model_kernel_mixed_signal::driver::{BranchResponse, ComplementaryDriver, Linearization};

fn invalid(message: &str) -> SpiceError {
    SpiceError::circuit(format!("rail driver: {message}"))
}

fn material_error(error: impl std::fmt::Display) -> SpiceError {
    SpiceError::circuit(format!("rail driver material: {error}"))
}

/// AC policy is independent of the exact nonlinear Newton derivative.
#[derive(Debug, Clone, Copy)]
pub enum SmallSignalPolicy {
    /// Exact derivative of the complete nonlinear command and branch law.
    Physical,
    /// Linearize the selected branch amplitude rather than the affine
    /// correction. Output bound derivatives do not propagate to the
    /// command tangent; the selected multiplier coordinate is retained.
    Selected {
        /// Independently qualified compliance derivative policy.
        material: Linearization,
        /// Optional (command half-width in amperes, compliance slope scale)
        /// for the open crossover interval.
        crossover_slope: Option<(Real, Real)>,
    },
}

/// Shared current-law material bound to explicit electrical coordinates.
#[derive(Debug, Clone, Copy)]
pub struct RailDriverSpec {
    /// Shared physical current-command driver.
    pub material: ComplementaryDriver,
    /// Bound voltage command and power controls.
    pub command: CommandSpec,
    /// Bias-local small-signal policy.
    pub small_signal: SmallSignalPolicy,
}

/// Native rail-current stage. It has no hidden state: storage and histories
/// belong to the physical capacitors and input network in the enclosing
/// amplifier graph.
#[derive(Debug)]
pub struct RailDriver {
    name: String,
    nodes: Vec<NodeId>,
    command: BoundCommand,
    material: ComplementaryDriver,
    small_signal: SmallSignalPolicy,
}

impl RailDriver {
    /// Bind positive rail, output, negative rail in that order. Aliased
    /// terminal identities share one electrical coordinate.
    /// # Errors
    /// Invalid command settings or empty device identity.
    pub fn new(
        name: impl Into<String>,
        terminals: [NodeId; 3],
        spec: &RailDriverSpec,
    ) -> SpiceResult<Self> {
        let name = name.into();
        if name.is_empty() {
            return Err(invalid("empty instance name"));
        }
        if let SmallSignalPolicy::Selected {
            material,
            crossover_slope,
        } = spec.small_signal
            && (!material.compliance_slope_scale.is_finite()
                || material.compliance_slope_scale < 0.
                || crossover_slope.is_some_and(|(width, scale)| {
                    !width.is_finite() || width < 0. || !scale.is_finite() || scale < 0.
                }))
        {
            return Err(invalid("invalid small-signal material policy"));
        }
        let mut nodes = Vec::with_capacity(MAX_TERMINALS);
        let command = BoundCommand::bind(spec.command, terminals, &mut nodes)?;
        Ok(Self {
            name,
            nodes,
            command,
            material: spec.material,
            small_signal: spec.small_signal,
        })
    }

    fn branches(&self) -> [[NodeId; 2]; 2] {
        let [upper, output, lower] = self.command.rails.map(|index| self.nodes[index]);
        [[upper, output], [output, lower]]
    }

    fn values(&self, unknowns: &MnaUnknowns, solution: &Vector) -> SpiceResult<Voltages> {
        let mut values = [0.; MAX_TERMINALS];
        for (value, &node) in values.iter_mut().zip(&self.nodes) {
            if node != NodeId::GROUND {
                *value = unknowns
                    .node_row(node)
                    .and_then(|row| solution.get(row))
                    .ok_or_else(|| invalid("missing bound voltage"))?;
                if !value.is_finite() {
                    return Err(invalid("nonfinite bound voltage"));
                }
            }
        }
        Ok(values)
    }

    fn physical(&self, command: &CommandPoint) -> SpiceResult<[Point; 2]> {
        let selector = command.selector()?;
        let [source_drop, sink_drop] = command.drops;
        if let Some(affine) = command.affine()? {
            let response = self
                .material
                .evaluate_affine(
                    selector.value,
                    affine.value,
                    source_drop.value,
                    sink_drop.value,
                    command.powered,
                )
                .map_err(material_error)?;
            let branch =
                |response: model_kernel_mixed_signal::driver::AffineBranchResponse, drop, sign| {
                    Point::combination(
                        response.current,
                        [
                            (selector, sign * response.selector_derivative),
                            (affine, sign * response.affine_derivative),
                            (drop, response.drop_derivative),
                        ],
                    )
                    .checked()
                };
            return Ok([
                branch(response.source, source_drop, 1.)?,
                branch(response.sink, sink_drop, -1.)?,
            ]);
        }
        let response = self
            .material
            .evaluate(
                selector.value,
                source_drop.value,
                sink_drop.value,
                command.powered,
            )
            .map_err(material_error)?;
        let branch = |response: BranchResponse, drop, sign| {
            Point::combination(
                response.current,
                [
                    (selector, sign * response.command_derivative),
                    (drop, response.drop_derivative),
                ],
            )
            .checked()
        };
        Ok([
            branch(response.source, source_drop, 1.)?,
            branch(response.sink, sink_drop, -1.)?,
        ])
    }

    fn ac(&self, command: &CommandPoint) -> SpiceResult<[Point; 2]> {
        let SmallSignalPolicy::Selected {
            mut material,
            crossover_slope,
        } = self.small_signal
        else {
            return self.physical(command);
        };
        let unclamped = command.unclamped()?;
        if let Some((width, scale)) = crossover_slope
            && unclamped.value.abs() < width
        {
            material.compliance_slope_scale = scale;
        }
        let tangent = self
            .material
            .small_signal(
                unclamped.value,
                command.drops[0].value,
                command.drops[1].value,
                command.powered,
                material,
            )
            .map_err(material_error)?;
        let branch = |tangent: model_kernel_mixed_signal::driver::BranchTangent, index, sign| {
            Point::combination(
                0.,
                [
                    (unclamped, sign * tangent.command_derivative),
                    (command.drops[index], tangent.drop_derivative),
                ],
            )
            .checked()
        };
        Ok([
            branch(tangent.source, 0, 1.)?,
            branch(tangent.sink, 1, -1.)?,
        ])
    }

    fn entries(
        &self,
        points: [Point; 2],
        mut emit: impl FnMut(NodeId, NodeId, Real) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for (terminals, point) in self.branches().into_iter().zip(points) {
            if terminals[0] == terminals[1] {
                continue;
            }
            for (row, sign) in [(terminals[0], 1.), (terminals[1], -1.)] {
                for (&column, gradient) in self.nodes.iter().zip(point.gradient) {
                    emit(row, column, sign * gradient)?;
                }
            }
        }
        Ok(())
    }
}

fn linear_prediction(point: Point, coordinates: &Voltages, offset: Real) -> SpiceResult<Real> {
    let result = point
        .gradient
        .iter()
        .zip(coordinates)
        .fold(offset, |sum, (&slope, &value)| slope.mul_add(value, sum));
    let result = if result.is_finite() {
        result
    } else {
        let mut products = [(0., 0., false); MAX_TERMINALS + 1];
        for ((term, slope), &coordinate) in products.iter_mut().zip(point.gradient).zip(coordinates)
        {
            *term = (slope, coordinate, false);
        }
        products[MAX_TERMINALS] = (offset, 1., false);
        crate::primitives::rounded_product_ratio(products, [(1., false)])
    };
    if result.is_finite() {
        Ok(result)
    } else {
        Err(invalid("nonrepresentable Newton residual"))
    }
}

impl Device for RailDriver {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn terminals(&self) -> &[NodeId] {
        &self.nodes
    }
    fn is_nonlinear(&self) -> bool {
        true
    }
    fn limits_voltage_steps(&self) -> bool {
        false
    }

    fn setup_matrix(&self, setup: &mut MatrixSetup<'_>) -> SpiceResult<bool> {
        let zero = Point {
            value: 0.,
            gradient: [0.; MAX_TERMINALS],
        };
        self.entries([zero; 2], |row, col, _| {
            setup.element(setup.node(row), setup.node(col));
            Ok(())
        })?;
        Ok(true)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if context.mode.is_ac() {
            return Err(invalid("small-signal assembly requires a bias"));
        }
        let values = self.values(context.unknowns, context.solution)?;
        let mode = if context.mode.is_bias() {
            SampleMode::Bias
        } else {
            SampleMode::Dynamic
        };
        let points = self.physical(&self.command.sample(&values, mode)?)?;
        self.entries(points, |row, col, gradient| {
            context.stamp(row, col, gradient)
        })?;
        for (terminals, point) in self.branches().into_iter().zip(points) {
            if terminals[0] == terminals[1] {
                continue;
            }
            let rhs = linear_prediction(point, &values, -point.value)?;
            for (node, sign) in [(terminals[0], 1.), (terminals[1], -1.)] {
                if let Some(row) = context.unknowns.node_row(node) {
                    context.rhs.add_to(row, sign * rhs)?;
                }
            }
        }
        Ok(())
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let values = self.values(context.unknowns, bias)?;
        let points = self.ac(&self.command.sample(&values, SampleMode::Spectral)?)?;
        self.entries(points, |row, col, gradient| {
            if let (Some(row), Some(col)) = (
                context.unknowns.node_row(row),
                context.unknowns.node_row(col),
            ) {
                context.system.a.add(row, col, gradient)?;
            }
            Ok(())
        })
    }

    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    fn assemble_nonlinear_charge(&self, _context: &mut ChargeContext<'_>) -> SpiceResult<()> {
        Ok(())
    }

    fn convergence_hook(&self) -> Option<&dyn DeviceConvergence> {
        Some(self)
    }

    fn noise(
        &self,
        context: &NoiseContext<'_>,
        sources: &mut Vec<NoiseSource>,
    ) -> SpiceResult<DeviceNoise<'_>> {
        let noise = self.material.thermal_noise();
        let temperature = context.circuit_kelvin();
        let mut active = false;
        for ((nodes, conductance), suffix) in self
            .branches()
            .into_iter()
            .zip([noise.source, noise.sink])
            .zip(["_source", "_sink"])
        {
            if conductance != 0. {
                active = true;
                sources.push(NoiseSource {
                    nodes,
                    suffix: suffix.into(),
                    kind: NoiseKind::Thermal {
                        conductance,
                        temperature,
                    },
                });
            }
        }
        Ok(if active {
            DeviceNoise::Sources {
                family: NoiseFamily::AnalogCodeModel,
                model: None,
                total: true,
            }
        } else {
            DeviceNoise::Noiseless
        })
    }
}

impl DeviceConvergence for RailDriver {
    fn convergence_test(&self, context: &ConvergenceContext<'_>) -> SpiceResult<bool> {
        let previous = self.values(context.unknowns, context.previous)?;
        let current = self.values(context.unknowns, context.solution)?;
        let delta = std::array::from_fn(|index| current[index] - previous[index]);
        let mode = if context.mode.is_bias() {
            SampleMode::Bias
        } else {
            SampleMode::Dynamic
        };
        let old = self.physical(&self.command.sample(&previous, mode)?)?;
        let new = self.physical(&self.command.sample(&current, mode)?)?;
        for (prior, actual) in old.into_iter().zip(new) {
            let predicted = linear_prediction(prior, &delta, prior.value)?;
            let tolerance = context
                .reltol
                .mul_add(actual.value.abs().max(predicted.abs()), context.abstol);
            if (actual.value - predicted).abs() > tolerance {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
