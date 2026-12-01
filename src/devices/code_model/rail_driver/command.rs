//! Bound electrical command coordinates. Source adapters resolve offsets,
//! ordering and policies; this module does not interpret source parameters.
use super::{invalid, material_error};
use crate::primitives::{ExactSum, NodeId, Real, SpiceResult, Wide};
use model_kernel_mixed_signal::driver::input::InputShaper;

pub(super) const MAX_TERMINALS: usize = 10;
pub(super) type Voltages = [Real; MAX_TERMINALS];

/// The voltage command before polarity, optional output bounds and multiplier.
#[derive(Debug, Clone, Copy)]
pub enum CommandInput {
    /// Select the lower connected voltage in each ordered pair. An absent
    /// secondary is not a grounded electrical port. Then shape and subtract
    /// the two selected voltages.
    Differential {
        /// Positive and negative primary sense nodes.
        primary: [NodeId; 2],
        /// Optional additional candidates in the same electrical order.
        secondary: [Option<NodeId>; 2],
        /// Shared rail-relative voltage limiting material.
        shaper: InputShaper,
        /// Offset added to the oriented differential voltage.
        offset: Real,
    },
    /// Supply midpoint minus the specified stage node.
    RailMidpoint {
        /// The preceding stage's physical output.
        node: NodeId,
    },
}

/// Optional multiplicative voltage coordinate.
#[derive(Debug, Clone, Copy)]
pub struct Multiplier {
    /// Positive and negative terminals.
    pub terminals: [NodeId; 2],
    /// Constant offset added to the differential.
    pub offset: Real,
}

/// Supply-relative enable input. Equality is inactive.
#[derive(Debug, Clone, Copy)]
pub struct EnableInput {
    /// Enable voltage terminal.
    pub node: NodeId,
    /// Offset from the negative supply, or None for the supply midpoint.
    pub threshold: Option<Real>,
}

/// All controls of a physical current-command stage. No source defaults
/// are inferred from absent ports or attributes.
#[derive(Debug, Clone, Copy)]
pub struct CommandSpec {
    /// Physical voltage command.
    pub input: CommandInput,
    /// Signed gain; the sign orients the voltage before output bounds.
    pub transconductance: Real,
    /// Optional multiplication after voltage bounds.
    pub multiplier: Option<Multiplier>,
    /// Lower and upper output-relative bounds, measured from the low rail.
    /// A reversed pair selects the lower boundary as the branch selector,
    /// but retains an independent affine command coordinate.
    pub output_bounds: [Option<Real>; 2],
    /// Optional voltage-enable input.
    pub enable: Option<EnableInput>,
    /// Optional minimum supply span; equality is active.
    pub minimum_supply: Option<Real>,
    /// Explicit equilibrium command voltage after polarity, bounds and
    /// multiplication. During AC the override selects the branch, but the
    /// live input coordinates determine its qualified small-signal tangent.
    /// Transient physical loads, including UIC, ignore this override.
    pub bias_command: Option<Real>,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Point {
    pub(super) value: Real,
    pub(super) gradient: Voltages,
}

impl Point {
    const fn constant(value: Real) -> Self {
        Self {
            value,
            gradient: [0.; MAX_TERMINALS],
        }
    }

    const fn variable(index: usize, values: &Voltages) -> Self {
        let mut point = Self::constant(values[index]);
        point.gradient[index] = 1.;
        point
    }

    const fn shifted(self, offset: Real) -> Self {
        Self {
            value: self.value + offset,
            ..self
        }
    }

    pub(super) fn scaled(self, scale: Real) -> Self {
        Self {
            value: self.value * scale,
            gradient: self.gradient.map(|entry| entry * scale),
        }
    }

    pub(super) fn difference(self, other: Self) -> Self {
        Self::combination(self.value - other.value, [(self, 1.), (other, -1.)])
    }

    pub(super) fn combination<const N: usize>(value: Real, terms: [(Self, Real); N]) -> Self {
        Self {
            value,
            gradient: std::array::from_fn(|index| {
                let result = terms.iter().fold(0., |sum, (point, scale)| {
                    point.gradient[index].mul_add(*scale, sum)
                });
                if result.is_finite()
                    || terms.iter().any(|(point, scale)| {
                        !point.gradient[index].is_finite() || !scale.is_finite()
                    })
                {
                    result
                } else {
                    ExactSum::rounded_products(
                        terms.map(|(point, scale)| (point.gradient[index], scale)),
                    )
                }
            }),
        }
    }

    fn midpoint(self, other: Self) -> Self {
        Self::combination(
            self.value.midpoint(other.value),
            [(self, 0.5), (other, 0.5)],
        )
    }

    fn shaped(self, shaper: InputShaper, upper: Self, lower: Self) -> SpiceResult<Self> {
        let response = shaper
            .evaluate(self.value, upper.value, lower.value)
            .map_err(material_error)?;
        Ok(Self::combination(
            response.voltage,
            [
                (self, response.input_derivative),
                (upper, response.upper_derivative),
                (lower, response.lower_derivative),
            ],
        ))
    }

    pub(super) fn checked(self) -> SpiceResult<Self> {
        if self.value.is_finite() && self.gradient.iter().all(|entry| entry.is_finite()) {
            Ok(self)
        } else {
            Err(invalid("nonrepresentable command or derivative"))
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum Input {
    Differential {
        primary: [usize; 2],
        secondary: [Option<usize>; 2],
        shaper: InputShaper,
        offset: Real,
    },
    RailMidpoint(usize),
}

#[derive(Debug, Clone, Copy)]
pub(super) struct BoundCommand {
    input: Input,
    gain: Real,
    multiplier: Option<([usize; 2], Real)>,
    bounds: [Option<Real>; 2],
    enable: Option<(usize, Option<Real>)>,
    minimum_supply: Option<Real>,
    bias_command: Option<Real>,
    pub(super) rails: [usize; 3],
}

/// The physical load and the qualified spectral linearization need
/// different command coordinates when an equilibrium override is present.
#[derive(Debug, Clone, Copy)]
pub(super) enum SampleMode {
    Bias,
    Dynamic,
    Spectral,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct CommandPoint {
    raw: Point,
    selected: Point,
    affine: Option<Point>,
    multiplier: Point,
    magnitude: Real,
    override_current: Option<Real>,
    pub(super) drops: [Point; 2],
    pub(super) powered: bool,
}

// Scale a product without losing a representable value to an overflowing
// or subnormal intermediate. The ordinary path needs only two products.
fn product3(a: Real, b: Real, c: Real) -> Real {
    let pair = a * b;
    if pair.is_normal() || a == 0. || b == 0. {
        pair * c
    } else {
        Wide::product_ratio(&[a, b, c], 1., 0).hi
    }
}

impl CommandPoint {
    fn current(&self, voltage: Point, derivative: Point) -> SpiceResult<Point> {
        let multiplier = self.multiplier;
        let magnitude = self.magnitude;
        Point {
            value: product3(voltage.value, multiplier.value, magnitude),
            gradient: std::array::from_fn(|i| {
                let left = product3(derivative.gradient[i], multiplier.value, magnitude);
                let right = product3(multiplier.gradient[i], voltage.value, magnitude);
                left + right
            }),
        }
        .checked()
    }

    pub(super) fn selector(&self) -> SpiceResult<Point> {
        self.override_current.map_or_else(
            || self.current(self.selected, self.selected),
            |value| Point::constant(value).checked(),
        )
    }

    pub(super) fn affine(&self) -> SpiceResult<Option<Point>> {
        if self.override_current.is_some() {
            return Ok(None);
        }
        self.affine
            .map(|point| self.current(point, point))
            .transpose()
    }

    pub(super) fn unclamped(&self) -> SpiceResult<Point> {
        let mut point = self.current(self.selected, self.raw)?;
        if let Some(value) = self.override_current {
            point.value = value;
        }
        point.checked()
    }
}

impl BoundCommand {
    pub(super) fn bind(
        spec: CommandSpec,
        terminals: [NodeId; 3],
        nodes: &mut Vec<NodeId>,
    ) -> SpiceResult<Self> {
        if !spec.transconductance.is_finite()
            || spec.transconductance == 0.
            || spec.bias_command.is_some_and(|value| {
                !value.is_finite() || !(value * spec.transconductance.abs()).is_finite()
            })
            || spec
                .output_bounds
                .into_iter()
                .flatten()
                .any(|value| !value.is_finite())
            || spec
                .minimum_supply
                .is_some_and(|value| !value.is_finite() || value < 0.)
            || spec
                .enable
                .and_then(|enable| enable.threshold)
                .is_some_and(|value| !value.is_finite())
            || spec
                .multiplier
                .is_some_and(|multiplier| !multiplier.offset.is_finite())
        {
            return Err(invalid("invalid command material"));
        }
        let mut bind = |node| {
            nodes
                .iter()
                .position(|existing| *existing == node)
                .map_or_else(
                    || {
                        let index = nodes.len();
                        nodes.push(node);
                        index
                    },
                    |index| index,
                )
        };
        let rails = terminals.map(&mut bind);
        let input = match spec.input {
            CommandInput::Differential {
                primary,
                secondary,
                shaper,
                offset,
            } => {
                if !offset.is_finite() {
                    return Err(invalid("nonfinite differential offset"));
                }
                Input::Differential {
                    primary: primary.map(&mut bind),
                    secondary: secondary.map(|node| node.map(&mut bind)),
                    shaper,
                    offset,
                }
            }
            CommandInput::RailMidpoint { node } => Input::RailMidpoint(bind(node)),
        };
        let multiplier = spec
            .multiplier
            .map(|multiplier| (multiplier.terminals.map(&mut bind), multiplier.offset));
        let enable = spec
            .enable
            .map(|enable| (bind(enable.node), enable.threshold));
        Ok(Self {
            input,
            gain: spec.transconductance,
            multiplier,
            bounds: spec.output_bounds,
            enable,
            minimum_supply: spec.minimum_supply,
            bias_command: spec.bias_command,
            rails,
        })
    }

    fn input(self, values: &Voltages, upper: Point, lower: Point) -> SpiceResult<Point> {
        let point = |index| Point::variable(index, values);
        match self.input {
            Input::Differential {
                primary,
                secondary,
                shaper,
                offset,
            } => {
                let selected = |index: usize| {
                    let primary = point(primary[index]);
                    secondary[index].map_or(primary, |candidate| {
                        let candidate = point(candidate);
                        if candidate.value < primary.value {
                            candidate
                        } else {
                            primary
                        }
                    })
                };
                Ok(selected(0)
                    .shaped(shaper, upper, lower)?
                    .difference(selected(1).shaped(shaper, upper, lower)?)
                    .shifted(offset))
            }
            Input::RailMidpoint(index) => Ok(upper.midpoint(lower).difference(point(index))),
        }
    }

    fn bounded(self, raw: Point, base: Point) -> (Point, Option<Point>) {
        let [lower, upper] = self
            .bounds
            .map(|bound| bound.map(|offset| base.shifted(offset)));
        if let (Some(lower), Some(upper)) = (lower, upper)
            && lower.value > upper.value
        {
            let affine = if raw.value > upper.value {
                upper
            } else {
                lower
            };
            return (lower, Some(affine));
        }
        let selected = if let Some(lower) = lower
            && raw.value < lower.value
        {
            lower
        } else if let Some(upper) = upper
            && raw.value > upper.value
        {
            upper
        } else {
            raw
        };
        (selected, None)
    }

    pub(super) fn sample(self, values: &Voltages, mode: SampleMode) -> SpiceResult<CommandPoint> {
        let [upper, output, lower] = self.rails.map(|index| Point::variable(index, values));
        let midpoint = upper.value.midpoint(lower.value);
        let powered = self.enable.is_none_or(|(index, threshold)| {
            values[index] > threshold.map_or(midpoint, |offset| lower.value + offset)
        }) && self
            .minimum_supply
            .is_none_or(|minimum| upper.value - lower.value >= minimum);
        let drops = [
            upper.difference(output).checked()?,
            output.difference(lower).checked()?,
        ];
        // An inactive driver does not evaluate a possibly singular active
        // input law. Its passive material remains connected.
        if !powered {
            let zero = Point::constant(0.);
            return Ok(CommandPoint {
                raw: zero,
                selected: zero,
                affine: None,
                multiplier: Point::constant(1.),
                magnitude: 1.,
                override_current: None,
                drops,
                powered,
            });
        }
        let override_current = if matches!(mode, SampleMode::Dynamic) {
            None
        } else {
            self.bias_command.map(|volts| volts * self.gain.abs())
        };
        // Bias evaluates only the explicit constant command; its Newton
        // derivative does not depend on the input, multiplier or clamps.
        if matches!(mode, SampleMode::Bias) && override_current.is_some() {
            let zero = Point::constant(0.);
            return Ok(CommandPoint {
                raw: zero,
                selected: zero,
                affine: None,
                multiplier: Point::constant(1.),
                magnitude: 1.,
                override_current,
                drops,
                powered,
            });
        }
        let raw = self
            .input(values, upper, lower)?
            .scaled(self.gain.signum())
            .checked()?;
        let (selector, affine) = self.bounded(raw, lower.difference(output));
        let multiplier = self
            .multiplier
            .map_or(Point::constant(1.), |(indices, offset)| {
                let [positive, negative] = indices.map(|index| Point::variable(index, values));
                positive.difference(negative).shifted(offset)
            });
        Ok(CommandPoint {
            raw,
            selected: selector.checked()?,
            affine: affine.map(Point::checked).transpose()?,
            multiplier: multiplier.checked()?,
            magnitude: self.gain.abs(),
            override_current,
            drops,
            powered,
        })
    }
}
