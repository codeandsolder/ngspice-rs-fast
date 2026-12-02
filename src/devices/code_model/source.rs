//! Source-level native code-model schemas. Port defaults, parameter shapes and
//! vector dimensions are shared by parsing, normalized emission and binding.
use crate::netlist::ast::{
    CodePortKind, DeviceInstance, ModelCard, ParameterAssignment, ParameterKind,
};
use crate::primitives::{Real, SpiceError, SpiceResult, parse_spice_number};

/// Registered source-level A-instance model.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SourceModel {
    /// Rational voltage/current transfer.
    RationalTransfer,
    /// Tabulated complex AC transfer.
    FrequencyTransfer,
    /// Prepared polar response with explicit boundary policies.
    PolarTransfer,
    /// Qualified analog receivers with event logic output.
    LogicEvent,
    /// A fixed digital source without input terminals.
    LogicConstant,
    /// Ordered differential-voltage ranges with independent occurrence history.
    LogicRange,
    /// Ideal digital-to-voltage bridge.
    LogicVoltage,
    /// Digital drive-selected passive conductance.
    LogicConductance,
    /// Physical binary resistor ladder with differential receivers.
    ResistorLadder,
    /// Complementary current driver with explicit rail compliance.
    ComplementaryDriver,
    /// Complementary rail-powered logic gate.
    RailPoweredGate,
    /// Timed conductance switch.
    TimedSwitch,
    /// Cubic logarithmic or linear PSpice-style switch.
    PSwitch,
    /// Exponential or linear analog switch.
    ASwitch,
    /// Exact native multiwinding ideal transformer.
    IdealTransformer,
    /// Finite ordered winding constraint with explicit regularization.
    RegularizedTransformer,
}

/// Static parameter representation accepted by a source model.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ParameterShape {
    /// Finite real or scoped scalar expression.
    Real,
    /// Exact integer or scoped scalar expression.
    Integer,
    /// Boolean literal or scoped scalar expression producing 0 or 1.
    Boolean,
    /// Vector of finite numeric coefficients.
    RealVector,
    /// Vector of exact integer values.
    IntegerVector,
    /// Vector of boolean values.
    BooleanVector,
}

impl ParameterShape {
    /// Whether a bracketed array is required.
    #[must_use = "the shape determines whether a parameter requires bracketed grouping"]
    pub const fn vector(self) -> bool {
        matches!(
            self,
            Self::RealVector | Self::IntegerVector | Self::BooleanVector
        )
    }

    /// Whether literal boolean spellings are accepted.
    #[must_use = "the result determines whether boolean spellings are valid"]
    pub const fn boolean(self) -> bool {
        matches!(self, Self::Boolean | Self::BooleanVector)
    }
}

/// One ordered scalar/vector port declaration.
#[derive(Clone, Copy, Debug)]
pub struct PortSpec {
    /// Kind for unmarked terminals.
    pub default: CodePortKind,
    /// Explicitly permitted terminal types.
    pub allowed: &'static [CodePortKind],
    /// Required bracket grouping.
    pub vector: bool,
    /// Whether inversion is meaningful on this port.
    pub inversion: bool,
}

use CodePortKind::{
    BranchCurrent, Conductance, ConductanceDifferential, Current, CurrentDifferential, Digital,
    Voltage, VoltageDifferential,
};
const ANALOG: &[CodePortKind] = &[Voltage, VoltageDifferential];
const TRANSFER: &[CodePortKind] = &[Voltage, VoltageDifferential, Current, CurrentDifferential];
const EVENT: &[CodePortKind] = &[Digital];
const LOGIC_INPUT: &[CodePortKind] = &[Voltage, VoltageDifferential, Digital];
const BRANCH: &[CodePortKind] = &[ConductanceDifferential];

impl PortSpec {
    const fn new(
        default: CodePortKind,
        allowed: &'static [CodePortKind],
        vector: bool,
        inversion: bool,
    ) -> Self {
        Self {
            default,
            allowed,
            vector,
            inversion,
        }
    }
}

impl SourceModel {
    /// Registered model type, without applying node aliasing.
    #[must_use = "the lookup result identifies the registered source model or an unsupported name"]
    pub const fn from_base(base: &str) -> Option<Self> {
        if base.eq_ignore_ascii_case("s_xfer") {
            Some(Self::RationalTransfer)
        } else if base.eq_ignore_ascii_case("xfer") {
            Some(Self::FrequencyTransfer)
        } else if base.eq_ignore_ascii_case("polar_xfer") {
            Some(Self::PolarTransfer)
        } else if base.eq_ignore_ascii_case("preprocess_logic_event") {
            Some(Self::LogicEvent)
        } else if base.eq_ignore_ascii_case("preprocess_logic_constant") {
            Some(Self::LogicConstant)
        } else if base.eq_ignore_ascii_case("preprocess_logic_range") {
            Some(Self::LogicRange)
        } else if base.eq_ignore_ascii_case("preprocess_logic_voltage") {
            Some(Self::LogicVoltage)
        } else if base.eq_ignore_ascii_case("preprocess_logic_conductance") {
            Some(Self::LogicConductance)
        } else if base.eq_ignore_ascii_case("resistor_ladder_dac") {
            Some(Self::ResistorLadder)
        } else if base.eq_ignore_ascii_case("complementary_driver") {
            Some(Self::ComplementaryDriver)
        } else if base.eq_ignore_ascii_case("rail_powered_gate") {
            Some(Self::RailPoweredGate)
        } else if base.eq_ignore_ascii_case("preprocess_timed_switch") {
            Some(Self::TimedSwitch)
        } else if base.eq_ignore_ascii_case("pswitch") {
            Some(Self::PSwitch)
        } else if base.eq_ignore_ascii_case("aswitch") {
            Some(Self::ASwitch)
        } else if base.eq_ignore_ascii_case("ideal_transformer") {
            Some(Self::IdealTransformer)
        } else if base.eq_ignore_ascii_case("regularized_transformer") {
            Some(Self::RegularizedTransformer)
        } else {
            None
        }
    }

    /// Ordered terminal groups and their default domains.
    #[must_use = "the port specifications are required to bind terminal groups in source order"]
    pub const fn ports(self) -> &'static [PortSpec] {
        const TRANSFER_PORTS: &[PortSpec] = &[
            PortSpec::new(Voltage, TRANSFER, false, false),
            PortSpec::new(Voltage, TRANSFER, false, false),
        ];
        const LOGIC_PORTS: &[PortSpec] = &[
            PortSpec::new(Voltage, LOGIC_INPUT, true, true),
            PortSpec::new(Digital, EVENT, false, false),
        ];
        const CONSTANT_PORTS: &[PortSpec] = &[PortSpec::new(Digital, EVENT, false, false)];
        const RANGE_PORTS: &[PortSpec] = &[
            PortSpec::new(Voltage, ANALOG, false, false),
            PortSpec::new(Digital, EVENT, false, false),
        ];
        const VOLTAGE_PORTS: &[PortSpec] = &[
            PortSpec::new(Digital, EVENT, false, true),
            PortSpec::new(Voltage, ANALOG, false, false),
        ];
        const CONDUCTANCE_PORTS: &[PortSpec] = &[
            PortSpec::new(Digital, EVENT, false, true),
            PortSpec::new(ConductanceDifferential, BRANCH, false, false),
        ];
        const RAIL_GATE_PORTS: &[PortSpec] = &[
            PortSpec::new(VoltageDifferential, &[VoltageDifferential], false, false),
            PortSpec::new(Voltage, &[Voltage], true, false),
            PortSpec::new(Voltage, &[Voltage], true, false),
        ];
        const SWITCH_PORTS: &[PortSpec] = &[
            PortSpec::new(
                VoltageDifferential,
                &[
                    Voltage,
                    VoltageDifferential,
                    Current,
                    CurrentDifferential,
                    BranchCurrent,
                ],
                false,
                false,
            ),
            PortSpec::new(ConductanceDifferential, BRANCH, false, false),
        ];
        const PSWITCH_PORTS: &[PortSpec] = &[
            PortSpec::new(
                ConductanceDifferential,
                &[Conductance, ConductanceDifferential],
                false,
                false,
            ),
            PortSpec::new(ConductanceDifferential, BRANCH, false, false),
        ];
        const ASWITCH_PORTS: &[PortSpec] = &[
            PortSpec::new(
                Voltage,
                &[
                    Voltage,
                    VoltageDifferential,
                    Current,
                    CurrentDifferential,
                    BranchCurrent,
                ],
                false,
                false,
            ),
            PortSpec::new(ConductanceDifferential, BRANCH, false, false),
        ];
        const DRIVER_PORTS: &[PortSpec] = &[
            PortSpec::new(VoltageDifferential, ANALOG, false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
        ];
        const LADDER_PORTS: &[PortSpec] = &[
            PortSpec::new(VoltageDifferential, ANALOG, true, false),
            PortSpec::new(VoltageDifferential, ANALOG, false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
            PortSpec::new(Voltage, &[Voltage], false, false),
        ];
        const TRANSFORMER_PORTS: &[PortSpec] =
            &[PortSpec::new(ConductanceDifferential, BRANCH, true, false)];
        match self {
            Self::IdealTransformer | Self::RegularizedTransformer => TRANSFORMER_PORTS,
            Self::PSwitch => PSWITCH_PORTS,
            Self::ASwitch => ASWITCH_PORTS,
            Self::RationalTransfer | Self::FrequencyTransfer | Self::PolarTransfer => {
                TRANSFER_PORTS
            }
            Self::LogicEvent => LOGIC_PORTS,
            Self::LogicConstant => CONSTANT_PORTS,
            Self::LogicRange => RANGE_PORTS,
            Self::LogicVoltage => VOLTAGE_PORTS,
            Self::LogicConductance => CONDUCTANCE_PORTS,
            Self::TimedSwitch => SWITCH_PORTS,
            Self::ResistorLadder => LADDER_PORTS,
            Self::ComplementaryDriver => DRIVER_PORTS,
            Self::RailPoweredGate => RAIL_GATE_PORTS,
        }
    }

    /// Shape of a declared static setter. Unknown setters are rejected during
    /// model binding, after source expressions have been evaluated.
    #[must_use = "the shape determines how the static setter must be interpreted"]
    pub fn parameter(self, name: &str) -> Option<ParameterShape> {
        use ParameterShape::{Boolean, BooleanVector, Integer, IntegerVector, Real, RealVector};
        match self {
            Self::IdealTransformer => (name == "turns").then_some(RealVector),
            Self::RegularizedTransformer => match name {
                "turns" => Some(RealVector),
                "edge_resistance" | "shunt_conductance" => Some(Real),
                _ => None,
            },
            Self::RationalTransfer => match name {
                "num_coeff" | "den_coeff" | "int_ic" => Some(RealVector),
                "gain" | "denormalized_freq" | "in_offset" => Some(Real),
                _ => None,
            },
            Self::FrequencyTransfer => match name {
                "table" => Some(RealVector),
                "r_i" | "db" | "rad" => Some(Boolean),
                "span" | "offset" => Some(Integer),
                _ => None,
            },
            Self::PolarTransfer => match name {
                "table" => Some(RealVector),
                "dc_gain" | "scale" | "delf" | "maxf" | "causal_tol" => Some(Real),
                "low_policy" | "high_policy" => Some(Integer),
                _ => None,
            },
            Self::LogicConstant => match name {
                "ic" | "strength" | "override_margin" => Some(Integer),
                "strength_paths" => Some(IntegerVector),
                "zero_rank_competes" => Some(Boolean),
                "output_capacitance" => Some(Real),
                _ => None,
            },
            Self::LogicEvent => Self::logic_event_parameter(name),
            Self::LogicRange => match name {
                "ranges" => Some(RealVector),
                "sample_frequency" | "output_capacitance" => Some(Real),
                "initial_range" | "gap_policy" | "override_margin" | "sample_stride" => {
                    Some(Integer)
                }
                "zero_rank_competes" => Some(Boolean),
                "gap_drive" => Some(IntegerVector),
                _ => None,
            },
            Self::LogicVoltage => match name {
                "out_low" | "out_high" => Some(Real),
                _ => None,
            },
            Self::PSwitch | Self::ASwitch => match name {
                "cntl_on" | "cntl_off" | "r_on" | "r_off" => Some(Real),
                "log" => Some(Boolean),
                "r_cntl_in" if self == Self::PSwitch => Some(Real),
                "limit" if self == Self::ASwitch => Some(Boolean),
                _ => None,
            },
            Self::LogicConductance => match name {
                "conductance"
                | "conductance_by_rank"
                | "conductance_by_state"
                | "resistance_duration" => Some(RealVector),
                "resistance_shape" | "resistance_clock_frequency" | "input_capacitance" => {
                    Some(Real)
                }
                "resistance_geometric" => Some(Boolean),
                "initial_state" => Some(Integer),
                _ => None,
            },
            Self::ComplementaryDriver => match name {
                "resistance"
                | "crossover"
                | "compliance"
                | "leakage"
                | "timetol"
                | "ac_compliance_scale"
                | "voltage_noise"
                | "current_noise" => Some(Real),
                "initial_power" | "ac_clamp" | "noise_clamp" => Some(Boolean),
                _ => None,
            },
            Self::ResistorLadder => match name {
                "resistance" | "off_conductance" | "isolation_conductance" | "timetol" => {
                    Some(Real)
                }
                "high_termination" | "initial_power" | "thermal" => Some(Boolean),
                "initial_bits" => Some(BooleanVector),
                _ => None,
            },
            Self::RailPoweredGate => match name {
                "operation" => Some(Integer),
                "ic" => Some(Boolean),
                "source_resistance"
                | "sink_resistance"
                | "impedance_multiplier"
                | "cap_upper"
                | "cap_lower"
                | "off_upper_scale"
                | "off_lower_scale"
                | "damping_scale"
                | "minimum_supply"
                | "threshold_offset"
                | "rise_time"
                | "fall_time"
                | "rise_delay"
                | "fall_delay"
                | "timetol" => Some(Real),
                _ => None,
            },
            Self::TimedSwitch => match name {
                "ron" | "roff" | "vt" | "vh" | "ton" | "toff" | "td_on" | "td_off" | "timetol" => {
                    Some(Real)
                }
                "ic" | "delay_policy" | "threshold_policy" => Some(Integer),
                "instantaneous" | "inclusive_rise" => Some(Boolean),
                _ => None,
            },
        }
    }

    fn logic_event_parameter(name: &str) -> Option<ParameterShape> {
        use ParameterShape::{Boolean, BooleanVector, Integer, IntegerVector, Real, RealVector};
        match name {
            "operation" | "ic" | "strength" | "override_margin" | "group_width" => Some(Integer),
            "gate_enable" | "zero_rank_competes" | "inertial" => Some(Boolean),
            "delay"
            | "low"
            | "high"
            | "output_capacitance"
            | "pulse_reject"
            | "delay_grid_frequency" => Some(Real),
            "input_capacitance"
            | "load_resistance"
            | "delay_paths"
            | "delay_windows"
            | "delay_gate"
            | "delay_preset"
            | "delay_clear"
            | "delay_gate_windows"
            | "delay_preset_windows"
            | "delay_clear_windows"
            | "timing_setup"
            | "timing_hold"
            | "timing_clock_min"
            | "timing_async_min"
            | "timing_enable_setup"
            | "timing_enable_hold"
            | "timing_recovery" => Some(RealVector),
            "inverted" => Some(BooleanVector),
            "rx_ic" | "async_policy" | "edge_enable" | "strength_paths" | "timing_violation" => {
                Some(IntegerVector)
            }
            _ => None,
        }
    }

    /// Validate the complete typed connection list.
    ///
    /// # Errors
    /// Unknown domain, invalid grouping, inversion, missing or extra ports.
    pub fn validate_ports(self, instance: &DeviceInstance) -> SpiceResult<()> {
        let invalid = |message| SpiceError::parse(instance.location.clone(), message);
        let schema_ports = self.ports();
        if !instance.nodes.is_empty()
            || !instance.parameters.is_empty()
            || instance.code_ports.len() != schema_ports.len()
        {
            return Err(invalid(
                "invalid A-instance port count or instance parameters",
            ));
        }
        for (index, (port, spec)) in instance.code_ports.iter().zip(schema_ports).enumerate() {
            if port.vector != spec.vector
                || port.terminals.is_empty()
                || (!spec.vector && port.terminals.len() != 1)
            {
                return Err(invalid("A-instance port grouping does not match model"));
            }
            for terminal in &port.terminals {
                let kind = terminal.kind;
                if !spec.allowed.contains(&kind)
                    || terminal.negative.is_some() != kind.differential()
                    || (terminal.inverted && (!spec.inversion || kind != Digital))
                    || (terminal.positive.eq_ignore_ascii_case("null")
                        && !(self == Self::RailPoweredGate && index > 0))
                    || terminal
                        .negative
                        .as_ref()
                        .is_some_and(|node| node.eq_ignore_ascii_case("null"))
                {
                    return Err(invalid("invalid A-instance terminal shape"));
                }
            }
        }
        Ok(())
    }

    /// Validate static parameter names and shapes, including all duplicate
    /// setters before the model applies their values in source order.
    ///
    /// # Errors
    /// Unknown, unresolved, nonfinite or incompatible parameter.
    pub fn validate_parameters(self, card: &ModelCard) -> SpiceResult<()> {
        for parameter in &card.parameters {
            let shape = self.parameter(&parameter.name).ok_or_else(|| {
                SpiceError::parse(
                    parameter.location.clone(),
                    format!("unknown {} parameter {}", card.base, parameter.name),
                )
            })?;
            if shape.vector() {
                for value in numeric_vector(parameter)? {
                    validate_value(parameter, shape, value)?;
                }
            } else {
                validate_value(parameter, shape, numeric_scalar(parameter)?)?;
            }
        }
        Ok(())
    }
}

pub(in crate::devices) fn numeric_scalar(parameter: &ParameterAssignment) -> SpiceResult<Real> {
    parse_spice_number(&parameter.value)
        .filter(|value| value.is_finite() && parameter.kind == ParameterKind::Scalar)
        .ok_or_else(|| {
            SpiceError::parse(
                parameter.location.clone(),
                "expected finite resolved scalar",
            )
        })
}

pub(in crate::devices) fn numeric_vector(
    parameter: &ParameterAssignment,
) -> SpiceResult<Vec<Real>> {
    let ParameterKind::NumericVector(entries) = &parameter.kind else {
        return Err(SpiceError::parse(
            parameter.location.clone(),
            "expected resolved numeric vector",
        ));
    };
    entries
        .iter()
        .map(|entry| {
            parse_spice_number(&entry.source.text)
                .filter(|value| value.is_finite() && entry.expression.is_none())
                .ok_or_else(|| {
                    SpiceError::parse(
                        entry.source.location.clone(),
                        "expected finite resolved vector entry",
                    )
                })
        })
        .collect()
}

fn validate_value(
    parameter: &ParameterAssignment,
    shape: ParameterShape,
    value: Real,
) -> SpiceResult<()> {
    let valid = match shape {
        ParameterShape::Integer | ParameterShape::IntegerVector => value.fract() == 0.,
        ParameterShape::Boolean | ParameterShape::BooleanVector => matches!(value, 0. | 1.),
        ParameterShape::Real | ParameterShape::RealVector => true,
    };
    if !valid {
        return Err(SpiceError::parse(
            parameter.location.clone(),
            "invalid integer or boolean code-model parameter",
        ));
    }
    Ok(())
}

use super::pulse::PulseFilter;
use super::sequential_timing::TimingSpec;
use super::source_logic::{
    AsyncPolicy, CausalPaths, DriveStrengths, EdgeEnablePolicy, LogicKernel, Operation,
};
use super::window_delays::WindowPaths;
use super::{
    Adc, AnalogOutputConfig, AnalogOutputDevice, ConductanceConfig, DacConfig, DelayMode, Delays,
    Drive, GapPolicy, Logic, OutputPort, RangeReceiver, Strength, VoltageRange,
};
use crate::analysis::digital::{
    AdcBinding, AnalogOutputBinding, NativeTopology, NetId, Network, RangeBinding, ReceiverBinding,
};
use crate::devices::circuit::ElaboratedDevice;
use crate::devices::models::{PreparationKey, ResolvedModel};
use crate::devices::{Device, ElaborationLimits};
use crate::netlist::ast::CodeTerminal;
use crate::primitives::{NodeAppend, NodeId};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
struct LogicMaterial {
    operation: Real,
    delays: Delays,
    windows: Option<super::WindowDelays>,
    window_paths: WindowPaths,
    causal: CausalPaths,
    inertial: bool,
    pulse: Option<PulseFilter>,
    initial: Logic,
    strength: DriveStrengths,
    margin: Option<std::num::NonZeroU8>,
    zero_rank: Option<super::ZeroRank>,
    input_capacitance: Option<Vec<Real>>,
    output_capacitance: Real,
    load_resistance: Option<[Real; 3]>,
    delay_grid_frequency: Option<Real>,
    asynchronous: Option<AsyncPolicy>,
    edge_enable: Option<EdgeEnablePolicy>,
    group_width: Option<std::num::NonZeroUsize>,
    gate_enable: Option<Logic>,
    timing: TimingSpec,
    low: Real,
    high: Real,
    inverted: Option<Vec<bool>>,
    receiver_initial: Option<Vec<Logic>>,
}

impl Default for LogicMaterial {
    fn default() -> Self {
        Self {
            operation: 0.,
            delays: Delays::ZERO,
            windows: None,
            window_paths: WindowPaths::default(),
            causal: CausalPaths::default(),
            inertial: true,
            pulse: None,
            initial: Logic::Zero,
            strength: DriveStrengths::uniform(Strength::STRONG),
            margin: None,
            zero_rank: None,
            input_capacitance: None,
            output_capacitance: 0.,
            load_resistance: None,
            delay_grid_frequency: None,
            asynchronous: None,
            edge_enable: None,
            group_width: None,
            gate_enable: None,
            timing: TimingSpec::default(),
            low: 2.,
            high: 3.,
            inverted: None,
            receiver_initial: None,
        }
    }
}

fn binary(value: Real) -> SpiceResult<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(SpiceError::circuit("expected binary code-model parameter")),
    }
}

fn logic(value: Real) -> SpiceResult<Logic> {
    Ok(if binary(value)? {
        Logic::One
    } else {
        Logic::Zero
    })
}

fn three_logic(value: Real) -> SpiceResult<Logic> {
    if matches!(value, 2.) {
        Ok(Logic::Unknown)
    } else {
        logic(value)
    }
}

fn rank(value: Real) -> SpiceResult<Strength> {
    Strength::from_rank(
        crate::primitives::exact_nonnegative_integer(value)
            .ok_or_else(|| SpiceError::circuit("invalid digital strength rank"))?,
    )
}

fn strength_margin(value: Real) -> SpiceResult<std::num::NonZeroU8> {
    crate::primitives::exact_nonnegative_integer::<u8>(value)
        .filter(|&value| value <= 64)
        .and_then(std::num::NonZeroU8::new)
        .ok_or_else(|| SpiceError::circuit("invalid digital net strength margin"))
}

fn zero_rank_policy(value: Real) -> SpiceResult<super::ZeroRank> {
    Ok(if binary(value)? {
        super::ZeroRank::Competing
    } else {
        super::ZeroRank::Disconnected
    })
}

fn resolution_policy(
    margin: Option<std::num::NonZeroU8>,
    zero_rank: Option<super::ZeroRank>,
) -> SpiceResult<Option<super::ResolutionPolicy>> {
    if margin.is_some() || zero_rank.is_some() {
        Ok(Some(super::ResolutionPolicy::new(
            margin.unwrap_or(std::num::NonZeroU8::MIN),
            zero_rank.unwrap_or_default(),
        )?))
    } else {
        Ok(None)
    }
}

fn nonnegative(value: Real) -> SpiceResult<Real> {
    if value.is_finite() && value >= 0. {
        Ok(value)
    } else {
        Err(SpiceError::circuit(
            "invalid digital electrical loading parameter",
        ))
    }
}

fn window_delays(values: &[Real]) -> SpiceResult<super::WindowDelays> {
    use crate::analysis::digital::timing::DelayWindow;
    match values {
        [rmin, rmax, fmin, fmax] => Ok(super::WindowDelays::binary(
            DelayWindow::new(*rmin, *rmax)?,
            DelayWindow::new(*fmin, *fmax)?,
        )),
        [
            rise_min,
            rise_max,
            fall_min,
            fall_max,
            low_z_min,
            low_z_max,
            high_z_min,
            high_z_max,
            z_low_min,
            z_low_max,
            z_high_min,
            z_high_max,
        ] => Ok(super::WindowDelays::paths([
            DelayWindow::new(*rise_min, *rise_max)?,
            DelayWindow::new(*fall_min, *fall_max)?,
            DelayWindow::new(*low_z_min, *low_z_max)?,
            DelayWindow::new(*high_z_min, *high_z_max)?,
            DelayWindow::new(*z_low_min, *z_low_max)?,
            DelayWindow::new(*z_high_min, *z_high_max)?,
        ])),
        _ => Err(SpiceError::circuit(
            "delay window table requires four or twelve directional bounds",
        )),
    }
}

fn exact_delays(values: &[Real]) -> SpiceResult<Delays> {
    match values {
        [rise, fall] => Delays::new(*rise, *fall),
        [rise, fall, low_z, high_z, z_low, z_high] => {
            Delays::paths([*rise, *fall, *low_z, *high_z, *z_low, *z_high])
        }
        _ => Err(SpiceError::circuit(
            "delay path table requires two or six directional values",
        )),
    }
}

impl LogicMaterial {
    fn compile(schema: SourceModel, card: &ModelCard) -> SpiceResult<Self> {
        schema.validate_parameters(card)?;
        let mut material = Self::default();
        let mut timing_given = false;
        let mut strength_given = false;
        let mut mode_given = false;
        for parameter in &card.parameters {
            match parameter.name.as_str() {
                "operation" => material.operation = numeric_scalar(parameter)?,
                "group_width" => {
                    material.group_width = Some(
                        crate::primitives::exact_nonnegative_integer::<usize>(numeric_scalar(
                            parameter,
                        )?)
                        .and_then(std::num::NonZeroUsize::new)
                        .ok_or_else(|| SpiceError::circuit("invalid compound gate group width"))?,
                    );
                }
                "gate_enable" => material.gate_enable = Some(logic(numeric_scalar(parameter)?)?),
                "delay"
                | "delay_paths"
                | "delay_windows"
                | "delay_gate"
                | "delay_preset"
                | "delay_clear"
                | "delay_gate_windows"
                | "delay_preset_windows"
                | "delay_clear_windows" => {
                    material.bind_delay_parameter(parameter, &mut timing_given)?;
                }
                "inertial" | "pulse_reject" => {
                    if mode_given {
                        return Err(SpiceError::circuit(
                            "specify exactly one logic pulse policy",
                        ));
                    }
                    mode_given = true;
                    if parameter.name == "inertial" {
                        material.inertial = binary(numeric_scalar(parameter)?)?;
                    } else {
                        material.pulse = Some(PulseFilter::new(numeric_scalar(parameter)?)?);
                    }
                }
                "delay_grid_frequency" => {
                    let frequency = numeric_scalar(parameter)?;
                    if !frequency.is_finite() || frequency <= 0. {
                        return Err(SpiceError::circuit("invalid propagation grid frequency"));
                    }
                    material.delay_grid_frequency = Some(frequency);
                }
                "ic" => material.initial = three_logic(numeric_scalar(parameter)?)?,
                "zero_rank_competes" => {
                    material.zero_rank = Some(zero_rank_policy(numeric_scalar(parameter)?)?);
                }
                "strength" | "strength_paths" | "override_margin" | "input_capacitance"
                | "output_capacitance" | "load_resistance" => {
                    material.bind_electrical_parameter(parameter, &mut strength_given)?;
                }
                "async_policy"
                | "edge_enable"
                | "timing_setup"
                | "timing_hold"
                | "timing_enable_setup"
                | "timing_enable_hold"
                | "timing_clock_min"
                | "timing_async_min"
                | "timing_recovery"
                | "timing_violation" => {
                    material.bind_sequential_parameter(parameter)?;
                }
                "low" => material.low = numeric_scalar(parameter)?,
                "high" => material.high = numeric_scalar(parameter)?,
                "inverted" => {
                    material.inverted = Some(
                        numeric_vector(parameter)?
                            .into_iter()
                            .map(binary)
                            .collect::<SpiceResult<_>>()?,
                    );
                }
                "rx_ic" => {
                    material.receiver_initial = Some(
                        numeric_vector(parameter)?
                            .into_iter()
                            .map(logic)
                            .collect::<SpiceResult<_>>()?,
                    );
                }
                _ => return Err(SpiceError::circuit("unregistered logic parameter")),
            }
        }
        if material.window_paths.any() && material.windows.is_none() {
            material.windows = Some(super::WindowDelays::exact(material.delays));
        }
        if material.windows.is_some() && !mode_given {
            material.inertial = false;
        }
        Adc::qualified(material.low, material.high, Logic::Zero, false)?;
        Ok(material)
    }

    fn bind_sequential_parameter(&mut self, parameter: &ParameterAssignment) -> SpiceResult<()> {
        match parameter.name.as_str() {
            "async_policy" => {
                let [preset, clear, both, retained]: [Real; 4] = numeric_vector(parameter)?.try_into()
                        .map_err(|_| SpiceError::circuit("async_policy requires preset level, clear level, simultaneous output and retained bit"))?;
                self.asynchronous = Some(AsyncPolicy {
                    preset: logic(preset)?,
                    clear: logic(clear)?,
                    both: three_logic(both)?,
                    both_retained: three_logic(retained)?,
                });
            }
            "edge_enable" => {
                let [rise, fall]: [Real; 2] =
                    numeric_vector(parameter)?.try_into().map_err(|_| {
                        SpiceError::circuit("edge_enable requires rising and falling enable levels")
                    })?;
                self.edge_enable = Some(EdgeEnablePolicy::new([logic(rise)?, logic(fall)?]));
            }
            "timing_setup"
            | "timing_hold"
            | "timing_enable_setup"
            | "timing_enable_hold"
            | "timing_clock_min"
            | "timing_async_min"
            | "timing_recovery" => {
                self.timing
                    .set_vector(&parameter.name, numeric_vector(parameter)?)?;
            }
            "timing_violation" => self.timing.set_policies(numeric_vector(parameter)?)?,
            _ => {
                return Err(SpiceError::circuit(
                    "unregistered sequential timing parameter",
                ));
            }
        }
        Ok(())
    }

    fn bind_delay_parameter(
        &mut self,
        parameter: &ParameterAssignment,
        timing_given: &mut bool,
    ) -> SpiceResult<()> {
        match parameter.name.as_str() {
            "delay" | "delay_paths" => {
                if *timing_given {
                    return Err(SpiceError::circuit(
                        "specify exactly one logic timing declaration",
                    ));
                }
                *timing_given = true;
                self.delays = if parameter.name == "delay" {
                    let delay = numeric_scalar(parameter)?;
                    Delays::new(delay, delay)?
                } else {
                    exact_delays(&numeric_vector(parameter)?)?
                };
            }
            "delay_windows" => {
                if *timing_given {
                    return Err(SpiceError::circuit(
                        "specify exactly one logic timing declaration",
                    ));
                }
                *timing_given = true;
                self.windows = Some(window_delays(&numeric_vector(parameter)?)?);
            }
            "delay_gate"
            | "delay_preset"
            | "delay_clear"
            | "delay_gate_windows"
            | "delay_preset_windows"
            | "delay_clear_windows" => {
                let (exact, window) = match parameter.name.as_str() {
                    "delay_gate" | "delay_gate_windows" => {
                        (&mut self.causal.gate, &mut self.window_paths.gate)
                    }
                    "delay_preset" | "delay_preset_windows" => {
                        (&mut self.causal.preset, &mut self.window_paths.preset)
                    }
                    _ => (&mut self.causal.clear, &mut self.window_paths.clear),
                };
                if exact.is_some() || window.is_some() {
                    return Err(SpiceError::circuit(
                        "duplicate causal propagation path declaration",
                    ));
                }
                let values = numeric_vector(parameter)?;
                if parameter.name.ends_with("_windows") {
                    *window = Some(window_delays(&values)?);
                } else {
                    *exact = Some(exact_delays(&values)?);
                }
            }
            _ => return Err(SpiceError::circuit("unregistered logic delay parameter")),
        }
        Ok(())
    }

    fn bind_electrical_parameter(
        &mut self,
        parameter: &ParameterAssignment,
        strength_given: &mut bool,
    ) -> SpiceResult<()> {
        match parameter.name.as_str() {
            "strength" | "strength_paths" => {
                if *strength_given {
                    return Err(SpiceError::circuit(
                        "specify exactly one logic strength declaration",
                    ));
                }
                *strength_given = true;
                self.strength = if parameter.name == "strength" {
                    DriveStrengths::uniform(match numeric_scalar(parameter)? {
                        1. => Strength::RESISTIVE,
                        2. => Strength::STRONG,
                        _ => {
                            return Err(SpiceError::circuit(
                                "logic strength must be resistive (1) or strong (2)",
                            ));
                        }
                    })
                } else {
                    let [low, high, unknown]: [Real; 3] = numeric_vector(parameter)?
                        .try_into()
                        .map_err(|_| SpiceError::circuit("strength_paths requires L/H/X ranks"))?;
                    DriveStrengths([rank(low)?, rank(high)?, rank(unknown)?])
                };
            }
            "override_margin" => {
                self.margin = Some(strength_margin(numeric_scalar(parameter)?)?);
            }
            "input_capacitance" => {
                self.input_capacitance = Some(
                    numeric_vector(parameter)?
                        .into_iter()
                        .map(nonnegative)
                        .collect::<SpiceResult<_>>()?,
                );
            }
            "output_capacitance" => {
                self.output_capacitance = nonnegative(numeric_scalar(parameter)?)?;
            }
            "load_resistance" => {
                let values: [Real; 3] = numeric_vector(parameter)?
                    .into_iter()
                    .map(nonnegative)
                    .collect::<SpiceResult<Vec<_>>>()?
                    .try_into()
                    .map_err(|_| {
                        SpiceError::circuit("load_resistance requires L/H/Z resistances")
                    })?;
                self.load_resistance = Some(values);
            }
            _ => {
                return Err(SpiceError::circuit(
                    "unregistered logic electrical parameter",
                ));
            }
        }
        Ok(())
    }

    fn bind(
        &self,
        schema: SourceModel,
        terminals: &[CodeTerminal],
        nodes: &mut NodeAppend<'_>,
    ) -> SpiceResult<(LogicKernel, Vec<LogicInput>, Vec<NodeId>)> {
        let inputs = terminals.len();
        if self
            .inverted
            .as_ref()
            .is_some_and(|values| values.len() != inputs)
            || self
                .receiver_initial
                .as_ref()
                .is_some_and(|values| values.len() != inputs)
            || self
                .input_capacitance
                .as_ref()
                .is_some_and(|values| values.len() != inputs)
        {
            return Err(SpiceError::circuit(
                "logic parameter vector length must match input port",
            ));
        }
        let mut invert = Vec::with_capacity(inputs);
        let mut bindings = Vec::with_capacity(inputs);
        let mut analog = Vec::with_capacity(inputs.saturating_mul(2));
        for (index, terminal) in terminals.iter().enumerate() {
            let inverted = self.inverted.as_ref().is_some_and(|values| values[index]);
            let capacitance = self
                .input_capacitance
                .as_ref()
                .map_or(0., |values| values[index]);
            if terminal.kind == Digital {
                invert.push(terminal.inverted ^ inverted);
                bindings.push(LogicInput::Digital {
                    name: terminal.positive.clone(),
                    capacitance,
                });
            } else {
                if capacitance != 0. {
                    return Err(SpiceError::circuit(
                        "analog receiver capacitance must be a physical circuit element",
                    ));
                }
                invert.push(false);
                let terminals = analog_pair(terminal, nodes)?;
                analog.extend(terminals);
                bindings.push(LogicInput::Analog {
                    terminals,
                    thresholds: Adc::qualified(
                        self.low,
                        self.high,
                        self.receiver_initial
                            .as_ref()
                            .map_or(Logic::Zero, |values| values[index]),
                        inverted,
                    )?,
                });
            }
        }
        let operation = if schema == SourceModel::LogicConstant {
            Operation::Constant(self.initial)
        } else {
            Operation::from_value(
                self.operation,
                inputs,
                self.asynchronous,
                self.edge_enable,
                self.group_width,
                self.gate_enable,
            )?
        };
        self.causal.validate(operation)?;
        if self.window_paths.gate.is_some() && !operation.has_gate_path() {
            return Err(SpiceError::circuit(
                "gate propagation windows require transparent storage",
            ));
        }
        if (self.window_paths.preset.is_some() || self.window_paths.clear.is_some())
            && !operation.has_async_paths()
        {
            return Err(SpiceError::circuit(
                "asynchronous propagation windows require preset/clear ports",
            ));
        }
        let timing = self.timing.bind(operation, inputs)?;
        let kernel = LogicKernel {
            operation,
            timing,
            inputs,
            initial: self.initial,
            delays: self.delays,
            causal: self.causal,
            pulse: self.pulse,
            mode: if self.inertial {
                DelayMode::Inertial
            } else {
                DelayMode::Transport
            },
            strength: self.strength,
            invert,
        };
        Ok((kernel, bindings, analog))
    }
}

#[derive(Debug)]
enum LogicInput {
    Analog {
        terminals: [NodeId; 2],
        thresholds: Adc,
    },
    Digital {
        name: String,
        capacitance: Real,
    },
}

#[derive(Debug)]
struct LogicReceiverDevice {
    name: String,
    model: String,
    terminals: Vec<NodeId>,
    output: String,
    kernel: LogicKernel,
    windows: Option<super::WindowDelays>,
    window_paths: WindowPaths,
    resolution: Option<super::ResolutionPolicy>,
    output_capacitance: Real,
    load_resistance: Option<[Real; 3]>,
    delay_grid_frequency: Option<Real>,
    inputs: Vec<LogicInput>,
}

impl Device for LogicReceiverDevice {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn model_name(&self) -> Option<&str> {
        Some(&self.model)
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn setup_matrix(
        &self,
        _setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        Ok(true)
    }
    fn stamp(&self, _context: &mut crate::devices::StampContext<'_>) -> SpiceResult<()> {
        Ok(())
    }
    fn assemble_linear(
        &self,
        _context: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        Ok(())
    }
}

#[derive(Debug)]
struct RangeReceiverDevice {
    name: String,
    model: String,
    terminals: [NodeId; 2],
    output: String,
    receiver: RangeReceiver,
    output_capacitance: Real,
    resolution: Option<super::ResolutionPolicy>,
}

impl Device for RangeReceiverDevice {
    fn name(&self) -> &str {
        &self.name
    }
    fn designator(&self) -> char {
        'a'
    }
    fn model_name(&self) -> Option<&str> {
        Some(&self.model)
    }
    fn terminals(&self) -> &[NodeId] {
        &self.terminals
    }
    fn setup_matrix(&self, _: &mut crate::devices::setup::MatrixSetup<'_>) -> SpiceResult<bool> {
        Ok(true)
    }
    fn stamp(&self, _: &mut crate::devices::StampContext<'_>) -> SpiceResult<()> {
        Ok(())
    }
    fn assemble_linear(
        &self,
        _: &mut crate::devices::linear::LinearContext<'_>,
    ) -> SpiceResult<()> {
        Ok(())
    }
}

fn range_drive(value: Real, strength: Real) -> SpiceResult<Drive> {
    let logic = match value {
        0. => Logic::Zero,
        1. => Logic::One,
        2. => Logic::Unknown,
        3. => Logic::Rising,
        4. => Logic::Falling,
        _ => return Err(SpiceError::circuit("invalid receiver range logic code")),
    };
    Ok(Drive {
        logic,
        strength: rank(strength)?,
    })
}

struct RangeMaterial {
    receiver: RangeReceiver,
    output_capacitance: Real,
    resolution: Option<super::ResolutionPolicy>,
}

fn range_material(card: &ModelCard) -> SpiceResult<RangeMaterial> {
    SourceModel::LogicRange.validate_parameters(card)?;
    let mut ranges = Vec::new();
    let mut initial = 0;
    let mut gap = None;
    let mut frequency = None;
    let mut stride = None;
    let mut output_capacitance = 0.;
    let mut margin = None;
    let mut zero_rank = None;
    for parameter in &card.parameters {
        match parameter.name.as_str() {
            "ranges" => {
                let values = numeric_vector(parameter)?;
                let (entries, remainder) = values.as_chunks::<4>();
                if entries.is_empty() || !remainder.is_empty() {
                    return Err(SpiceError::circuit(
                        "ranges requires voltage-low, voltage-high, logic, strength tuples",
                    ));
                }
                ranges = entries
                    .iter()
                    .map(|&[lo, hi, logic, strength]| {
                        VoltageRange::new(lo, hi, range_drive(logic, strength)?)
                    })
                    .collect::<SpiceResult<_>>()?;
            }
            "sample_frequency" => frequency = Some(numeric_scalar(parameter)?),
            "sample_stride" => stride = Some(numeric_scalar(parameter)?),
            "output_capacitance" => output_capacitance = nonnegative(numeric_scalar(parameter)?)?,
            "override_margin" => {
                margin = Some(strength_margin(numeric_scalar(parameter)?)?);
            }
            "zero_rank_competes" => {
                zero_rank = Some(zero_rank_policy(numeric_scalar(parameter)?)?);
            }
            "initial_range" => {
                initial = crate::primitives::exact_nonnegative_integer(numeric_scalar(parameter)?)
                    .ok_or_else(|| SpiceError::circuit("invalid receiver initial range index"))?;
            }
            "gap_policy" | "gap_drive" => {
                if gap.is_some() {
                    return Err(SpiceError::circuit("specify one receiver gap policy"));
                }
                gap = Some(if parameter.name == "gap_policy" {
                    match numeric_scalar(parameter)? {
                        0. => GapPolicy::Error,
                        1. => GapPolicy::Nearest,
                        _ => return Err(SpiceError::circuit("invalid receiver gap policy")),
                    }
                } else {
                    let [logic, strength]: [Real; 2] =
                        numeric_vector(parameter)?.try_into().map_err(|_| {
                            SpiceError::circuit("gap_drive requires logic and strength")
                        })?;
                    GapPolicy::Drive(range_drive(logic, strength)?)
                });
            }
            _ => {
                return Err(SpiceError::circuit(
                    "unregistered ordered receiver parameter",
                ));
            }
        }
    }
    let receiver = RangeReceiver::new(ranges, initial, gap.unwrap_or(GapPolicy::Error))?;
    let receiver = match (frequency, stride) {
        (Some(frequency), stride) => {
            receiver.with_sampling_grid(frequency, stride.unwrap_or(1.))?
        }
        (None, None) => receiver,
        (None, Some(_)) => {
            return Err(SpiceError::circuit(
                "sample_stride requires sample_frequency",
            ));
        }
    };
    Ok(RangeMaterial {
        receiver,
        output_capacitance,
        resolution: resolution_policy(margin, zero_rank)?,
    })
}

#[derive(Clone, Debug)]
pub(crate) struct NativeOutputBinding {
    pub(crate) model: String,
    net: String,
    input_capacitance: Real,
}

pub(in crate::devices) fn analog_pair(
    terminal: &CodeTerminal,
    nodes: &mut NodeAppend<'_>,
) -> SpiceResult<[NodeId; 2]> {
    Ok([
        nodes.intern(&terminal.positive)?,
        nodes.intern(terminal.negative.as_deref().unwrap_or("0"))?,
    ])
}

fn voltage_material(card: &ModelCard) -> SpiceResult<[Real; 2]> {
    SourceModel::LogicVoltage.validate_parameters(card)?;
    let mut rails = [0., 1.];
    for parameter in &card.parameters {
        match parameter.name.as_str() {
            "out_low" => rails[0] = numeric_scalar(parameter)?,
            "out_high" => rails[1] = numeric_scalar(parameter)?,
            _ => return Err(SpiceError::circuit("unregistered voltage parameter")),
        }
    }
    Ok(rails)
}

fn resistance_slew(
    duration: Option<[Real; 6]>,
    shape: Option<Real>,
    geometric: bool,
    clock: Option<crate::primitives::ClockGrid>,
) -> SpiceResult<Option<super::conductance::ResistanceSlew>> {
    use super::conductance::{ResistanceLaw, ResistanceSlew};
    Ok(match (duration, shape, geometric) {
        (None, None, false) if clock.is_none() => None,
        (Some(duration), Some(shape), false) => Some(ResistanceSlew::new(
            duration,
            ResistanceLaw::NormalizedExponential { shape },
            clock,
        )?),
        (Some(duration), None, true) => Some(ResistanceSlew::new(
            duration,
            ResistanceLaw::Geometric,
            clock,
        )?),
        _ => {
            return Err(SpiceError::circuit(
                "resistance slew requires duration and exactly one interpolation law",
            ));
        }
    })
}

fn conductance_material(card: &ModelCard) -> SpiceResult<(ConductanceConfig, Real)> {
    SourceModel::LogicConductance.validate_parameters(card)?;
    let mut table = None;
    let mut duration = None;
    let mut shape = None;
    let mut geometric = None;
    let mut clock = None;
    let mut initial = None;
    let mut input_capacitance = 0.;
    for parameter in &card.parameters {
        match parameter.name.as_str() {
            "input_capacitance" => input_capacitance = nonnegative(numeric_scalar(parameter)?)?,
            "conductance" | "conductance_by_rank" | "conductance_by_state" => {
                if table.is_some() {
                    return Err(SpiceError::circuit("specify one electrical drive table"));
                }
                table = Some((numeric_vector(parameter)?, parameter.name.as_str()));
            }
            "initial_state" => {
                if initial.is_some() {
                    return Err(SpiceError::circuit("duplicate initial electrical state"));
                }
                initial = Some(
                    crate::primitives::exact_nonnegative_integer(numeric_scalar(parameter)?)
                        .ok_or_else(|| SpiceError::circuit("invalid initial electrical state"))?,
                );
            }
            "resistance_duration" => {
                if duration.is_some() {
                    return Err(SpiceError::circuit("duplicate resistance duration"));
                }
                let values: [Real; 6] = numeric_vector(parameter)?.try_into().map_err(|_| {
                    SpiceError::circuit("resistance_duration requires L H X R F Z durations")
                })?;
                duration = Some(values);
            }
            "resistance_shape" => {
                if shape.is_some() {
                    return Err(SpiceError::circuit("duplicate resistance shape"));
                }
                shape = Some(numeric_scalar(parameter)?);
            }
            "resistance_clock_frequency" => {
                if clock.is_some() {
                    return Err(SpiceError::circuit("duplicate resistance clock frequency"));
                }
                clock = Some(crate::primitives::ClockGrid::new(numeric_scalar(
                    parameter,
                )?)?);
            }
            "resistance_geometric" => {
                if geometric.is_some() {
                    return Err(SpiceError::circuit(
                        "duplicate geometric resistance selector",
                    ));
                }
                geometric = Some(binary(numeric_scalar(parameter)?)?);
            }
            _ => return Err(SpiceError::circuit("unregistered conductance parameter")),
        }
    }
    let (values, representation) = table.ok_or_else(|| {
        SpiceError::circuit("logic conductance requires an electrical drive table")
    })?;
    let slew = resistance_slew(duration, shape, geometric.unwrap_or(false), clock)?;
    let config = if representation == "conductance_by_state" {
        let (entries, remainder) = values.as_chunks::<2>();
        if !remainder.is_empty() {
            return Err(SpiceError::circuit(
                "state conductance requires state, value pairs",
            ));
        }
        let entries = entries
            .iter()
            .map(|&[state, value]| {
                let state = crate::primitives::exact_nonnegative_integer(state)
                    .ok_or_else(|| SpiceError::circuit("invalid electrical state index"))?;
                Ok((state, value))
            })
            .collect::<SpiceResult<Vec<_>>>()?;
        ConductanceConfig::new_states(&entries, initial, slew)
    } else {
        if initial.is_some() {
            return Err(SpiceError::circuit(
                "initial_state requires conductance_by_state",
            ));
        }
        ConductanceConfig::new(&values, representation == "conductance_by_rank", slew)
    }?;
    Ok((config, input_capacitance))
}

pub(in crate::devices) fn instantiate(
    schema: SourceModel,
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    schema.validate_ports(instance)?;
    match schema {
        SourceModel::IdealTransformer | SourceModel::RegularizedTransformer => {
            super::super::transformer::instantiate(instance, nodes, model)
        }
        SourceModel::LogicEvent | SourceModel::LogicConstant => {
            let material = model.prepare(PreparationKey::Inputs, || {
                LogicMaterial::compile(schema, model.card())
            })?;
            let (inputs, output) = match instance.code_ports.as_slice() {
                [input, output] => (input.terminals.as_slice(), output),
                [output] => (&[][..], output),
                _ => return Err(SpiceError::circuit("logic port count mismatch")),
            };
            let (kernel, inputs, terminals) = material.bind(schema, inputs, nodes)?;
            Ok(Box::new(LogicReceiverDevice {
                name: instance.name.clone(),
                model: model.card().name.clone(),
                terminals,
                output: output.terminals[0].positive.clone(),
                kernel,
                windows: material.windows,
                window_paths: material.window_paths,
                resolution: resolution_policy(material.margin, material.zero_rank)?,
                output_capacitance: material.output_capacitance,
                load_resistance: material.load_resistance,
                delay_grid_frequency: material.delay_grid_frequency,
                inputs,
            }))
        }
        SourceModel::LogicRange => {
            let receiver =
                model.prepare(PreparationKey::Inputs, || range_material(model.card()))?;
            let [input, output] = instance.code_ports.as_slice() else {
                return Err(SpiceError::circuit("ordered receiver port count mismatch"));
            };
            let terminals = analog_pair(&input.terminals[0], nodes)?;
            Ok(Box::new(RangeReceiverDevice {
                name: instance.name.clone(),
                model: model.card().name.clone(),
                terminals,
                output: output.terminals[0].positive.clone(),
                receiver: receiver.receiver.clone(),
                output_capacitance: receiver.output_capacitance,
                resolution: receiver.resolution,
            }))
        }
        SourceModel::LogicVoltage | SourceModel::LogicConductance => {
            instantiate_analog_output(schema, instance, nodes, model)
        }
        SourceModel::RationalTransfer => super::rational::instantiate(instance, nodes, model),
        SourceModel::FrequencyTransfer | SourceModel::PolarTransfer => {
            super::frequency::instantiate(schema, instance, nodes, model)
        }
        SourceModel::PSwitch | SourceModel::ASwitch => {
            super::continuous_switch_device::instantiate(schema, instance, nodes, model)
        }
        SourceModel::ComplementaryDriver => {
            super::complementary_driver::instantiate(instance, nodes, model)
        }
        SourceModel::ResistorLadder => super::resistor_ladder::instantiate(instance, nodes, model),
        SourceModel::RailPoweredGate => super::powered_gate::instantiate(instance, nodes, model),
        SourceModel::TimedSwitch => {
            let material = model.prepare(PreparationKey::Inputs, || {
                super::timed_switch_device::compile(model.card())
            })?;
            let [control, branch] = instance.code_ports.as_slice() else {
                return Err(SpiceError::circuit("timed switch port count mismatch"));
            };
            let input = &control.terminals[0];
            let control = super::switch_control::SwitchControl::parse(input, &instance.location)?;
            nodes.transaction(|nodes| {
                let [cp, cn] = control.bind_nodes(input, nodes, &instance.location)?;
                let [p, n] = analog_pair(&branch.terminals[0], nodes)?;
                match *material {
                    super::timed_switch_device::Binding::Timed(material) => {
                        Ok(Box::new(super::timed_switch_device::TimedSwitch {
                            name: instance.name.clone(),
                            model_name: model.card().name.clone(),
                            terminals: [cp, cn, p, n],
                            control,
                            material,
                        }) as Box<dyn Device>)
                    }
                    super::timed_switch_device::Binding::Continuous(material) => {
                        super::continuous_switch_device::from_bound_ports(
                            instance,
                            model,
                            material,
                            control,
                            [cp, cn],
                            [p, n],
                        )
                    }
                }
            })
        }
    }
}

fn instantiate_analog_output(
    schema: SourceModel,
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
    model: &ResolvedModel<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let [input, output] = instance.code_ports.as_slice() else {
        return Err(SpiceError::circuit(
            "logic analog-output port count mismatch",
        ));
    };
    let input = &input.terminals[0];
    let terminals = analog_pair(&output.terminals[0], nodes)?;
    if terminals[0] == terminals[1] {
        return Err(SpiceError::circuit("shorted logic analog output"));
    }
    let (config, input_capacitance) = if schema == SourceModel::LogicVoltage {
        let rails = model.prepare(PreparationKey::Inputs, || voltage_material(model.card()))?;
        let [low, high] = *rails;
        (
            AnalogOutputConfig::Voltage(if input.inverted {
                DacConfig::ideal(high, low)?
            } else {
                DacConfig::ideal(low, high)?
            }),
            0.,
        )
    } else {
        let values = model.prepare(PreparationKey::Inputs, || {
            conductance_material(model.card())
        })?;
        (
            AnalogOutputConfig::Conductance(values.0.clone().with_inversion(input.inverted)),
            values.1,
        )
    };
    Ok(Box::new(AnalogOutputDevice {
        name: instance.name.clone(),
        terminals,
        port: OutputPort::default(),
        config,
        native: Some(NativeOutputBinding {
            model: model.card().name.clone(),
            net: input.positive.clone(),
            input_capacitance,
        }),
    }))
}

fn digital_net(
    network: &mut Network,
    names: &mut BTreeMap<String, NetId>,
    name: &str,
    limit: usize,
) -> SpiceResult<NetId> {
    if let Some(&id) = names.get(name) {
        return Ok(id);
    }
    if network.net_count() >= limit {
        return Err(SpiceError::circuit("digital net resource limit exceeded"));
    }
    let id = network.add_net();
    names.insert(name.to_owned(), id);
    Ok(id)
}

fn bind_receiver(
    device: &LogicReceiverDevice,
    network: &mut Network,
    names: &mut BTreeMap<String, NetId>,
    adcs: &mut Vec<ReceiverBinding>,
    capacitances: &BTreeMap<&str, Real>,
    limits: ElaborationLimits,
) -> SpiceResult<()> {
    let output = digital_net(network, names, &device.output, limits.nodes)?;
    if let Some(policy) = device.resolution {
        network.set_resolution(output, policy)?;
    }
    let mut inputs = Vec::with_capacity(device.inputs.len());
    let zero = Delays::ZERO;
    for input in &device.inputs {
        let net = match input {
            LogicInput::Digital { name, .. } => digital_net(network, names, name, limits.nodes)?,
            LogicInput::Analog {
                terminals,
                thresholds,
            } => {
                if network.net_count() >= limits.nodes || adcs.len() >= limits.state_slots {
                    return Err(SpiceError::circuit(
                        "qualified receiver resource limit exceeded",
                    ));
                }
                // Independent receiver history even when two terminals
                // have identical analog node spelling.
                let net = network.add_net();
                let source = network.add_source(net)?;
                adcs.push(
                    AdcBinding {
                        terminals: *terminals,
                        source,
                        thresholds: *thresholds,
                        delays: zero,
                        mode: DelayMode::Transport,
                    }
                    .into(),
                );
                net
            }
        };
        inputs.push(net);
    }
    let mut kernel = device.kernel.clone();
    let mut windows = device.windows;
    let mut window_paths = device.window_paths;
    if device.load_resistance.is_some() || device.delay_grid_frequency.is_some() {
        let resistances = device.load_resistance.unwrap_or([0.; 3]);
        let total = capacitances
            .get(device.output.as_str())
            .copied()
            .unwrap_or(0.);
        let load = resistances.map(|resistance| resistance * (total * std::f64::consts::LN_2));
        if load.iter().any(|value| !value.is_finite()) {
            return Err(SpiceError::circuit("digital loading delay overflow"));
        }
        let load = super::PropagationLoad {
            extra: load,
            frequency: device.delay_grid_frequency,
        };
        kernel.delays = kernel.delays.with_load(load)?;
        kernel.causal = kernel.causal.with_load(load)?;
        windows = windows.map(|w| w.with_load(load)).transpose()?;
        window_paths = window_paths.with_load(load)?;
    }
    if let Some(windows) = windows {
        network.add_named_model(
            &device.name,
            super::GuardedLogic::from_kernel(kernel, windows, &window_paths),
            &inputs,
            &[output],
        )
    } else {
        network.add_named_model(&device.name, kernel, &inputs, &[output])
    }
}

/// Sum terminal capacitance once after flattening, including every
/// occurrence even when the same net is attached to multiple input ports.
fn digital_capacitances(devices: &[ElaboratedDevice]) -> SpiceResult<BTreeMap<&str, Real>> {
    let mut totals = BTreeMap::<&str, Real>::new();
    for device in devices {
        if device.designator() != 'a' {
            continue;
        }
        let any = device.as_ref() as &dyn std::any::Any;
        let mut add = |name, value| -> SpiceResult<()> {
            let total = totals.entry(name).or_default();
            *total += value;
            if !total.is_finite() {
                return Err(SpiceError::circuit("digital net capacitance overflow"));
            }
            Ok(())
        };
        if let Some(receiver) = any.downcast_ref::<LogicReceiverDevice>() {
            add(receiver.output.as_str(), receiver.output_capacitance)?;
            for input in &receiver.inputs {
                if let LogicInput::Digital { name, capacitance } = input {
                    add(name.as_str(), *capacitance)?;
                }
            }
        } else if let Some(receiver) = any.downcast_ref::<RangeReceiverDevice>() {
            add(receiver.output.as_str(), receiver.output_capacitance)?;
        } else if let Some(output) = any
            .downcast_ref::<AnalogOutputDevice>()
            .and_then(|device| device.native.as_ref())
        {
            add(output.net.as_str(), output.input_capacitance)?;
        }
    }
    Ok(totals)
}

/// Build the fixed mixed-domain topology once after native device binding.
/// The analog-only path never constructs a network or event state.
pub(in crate::devices) fn mixed_topology(
    devices: &[ElaboratedDevice],
    limits: ElaborationLimits,
) -> SpiceResult<Option<NativeTopology>> {
    let capacitances = digital_capacitances(devices)?;
    let mut topology = None;
    for device in devices {
        if device.designator() != 'a' {
            continue;
        }
        let any = device.as_ref() as &dyn std::any::Any;
        let receiver = any.downcast_ref::<LogicReceiverDevice>();
        let range = any.downcast_ref::<RangeReceiverDevice>();
        let voltage = any
            .downcast_ref::<AnalogOutputDevice>()
            .and_then(|device| device.native.as_ref().map(|binding| (device, binding)));
        if receiver.is_none() && range.is_none() && voltage.is_none() {
            continue;
        }
        let (network, names, adcs, analog_outputs): &mut (
            Network,
            BTreeMap<String, NetId>,
            Vec<ReceiverBinding>,
            Vec<AnalogOutputBinding>,
        ) = topology.get_or_insert_with(Default::default);
        if let Some(receiver) = receiver {
            bind_receiver(receiver, network, names, adcs, &capacitances, limits)?;
        }
        if let Some(device) = range {
            if adcs.len() >= limits.state_slots {
                return Err(SpiceError::circuit(
                    "ordered receiver resource limit exceeded",
                ));
            }
            let net = digital_net(network, names, &device.output, limits.nodes)?;
            if let Some(policy) = device.resolution {
                network.set_resolution(net, policy)?;
            }
            let source = network.add_source(net)?;
            adcs.push(
                RangeBinding {
                    name: device.name.as_str().into(),
                    terminals: device.terminals,
                    source,
                    receiver: device.receiver.clone(),
                    delays: Delays::ZERO,
                    mode: DelayMode::Transport,
                }
                .into(),
            );
        }
        if let Some((device, binding)) = voltage {
            let net = digital_net(network, names, &binding.net, limits.nodes)?;
            analog_outputs.push(AnalogOutputBinding {
                name: device.name.clone(),
                net,
                config: device.config.clone(),
                port: device.port.clone(),
            });
        }
    }
    Ok(topology.map(|(network, _, adcs, analog_outputs)| {
        NativeTopology::new(network, adcs, analog_outputs)
    }))
}
