//! Device models and the MNA stamping contract.
//!
//! | Module | Job | State |
//! | --- | --- | --- |
//! | [`traits`] | the [`Device`] trait, [`StampContext`] and the unknown map | real stamping and immutable equation-assembly contracts |
//! | [`state`] | trial versus accepted device state ([`StateHistory`], [`TrialState`]) | rotating accepted history, atomic commits |
//! | [`limiting`] | Newton junction/FET voltage limiting (`DEVpnjlim`, `DEVfetlim`, `DEVlimvds`) and the [`limiting::Limiter`] device hook | diode, BJT and MOS1 |
//! | [`circuit`] | node/device container, borrowed incidence topology and unknown numbering | ported |
//! | [`registry`] | designator letter → device factory | scalar R/C/L/V/I and linear E/F/G/H factories |
//! | [`sources`] | independent DC/AC/transient sources | Constant/Step/PWL/PULSE/SIN/EXP/SFFM/AM waveforms |
//! | [`controlled`] | linear E/F/G/H controlled sources | VCVS/CCCS/VCCS/CCVS gain stamps; F/H controlling branches resolved by [`circuit`] |
//! | [`behavioural`] | B sources and the lowered E/G/F/H VALUE/TABLE/POLY forms | `inpptree.c` function set with C's derivative rules; Newton, AC and transient loads |
//! | [`mutual`] | K mutual inductance | coupled flux in DC/AC/companion/BDF; inductors and inductive-system checks resolved by [`circuit`] |
//! | [`switch`] | S/W voltage- and current-controlled switches | hysteresis, accepted switch state, Newton phases, `swtrunc.c` step control |
//! | [`tline`] | T lossless transmission line | DC, AC (`exp(-j omega TD)`), companion transient with delay history and device breakpoints |
//! | [`ltra`] | O lossy transmission line (`ltra` LC/RLC/RC/RG cases) | DC, exact AC, companion transient convolution over the unpruned delay history |
//! | [`pulse`] | analytic periodic PULSE, C defaults, lazy corners | left/right limits, pulse count |
//! | [`functions`] | analytic SIN/EXP/SFFM/AM and delayed/repeating PWL | C defaults, lazy corners |
//! | [`delay`] | device-owned delay history, device breakpoints and step bounds | T and O transmission lines; companion driver only |
//! | [`linear`] | immutable E x' + A x = b(t) assembly | linear devices only |
//! | [`rlc`] | resistor, capacitor, inductor | linear static/dynamic equations; trap/Gear-2 C/L companion stamps (no driver yet) |
//! | [`passive`] | bounded model-backed R/C/L | schemas, geometry and contextual temperature/scale/multiplicity |
//! | [`sweep`] | physical resistor metadata, immutable per-point resistor and instance-parameter overrides | typed `.dc` resistor and `@inst[param]` targets |
//! | [`noise`] | `.noise` generators: the [`Device::noise`] hook, thermal/shot/flicker laws and C's instance order | `mes/`, R, D, Q, MOS1, S/W; explicit `Noiseless` for C's noise-free devices (MESA and both HFET levels) |
//! | [`setup`] | C's `CKTsetup`/`CKTload` device order and `TSTALLOC` element allocation | type table, model/instance order |
//! | [`subckt`] | `X` instance expansion: port binding, hierarchical names, scoped parameters and models | top-level definitions, named overrides, `.global` nodes |
//! | [`urc`] | `U` uniform RC lines expanded into lumped R/C/D sections (`urcsetup.c`) | factory expansion into existing devices |
//!
//! The C equivalent is `src/spicelib/devices/`: `ckt*.c` for the framework
//! (`CKTcrte`, `CKTbindNode`, the `CKTdevice` vtable) and one directory per
//! device, each with `<dev>load.c` doing the stamping. `src/spicelib/devices/`
//! is 464k lines of the C tree's 723k, so the registry is designed to be the
//! extension point that keeps the core small — see `docs/port/ROADMAP.md`.
//!
//! `Circuit::from_netlist` accepts literal R/C/L/V/I, linear E/F/G/H controlled
//! sources, K mutual inductance, bounded model-backed R/C/L and the explicitly bounded M4
//! diode/Gummel-Poon BJT/MOS1 subset.
//! Parsing alone never enables unsupported physics; model-aware schemas reject it.
//! Constant/Step/Pwl/Pulse forcing is available both through the device API and
//! from numeric `PULSE(...)`/`PWL(...)` source setters; `SIN`/`EXP`/`SFFM`/`AM`
//! and PWL `td=`/`r=` elaborate to [`functions`] forcing. See
//! `docs/port/NATIVE_SOLVER.md` and the central `TODO.md`.

pub mod behavioural;
pub mod binning;
pub mod bjt;
pub mod breaks;
pub mod bsim3;
pub mod bsim4;
mod bsim_model_inputs;
mod bsim_physics;
mod legacy_bsim;
pub use breaks::{BreakTable, SourceBreaks};
pub mod circuit;
pub mod code_model;
pub mod controlled;
pub mod cpl;
pub mod delay;
pub mod digital_bridge;
pub mod distortion;
mod ekv;
mod elaboration;
mod factory;
pub mod functions;
pub mod hfet;
mod ideal_diode;
/// Shared Berkeley short-channel input plumbing (BSIM3/BSIM4).
pub(crate) mod ifparam;
mod initial;
pub mod jfet;
pub mod jfet2;
pub mod limiting;
pub mod linear;
mod ltspice_diode;
pub mod mesfet;
mod mextram;
pub mod models;
pub mod mos;
pub mod mos1;
pub mod mos2;
pub mod mos3;
pub mod mos6;
pub mod mos9;
pub mod mutual;
pub mod noise;
pub mod nonlinear;
pub mod nport;
pub mod osdi;
pub mod passive;
pub mod passive_bias;
pub mod passive_network;
pub mod physical_dae;
mod polynomial_storage;
pub mod prepared_model;
mod prepared_mos;
pub mod prepared_waveform;
pub mod pulse;
mod pwl_resistor;
pub mod rf_passive;
mod simetrix_diode;
pub use passive::PassiveParameters;
pub mod schema;
pub mod sensitivity;
pub use models::{
    DEFAULT_GMIN, DEFAULT_RELTOL, DiodeInstanceParameters, DiodeModelParameters, LevelSelection,
    ModelBackend, ModelContext, ModelFamily, ModelResolver, ResolvedModel,
};
pub mod ltra;
pub mod registry;
pub mod sources;
pub mod stochastic;
pub mod subckt;
pub mod sweep;
pub mod switch;
pub mod tline;
pub mod transformer;
pub mod txl;
pub mod urc;
pub use functions::{
    AmSpec, ExpSpec, FunctionSpec, PwlBreakpoints, PwlSource, SffmSpec, SineSpec, SourceFunction,
};
pub use linear::{
    Forcing, Limit, LinearContext, LinearSource, LinearSystem, SourceKind, SourceTimeline,
    SystemBreakpoints, Waveform, WaveformBreakpoints, WaveformEvent, WaveformEventKind,
};
pub use pulse::{Pulse, PulseBreakpoints, PulseSpec, TransientTiming};
pub use sources::{IndependentSource, RfPort};
pub use subckt::{ExpandedNetlist, SubcircuitLimits, expand_subcircuits};
pub mod rlc;
pub mod setup;
pub mod state;
pub mod traits;

pub use behavioural::{Behavioural, BehaviouralOutput, BehaviouralScale};
pub use circuit::{Circuit, CircuitComponents, CircuitIncidence, ElaboratedDevice};
pub use circuit::{ConvergenceRequest, DelayAcceptance, LoadRequest, PreparedRun};
pub use controlled::{ControlledKind, ControlledSource};
pub use elaboration::ElaborationLimits;
pub use mutual::{MutualInductance, MutualLimits};
pub use registry::{DeviceEntry, DeviceSupport, Registry};
pub use rlc::{Capacitor, Inductor, Resistor, ResistorNoise, ThermalConductance};
pub use state::{
    ACCEPTED_DEPTH, DeviceState, IterationPhase, StateHistory, StateSnapshot, TrialState,
};
pub use sweep::{
    InstanceOverride, InstanceTarget, MAX_INSTANCE_OVERRIDES, MAX_RESISTOR_OVERRIDES,
    ResistorMetadata, ResistorOrigin, ResistorOverride,
};
pub use switch::{Switch, SwitchKind, SwitchState};
pub use traits::{
    AcceptContext, AnalysisMode, BranchQuantity, ControlReference, ConvergenceContext,
    ConvergenceKind, Device, DeviceAcceptNotification, DeviceAcceptValidation, DeviceConvergence,
    DeviceTimestepControl, InductanceValue, InitialCoordinate, InitialCoordinateHistory,
    InitialExpressionStorage, InitialStoragePolicy, InitialStorageRow, InitialVoltageLaw,
    InitialVoltageRelation, InitialVoltageStorage, MnaUnknowns, MutualCoupling, MutualTerm,
    StampContext, StorageElement, StorageKind, TruncationContext,
};

/// The C reference for the device framework, used in `NotYetPorted` errors.
pub const C_REFERENCE_FRAMEWORK: &str = "src/spicelib/devices/ (ckt*.c)";

pub mod observe;
