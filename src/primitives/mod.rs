//! Core primitives shared by every layer of the ngspice Rust port.
//!
//! This crate deliberately has no dependencies, on crates.io or otherwise. It
//! holds the vocabulary the rest of the port is written in:
//!
//! - [`Real`] and [`Complex`] — the numeric types
//! - [`parse_spice_number`] / [`format_spice_number`] — SPICE literals and the
//!   scale factors that go with them
//! - [`NodeTable`] — node identity and the `gnd` → `0` aliasing rule
//! - [`SpiceError`] — the error vocabulary, including the
//!   [`SpiceError::NotYetPorted`] variant that every unimplemented entry point
//!   returns
//! - [`AnalysisKind`] — the taxonomy of analyses, shared between the netlist
//!   front-end and the analysis engine
//!
//! Behaviour documented here is ported from the C tree; the C file and function
//! that define it are named in each doc comment.

pub mod ascii;
mod clock;
mod disjoint;
pub(crate) use disjoint::DenseSets;
pub mod error;
mod exact;
pub(crate) use exact::{positive_axis_span, rounded_product_ratio};
pub mod node;
pub mod numeric;
pub(crate) mod random;
pub mod value;
mod wide;

pub use error::{SourceLoc, SpiceError, SpiceResult};
pub use node::{GROUND_ALIAS, GROUND_NAME, Node, NodeAppend, NodeId, NodeKind, NodeTable};
pub use numeric::{
    c_integer, exact_nonnegative_integer, exact_signed_integer, truncating_signed_integer,
};
pub use value::{
    Complex, ParsedNumber, Real, almost_equal_ulps, approx_eq, format_spice_number,
    parse_numparam_number, parse_numparam_number_prefix, parse_spice_number,
    parse_spice_number_prefix,
};

/// Canonical binary64 projection of an integer physical-clock lattice.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ClockGrid {
    frequency: Real,
}

pub(crate) fn checked_deadline(at: Real, duration: Real, deadline: Real) -> SpiceResult<Real> {
    if !deadline.is_finite() || (duration > 0. && deadline <= at) {
        return Err(SpiceError::circuit(
            "propagation deadline outside representable time range",
        ));
    }
    Ok(deadline)
}

/// Portable two-word real arithmetic for cancellation-sensitive calculations.
/// Both words remain binary64, extending precision rather than exponent range.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Wide {
    pub(crate) hi: Real,
    lo: Real,
}

/// Bounded, exact accumulator of finite binary64 weighted products.
/// Arithmetic is implemented in the private exact module.
#[derive(Clone)]
pub(crate) struct ExactSum {
    bins: [i128; exact::LIMBS],
    terms: u32,
}

/// Allocate initialized storage without overflowing the allocation size.
pub(crate) fn filled_vec<T: Clone>(len: usize, value: T, context: &str) -> SpiceResult<Vec<T>> {
    let mut data = Vec::new();
    data.try_reserve_exact(len)
        .map_err(|error| SpiceError::Numerical {
            context: context.to_owned(),
            message: format!("cannot allocate {len} entries: {error}"),
        })?;
    data.resize(len, value);
    Ok(data)
}

/// The kinds of analysis ngspice can run.
///
/// Shared vocabulary: the netlist front-end records which analyses a deck asks
/// for, and the analysis engine dispatches on them. Mirrors the `.op`, `.dc`,
/// `.ac`, `.tran`, `.noise`, `.disto`, `.pz`, `.sens`, `.tf`, `.four` and
/// (RFSPICE builds) `.sp` cards handled throughout `src/spicelib/analysis/`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AnalysisKind {
    /// `.op` — DC operating point.
    OperatingPoint,
    /// `.dc` — DC sweep of a source, a resistor or the temperature.
    DcSweep,
    /// `.ac` — small-signal frequency sweep.
    Ac,
    /// `.tran` — transient analysis.
    Transient,
    /// `.noise` — noise analysis.
    Noise,
    /// `.disto` — distortion analysis.
    Distortion,
    /// `.pz` — pole-zero analysis.
    PoleZero,
    /// `.sens` — DC or AC sensitivity.
    Sensitivity,
    /// `.tf` — transfer function.
    TransferFunction,
    /// `.four` — Fourier analysis of a transient result.
    Fourier,
    /// `.sp` — S-parameter analysis over RF port sources (`span.c`, an
    /// `RFSPICE` build option).
    SParameter,
    /// `.pss` — autonomous periodic steady-state shooting.
    PeriodicSteadyState,
    /// Native forced frequency-domain harmonic balance.
    HarmonicBalance,
}

impl AnalysisKind {
    /// Every analysis kind, in the order ngspice documents them.
    pub const ALL: [Self; 13] = [
        Self::OperatingPoint,
        Self::DcSweep,
        Self::Ac,
        Self::Transient,
        Self::Noise,
        Self::Distortion,
        Self::PoleZero,
        Self::Sensitivity,
        Self::TransferFunction,
        Self::Fourier,
        Self::SParameter,
        Self::PeriodicSteadyState,
        Self::HarmonicBalance,
    ];

    /// The name without the leading dot, e.g. `"tran"`.
    #[must_use = "the returned spelling identifies the analysis in netlist and diagnostic text"]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::OperatingPoint => "op",
            Self::DcSweep => "dc",
            Self::Ac => "ac",
            Self::Transient => "tran",
            Self::Noise => "noise",
            Self::Distortion => "disto",
            Self::PoleZero => "pz",
            Self::Sensitivity => "sens",
            Self::TransferFunction => "tf",
            Self::Fourier => "four",
            Self::SParameter => "sp",
            Self::PeriodicSteadyState => "pss",
            Self::HarmonicBalance => "hb",
        }
    }

    /// Parses a card name, with or without its leading dot, case-insensitively.
    ///
    /// Returns `None` for a `.` command that is not an analysis.
    #[must_use = "the result identifies an analysis card or rejects a different command"]
    pub fn parse(name: &str) -> Option<Self> {
        let name = name.strip_prefix('.').unwrap_or(name);
        Self::ALL
            .into_iter()
            .find(|kind| name.eq_ignore_ascii_case(kind.as_str()))
    }
}

#[cfg(test)]
mod tests {
    use super::AnalysisKind;

    #[test]
    fn parses_card_names_case_insensitively() {
        assert_eq!(AnalysisKind::parse(".TRAN"), Some(AnalysisKind::Transient));
        assert_eq!(AnalysisKind::parse("tran"), Some(AnalysisKind::Transient));
        assert_eq!(
            AnalysisKind::parse(".op"),
            Some(AnalysisKind::OperatingPoint)
        );
        assert_eq!(AnalysisKind::parse(".model"), None);
    }

    #[test]
    fn as_str_round_trips() {
        for kind in AnalysisKind::ALL {
            assert_eq!(AnalysisKind::parse(kind.as_str()), Some(kind));
        }
    }
}
