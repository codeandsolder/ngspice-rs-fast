//! Orientation-aware equilibrium partition of BSIM4 channel charge.
//!
//! The intrinsic C-V kernel reports charge/capacitances in local channel
//! orientation. The partition below returns fractions and derivatives in
//! physical terminal order. Transient and PZ callers own their distinct
//! equilibrium charge sources and all charge-deficit stamping.
use super::fields::{Instance, Model, SizeParam};

#[derive(Clone, Copy)]
pub(super) enum Orientation {
    Forward,
    Reverse,
}

impl Orientation {
    pub(super) const fn from_forward(forward: bool) -> Self {
        if forward {
            Self::Forward
        } else {
            Self::Reverse
        }
    }

    fn physical(self, [drain, gate, source]: [f64; 3]) -> [f64; 3] {
        match self {
            Self::Forward => [drain, gate, source],
            Self::Reverse => [source, gate, drain],
        }
    }

    const fn pair(self, local_drain: Fraction, local_source: Fraction) -> NqsPartition {
        match self {
            Self::Forward => NqsPartition {
                drain: local_drain,
                source: local_source,
            },
            Self::Reverse => NqsPartition {
                drain: local_source,
                source: local_drain,
            },
        }
    }
}

/// Intrinsic oxide capacitance of all fingers, in the original product order.
pub(super) fn oxide_area(model: &Model, size: &SizeParam, instance: &Instance) -> f64 {
    model.coxe * size.weffCV * instance.nf * size.leffCV
}

/// Partial derivatives of a dimensionless fraction with respect to the
/// physical intrinsic terminal voltages.
#[derive(Clone, Copy, Default)]
pub(super) struct TerminalPartials {
    pub(super) drain: f64,
    pub(super) gate: f64,
    pub(super) source: f64,
    pub(super) bulk: f64,
}

impl TerminalPartials {
    fn from_nonbulk([drain, gate, source]: [f64; 3]) -> Self {
        // Do not derive bulk in local orientation and swap afterwards:
        // the physical D+G+S grouping is the reference rounding order.
        Self {
            drain,
            gate,
            source,
            bulk: -(drain + gate + source),
        }
    }

    fn complementary(self) -> Self {
        Self::from_nonbulk([-self.drain, -self.gate, -self.source])
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Fraction {
    pub(super) value: f64,
    pub(super) partials: TerminalPartials,
}

impl Fraction {
    fn constant(value: f64) -> Self {
        Self {
            value,
            partials: TerminalPartials::default(),
        }
    }

    fn complementary(self) -> Self {
        Self {
            value: 1. - self.value,
            partials: self.partials.complementary(),
        }
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct NqsPartition {
    pub(super) drain: Fraction,
    pub(super) source: Fraction,
}

impl NqsPartition {
    /// QS and inactive companions have two independent positive-zero
    /// derivative sets, not an NQS fraction and its signed complement.
    pub(super) fn quasi_static(orientation: Orientation) -> Self {
        orientation.pair(Fraction::constant(0.4), Fraction::constant(0.6))
    }

    /// The quotient derivative uses local drain and inferred local source
    /// capacitances, preserving each sum and fused numerator. At the
    /// low-charge threshold the selected fraction is constant and its
    /// complementary fraction has the reference signed-zero derivatives.
    pub(super) fn equilibrium(
        orientation: Orientation,
        xpart: f64,
        oxide_area: f64,
        channel_charge: f64,
        local_drain_charge: f64,
        h: &Instance,
    ) -> Self {
        let local_drain = if channel_charge.abs() <= 1e-5 * oxide_area {
            let value = if xpart < 0.5 {
                0.4
            } else if xpart > 0.5 {
                0.
            } else {
                0.5
            };
            Fraction::constant(value)
        } else {
            let value = local_drain_charge / channel_charge;
            let drain = [h.cddb, h.cdgb, h.cdsb];
            let source = [
                -(h.cgdb + h.cddb + h.cbdb),
                -(h.cggb + h.cdgb + h.cbgb),
                -(h.cgsb + h.cdsb + h.cbsb),
            ];
            let local = std::array::from_fn(|index| {
                value.mul_add(-(drain[index] + source[index]), drain[index]) / channel_charge
            });
            Fraction {
                value,
                partials: TerminalPartials::from_nonbulk(orientation.physical(local)),
            }
        };
        orientation.pair(local_drain, local_drain.complementary())
    }
}
