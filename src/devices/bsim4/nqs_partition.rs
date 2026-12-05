//! Orientation-aware equilibrium partition of BSIM4 channel charge.
//!
//! The intrinsic C-V kernel reports charge/capacitances in local channel
//! orientation. The partition below returns fractions and derivatives in
//! physical terminal order. Transient and PZ callers own their distinct
//! equilibrium charge sources and all charge-deficit stamping.
use super::fields::{Instance, Model, SizeParam};
use crate::maths::taylor::Constitutive;
use crate::primitives::SpiceResult;
use std::cmp::Ordering;

/// Physical charge represented by one unit of the normalized deficit.
pub(super) const NQS_SCALE: f64 = 1e-9;

fn partition_fallback<S: Constitutive>(channel: &S, xpart: f64, oxide_area: f64) -> Option<f64> {
    let threshold = 1e-5 * oxide_area;
    if matches!(
        channel.compare(threshold),
        Some(Ordering::Less | Ordering::Equal)
    ) && matches!(
        channel.compare(-threshold),
        Some(Ordering::Greater | Ordering::Equal)
    ) {
        Some(if xpart < 0.5 {
            0.4
        } else if xpart > 0.5 {
            0.
        } else {
            0.5
        })
    } else {
        None
    }
}

/// Local drain fraction, with the same inclusive charge threshold as the
/// scalar companion. Comparisons are executed on the constitutive germ so
/// crossing either charge threshold is visible to the event locator.
pub(super) fn local_drain_fraction<S: Constitutive>(
    xpart: f64,
    oxide_area: f64,
    channel: &S,
    drain: S,
) -> SpiceResult<S> {
    partition_fallback(channel, xpart, oxide_area).map_or_else(
        || drain.divide(channel),
        |value| Ok(channel.constant(value)),
    )
}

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
pub(super) const fn oxide_area(model: &Model, size: &SizeParam, instance: &Instance) -> f64 {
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
    const ZERO: Self = Self {
        drain: 0.,
        gate: 0.,
        source: 0.,
        bulk: 0.,
    };
    const fn from_nonbulk([drain, gate, source]: [f64; 3]) -> Self {
        // Do not derive bulk in local orientation and swap afterwards:
        // the physical D+G+S grouping is the reference rounding order.
        Self {
            drain,
            gate,
            source,
            bulk: -(drain + gate + source),
        }
    }

    const fn complementary(self) -> Self {
        Self::from_nonbulk([-self.drain, -self.gate, -self.source])
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Fraction {
    pub(super) value: f64,
    pub(super) partials: TerminalPartials,
}

impl Fraction {
    const fn constant(value: f64) -> Self {
        Self {
            value,
            partials: TerminalPartials::ZERO,
        }
    }

    const fn complementary(self) -> Self {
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
    pub(super) const fn quasi_static(orientation: Orientation) -> Self {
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
        if let Some(value) = partition_fallback(&channel_charge, xpart, oxide_area) {
            let fraction = Fraction::constant(value);
            return orientation.pair(fraction, fraction.complementary());
        }
        let value = local_drain_charge / channel_charge;
        let quotient = |own: f64, other: f64| value.mul_add(-(own + other), own) / channel_charge;
        let d = quotient(h.cddb, -(h.cgdb + h.cddb + h.cbdb));
        let g = quotient(h.cdgb, -(h.cggb + h.cdgb + h.cbgb));
        let s = quotient(h.cdsb, -(h.cgsb + h.cdsb + h.cbsb));
        match orientation {
            Orientation::Forward => {
                let drain = Fraction {
                    value,
                    partials: TerminalPartials::from_nonbulk([d, g, s]),
                };
                Self {
                    drain,
                    source: drain.complementary(),
                }
            }
            Orientation::Reverse => {
                let source = Fraction {
                    value,
                    partials: TerminalPartials::from_nonbulk([s, g, d]),
                };
                Self {
                    drain: source.complementary(),
                    source,
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Fraction, Instance, NqsPartition, Orientation, TerminalPartials};

    fn bits(fraction: Fraction) -> [u64; 5] {
        let TerminalPartials {
            drain,
            gate,
            source,
            bulk,
        } = fraction.partials;
        [fraction.value, drain, gate, source, bulk].map(f64::to_bits)
    }

    fn assert_fraction(fraction: Fraction, expected: [f64; 5]) {
        assert_eq!(bits(fraction), expected.map(f64::to_bits));
    }

    fn local_pair(partition: NqsPartition, orientation: Orientation) -> [Fraction; 2] {
        match orientation {
            Orientation::Forward => [partition.drain, partition.source],
            Orientation::Reverse => [partition.source, partition.drain],
        }
    }

    #[test]
    fn threshold_is_inclusive_and_preserves_signed_zero() {
        let oxide = 0.25;
        let threshold = 1e-5_f64 * oxide;
        let instance = Instance::default();
        for orientation in [Orientation::Forward, Orientation::Reverse] {
            let [primary, complement] =
                local_pair(NqsPartition::quasi_static(orientation), orientation);
            assert_fraction(primary, [0.4, 0., 0., 0., 0.]);
            assert_fraction(complement, [0.6, 0., 0., 0., 0.]);
            for (xpart, fallback) in [
                (0., 0.4),
                (0.5_f64.next_down(), 0.4),
                (0.5, 0.5),
                (0.5_f64.next_up(), 0.),
                (1., 0.),
            ] {
                for channel in [
                    0.,
                    -0.,
                    threshold,
                    -threshold,
                    threshold.next_down(),
                    -threshold.next_down(),
                ] {
                    let partition = NqsPartition::equilibrium(
                        orientation,
                        xpart,
                        oxide,
                        channel,
                        f64::NAN,
                        &instance,
                    );
                    let [primary, complement] = local_pair(partition, orientation);
                    // No division (even by zero) and no capacitance reads on
                    // the constant low-charge branch.
                    assert_fraction(primary, [fallback, 0., 0., 0., 0.]);
                    assert_fraction(complement, [1. - fallback, -0., -0., -0., 0.]);
                }
                for channel in [threshold.next_up(), -threshold.next_up()] {
                    let [primary, complement] = local_pair(
                        NqsPartition::equilibrium(
                            orientation,
                            xpart,
                            oxide,
                            channel,
                            channel * 0.25,
                            &instance,
                        ),
                        orientation,
                    );
                    assert_eq!(primary.value.to_bits(), 0.25_f64.to_bits());
                    assert_eq!(complement.value.to_bits(), 0.75_f64.to_bits());
                }
            }
        }
    }

    #[test]
    fn physical_partition_selects_one_sided_thresholds() -> crate::primitives::SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        let oxide = 0.25;
        let threshold = 1e-5 * oxide;
        for (xpart, fallback) in [(0., 0.4_f64), (0.5, 0.5), (1., 0.)] {
            for (charge, slope, outside) in [
                (0., 0., false),
                (threshold, 0., false),
                (-threshold, 0., false),
                (threshold, threshold, true),
                (threshold, -threshold, false),
                (-threshold, threshold, false),
                (-threshold, -threshold, true),
            ] {
                let channel = Differential::<1>::variable(0, Jet::affine(2, charge, slope))?;
                let drain = Differential::constant(2, charge * 0.25);
                let fraction = super::local_drain_fraction(xpart, oxide, &channel, drain)?;
                if outside {
                    assert_eq!(fraction.value.value().to_bits(), 0.25_f64.to_bits());
                    assert!((fraction.value.coefficients()[1] + 0.25).abs() <= 1e-15);
                    assert!((fraction.value.coefficients()[2] - 0.25).abs() <= 1e-15);
                } else {
                    assert_eq!(fraction.value.value().to_bits(), fallback.to_bits());
                    assert!(fraction.value.coefficients()[1..].iter().all(|v| *v == 0.));
                    assert!(fraction.gradient.iter().all(Option::is_none));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bulk_is_reconstructed_after_orientation_mapping() {
        // Fraction zero: the quotient's nonbulk derivatives reduce to the
        // supplied intrinsic drain derivatives. With this asymmetric scale,
        // summing in local orientation would give the wrong reverse bulk.
        let instance = Instance {
            cddb: 1e16,
            cdgb: -1e16,
            cdsb: 1.,
            ..Instance::default()
        };
        let forward = NqsPartition::equilibrium(Orientation::Forward, 0.4, 1., 1., 0., &instance);
        assert_fraction(forward.drain, [0., 1e16, -1e16, 1., -1.]);
        assert_fraction(forward.source, [1., -1e16, 1e16, -1., 1.]);
        let reverse = NqsPartition::equilibrium(Orientation::Reverse, 0.4, 1., 1., 0., &instance);
        assert_fraction(reverse.source, [0., 1., -1e16, 1e16, -0.]);
        assert_fraction(reverse.drain, [1., -1., 1e16, -1e16, -0.]);
    }

    #[test]
    fn both_orientations_retain_sub_ulp_quotient_derivative() {
        let charge = 0.5 + 2_f64.powi(-28);
        let instance = Instance {
            cddb: 0.5,
            cgdb: -(1. - 2_f64.powi(-27)),
            ..Instance::default()
        };
        let forward =
            NqsPartition::equilibrium(Orientation::Forward, 0.5, 1., 1., charge, &instance);
        let reverse =
            NqsPartition::equilibrium(Orientation::Reverse, 0.5, 1., 1., charge, &instance);
        let derivative = 2_f64.powi(-55);
        assert_eq!(forward.drain.partials.drain.to_bits(), derivative.to_bits());
        assert_eq!(
            forward.source.partials.drain.to_bits(),
            (-derivative).to_bits()
        );
        assert_eq!(
            reverse.source.partials.source.to_bits(),
            derivative.to_bits()
        );
        assert_eq!(
            reverse.drain.partials.source.to_bits(),
            (-derivative).to_bits()
        );
    }

    fn partials(fraction: Fraction) -> [f64; 4] {
        let p = fraction.partials;
        [p.drain, p.gate, p.source, p.bulk]
    }

    #[test]
    fn physical_partials_match_independent_charge_quotient() {
        // Independently defined affine Qd and Qch laws with exact binary
        // coefficients. The fourth partial enforces common-mode invariance.
        let local_drain: [f64; 4] = [0.25, -0.5, 0.125, 0.125];
        let local_channel: [f64; 4] = [-0.5, 0.75, 0.125, -0.375];
        let instance = Instance {
            cddb: local_drain[0],
            cdgb: local_drain[1],
            cdsb: local_drain[2],
            cgdb: -local_channel[0],
            cggb: -local_channel[1],
            cgsb: -local_channel[2],
            ..Instance::default()
        };
        let epsilon = 2_f64.powi(-18);
        for orientation in [Orientation::Forward, Orientation::Reverse] {
            let order = match orientation {
                Orientation::Forward => [0, 1, 2, 3],
                Orientation::Reverse => [2, 1, 0, 3],
            };
            for channel in [-2., 2.] {
                let charge = 0.375 * channel;
                let [primary, complement] = local_pair(
                    NqsPartition::equilibrium(orientation, 0.5, 1., channel, charge, &instance),
                    orientation,
                );
                assert_eq!(
                    (primary.value + complement.value).to_bits(),
                    1_f64.to_bits()
                );
                for (physical, local) in order.into_iter().enumerate() {
                    let value = |delta: f64| {
                        local_drain[local].mul_add(delta, charge)
                            / local_channel[local].mul_add(delta, channel)
                    };
                    let expected = (value(epsilon) - value(-epsilon)) / (2. * epsilon);
                    let actual = partials(primary)[physical];
                    let other = partials(complement)[physical];
                    assert!(
                        (actual - expected).abs() < 2e-10,
                        "{actual:e} != {expected:e}"
                    );
                    assert!((actual + other).abs() < 1e-15);
                }
                assert!(partials(primary).into_iter().sum::<f64>().abs() < 1e-15);
                assert!(partials(complement).into_iter().sum::<f64>().abs() < 1e-15);
            }
        }
    }
}
