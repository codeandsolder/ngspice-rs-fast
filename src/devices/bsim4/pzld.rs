//! `b4pzld.c` (`BSIM4pzLoad`): the pole-zero load, followed statement by
//! statement over C's struct members.
//!
//! C adds `x * s` as `*(ptr) += x * s->real; *(ptr + 1) += x * s->imag`;
//! the port passes `x` to [`SmallSignalCkt::cap`], the coefficient of `s`
//! in the pencil `A + s E`. Every `b4pzld.c` term is affine in `s`. One
//! grouping differs from C: the AC NQS charge-node term
//! `m * s->real * ScalingFactor` is the coefficient `m * ScalingFactor`
//! times `s`, which rounds differently from C's left-to-right product.
// PZ conductance and charge-partition products use FMA where the physical
// derivative requires cancellation-sensitive arithmetic. Branch thresholds
// and the input model's dimensionless charge-partition limits remain distinct.
use super::fields::{Instance, Model, SizeParam};
use super::host::{SmallSignalCkt, state};
use super::nqs_partition::{NqsPartition, Orientation, oxide_area};
use super::stamp_common::{
    self, ChannelCurrent, ChannelGain, GateCurrent, GateResistance, GateStamp, MidGateCharge,
    Pencil, SeriesResistance, SubstrateCurrent,
};

/// `BSIM4pzLoad` for one instance, from the values the `MODEINITSMSIG`
/// load left on `h`.
///
/// Like C's always-successful kernel, this cannot fail itself; the caller
/// checks the host's recorded stamping error.
#[expect(
    clippy::too_many_lines,
    reason = "keeps the reference numerical routine in the original statement and rounding order"
)] // One C function, kept in C's shape.
pub(super) fn pz_load(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    ckt: &mut dyn SmallSignalCkt,
) {
    let charge_scale = 1.0e-9;
    let cgso = instance.cgso;
    let cgdo = instance.cgdo;

    let mut xcdbdb = 0.0;
    let mid = MidGateCharge::new::<Pencil>(instance, size, 0.);
    let MidGateCharge {
        drain: xcdgmb,
        source: xcsgmb,
        bulk: xcbgmb,
        ..
    } = mid;
    let mut xcsbsb = 0.0;
    let mut xcqgb = 0.0;
    let mut xcqdb = 0.0;
    let mut xcqsb = 0.0;
    let mut xcqbb = 0.0;

    let real_gain = ChannelGain::new(instance.mode, instance.gm, instance.gmbs);
    let substrate = SubstrateCurrent::new(instance);
    let gate_current = GateCurrent::new(model, instance);
    let GateCurrent {
        gate_current_by_gate,
        gate_current_by_drain,
        gate_current_by_source,
        gate_current_by_bulk,
        ..
    } = gate_current;
    let resistance = GateResistance::new(instance, ckt);
    let GateResistance {
        gcrgd,
        gcrgg,
        gcrgs,
        gcrgb,
        ..
    } = resistance;
    let (xcggb, xcgdb, xcgsb, xcgbb, xcbgb, xcbdb, xcbsb, xcbbb);
    let (xcdgb, xcddb, xcdsb, xcdbb, xcsgb, xcsdb, xcssb, xcsbb);
    let (xgtg, xgtd, xgts, xgtb);
    let orientation = Orientation::from_forward(instance.mode >= 0);
    let partition = if instance.acnqsMod == 0 {
        NqsPartition::quasi_static(orientation)
    } else {
        NqsPartition::equilibrium(
            orientation,
            model.xpart,
            oxide_area(model, size, instance),
            -(instance.qgate + instance.qbulk),
            instance.qdrn,
            instance,
        )
    };

    if instance.mode >= 0 {
        if instance.acnqsMod == 0 {
            if instance.rgateMod == 3 {
                xcggb = instance.cggb;
                xcgdb = instance.cgdb;
                xcgsb = instance.cgsb;
                xcgbb = -(xcggb + xcgdb + xcgsb);

                xcdgb = instance.cdgb;
                xcsgb = -(instance.cggb + instance.cbgb + instance.cdgb);
                xcbgb = instance.cbgb;
            } else {
                xcggb = instance.cggb + cgdo + cgso + size.cgbo;
                xcgdb = instance.cgdb - cgdo;
                xcgsb = instance.cgsb - cgso;
                xcgbb = -(xcggb + xcgdb + xcgsb);

                xcdgb = instance.cdgb - cgdo;
                xcsgb = -(instance.cggb + instance.cbgb + instance.cdgb + cgso);
                xcbgb = instance.cbgb - size.cgbo;
            }
            xcddb = instance.cddb + instance.capbd + cgdo;
            xcdsb = instance.cdsb;

            xcsdb = -(instance.cgdb + instance.cbdb + instance.cddb);
            xcssb = instance.capbs + cgso - (instance.cgsb + instance.cbsb + instance.cdsb);

            if instance.rbodyMod == 0 {
                xcdbb = -(xcdgb + xcddb + xcdsb + xcdgmb);
                xcsbb = -(xcsgb + xcsdb + xcssb + xcsgmb);
                xcbdb = instance.cbdb - instance.capbd;
                xcbsb = instance.cbsb - instance.capbs;
                xcdbdb = 0.0;
            } else {
                xcdbb = -(instance.cddb + instance.cdgb + instance.cdsb);
                xcsbb = -(xcsgb + xcsdb + xcssb + xcsgmb) + instance.capbs;
                xcbdb = instance.cbdb;
                xcbsb = instance.cbsb;

                xcdbdb = -instance.capbd;
                xcsbsb = -instance.capbs;
            }
            xcbbb = -(xcbdb + xcbgb + xcbsb + xcbgmb);

            (xgtg, xgtd, xgts, xgtb) = (0.0, 0.0, 0.0, 0.0);
        } else {
            (xcggb, xcgdb, xcgsb, xcgbb) = (0.0, 0.0, 0.0, 0.0);
            (xcbgb, xcbdb, xcbsb, xcbbb) = (0.0, 0.0, 0.0, 0.0);
            (xcdgb, xcddb, xcdsb, xcdbb) = (0.0, 0.0, 0.0, 0.0);
            (xcsgb, xcsdb, xcssb, xcsbb) = (0.0, 0.0, 0.0, 0.0);

            xgtg = instance.gtg;
            xgtd = instance.gtd;
            xgts = instance.gts;
            xgtb = instance.gtb;

            xcqgb = instance.cqgb;
            xcqdb = instance.cqdb;
            xcqsb = instance.cqsb;
            xcqbb = instance.cqbb;
        }
    } else {
        if instance.acnqsMod == 0 {
            if instance.rgateMod == 3 {
                xcggb = instance.cggb;
                xcgdb = instance.cgsb;
                xcgsb = instance.cgdb;
                xcgbb = -(xcggb + xcgdb + xcgsb);

                xcdgb = -(instance.cggb + instance.cbgb + instance.cdgb);
                xcsgb = instance.cdgb;
                xcbgb = instance.cbgb;
            } else {
                xcggb = instance.cggb + cgdo + cgso + size.cgbo;
                xcgdb = instance.cgsb - cgdo;
                xcgsb = instance.cgdb - cgso;
                xcgbb = -(xcggb + xcgdb + xcgsb);

                xcdgb = -(instance.cggb + instance.cbgb + instance.cdgb + cgdo);
                xcsgb = instance.cdgb - cgso;
                xcbgb = instance.cbgb - size.cgbo;
            }
            xcddb = instance.capbd + cgdo - (instance.cgsb + instance.cbsb + instance.cdsb);
            xcdsb = -(instance.cgdb + instance.cbdb + instance.cddb);

            xcsdb = instance.cdsb;
            xcssb = instance.cddb + instance.capbs + cgso;

            if instance.rbodyMod == 0 {
                xcdbb = -(xcdgb + xcddb + xcdsb + xcdgmb);
                xcsbb = -(xcsgb + xcsdb + xcssb + xcsgmb);
                xcbdb = instance.cbsb - instance.capbd;
                xcbsb = instance.cbdb - instance.capbs;
                xcdbdb = 0.0;
            } else {
                xcdbb = -(xcdgb + xcddb + xcdsb + xcdgmb) + instance.capbd;
                xcsbb = -(instance.cddb + instance.cdgb + instance.cdsb);
                xcbdb = instance.cbsb;
                xcbsb = instance.cbdb;
                xcdbdb = -instance.capbd;
                xcsbsb = -instance.capbs;
            }
            xcbbb = -(xcbgb + xcbdb + xcbsb + xcbgmb);

            (xgtg, xgtd, xgts, xgtb) = (0.0, 0.0, 0.0, 0.0);
        } else {
            (xcggb, xcgdb, xcgsb, xcgbb) = (0.0, 0.0, 0.0, 0.0);
            (xcbgb, xcbdb, xcbsb, xcbbb) = (0.0, 0.0, 0.0, 0.0);
            (xcdgb, xcddb, xcdsb, xcdbb) = (0.0, 0.0, 0.0, 0.0);
            (xcsgb, xcsdb, xcssb, xcsbb) = (0.0, 0.0, 0.0, 0.0);

            xgtg = instance.gtg;
            xgtd = instance.gts;
            xgts = instance.gtd;
            xgtb = instance.gtb;

            xcqgb = instance.cqgb;
            xcqdb = instance.cqsb;
            xcqsb = instance.cqdb;
            xcqbb = instance.cqbb;
        }
    }

    let NqsPartition { drain, source } = partition;
    let series = SeriesResistance::new(model, instance);
    let SeriesResistance {
        gstot,
        gstots,
        gdtot,
        gdtotd,
        gdpr,
        gspr,
        ..
    } = series;

    let charge_deficit_rate = ckt.state0(state::QDEF) * instance.gtau;
    let gds = instance.gds;

    // Loading PZ matrix
    let mm = instance.m;
    let mult_i = instance.mult_i * instance.m;
    let mult_q = instance.mult_q * instance.m;

    let geltd = instance.grgeltd;

    let (drain_prime, gate_prime, source_prime, bulk_prime) = (
        instance.dNodePrime,
        instance.gNodePrime,
        instance.sNodePrime,
        instance.bNodePrime,
    );
    let (external_drain, external_source, charge_node) =
        (instance.dNode, instance.sNode, instance.qNode);

    let prime_real = match instance.rgateMod {
        1 => [
            mult_q.mul_add(-xgtg, mult_i * (geltd + gate_current_by_gate)),
            -mult_i.mul_add(-gate_current_by_drain, mult_q * xgtd),
            -mult_i.mul_add(-gate_current_by_source, mult_q * xgts),
            -mult_i.mul_add(-gate_current_by_bulk, mult_q * xgtb),
        ],
        2 | 3 => [
            -mult_q.mul_add(xgtg, mult_i * (gcrgg - gate_current_by_gate)),
            -mult_q.mul_add(xgtd, mult_i * (gcrgd - gate_current_by_drain)),
            -mult_q.mul_add(xgts, mult_i * (gcrgs - gate_current_by_source)),
            -mult_q.mul_add(xgtb, mult_i * (gcrgb - gate_current_by_bulk)),
        ],
        _ => [
            -mult_i.mul_add(-gate_current_by_gate, mult_q * xgtg),
            -mult_i.mul_add(-gate_current_by_drain, mult_q * xgtd),
            -mult_i.mul_add(-gate_current_by_source, mult_q * xgts),
            -mult_i.mul_add(-gate_current_by_bulk, mult_q * xgtb),
        ],
    };
    GateStamp {
        real: prime_real,
        charge: [xcggb, xcgdb, xcgsb, xcgbb],
        mid,
    }
    .emit::<Pencil>(instance, &resistance, ckt);

    series.emit_external(model, instance, ckt);
    let current =
        ChannelCurrent::new::<Pencil>(instance, real_gain, gds, &substrate, &gate_current, &series);

    ckt.cap(drain_prime, drain_prime, mult_q * xcddb);
    ckt.real(
        drain_prime,
        drain_prime,
        mult_q.mul_add(
            charge_deficit_rate.mul_add(drain.partials.drain, drain.value * xgtd),
            mult_i * current.drain[0],
        ),
    );
    ckt.real(drain_prime, external_drain, -(mult_i * (gdpr + gdtot)));
    ckt.cap(drain_prime, gate_prime, mult_q * xcdgb);
    ckt.real(
        drain_prime,
        gate_prime,
        mult_q.mul_add(
            f64::mul_add(drain.value, xgtg, charge_deficit_rate * drain.partials.gate),
            mult_i * current.drain[1],
        ),
    );
    ckt.cap(drain_prime, source_prime, mult_q * xcdsb);
    ckt.real(
        drain_prime,
        source_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                drain.value,
                xgts,
                charge_deficit_rate * drain.partials.source,
            ),
            mult_i * current.drain[2],
        ),
    );
    ckt.cap(drain_prime, bulk_prime, mult_q * xcdbb);
    ckt.real(
        drain_prime,
        bulk_prime,
        -(mult_q * charge_deficit_rate).mul_add(
            -f64::mul_add(drain.value, xgtb, drain.partials.bulk),
            mult_i * current.drain[3],
        ),
    );

    ckt.real(external_drain, drain_prime, -(mult_i * (gdpr - gdtotd)));
    ckt.real(external_drain, external_drain, mult_i * (gdpr + gdtot));

    ckt.cap(source_prime, drain_prime, mult_q * xcsdb);
    ckt.real(
        source_prime,
        drain_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                xgtd,
                charge_deficit_rate * source.partials.drain,
            ),
            mult_i * current.source[0],
        ),
    );
    ckt.cap(source_prime, gate_prime, mult_q * xcsgb);
    ckt.real(
        source_prime,
        gate_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                xgtg,
                charge_deficit_rate * source.partials.gate,
            ),
            mult_i * current.source[1],
        ),
    );
    ckt.cap(source_prime, source_prime, mult_q * xcssb);
    ckt.real(
        source_prime,
        source_prime,
        mult_q.mul_add(
            charge_deficit_rate.mul_add(source.partials.source, source.value * xgts),
            mult_i * current.source[2],
        ),
    );
    ckt.real(source_prime, external_source, -(mult_i * (gspr + gstot)));
    ckt.cap(source_prime, bulk_prime, mult_q * xcsbb);
    ckt.real(
        source_prime,
        bulk_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                xgtb,
                charge_deficit_rate * source.partials.bulk,
            ),
            mult_i * current.source[3],
        ),
    );

    ckt.real(external_source, source_prime, -(mult_i * (gspr - gstots)));
    ckt.real(external_source, external_source, mult_i * (gspr + gstot));

    stamp_common::bulk::<Pencil>(
        instance,
        &substrate,
        &gate_current,
        [xcbdb, xcbgb, xcbsb, xcbbb],
        ckt,
    );
    stamp_common::body_network::<Pencil>(instance, [xcdbdb, xcsbsb], ckt);

    if instance.acnqsMod != 0 {
        // C: `*(QqPtr) += m * s->real * ScalingFactor` (see the module note).
        ckt.cap(charge_node, charge_node, mm * charge_scale);
        ckt.cap(charge_node, gate_prime, -(mm * xcqgb));
        ckt.cap(charge_node, drain_prime, -(mm * xcqdb));
        ckt.cap(charge_node, bulk_prime, -(mm * xcqbb));
        ckt.cap(charge_node, source_prime, -(mm * xcqsb));

        ckt.real(gate_prime, charge_node, -(mm * instance.gtau));
        ckt.real(drain_prime, charge_node, mm * drain.value * instance.gtau);
        ckt.real(source_prime, charge_node, mm * source.value * instance.gtau);

        ckt.real(charge_node, charge_node, mm * instance.gtau);
        ckt.real(charge_node, gate_prime, mm * xgtg);
        ckt.real(charge_node, drain_prime, mm * xgtd);
        ckt.real(charge_node, bulk_prime, mm * xgtb);
        ckt.real(charge_node, source_prime, mm * xgts);
    }
}

#[cfg(test)]
mod tests {
    use super::super::acld::tests::check_shapes;
    use super::SizeParam;

    /// The exact derivative is 2^-55: its separate product rounds to 1/2,
    /// so the historical C-shaped subtraction returned zero. Check the
    /// derivative through the actual PZ stamp and its source companion.
    #[test]
    fn pz_nqs_partition_derivative_retains_sub_ulp_cancellation() {
        use super::super::acld::tests::{Recorder, shaped};
        use super::super::host::state;
        use super::{Instance, Model};
        let mut h: Instance = shaped(0, 0, 1);
        h.acnqsMod = 1;
        h.qgate = -1.;
        h.qdrn = 0.5 + 2_f64.powi(-28);
        h.cddb = 0.5;
        h.cgdb = -(1. - 2_f64.powi(-27));
        h.gtau = 1.;
        for mode in [1, -1] {
            h.mode = mode;
            let mut ckt = Recorder {
                state: vec![0.; state::COUNT],
                ..Recorder::default()
            };
            ckt.state[state::QDEF] = 1.;
            super::pz_load(&Model::default(), &h, &SizeParam::default(), &mut ckt);
            let stamp = |row, col| {
                ckt.real
                    .iter()
                    .filter(|&&(r, c, _)| r == row && c == col)
                    .map(|entry| entry.2)
                    .sum::<f64>()
            };
            let (local_drain, local_source) = if mode > 0 {
                (h.dNodePrime, h.sNodePrime)
            } else {
                (h.sNodePrime, h.dNodePrime)
            };
            let retained = stamp(local_drain, local_drain);
            assert_eq!(retained, 2_f64.powi(-55));
            let companion = stamp(local_source, local_drain);
            assert_eq!(companion, -retained);
            assert!((retained + companion).abs() <= f64::MIN_POSITIVE);
        }
    }

    #[test]
    fn pz_stamps_land_on_allocated_elements() {
        check_shapes(
            |m, h, ckt| super::pz_load(m, h, &SizeParam::default(), ckt),
            true,
            false,
        );
    }
}
