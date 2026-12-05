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
    self, ChannelCurrent, ChannelGain, ChargeRows, GateCurrent, GateResistance, GateStamp,
    MidGateCharge, Pencil, SeriesResistance, SubstrateCurrent, TerminalRow,
};

fn project_charge(instance: &Instance, size: &SizeParam, mid: MidGateCharge) -> ChargeRows {
    let mut projected = ChargeRows::default();
    if instance.acnqsMod != 0 {
        return projected;
    }
    let source_overlap = instance.cgso;
    let drain_overlap = instance.cgdo;
    let forward = instance.mode >= 0;
    let gate = &mut projected.channel.gate;
    let (gate_by_drain, gate_by_source) = if forward {
        (instance.cgdb, instance.cgsb)
    } else {
        (instance.cgsb, instance.cgdb)
    };
    // These source sums are ordered differently from the AC kernel.
    let source_gate_sum = instance.cggb + instance.cbgb + instance.cdgb;
    if instance.rgateMod == 3 {
        gate.gate = instance.cggb;
        gate.drain = gate_by_drain;
        gate.source = gate_by_source;
        (projected.channel.drain.gate, projected.channel.source.gate) = if forward {
            (instance.cdgb, -source_gate_sum)
        } else {
            (-source_gate_sum, instance.cdgb)
        };
        projected.bulk.gate = instance.cbgb;
    } else {
        gate.gate = instance.cggb + drain_overlap + source_overlap + size.cgbo;
        gate.drain = gate_by_drain - drain_overlap;
        gate.source = gate_by_source - source_overlap;
        (projected.channel.drain.gate, projected.channel.source.gate) = if forward {
            (
                instance.cdgb - drain_overlap,
                -(source_gate_sum + source_overlap),
            )
        } else {
            (
                -(source_gate_sum + drain_overlap),
                instance.cdgb - source_overlap,
            )
        };
        projected.bulk.gate = instance.cbgb - size.cgbo;
    }
    gate.bulk = -(gate.gate + gate.drain + gate.source);
    let drain = &mut projected.channel.drain;
    let source = &mut projected.channel.source;
    let source_drain_sum = -(instance.cgdb + instance.cbdb + instance.cddb);
    let source_diagonal_sum = instance.cgsb + instance.cbsb + instance.cdsb;
    if forward {
        drain.drain = instance.cddb + instance.capbd + drain_overlap;
        drain.source = instance.cdsb;
        source.drain = source_drain_sum;
        source.source = instance.capbs + source_overlap - source_diagonal_sum;
    } else {
        drain.drain = instance.capbd + drain_overlap - source_diagonal_sum;
        drain.source = source_drain_sum;
        source.drain = instance.cdsb;
        source.source = instance.cddb + instance.capbs + source_overlap;
    }
    let (bulk_by_drain, bulk_by_source) = if forward {
        (instance.cbdb, instance.cbsb)
    } else {
        (instance.cbsb, instance.cbdb)
    };
    if instance.rbodyMod == 0 {
        drain.bulk = drain.charge_bulk(mid.drain);
        source.bulk = source.charge_bulk(mid.source);
        projected.bulk.drain = bulk_by_drain - instance.capbd;
        projected.bulk.source = bulk_by_source - instance.capbs;
    } else {
        let local_drain_bulk = -(instance.cddb + instance.cdgb + instance.cdsb);
        if forward {
            drain.bulk = local_drain_bulk;
            source.bulk = source.charge_bulk(mid.source) + instance.capbs;
        } else {
            drain.bulk = drain.charge_bulk(mid.drain) + instance.capbd;
            source.bulk = local_drain_bulk;
        }
        projected.bulk.drain = bulk_by_drain;
        projected.bulk.source = bulk_by_source;
        projected.junctions = [-instance.capbd, -instance.capbs];
    }
    projected.bulk.bulk = if forward {
        -(projected.bulk.drain + projected.bulk.gate + projected.bulk.source + mid.bulk)
    } else {
        projected.bulk.charge_bulk(mid.bulk)
    };
    projected
}

/// Pole-zero charge and relaxation parameters, in physical orientation.
struct PencilResponse {
    charge: ChargeRows,
    deficit: TerminalRow,
    relaxation: TerminalRow,
    partition: NqsPartition,
}

impl PencilResponse {
    fn new(model: &Model, instance: &Instance, size: &SizeParam, mid: MidGateCharge) -> Self {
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

        let mut deficit = TerminalRow::ZERO;
        let mut relaxation = TerminalRow::ZERO;
        if instance.acnqsMod != 0 {
            deficit = TerminalRow {
                gate: instance.cqgb,
                drain: instance.cqdb,
                source: instance.cqsb,
                bulk: instance.cqbb,
            };
            relaxation = TerminalRow {
                gate: instance.gtg,
                drain: instance.gtd,
                source: instance.gts,
                bulk: instance.gtb,
            };
            if instance.mode < 0 {
                deficit = deficit.reversed();
                relaxation = relaxation.reversed();
            }
        }
        Self {
            charge: project_charge(instance, size, mid),
            deficit,
            relaxation,
            partition,
        }
    }
}

fn emit_gate(
    instance: &Instance,
    gate: &GateCurrent,
    resistance: &GateResistance,
    charge: TerminalRow,
    relaxation: TerminalRow,
    mid: MidGateCharge,
    ckt: &mut dyn SmallSignalCkt,
) {
    let mult_i = instance.mult_i * instance.m;
    let mult_q = instance.mult_q * instance.m;
    let geltd = instance.grgeltd;
    let prime_real = match instance.rgateMod {
        1 => [
            mult_q.mul_add(-relaxation.gate, mult_i * (geltd + gate.total.gate)),
            -mult_i.mul_add(-gate.total.drain, mult_q * relaxation.drain),
            -mult_i.mul_add(-gate.total.source, mult_q * relaxation.source),
            -mult_i.mul_add(-gate.total.bulk, mult_q * relaxation.bulk),
        ],
        2 | 3 => [
            -mult_q.mul_add(
                relaxation.gate,
                mult_i * (resistance.gcrgg - gate.total.gate),
            ),
            -mult_q.mul_add(
                relaxation.drain,
                mult_i * (resistance.gcrgd - gate.total.drain),
            ),
            -mult_q.mul_add(
                relaxation.source,
                mult_i * (resistance.gcrgs - gate.total.source),
            ),
            -mult_q.mul_add(
                relaxation.bulk,
                mult_i * (resistance.gcrgb - gate.total.bulk),
            ),
        ],
        _ => [
            -mult_i.mul_add(-gate.total.gate, mult_q * relaxation.gate),
            -mult_i.mul_add(-gate.total.drain, mult_q * relaxation.drain),
            -mult_i.mul_add(-gate.total.source, mult_q * relaxation.source),
            -mult_i.mul_add(-gate.total.bulk, mult_q * relaxation.bulk),
        ],
    };
    GateStamp {
        real: prime_real,
        charge: charge.gate_order(),
        mid,
    }
    .emit::<Pencil>(instance, resistance, ckt);
}

fn emit_drain(
    instance: &Instance,
    response: &PencilResponse,
    current: &ChannelCurrent,
    series: &SeriesResistance,
    charge_deficit_rate: f64,
    ckt: &mut dyn SmallSignalCkt,
) {
    let mult_i = instance.mult_i * instance.m;
    let mult_q = instance.mult_q * instance.m;
    let (drain_prime, gate_prime, source_prime, bulk_prime) = (
        instance.dNodePrime,
        instance.gNodePrime,
        instance.sNodePrime,
        instance.bNodePrime,
    );
    let external_drain = instance.dNode;
    let drain = response.partition.drain;
    let charge = &response.charge;
    let relaxation = &response.relaxation;
    ckt.cap(
        drain_prime,
        drain_prime,
        mult_q * charge.channel.drain.drain,
    );
    ckt.real(
        drain_prime,
        drain_prime,
        mult_q.mul_add(
            charge_deficit_rate.mul_add(drain.partials.drain, drain.value * relaxation.drain),
            mult_i * current.drain[0],
        ),
    );
    ckt.real(
        drain_prime,
        external_drain,
        -(mult_i * (series.gdpr + series.gdtot)),
    );
    ckt.cap(drain_prime, gate_prime, mult_q * charge.channel.drain.gate);
    ckt.real(
        drain_prime,
        gate_prime,
        mult_q.mul_add(
            f64::mul_add(
                drain.value,
                relaxation.gate,
                charge_deficit_rate * drain.partials.gate,
            ),
            mult_i * current.drain[1],
        ),
    );
    ckt.cap(
        drain_prime,
        source_prime,
        mult_q * charge.channel.drain.source,
    );
    ckt.real(
        drain_prime,
        source_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                drain.value,
                relaxation.source,
                charge_deficit_rate * drain.partials.source,
            ),
            mult_i * current.drain[2],
        ),
    );
    ckt.cap(drain_prime, bulk_prime, mult_q * charge.channel.drain.bulk);
    ckt.real(
        drain_prime,
        bulk_prime,
        -(mult_q * charge_deficit_rate).mul_add(
            -f64::mul_add(drain.value, relaxation.bulk, drain.partials.bulk),
            mult_i * current.drain[3],
        ),
    );

    ckt.real(
        external_drain,
        drain_prime,
        -(mult_i * (series.gdpr - series.gdtotd)),
    );
    ckt.real(
        external_drain,
        external_drain,
        mult_i * (series.gdpr + series.gdtot),
    );
}

fn emit_source(
    instance: &Instance,
    response: &PencilResponse,
    current: &ChannelCurrent,
    series: &SeriesResistance,
    charge_deficit_rate: f64,
    ckt: &mut dyn SmallSignalCkt,
) {
    let mult_i = instance.mult_i * instance.m;
    let mult_q = instance.mult_q * instance.m;
    let (drain_prime, gate_prime, source_prime, bulk_prime) = (
        instance.dNodePrime,
        instance.gNodePrime,
        instance.sNodePrime,
        instance.bNodePrime,
    );
    let external_source = instance.sNode;
    let source = response.partition.source;
    let charge = &response.charge;
    let relaxation = &response.relaxation;
    ckt.cap(
        source_prime,
        drain_prime,
        mult_q * charge.channel.source.drain,
    );
    ckt.real(
        source_prime,
        drain_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                relaxation.drain,
                charge_deficit_rate * source.partials.drain,
            ),
            mult_i * current.source[0],
        ),
    );
    ckt.cap(
        source_prime,
        gate_prime,
        mult_q * charge.channel.source.gate,
    );
    ckt.real(
        source_prime,
        gate_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                relaxation.gate,
                charge_deficit_rate * source.partials.gate,
            ),
            mult_i * current.source[1],
        ),
    );
    ckt.cap(
        source_prime,
        source_prime,
        mult_q * charge.channel.source.source,
    );
    ckt.real(
        source_prime,
        source_prime,
        mult_q.mul_add(
            charge_deficit_rate.mul_add(source.partials.source, source.value * relaxation.source),
            mult_i * current.source[2],
        ),
    );
    ckt.real(
        source_prime,
        external_source,
        -(mult_i * (series.gspr + series.gstot)),
    );
    ckt.cap(
        source_prime,
        bulk_prime,
        mult_q * charge.channel.source.bulk,
    );
    ckt.real(
        source_prime,
        bulk_prime,
        -mult_q.mul_add(
            -f64::mul_add(
                source.value,
                relaxation.bulk,
                charge_deficit_rate * source.partials.bulk,
            ),
            mult_i * current.source[3],
        ),
    );

    ckt.real(
        external_source,
        source_prime,
        -(mult_i * (series.gspr - series.gstots)),
    );
    ckt.real(
        external_source,
        external_source,
        mult_i * (series.gspr + series.gstot),
    );
}

/// `BSIM4pzLoad` for one instance, from the values the `MODEINITSMSIG` load retained.
/// The host records any stamping error.
pub(super) fn pz_load(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    ckt: &mut dyn SmallSignalCkt,
) {
    let charge_scale = 1.0e-9;
    let mid = MidGateCharge::new::<Pencil>(instance, size, 0.);
    let real_gain = ChannelGain::new(instance.mode, instance.gm, instance.gmbs);
    let substrate = SubstrateCurrent::new(instance);
    let gate_current = GateCurrent::new(model, instance);
    let resistance = GateResistance::new(instance, ckt);
    let response = PencilResponse::new(model, instance, size, mid);
    let series = SeriesResistance::new(model, instance);
    let charge_deficit_rate = ckt.state0(state::QDEF) * instance.gtau;
    emit_gate(
        instance,
        &gate_current,
        &resistance,
        response.charge.channel.gate,
        response.relaxation,
        mid,
        ckt,
    );
    series.emit_external(model, instance, ckt);
    let current = ChannelCurrent::new::<Pencil>(
        instance,
        real_gain,
        instance.gds,
        &substrate,
        &gate_current,
        &series,
    );
    emit_drain(
        instance,
        &response,
        &current,
        &series,
        charge_deficit_rate,
        ckt,
    );
    emit_source(
        instance,
        &response,
        &current,
        &series,
        charge_deficit_rate,
        ckt,
    );
    stamp_common::bulk::<Pencil>(
        instance,
        &substrate,
        &gate_current,
        response.charge.bulk.drain_order(),
        ckt,
    );
    stamp_common::body_network::<Pencil>(instance, response.charge.junctions, ckt);

    let (drain_prime, gate_prime, source_prime, bulk_prime, charge_node) = (
        instance.dNodePrime,
        instance.gNodePrime,
        instance.sNodePrime,
        instance.bNodePrime,
        instance.qNode,
    );
    let NqsPartition { drain, source } = response.partition;
    let mm = instance.m;
    if instance.acnqsMod != 0 {
        // C: `*(QqPtr) += m * s->real * ScalingFactor` (see the module note).
        ckt.cap(charge_node, charge_node, mm * charge_scale);
        ckt.cap(charge_node, gate_prime, -(mm * response.deficit.gate));
        ckt.cap(charge_node, drain_prime, -(mm * response.deficit.drain));
        ckt.cap(charge_node, bulk_prime, -(mm * response.deficit.bulk));
        ckt.cap(charge_node, source_prime, -(mm * response.deficit.source));

        ckt.real(gate_prime, charge_node, -(mm * instance.gtau));
        ckt.real(drain_prime, charge_node, mm * drain.value * instance.gtau);
        ckt.real(source_prime, charge_node, mm * source.value * instance.gtau);

        ckt.real(charge_node, charge_node, mm * instance.gtau);
        ckt.real(charge_node, gate_prime, mm * response.relaxation.gate);
        ckt.real(charge_node, drain_prime, mm * response.relaxation.drain);
        ckt.real(charge_node, bulk_prime, mm * response.relaxation.bulk);
        ckt.real(charge_node, source_prime, mm * response.relaxation.source);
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
