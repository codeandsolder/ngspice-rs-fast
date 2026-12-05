//! `b4acld.c` (`BSIM4acLoad`): the small-signal AC load, followed statement
//! by statement over C's struct members.
// C-compatible numerical expressions are kept in their reference order:
// Clippy's fused multiply-add suggestions change IEEE-754 rounding.
use super::fields::{Instance, Model, SizeParam};
use super::host::SmallSignalCkt;
use super::stamp_common::{
    self, Ac, ChannelCurrent, ChannelGain, ChannelRows, ChargeRows, GateCurrent, GateResistance,
    GateStamp, MidGateCharge, SeriesResistance, SubstrateCurrent, TerminalRow,
};

/// Real and quadrature gains of the AC charge-relaxation kernel
/// `1 / (1 + j omega tau)`.
///
/// For `|omega tau| > 1`, work with its reciprocal instead of squaring
/// the product. The original quadratic overflows at ~1e154, silently
/// discarding a *representable* quadrature tail. When two finite inputs
/// overflow their product, evaluate the reciprocal in separate factors.
/// Nonfinite input physics still propagates IEEE nonfinites.
fn nqs_relaxation(omega: f64, tau: f64) -> (f64, f64) {
    let x = omega * tau;
    if x.is_finite() && x.abs() > 1. {
        let reciprocal = 1. / x;
        let denominator = reciprocal.mul_add(reciprocal, 1.);
        return (
            reciprocal * reciprocal / denominator,
            reciprocal / denominator,
        );
    }
    if x.is_infinite() && omega.is_finite() && tau.is_finite() {
        return (0., (1. / omega) / tau);
    }
    let real = 1. / x.mul_add(x, 1.);
    (real, x * real)
}

/// Intrinsic AC channel response in its local orientation.
struct AcResponse {
    in_phase: ChannelGain,
    quadrature: ChannelGain,
    in_phase_gds: f64,
    quadrature_gds: f64,
    intrinsic: ChannelRows,
    loss: ChannelRows,
}

impl AcResponse {
    fn new(instance: &Instance, omega: f64) -> Self {
        let intrinsic_source_drain = -(instance.cddb + instance.cgdb + instance.cbdb);
        let intrinsic_source_gate = -(instance.cdgb + instance.cggb + instance.cbgb);
        let intrinsic_source_source = -(instance.cdsb + instance.cgsb + instance.cbsb);

        let (
            in_phase_gm,
            in_phase_gmbs,
            in_phase_gds,
            quadrature_gm,
            quadrature_gmbs,
            quadrature_gds,
        );
        let mut intrinsic = ChannelRows::default();
        let mut loss = ChannelRows::default();
        if instance.acnqsMod != 0 {
            let (relaxation_real, relaxation_quadrature) = nqs_relaxation(omega, instance.taunet);
            let nqs_cap_conductance = relaxation_quadrature * omega;

            in_phase_gm = instance.gm * relaxation_real;
            in_phase_gmbs = instance.gmbs * relaxation_real;
            in_phase_gds = instance.gds * relaxation_real;

            quadrature_gm = -instance.gm * relaxation_quadrature;
            quadrature_gmbs = -instance.gmbs * relaxation_quadrature;
            quadrature_gds = -instance.gds * relaxation_quadrature;

            intrinsic.drain.drain = instance.cddb * relaxation_real;
            intrinsic.drain.gate = instance.cdgb * relaxation_real;
            intrinsic.drain.source = instance.cdsb * relaxation_real;
            intrinsic.drain.bulk =
                -(intrinsic.drain.drain + intrinsic.drain.gate + intrinsic.drain.source);

            // WDLiu: Cxyi multiplied by jomega below, and actually to be of
            // conductance.
            loss.drain.drain = instance.cddb * nqs_cap_conductance;
            loss.drain.gate = instance.cdgb * nqs_cap_conductance;
            loss.drain.source = instance.cdsb * nqs_cap_conductance;
            loss.drain.bulk = -(loss.drain.drain + loss.drain.gate + loss.drain.source);

            intrinsic.source.drain = intrinsic_source_drain * relaxation_real;
            intrinsic.source.gate = intrinsic_source_gate * relaxation_real;
            intrinsic.source.source = intrinsic_source_source * relaxation_real;
            intrinsic.source.bulk =
                -(intrinsic.source.drain + intrinsic.source.gate + intrinsic.source.source);

            loss.source.drain = intrinsic_source_drain * nqs_cap_conductance;
            loss.source.gate = intrinsic_source_gate * nqs_cap_conductance;
            loss.source.source = intrinsic_source_source * nqs_cap_conductance;
            loss.source.bulk = -(loss.source.drain + loss.source.gate + loss.source.source);

            intrinsic.gate.drain =
                -(intrinsic.drain.drain + intrinsic.source.drain + instance.cbdb);
            intrinsic.gate.gate = -(intrinsic.drain.gate + intrinsic.source.gate + instance.cbgb);
            intrinsic.gate.source =
                -(intrinsic.drain.source + intrinsic.source.source + instance.cbsb);
            // C's intrinsic.gate.bulk = -(intrinsic.gate.drain + intrinsic.gate.gate + intrinsic.gate.source) is never read.

            loss.gate.drain = -(loss.drain.drain + loss.source.drain);
            loss.gate.gate = -(loss.drain.gate + loss.source.gate);
            loss.gate.source = -(loss.drain.source + loss.source.source);
            loss.gate.bulk = -(loss.gate.drain + loss.gate.gate + loss.gate.source);
        } else {
            // QS
            in_phase_gm = instance.gm;
            in_phase_gmbs = instance.gmbs;
            in_phase_gds = instance.gds;
            quadrature_gm = 0.0;
            quadrature_gmbs = 0.0;
            quadrature_gds = 0.0;

            intrinsic.drain.drain = instance.cddb;
            intrinsic.drain.gate = instance.cdgb;
            intrinsic.drain.source = instance.cdsb;
            intrinsic.drain.bulk =
                -(intrinsic.drain.drain + intrinsic.drain.gate + intrinsic.drain.source);

            intrinsic.source.drain = intrinsic_source_drain;
            intrinsic.source.gate = intrinsic_source_gate;
            intrinsic.source.source = intrinsic_source_source;
            intrinsic.source.bulk =
                -(intrinsic.source.drain + intrinsic.source.gate + intrinsic.source.source);

            intrinsic.gate.drain = instance.cgdb;
            intrinsic.gate.gate = instance.cggb;
            intrinsic.gate.source = instance.cgsb;
        }
        Self {
            in_phase: ChannelGain::new(instance.mode, in_phase_gm, in_phase_gmbs),
            quadrature: ChannelGain::new(instance.mode, quadrature_gm, quadrature_gmbs),
            in_phase_gds,
            quadrature_gds,
            intrinsic,
            loss,
        }
    }
}

/// Apply overlap and junction capacitance in physical orientation. The
/// forward and reverse reductions retain their distinct reference grouping.
fn project_charge(
    instance: &Instance,
    size: &SizeParam,
    omega: f64,
    intrinsic: ChannelRows,
    mid: MidGateCharge,
) -> ChargeRows {
    let source_overlap = instance.cgso;
    let drain_overlap = instance.cgdo;
    let forward = instance.mode >= 0;
    let intrinsic = intrinsic.oriented(forward);
    let mut projected = ChargeRows::default();
    let gate = &mut projected.channel.gate;
    if instance.rgateMod == 3 {
        gate.gate = intrinsic.gate.gate * omega;
        gate.drain = intrinsic.gate.drain * omega;
        gate.source = intrinsic.gate.source * omega;
        projected.channel.drain.gate = intrinsic.drain.gate * omega;
        projected.channel.source.gate = intrinsic.source.gate * omega;
        projected.bulk.gate = instance.cbgb * omega;
    } else {
        gate.gate = (intrinsic.gate.gate + drain_overlap + source_overlap + size.cgbo) * omega;
        gate.drain = (intrinsic.gate.drain - drain_overlap) * omega;
        gate.source = (intrinsic.gate.source - source_overlap) * omega;
        projected.channel.drain.gate = (intrinsic.drain.gate - drain_overlap) * omega;
        projected.channel.source.gate = (intrinsic.source.gate - source_overlap) * omega;
        projected.bulk.gate = (instance.cbgb - size.cgbo) * omega;
    }
    gate.bulk = -(gate.gate + gate.drain + gate.source);
    let drain = &mut projected.channel.drain;
    let source = &mut projected.channel.source;
    drain.drain = if forward {
        (intrinsic.drain.drain + instance.capbd + drain_overlap) * omega
    } else {
        (instance.capbd + drain_overlap + intrinsic.drain.drain) * omega
    };
    drain.source = intrinsic.drain.source * omega;
    source.drain = intrinsic.source.drain * omega;
    source.source = if forward {
        (instance.capbs + source_overlap + intrinsic.source.source) * omega
    } else {
        (intrinsic.source.source + instance.capbs + source_overlap) * omega
    };
    let (bulk_by_drain, bulk_by_source) = if forward {
        (instance.cbdb, instance.cbsb)
    } else {
        (instance.cbsb, instance.cbdb)
    };
    if instance.rbodyMod == 0 {
        drain.bulk = drain.charge_bulk(mid.drain);
        source.bulk = source.charge_bulk(mid.source);
        projected.bulk.drain = (bulk_by_drain - instance.capbd) * omega;
        projected.bulk.source = (bulk_by_source - instance.capbs) * omega;
    } else {
        if forward {
            drain.bulk = intrinsic.drain.bulk * omega;
            source.bulk = instance
                .capbs
                .mul_add(omega, source.charge_bulk(mid.source));
        } else {
            drain.bulk = instance.capbd.mul_add(omega, drain.charge_bulk(mid.drain));
            source.bulk = intrinsic.source.bulk * omega;
        }
        projected.bulk.drain = bulk_by_drain * omega;
        projected.bulk.source = bulk_by_source * omega;
        projected.junctions = [-instance.capbd * omega, -instance.capbs * omega];
    }
    projected.bulk.bulk = if forward {
        -(projected.bulk.drain + projected.bulk.gate + projected.bulk.source + mid.bulk)
    } else {
        projected.bulk.charge_bulk(mid.bulk)
    };
    projected
}

fn emit_gate(
    instance: &Instance,
    gate: &GateCurrent,
    resistance: &GateResistance,
    charge: TerminalRow,
    loss: TerminalRow,
    mid: MidGateCharge,
    ckt: &mut dyn SmallSignalCkt,
) {
    let mult_i = instance.mult_i * instance.m;
    let mult_q = instance.mult_q * instance.m;
    let geltd = instance.grgeltd;
    let prime_real = match instance.rgateMod {
        1 => [
            mult_q.mul_add(loss.gate, mult_i * (geltd + gate.total.gate)),
            mult_i.mul_add(gate.total.drain, mult_q * loss.drain),
            mult_i.mul_add(gate.total.source, mult_q * loss.source),
            mult_i.mul_add(gate.total.bulk, mult_q * loss.bulk),
        ],
        2 | 3 => [
            -mult_q.mul_add(-loss.gate, mult_i * (resistance.gcrgg - gate.total.gate)),
            -mult_q.mul_add(-loss.drain, mult_i * (resistance.gcrgd - gate.total.drain)),
            -mult_q.mul_add(
                -loss.source,
                mult_i * (resistance.gcrgs - gate.total.source),
            ),
            -mult_q.mul_add(-loss.bulk, mult_i * (resistance.gcrgb - gate.total.bulk)),
        ],
        _ => [
            mult_i.mul_add(gate.total.gate, mult_q * loss.gate),
            mult_i.mul_add(gate.total.drain, mult_q * loss.drain),
            mult_i.mul_add(gate.total.source, mult_q * loss.source),
            mult_i.mul_add(gate.total.bulk, mult_q * loss.bulk),
        ],
    };
    GateStamp {
        real: prime_real,
        charge: charge.gate_order(),
        mid,
    }
    .emit::<Ac>(instance, resistance, ckt);
}

fn emit_drain(
    instance: &Instance,
    response: &AcResponse,
    projected: &ChargeRows,
    loss: ChannelRows,
    current: &ChannelCurrent,
    series: &SeriesResistance,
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
    ckt.imag(
        drain_prime,
        drain_prime,
        mult_i.mul_add(
            response.quadrature_gds + response.quadrature.reverse,
            mult_q * projected.channel.drain.drain,
        ),
    );
    ckt.real(
        drain_prime,
        drain_prime,
        mult_q.mul_add(loss.drain.drain, mult_i * current.drain[0]),
    );
    ckt.real(
        drain_prime,
        external_drain,
        -(mult_i * (series.gdpr + series.gdtot)),
    );
    ckt.imag(
        drain_prime,
        gate_prime,
        mult_i.mul_add(
            response.quadrature.gm,
            mult_q * projected.channel.drain.gate,
        ),
    );
    ckt.real(
        drain_prime,
        gate_prime,
        mult_q.mul_add(loss.drain.gate, mult_i * current.drain[1]),
    );
    ckt.imag(
        drain_prime,
        source_prime,
        mult_i.mul_add(
            -(response.quadrature_gds + response.quadrature.forward),
            mult_q * projected.channel.drain.source,
        ),
    );
    ckt.real(
        drain_prime,
        source_prime,
        -mult_q.mul_add(-loss.drain.source, mult_i * current.drain[2]),
    );
    ckt.imag(
        drain_prime,
        bulk_prime,
        mult_i.mul_add(
            response.quadrature.gmbs,
            mult_q * projected.channel.drain.bulk,
        ),
    );
    ckt.real(
        drain_prime,
        bulk_prime,
        -mult_q.mul_add(-loss.drain.bulk, mult_i * current.drain[3]),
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
    response: &AcResponse,
    projected: &ChargeRows,
    loss: ChannelRows,
    current: &ChannelCurrent,
    series: &SeriesResistance,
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
    ckt.imag(
        source_prime,
        drain_prime,
        mult_i.mul_add(
            -(response.quadrature_gds + response.quadrature.reverse),
            mult_q * projected.channel.source.drain,
        ),
    );
    ckt.real(
        source_prime,
        drain_prime,
        -mult_q.mul_add(-loss.source.drain, mult_i * current.source[0]),
    );
    ckt.imag(
        source_prime,
        gate_prime,
        mult_i.mul_add(
            -response.quadrature.gm,
            mult_q * projected.channel.source.gate,
        ),
    );
    ckt.real(
        source_prime,
        gate_prime,
        -mult_q.mul_add(-loss.source.gate, mult_i * current.source[1]),
    );
    ckt.imag(
        source_prime,
        source_prime,
        mult_i.mul_add(
            response.quadrature_gds + response.quadrature.forward,
            mult_q * projected.channel.source.source,
        ),
    );
    ckt.real(
        source_prime,
        source_prime,
        mult_q.mul_add(loss.source.source, mult_i * current.source[2]),
    );
    ckt.real(
        source_prime,
        external_source,
        -(mult_i * (series.gspr + series.gstot)),
    );
    ckt.imag(
        source_prime,
        bulk_prime,
        mult_i.mul_add(
            -response.quadrature.gmbs,
            mult_q * projected.channel.source.bulk,
        ),
    );
    ckt.real(
        source_prime,
        bulk_prime,
        -mult_q.mul_add(-loss.source.bulk, mult_i * current.source[3]),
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

/// `BSIM4acLoad` for one instance, from the values the `MODEINITSMSIG` load retained.
pub(super) fn ac_load(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    ckt: &mut dyn SmallSignalCkt,
) {
    let omega = ckt.omega();
    let response = AcResponse::new(instance, omega);
    let substrate = SubstrateCurrent::new(instance);
    let gate_current = GateCurrent::new(model, instance);
    let resistance = GateResistance::new(instance, ckt);
    let mid = MidGateCharge::new::<Ac>(instance, size, omega);
    let projected = project_charge(instance, size, omega, response.intrinsic, mid);
    let loss = response.loss.oriented(instance.mode >= 0);
    let series = SeriesResistance::new(model, instance);
    emit_gate(
        instance,
        &gate_current,
        &resistance,
        projected.channel.gate,
        loss.gate,
        mid,
        ckt,
    );
    series.emit_external(model, instance, ckt);
    let current = ChannelCurrent::new::<Ac>(
        instance,
        response.in_phase,
        response.in_phase_gds,
        &substrate,
        &gate_current,
        &series,
    );
    emit_drain(
        instance, &response, &projected, loss, &current, &series, ckt,
    );
    emit_source(
        instance, &response, &projected, loss, &current, &series, ckt,
    );
    stamp_common::bulk::<Ac>(
        instance,
        &substrate,
        &gate_current,
        projected.bulk.drain_order(),
        ckt,
    );
    stamp_common::body_network::<Ac>(instance, projected.junctions, ckt);

    let (drain_prime, gate_prime, source_prime, bulk_prime, charge_node) = (
        instance.dNodePrime,
        instance.gNodePrime,
        instance.sNodePrime,
        instance.bNodePrime,
        instance.qNode,
    );
    // WDLiu: The internal charge node generated for transient NQS is not
    // needed for AC NQS. The following is not doing a real job, but we have
    // to keep it; otherwise a singular AC NQS matrix may occur if the
    // transient NQS is on. The charge node is isolated from the instance.
    if instance.trnqsMod != 0 {
        ckt.real(charge_node, charge_node, instance.m * 1.0);
        ckt.real(charge_node, gate_prime, 0.0);
        ckt.real(charge_node, drain_prime, 0.0);
        ckt.real(charge_node, source_prime, 0.0);
        ckt.real(charge_node, bulk_prime, 0.0);

        ckt.real(drain_prime, charge_node, 0.0);
        ckt.real(source_prime, charge_node, 0.0);
        ckt.real(gate_prime, charge_node, 0.0);
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::super::host::{SmallSignalCkt, node};
    use super::{Instance, Model, SizeParam};
    use std::collections::BTreeSet;

    /// Records every stamp, by kind.
    #[derive(Default)]
    pub(in crate::devices::bsim4) struct Recorder {
        pub(crate) omega: f64,
        pub(crate) state: Vec<f64>,
        pub(crate) real: Vec<(i32, i32, f64)>,
        pub(crate) imag: Vec<(i32, i32, f64)>,
        pub(crate) cap: Vec<(i32, i32, f64)>,
    }

    impl SmallSignalCkt for Recorder {
        fn omega(&self) -> f64 {
            self.omega
        }
        fn state0(&self, slot: usize) -> f64 {
            self.state.get(slot).copied().unwrap_or(0.0)
        }
        fn real(&mut self, row: i32, col: i32, value: f64) {
            self.real.push((row, col, value));
        }
        fn imag(&mut self, row: i32, col: i32, value: f64) {
            self.imag.push((row, col, value));
        }
        fn cap(&mut self, row: i32, col: i32, value: f64) {
            self.cap.push((row, col, value));
        }
    }

    impl Recorder {
        pub(crate) fn positions(&self) -> BTreeSet<(i32, i32)> {
            self.real
                .iter()
                .chain(&self.imag)
                .chain(&self.cap)
                .map(|&(r, c, _)| (r, c))
                .collect()
        }
    }

    /// An instance with node fields as `b4set.c` leaves them.
    pub(in crate::devices::bsim4) fn shaped(rgate: i32, rbody: i32, trnqs: i32) -> Instance {
        let created = rbody != 0;
        Instance {
            dNode: node::D,
            gNodeExt: node::G_EXT,
            sNode: node::S,
            bNode: node::B,
            dNodePrime: node::DP,
            sNodePrime: node::SP,
            gNodePrime: if rgate > 0 { node::GP } else { node::G_EXT },
            gNodeMid: if rgate == 3 { node::GM } else { node::G_EXT },
            dbNode: if created { node::DB } else { node::B },
            bNodePrime: if created { node::BP } else { node::B },
            sbNode: if created { node::SB } else { node::B },
            qNode: if trnqs != 0 { node::Q } else { node::GROUND },
            rgateMod: rgate,
            rbodyMod: rbody,
            trnqsMod: trnqs,
            m: 1.0,
            mult_i: 1.0,
            mult_q: 1.0,
            ..Instance::default()
        }
    }

    /// Every stamp lands on an element `b4set.c` allocates.
    pub(in crate::devices::bsim4) fn check_shapes(
        run: impl Fn(&Model, &Instance, &mut Recorder),
        expect_cap: bool,
        charge_node: bool,
    ) {
        for rgate in 0..=3 {
            for rbody in [0, 1] {
                for trnqs in [0, 1] {
                    for rds in [0, 1] {
                        let h = shaped(rgate, rbody, trnqs);
                        let m = Model {
                            rdsMod: rds,
                            ..Model::default()
                        };
                        let allowed: BTreeSet<_> = super::super::elements::matrix_elements(&m, &h)
                            .into_iter()
                            .collect();
                        let mut ckt = Recorder {
                            omega: 1e6,
                            ..Recorder::default()
                        };
                        run(&m, &h, &mut ckt);
                        let used = ckt.positions();
                        assert!(
                            used.is_subset(&allowed),
                            "rgate {rgate} rbody {rbody}: {:?}",
                            used.difference(&allowed).collect::<Vec<_>>()
                        );
                        assert_eq!(ckt.cap.is_empty(), !expect_cap);
                        assert_eq!(ckt.imag.is_empty(), expect_cap);
                        assert!(used.contains(&(h.gNodePrime, h.gNodePrime)));
                        assert_eq!(used.contains(&(node::DB, node::DB)), rbody != 0);
                        assert_eq!(
                            used.contains(&(node::Q, node::Q)),
                            charge_node && trnqs != 0
                        );
                        assert_eq!(used.contains(&(node::GM, node::GM)), rgate == 3);
                        assert_eq!(used.contains(&(h.dNode, h.gNodePrime)), rds != 0);
                    }
                }
            }
        }
    }

    #[test]
    fn ac_stamps_land_on_allocated_elements() {
        check_shapes(
            |m, h, ckt| super::ac_load(m, h, &SizeParam::default(), ckt),
            false,
            true,
        );
    }

    #[test]
    fn ac_nqs_relaxation_preserves_quadrature_across_square_overflow() {
        for x in [0., 1e-180, 0.25, 1., 2., 1e100, 1e155, 1e170, 1e250] {
            let (real, quadrature) = super::nqs_relaxation(x, 1.);
            assert!(real.is_finite() && quadrature.is_finite());
            let expected_quadrature = if x > 1e150 {
                1. / x
            } else {
                // Keep the square separately rounded in the independent oracle.
                let square = x * x;
                x / (1. + square)
            };
            assert!(
                (quadrature - expected_quadrature).abs() <= expected_quadrature.abs() * 2e-15,
                "omega*tau={x}, got {quadrature}, expected {expected_quadrature}"
            );
            if x <= 1. {
                let square = x * x;
                assert_eq!(real, 1. / (1. + square));
            }
        }
        let (real, imaginary) = super::nqs_relaxation(1e300, 1e20);
        assert_eq!(real, 0.);
        assert_eq!(imaginary, 1e-320);
        let (_, negative) = super::nqs_relaxation(-1e300, 1e20);
        assert_eq!(negative, -1e-320);
        let (_, invalid) = super::nqs_relaxation(f64::NAN, 1.);
        assert!(invalid.is_nan());
    }

    #[test]
    fn ac_nqs_high_frequency_capacitance_contribution_avoids_underflow() {
        let mut h = shaped(0, 0, 0);
        h.acnqsMod = 1;
        h.taunet = 1e-100;
        h.cddb = 1e-30;
        let mut ckt = Recorder {
            omega: 1e300,
            ..Recorder::default()
        };
        super::ac_load(&Model::default(), &h, &SizeParam::default(), &mut ckt);
        // omega*tau = 1e200: C's `(omega*tau)^2` overflows, but the
        // physically correct real NQS contribution remains ~1e70 S.
        let dp_dp = ckt
            .real
            .iter()
            .filter(|&&(r, c, _)| (r, c) == (h.dNodePrime, h.dNodePrime))
            .map(|entry| entry.2)
            .sum::<f64>();
        let want = 1e70;
        assert!(
            (dp_dp - want).abs() <= want.abs() * 2e-15,
            "high-frequency NQS stamp {dp_dp} vs {want}"
        );
        let sp_dp = ckt
            .real
            .iter()
            .filter(|&&(r, c, _)| (r, c) == (h.sNodePrime, h.dNodePrime))
            .map(|entry| entry.2)
            .sum::<f64>();
        assert!(
            (dp_dp + sp_dp).abs() <= want.abs() * 2e-15,
            "NQS drain/source column violates KCL: {dp_dp} + {sp_dp}"
        );
        assert!(ckt.real.iter().chain(&ckt.imag).all(|v| v.2.is_finite()));
    }

    #[test]
    fn ac_gate_capacitance_is_scaled_by_omega() {
        let mut h = shaped(0, 0, 0);
        h.cggb = 2e-15;
        h.cgdo = 1e-16;
        let mut ckt = Recorder {
            omega: 1e6,
            ..Recorder::default()
        };
        super::ac_load(&Model::default(), &h, &SizeParam::default(), &mut ckt);
        let gg = ckt
            .imag
            .iter()
            .find(|&&(r, c, _)| (r, c) == (h.gNodePrime, h.gNodePrime))
            .unwrap()
            .2;
        assert_eq!(gg, (2e-15 + 1e-16 + 0.0 + 0.0) * 1e6);
    }
    fn nonzero_small_signal_instance(rgate: i32, rbody: i32, trnqs: i32) -> Instance {
        let mut h = shaped(rgate, rbody, trnqs);
        h.gm = -0.3125;
        h.gmbs = -0.015_625;
        h.gds = 0.28125;
        h.gbds = -0.0625;
        h.gbgs = 0.234_375;
        h.gbbs = -0.109_375;
        h.gIgsg = 0.1875;
        h.gIgcsg = -0.15625;
        h.gIgcsd = 0.140_625;
        h.gIgss = -0.203_125;
        h.gIgcss = 0.09375;
        h.gIgcsb = -0.25;
        h.gIgdg = 0.046_875;
        h.gIgcdg = -0.296_875;
        h.gIgdd = 0.0;
        h.gIgcdd = 0.296_875;
        h.gIgcds = -0.046_875;
        h.gIgcdb = 0.25;
        h.gIgbg = -0.09375;
        h.gIgbd = 0.203_125;
        h.gIgbs = -0.140_625;
        h.gIgbb = 0.15625;
        h.gcrg = -0.1875;
        h.gcrgd = 0.109_375;
        h.gcrgg = -0.234_375;
        h.gcrgs = 0.0625;
        h.gcrgb = -0.28125;
        h.gstot = 0.015_625;
        h.gstotd = 0.3125;
        h.gstotg = -0.03125;
        h.gstots = 0.265_625;
        h.gstotb = -0.078_125;
        h.gdtot = 0.21875;
        h.gdtotd = -0.125;
        h.gdtotg = 0.171_875;
        h.gdtots = -0.171_875;
        h.gdtotb = 0.125;
        h.drainConductance = -0.21875;
        h.sourceConductance = 0.078_125;
        h.gbd = -0.265_625;
        h.gbs = 0.03125;
        h.grgeltd = -0.3125;
        h.grbpd = -0.015_625;
        h.grbdb = 0.28125;
        h.grbpb = -0.0625;
        h.grbps = 0.234_375;
        h.grbsb = -0.109_375;
        h.ggidld = 0.1875;
        h.ggidlg = -0.15625;
        h.ggidlb = 0.140_625;
        h.ggislg = -0.203_125;
        h.ggisls = 0.09375;
        h.ggislb = -0.25;
        h.cddb = 0.046_875;
        h.cdgb = -0.296_875;
        h.cdsb = 0.0;
        h.cgdb = 0.296_875;
        h.cggb = -0.046_875;
        h.cgsb = 0.25;
        h.cbdb = -0.09375;
        h.cbgb = 0.203_125;
        h.cbsb = -0.140_625;
        h.cgdo = 0.15625;
        h.cgso = -0.1875;
        h.capbd = 0.109_375;
        h.capbs = -0.234_375;
        h.gtg = 0.0625;
        h.gtd = -0.28125;
        h.gts = 0.015_625;
        h.gtb = 0.3125;
        h.cqgb = -0.03125;
        h.cqdb = 0.265_625;
        h.cqsb = -0.078_125;
        h.cqbb = 0.21875;
        h.gtau = -0.125;
        h.taunet = 0.03125;
        h.qgate = -0.75;
        h.qbulk = -0.125;
        h.qdrn = 0.375;
        h.m = 1.125;
        h.mult_i = 0.8125;
        h.mult_q = 1.375;
        h
    }

    #[test]
    fn small_signal_selector_matrix() {
        use super::super::host::state;
        use super::super::pzld::pz_load;
        use std::collections::BTreeMap;
        let p = SizeParam {
            cgbo: 0.007_812_5,
            weffCV: 1.,
            leffCV: 1.,
            ..SizeParam::default()
        };
        for rgate in 0..=3 {
            for rbody in 0..=2 {
                for rds in 0..=1 {
                    for igc in 0..=1 {
                        for igb in 0..=1 {
                            for nqs in 0..=1 {
                                for mode in [-1, 1] {
                                    let mut h = nonzero_small_signal_instance(rgate, rbody, nqs);
                                    h.mode = mode;
                                    h.acnqsMod = nqs;
                                    let m = Model {
                                        rdsMod: rds,
                                        igcMod: igc,
                                        igbMod: igb,
                                        coxe: 1.,
                                        xpart: 0.4,
                                        ..Model::default()
                                    };
                                    let mut ac = Recorder {
                                        omega: 13.25,
                                        state: vec![0.; state::COUNT],
                                        ..Recorder::default()
                                    };
                                    ac.state[state::VGES] = 0.3125;
                                    ac.state[state::VGMS] = 0.21875;
                                    ac.state[state::VGS] = 0.125;
                                    ac.state[state::QDEF] = 0.03125;
                                    let mut pz = Recorder {
                                        state: ac.state.clone(),
                                        ..Recorder::default()
                                    };
                                    super::ac_load(&m, &h, &p, &mut ac);
                                    pz_load(&m, &h, &p, &mut pz);
                                    // QS AC and the PZ pencil describe the same physical matrix.
                                    // Their reference arithmetic groups some terms differently.
                                    if nqs == 0 {
                                        let aggregate = |stamps: &[(i32, i32, f64)], scale: f64| {
                                            let mut result = BTreeMap::new();
                                            for &(r, c, v) in stamps {
                                                // Accumulate separately rounded stamps in reference order.
                                                let scaled = v * scale;
                                                *result.entry((r, c)).or_insert(0.) += scaled;
                                            }
                                            result
                                        };
                                        for (left, right) in [
                                            (aggregate(&ac.real, 1.), aggregate(&pz.real, 1.)),
                                            (aggregate(&ac.imag, 1.), aggregate(&pz.cap, ac.omega)),
                                        ] {
                                            for key in left.keys().chain(right.keys()) {
                                                let a = left.get(key).copied().unwrap_or(0.);
                                                let b = right.get(key).copied().unwrap_or(0.);
                                                assert!(
                                                    (a - b).abs()
                                                        <= 128.
                                                            * f64::EPSILON
                                                            * (1. + a.abs().max(b.abs())),
                                                    "gate {rgate} body {rbody} rds {rds} igc {igc} igb {igb} mode {mode} {key:?}: {a} {b}"
                                                );
                                            }
                                        }
                                    }
                                    // Ordered per-component fingerprints for the before/after comparison.
                                    for (kind, stamps) in [
                                        ("ac-real", &ac.real),
                                        ("ac-imag", &ac.imag),
                                        ("pz-real", &pz.real),
                                        ("pz-cap", &pz.cap),
                                    ] {
                                        let mut hash = 0xcbf2_9ce4_8422_2325_u64;
                                        for &(row, col, value) in stamps {
                                            for word in [
                                                u64::from(u32::try_from(row).unwrap()),
                                                u64::from(u32::try_from(col).unwrap()),
                                                value.to_bits(),
                                            ] {
                                                hash = (hash ^ word).wrapping_mul(0x100_0000_01b3);
                                            }
                                        }
                                        println!(
                                            "stamp-matrix {rgate} {rbody} {rds} {igc} {igb} {nqs} {mode} {kind} {hash:016x}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
