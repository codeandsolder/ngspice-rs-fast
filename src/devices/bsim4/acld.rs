//! `b4acld.c` (`BSIM4acLoad`): the small-signal AC load, followed statement
//! by statement over C's struct members.
// C-compatible numerical expressions are kept in their reference order:
// Clippy's fused multiply-add suggestions change IEEE-754 rounding.
use super::fields::{Instance, Model, SizeParam};
use super::host::SmallSignalCkt;
use super::stamp_common::{
    self, Ac, ChannelCurrent, ChannelGain, GateCurrent, GateResistance, GateStamp, MidGateCharge,
    SeriesResistance, SubstrateCurrent,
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

/// `BSIM4acLoad` for one instance, from the values the `MODEINITSMSIG`
/// load left on `h`.
#[expect(
    clippy::too_many_lines,
    reason = "keeps the reference numerical routine in the original statement and rounding order"
)] // One C function, kept in C's shape.
pub(super) fn ac_load(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    ckt: &mut dyn SmallSignalCkt,
) {
    let omega = ckt.omega();
    let cgso = instance.cgso;
    let cgdo = instance.cgdo;

    let intrinsic_source_drain = -(instance.cddb + instance.cgdb + instance.cbdb);
    let intrinsic_source_gate = -(instance.cdgb + instance.cggb + instance.cbgb);
    let intrinsic_source_source = -(instance.cdsb + instance.cgsb + instance.cbsb);

    let (gmr, gmbsr, gdsr, gmi, gmbsi, gdsi);
    let (
        relaxed_drain_drain,
        relaxed_drain_gate,
        relaxed_drain_source,
        relaxed_drain_bulk,
        loss_drain_drain,
        loss_drain_gate,
        loss_drain_source,
        loss_drain_bulk,
    );
    let (
        relaxed_source_drain,
        relaxed_source_gate,
        relaxed_source_source,
        relaxed_source_bulk,
        loss_source_drain,
        loss_source_gate,
        loss_source_source,
        loss_source_bulk,
    );
    let (
        relaxed_gate_drain,
        relaxed_gate_gate,
        relaxed_gate_source,
        loss_gate_drain,
        loss_gate_gate,
        loss_gate_source,
        loss_gate_bulk,
    );
    if instance.acnqsMod != 0 {
        let (relaxation_real, relaxation_quadrature) = nqs_relaxation(omega, instance.taunet);
        let nqs_cap_conductance = relaxation_quadrature * omega;

        gmr = instance.gm * relaxation_real;
        gmbsr = instance.gmbs * relaxation_real;
        gdsr = instance.gds * relaxation_real;

        gmi = -instance.gm * relaxation_quadrature;
        gmbsi = -instance.gmbs * relaxation_quadrature;
        gdsi = -instance.gds * relaxation_quadrature;

        relaxed_drain_drain = instance.cddb * relaxation_real;
        relaxed_drain_gate = instance.cdgb * relaxation_real;
        relaxed_drain_source = instance.cdsb * relaxation_real;
        relaxed_drain_bulk = -(relaxed_drain_drain + relaxed_drain_gate + relaxed_drain_source);

        // WDLiu: Cxyi multiplied by jomega below, and actually to be of
        // conductance.
        loss_drain_drain = instance.cddb * nqs_cap_conductance;
        loss_drain_gate = instance.cdgb * nqs_cap_conductance;
        loss_drain_source = instance.cdsb * nqs_cap_conductance;
        loss_drain_bulk = -(loss_drain_drain + loss_drain_gate + loss_drain_source);

        relaxed_source_drain = intrinsic_source_drain * relaxation_real;
        relaxed_source_gate = intrinsic_source_gate * relaxation_real;
        relaxed_source_source = intrinsic_source_source * relaxation_real;
        relaxed_source_bulk = -(relaxed_source_drain + relaxed_source_gate + relaxed_source_source);

        loss_source_drain = intrinsic_source_drain * nqs_cap_conductance;
        loss_source_gate = intrinsic_source_gate * nqs_cap_conductance;
        loss_source_source = intrinsic_source_source * nqs_cap_conductance;
        loss_source_bulk = -(loss_source_drain + loss_source_gate + loss_source_source);

        relaxed_gate_drain = -(relaxed_drain_drain + relaxed_source_drain + instance.cbdb);
        relaxed_gate_gate = -(relaxed_drain_gate + relaxed_source_gate + instance.cbgb);
        relaxed_gate_source = -(relaxed_drain_source + relaxed_source_source + instance.cbsb);
        // C's relaxed_gate_bulk = -(relaxed_gate_drain + relaxed_gate_gate + relaxed_gate_source) is never read.

        loss_gate_drain = -(loss_drain_drain + loss_source_drain);
        loss_gate_gate = -(loss_drain_gate + loss_source_gate);
        loss_gate_source = -(loss_drain_source + loss_source_source);
        loss_gate_bulk = -(loss_gate_drain + loss_gate_gate + loss_gate_source);
    } else {
        // QS
        gmr = instance.gm;
        gmbsr = instance.gmbs;
        gdsr = instance.gds;
        gmi = 0.0;
        gmbsi = 0.0;
        gdsi = 0.0;

        relaxed_drain_drain = instance.cddb;
        relaxed_drain_gate = instance.cdgb;
        relaxed_drain_source = instance.cdsb;
        relaxed_drain_bulk = -(relaxed_drain_drain + relaxed_drain_gate + relaxed_drain_source);
        loss_drain_drain = 0.0;
        loss_drain_gate = 0.0;
        loss_drain_source = 0.0;
        loss_drain_bulk = 0.0;

        relaxed_source_drain = intrinsic_source_drain;
        relaxed_source_gate = intrinsic_source_gate;
        relaxed_source_source = intrinsic_source_source;
        relaxed_source_bulk = -(relaxed_source_drain + relaxed_source_gate + relaxed_source_source);
        loss_source_drain = 0.0;
        loss_source_gate = 0.0;
        loss_source_source = 0.0;
        loss_source_bulk = 0.0;

        relaxed_gate_drain = instance.cgdb;
        relaxed_gate_gate = instance.cggb;
        relaxed_gate_source = instance.cgsb;
        loss_gate_drain = 0.0;
        loss_gate_gate = 0.0;
        loss_gate_source = 0.0;
        loss_gate_bulk = 0.0;
    }
    let _ = relaxed_source_bulk;

    let real_gain = ChannelGain::new(instance.mode, gmr, gmbsr);
    let ChannelGain {
        gm: quadrature_gm,
        gmbs: quadrature_gmbs,
        forward: quadrature_forward,
        reverse: quadrature_reverse,
    } = ChannelGain::new(instance.mode, gmi, gmbsi);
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
    let mid = MidGateCharge::new::<Ac>(instance, size, omega);
    let MidGateCharge {
        drain: xcdgmb,
        source: xcsgmb,
        bulk: xcbgmb,
        ..
    } = mid;
    let mut xcsbsb = 0.0;
    let (xcggbr, xcgdbr, xcgsbr, xcgbbr, xcdgbr, xcsgbr, xcbgb);
    let (xcddbr, xcdsbr, xcsdbr, xcssbr, xcdbbr, xcsbbr, xcbdb, xcbsb, xcdbdb, xcbbb);
    let (xcdgbi, xcsgbi, xcddbi, xcdsbi, xcsdbi, xcssbi, xcdbbi, xcsbbi);
    let (xcggbi, xcgdbi, xcgsbi);
    if instance.mode >= 0 {
        if instance.rgateMod == 3 {
            xcggbr = relaxed_gate_gate * omega;
            xcgdbr = relaxed_gate_drain * omega;
            xcgsbr = relaxed_gate_source * omega;
            xcgbbr = -(xcggbr + xcgdbr + xcgsbr);

            xcdgbr = relaxed_drain_gate * omega;
            xcsgbr = relaxed_source_gate * omega;
            xcbgb = instance.cbgb * omega;
        } else {
            xcggbr = (relaxed_gate_gate + cgdo + cgso + size.cgbo) * omega;
            xcgdbr = (relaxed_gate_drain - cgdo) * omega;
            xcgsbr = (relaxed_gate_source - cgso) * omega;
            xcgbbr = -(xcggbr + xcgdbr + xcgsbr);

            xcdgbr = (relaxed_drain_gate - cgdo) * omega;
            xcsgbr = (relaxed_source_gate - cgso) * omega;
            xcbgb = (instance.cbgb - size.cgbo) * omega;
        }
        xcddbr = (relaxed_drain_drain + instance.capbd + cgdo) * omega;
        xcdsbr = relaxed_drain_source * omega;
        xcsdbr = relaxed_source_drain * omega;
        xcssbr = (instance.capbs + cgso + relaxed_source_source) * omega;

        if instance.rbodyMod == 0 {
            xcdbbr = -(xcdgbr + xcddbr + xcdsbr + xcdgmb);
            xcsbbr = -(xcsgbr + xcsdbr + xcssbr + xcsgmb);

            xcbdb = (instance.cbdb - instance.capbd) * omega;
            xcbsb = (instance.cbsb - instance.capbs) * omega;
            xcdbdb = 0.0;
        } else {
            xcdbbr = relaxed_drain_bulk * omega;
            xcsbbr = instance
                .capbs
                .mul_add(omega, -(xcsgbr + xcsdbr + xcssbr + xcsgmb));

            xcbdb = instance.cbdb * omega;
            xcbsb = instance.cbsb * omega;

            xcdbdb = -instance.capbd * omega;
            xcsbsb = -instance.capbs * omega;
        }
        xcbbb = -(xcbdb + xcbgb + xcbsb + xcbgmb);

        xcdgbi = loss_drain_gate;
        xcsgbi = loss_source_gate;
        xcddbi = loss_drain_drain;
        xcdsbi = loss_drain_source;
        xcsdbi = loss_source_drain;
        xcssbi = loss_source_source;
        xcdbbi = loss_drain_bulk;
        xcsbbi = loss_source_bulk;
        xcggbi = loss_gate_gate;
        xcgdbi = loss_gate_drain;
        xcgsbi = loss_gate_source;
    } else {
        // Reverse mode
        if instance.rgateMod == 3 {
            xcggbr = relaxed_gate_gate * omega;
            xcgdbr = relaxed_gate_source * omega;
            xcgsbr = relaxed_gate_drain * omega;
            xcgbbr = -(xcggbr + xcgdbr + xcgsbr);

            xcdgbr = relaxed_source_gate * omega;
            xcsgbr = relaxed_drain_gate * omega;
            xcbgb = instance.cbgb * omega;
        } else {
            xcggbr = (relaxed_gate_gate + cgdo + cgso + size.cgbo) * omega;
            xcgdbr = (relaxed_gate_source - cgdo) * omega;
            xcgsbr = (relaxed_gate_drain - cgso) * omega;
            xcgbbr = -(xcggbr + xcgdbr + xcgsbr);

            xcdgbr = (relaxed_source_gate - cgdo) * omega;
            xcsgbr = (relaxed_drain_gate - cgso) * omega;
            xcbgb = (instance.cbgb - size.cgbo) * omega;
        }
        xcddbr = (instance.capbd + cgdo + relaxed_source_source) * omega;
        xcdsbr = relaxed_source_drain * omega;
        xcsdbr = relaxed_drain_source * omega;
        xcssbr = (relaxed_drain_drain + instance.capbs + cgso) * omega;

        if instance.rbodyMod == 0 {
            xcdbbr = -(xcdgbr + xcddbr + xcdsbr + xcdgmb);
            xcsbbr = -(xcsgbr + xcsdbr + xcssbr + xcsgmb);

            xcbdb = (instance.cbsb - instance.capbd) * omega;
            xcbsb = (instance.cbdb - instance.capbs) * omega;
            xcdbdb = 0.0;
        } else {
            xcdbbr = instance
                .capbd
                .mul_add(omega, -(xcdgbr + xcddbr + xcdsbr + xcdgmb));
            xcsbbr = relaxed_drain_bulk * omega;

            xcbdb = instance.cbsb * omega;
            xcbsb = instance.cbdb * omega;
            xcdbdb = -instance.capbd * omega;
            xcsbsb = -instance.capbs * omega;
        }
        xcbbb = -(xcbgb + xcbdb + xcbsb + xcbgmb);

        xcdgbi = loss_source_gate;
        xcsgbi = loss_drain_gate;
        xcddbi = loss_source_source;
        xcdsbi = loss_source_drain;
        xcsdbi = loss_drain_source;
        xcssbi = loss_drain_drain;
        xcdbbi = loss_source_bulk;
        xcsbbi = loss_drain_bulk;
        xcggbi = loss_gate_gate;
        xcgdbi = loss_gate_source;
        xcgsbi = loss_gate_drain;
    }

    let xcgbbi = loss_gate_bulk;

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

    // Loading AC matrix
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
            mult_q.mul_add(xcggbi, mult_i * (geltd + gate_current_by_gate)),
            mult_i.mul_add(gate_current_by_drain, mult_q * xcgdbi),
            mult_i.mul_add(gate_current_by_source, mult_q * xcgsbi),
            mult_i.mul_add(gate_current_by_bulk, mult_q * xcgbbi),
        ],
        2 | 3 => [
            -mult_q.mul_add(-xcggbi, mult_i * (gcrgg - gate_current_by_gate)),
            -mult_q.mul_add(-xcgdbi, mult_i * (gcrgd - gate_current_by_drain)),
            -mult_q.mul_add(-xcgsbi, mult_i * (gcrgs - gate_current_by_source)),
            -mult_q.mul_add(-xcgbbi, mult_i * (gcrgb - gate_current_by_bulk)),
        ],
        _ => [
            mult_i.mul_add(gate_current_by_gate, mult_q * xcggbi),
            mult_i.mul_add(gate_current_by_drain, mult_q * xcgdbi),
            mult_i.mul_add(gate_current_by_source, mult_q * xcgsbi),
            mult_i.mul_add(gate_current_by_bulk, mult_q * xcgbbi),
        ],
    };
    GateStamp {
        real: prime_real,
        charge: [xcggbr, xcgdbr, xcgsbr, xcgbbr],
        mid,
    }
    .emit::<Ac>(instance, &resistance, ckt);

    series.emit_external(model, instance, ckt);
    let current = ChannelCurrent::new::<Ac>(
        instance,
        real_gain,
        gdsr,
        &substrate,
        &gate_current,
        &series,
    );

    ckt.imag(
        drain_prime,
        drain_prime,
        mult_i.mul_add(gdsi + quadrature_reverse, mult_q * xcddbr),
    );
    ckt.real(
        drain_prime,
        drain_prime,
        mult_q.mul_add(xcddbi, mult_i * current.drain[0]),
    );
    ckt.real(drain_prime, external_drain, -(mult_i * (gdpr + gdtot)));
    ckt.imag(
        drain_prime,
        gate_prime,
        mult_i.mul_add(quadrature_gm, mult_q * xcdgbr),
    );
    ckt.real(
        drain_prime,
        gate_prime,
        mult_q.mul_add(xcdgbi, mult_i * current.drain[1]),
    );
    ckt.imag(
        drain_prime,
        source_prime,
        mult_i.mul_add(-(gdsi + quadrature_forward), mult_q * xcdsbr),
    );
    ckt.real(
        drain_prime,
        source_prime,
        -mult_q.mul_add(-xcdsbi, mult_i * current.drain[2]),
    );
    ckt.imag(
        drain_prime,
        bulk_prime,
        mult_i.mul_add(quadrature_gmbs, mult_q * xcdbbr),
    );
    ckt.real(
        drain_prime,
        bulk_prime,
        -mult_q.mul_add(-xcdbbi, mult_i * current.drain[3]),
    );

    ckt.real(external_drain, drain_prime, -(mult_i * (gdpr - gdtotd)));
    ckt.real(external_drain, external_drain, mult_i * (gdpr + gdtot));

    ckt.imag(
        source_prime,
        drain_prime,
        mult_i.mul_add(-(gdsi + quadrature_reverse), mult_q * xcsdbr),
    );
    ckt.real(
        source_prime,
        drain_prime,
        -mult_q.mul_add(-xcsdbi, mult_i * current.source[0]),
    );
    ckt.imag(
        source_prime,
        gate_prime,
        mult_i.mul_add(-quadrature_gm, mult_q * xcsgbr),
    );
    ckt.real(
        source_prime,
        gate_prime,
        -mult_q.mul_add(-xcsgbi, mult_i * current.source[1]),
    );
    ckt.imag(
        source_prime,
        source_prime,
        mult_i.mul_add(gdsi + quadrature_forward, mult_q * xcssbr),
    );
    ckt.real(
        source_prime,
        source_prime,
        mult_q.mul_add(xcssbi, mult_i * current.source[2]),
    );
    ckt.real(source_prime, external_source, -(mult_i * (gspr + gstot)));
    ckt.imag(
        source_prime,
        bulk_prime,
        mult_i.mul_add(-quadrature_gmbs, mult_q * xcsbbr),
    );
    ckt.real(
        source_prime,
        bulk_prime,
        -mult_q.mul_add(-xcsbbi, mult_i * current.source[3]),
    );

    ckt.real(external_source, source_prime, -(mult_i * (gspr - gstots)));
    ckt.real(external_source, external_source, mult_i * (gspr + gstot));

    stamp_common::bulk::<Ac>(
        instance,
        &substrate,
        &gate_current,
        [xcbdb, xcbgb, xcbsb, xcbbb],
        ckt,
    );
    stamp_common::body_network::<Ac>(instance, [xcdbdb, xcsbsb], ckt);

    // WDLiu: The internal charge node generated for transient NQS is not
    // needed for AC NQS. The following is not doing a real job, but we have
    // to keep it; otherwise a singular AC NQS matrix may occur if the
    // transient NQS is on. The charge node is isolated from the instance.
    if instance.trnqsMod != 0 {
        ckt.real(charge_node, charge_node, mm * 1.0);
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
