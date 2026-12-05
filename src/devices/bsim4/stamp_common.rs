//! Shared BSIM4 small-signal conductance and topology stamps, plus nonlinear leakage.
//! Keep additions in reference order even when local nodes alias.
use super::fields::{Instance, Model};
use super::host::{SmallSignalCkt, state};

/// A derivative row in physical drain/gate/source/bulk coordinates.
#[derive(Clone, Copy, Default)]
pub(super) struct TerminalRow {
    pub(super) drain: f64,
    pub(super) gate: f64,
    pub(super) source: f64,
    pub(super) bulk: f64,
}

impl TerminalRow {
    pub(super) const ZERO: Self = Self {
        drain: 0.,
        gate: 0.,
        source: 0.,
        bulk: 0.,
    };

    /// Exchange physical source/drain columns without recomputing sums.
    pub(super) const fn reversed(self) -> Self {
        Self {
            drain: self.source,
            source: self.drain,
            ..self
        }
    }

    /// Reconstruct the bulk coefficient from gate, drain, source and
    /// mid-gate overlap in the reference addition order.
    pub(super) const fn charge_bulk(self, mid: f64) -> f64 {
        -(self.gate + self.drain + self.source + mid)
    }

    pub(super) const fn drain_order(self) -> [f64; 4] {
        [self.drain, self.gate, self.source, self.bulk]
    }

    pub(super) const fn gate_order(self) -> [f64; 4] {
        [self.gate, self.drain, self.source, self.bulk]
    }
}

/// Intrinsic channel charge rows before or after physical orientation.
#[derive(Clone, Copy, Default)]
pub(super) struct ChannelRows {
    pub(super) drain: TerminalRow,
    pub(super) gate: TerminalRow,
    pub(super) source: TerminalRow,
}

impl ChannelRows {
    pub(super) const fn oriented(self, forward: bool) -> Self {
        if forward {
            self
        } else {
            Self {
                drain: self.source.reversed(),
                gate: self.gate.reversed(),
                source: self.drain.reversed(),
            }
        }
    }
}

/// Charge projection onto electrical nodes including overlaps and junctions.
#[derive(Clone, Copy, Default)]
pub(super) struct ChargeRows {
    pub(super) channel: ChannelRows,
    pub(super) bulk: TerminalRow,
    pub(super) junctions: [f64; 2],
}

/// Shared physical coordinates and multiplicities for channel matrix rows.
pub(super) struct ChannelStampContext {
    pub(super) prime: [i32; 4],
    pub(super) mult_i: f64,
    pub(super) mult_q: f64,
}

impl ChannelStampContext {
    pub(super) const fn new(instance: &Instance) -> Self {
        Self {
            prime: [
                instance.dNodePrime,
                instance.gNodePrime,
                instance.sNodePrime,
                instance.bNodePrime,
            ],
            mult_i: instance.mult_i * instance.m,
            mult_q: instance.mult_q * instance.m,
        }
    }
}

/// GIDL followed by GISL; the sum and multiplication order matches C.
pub(super) fn leakage(h: &Instance, mult_i: f64, mut add: impl FnMut(i32, i32, f64)) {
    let (dp, gp, sp, bp) = (h.dNodePrime, h.gNodePrime, h.sNodePrime, h.bNodePrime);
    let drain_leakage = TerminalRow {
        drain: h.ggidld,
        gate: h.ggidlg,
        source: 0.,
        bulk: h.ggidlb,
    };
    let source_leakage = TerminalRow {
        drain: 0.,
        gate: h.ggislg,
        source: h.ggisls,
        bulk: h.ggislb,
    };

    // stamp drain_leakage
    add(dp, dp, mult_i * drain_leakage.drain);
    add(dp, gp, mult_i * drain_leakage.gate);
    add(
        dp,
        sp,
        -(mult_i * ((drain_leakage.gate + drain_leakage.drain) + drain_leakage.bulk)),
    );
    add(dp, bp, mult_i * drain_leakage.bulk);
    add(bp, dp, -(mult_i * drain_leakage.drain));
    add(bp, gp, -(mult_i * drain_leakage.gate));
    add(
        bp,
        sp,
        mult_i * ((drain_leakage.gate + drain_leakage.drain) + drain_leakage.bulk),
    );
    add(bp, bp, -(mult_i * drain_leakage.bulk));
    // stamp source_leakage
    add(
        sp,
        dp,
        -(mult_i * ((source_leakage.source + source_leakage.gate) + source_leakage.bulk)),
    );
    add(sp, gp, mult_i * source_leakage.gate);
    add(sp, sp, mult_i * source_leakage.source);
    add(sp, bp, mult_i * source_leakage.bulk);
    add(
        bp,
        dp,
        mult_i * ((source_leakage.gate + source_leakage.source) + source_leakage.bulk),
    );
    add(bp, gp, -(mult_i * source_leakage.gate));
    add(bp, sp, -(mult_i * source_leakage.source));
    add(bp, bp, -(mult_i * source_leakage.bulk));
}

#[derive(Clone, Copy)]
pub(super) struct SubstrateCurrent {
    pub(super) gbbdp: f64,
    pub(super) gbbsp: f64,
    pub(super) gbdpg: f64,
    pub(super) gbdpdp: f64,
    pub(super) gbdpb: f64,
    pub(super) gbdpsp: f64,
    pub(super) gbspdp: f64,
    pub(super) gbspg: f64,
    pub(super) gbspb: f64,
    pub(super) gbspsp: f64,
}

impl SubstrateCurrent {
    #[inline]
    pub(super) const fn new(h: &Instance) -> Self {
        if h.mode >= 0 {
            Self {
                gbbdp: -h.gbds,
                gbbsp: h.gbds + h.gbgs + h.gbbs,
                gbdpg: h.gbgs,
                gbdpdp: h.gbds,
                gbdpb: h.gbbs,
                gbdpsp: -(h.gbgs + h.gbds + h.gbbs),
                gbspdp: 0.,
                gbspg: 0.,
                gbspb: 0.,
                gbspsp: 0.,
            }
        } else {
            Self {
                gbbsp: -h.gbds,
                gbbdp: h.gbds + h.gbgs + h.gbbs,
                gbdpg: 0.,
                gbdpsp: 0.,
                gbdpb: 0.,
                gbdpdp: 0.,
                gbspg: h.gbgs,
                gbspsp: h.gbds,
                gbspb: h.gbbs,
                gbspdp: -(h.gbgs + h.gbds + h.gbbs),
            }
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct GateCurrent {
    pub(super) source: TerminalRow,
    pub(super) drain: TerminalRow,
    pub(super) bulk: TerminalRow,
    pub(super) total: TerminalRow,
}

impl GateCurrent {
    #[inline]
    pub(super) const fn new(m: &Model, h: &Instance) -> Self {
        let (source, drain) = if m.igcMod == 0 {
            (TerminalRow::ZERO, TerminalRow::ZERO)
        } else if h.mode >= 0 {
            (
                TerminalRow {
                    gate: h.gIgsg + h.gIgcsg,
                    drain: h.gIgcsd,
                    source: h.gIgss + h.gIgcss,
                    bulk: h.gIgcsb,
                },
                TerminalRow {
                    gate: h.gIgdg + h.gIgcdg,
                    drain: h.gIgdd + h.gIgcdd,
                    source: h.gIgcds,
                    bulk: h.gIgcdb,
                },
            )
        } else {
            (
                TerminalRow {
                    gate: h.gIgsg + h.gIgcdg,
                    drain: h.gIgcds,
                    source: h.gIgss + h.gIgcdd,
                    bulk: h.gIgcdb,
                },
                TerminalRow {
                    gate: h.gIgdg + h.gIgcsg,
                    drain: h.gIgdd + h.gIgcss,
                    source: h.gIgcsd,
                    bulk: h.gIgcsb,
                },
            )
        };
        let bulk = if m.igbMod != 0 {
            let local = TerminalRow {
                gate: h.gIgbg,
                drain: h.gIgbd,
                source: h.gIgbs,
                bulk: h.gIgbb,
            };
            if h.mode >= 0 { local } else { local.reversed() }
        } else {
            TerminalRow::ZERO
        };
        let total = if m.igcMod != 0 || m.igbMod != 0 {
            TerminalRow {
                gate: source.gate + drain.gate + bulk.gate,
                drain: source.drain + drain.drain + bulk.drain,
                source: source.source + drain.source + bulk.source,
                bulk: source.bulk + drain.bulk + bulk.bulk,
            }
        } else {
            TerminalRow::ZERO
        };
        Self {
            source,
            drain,
            bulk,
            total,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct GateResistance {
    pub(super) gcrg: f64,
    pub(super) gcrgd: f64,
    pub(super) gcrgg: f64,
    pub(super) gcrgs: f64,
    pub(super) gcrgb: f64,
}

impl GateResistance {
    #[inline]
    pub(super) fn new(h: &Instance, ckt: &dyn SmallSignalCkt) -> Self {
        let voltage = match h.rgateMod {
            2 => ckt.state0(state::VGES) - ckt.state0(state::VGS),
            3 => ckt.state0(state::VGMS) - ckt.state0(state::VGS),
            _ => 0.,
        };
        if h.rgateMod <= 1 {
            return Self {
                gcrg: 0.,
                gcrgd: 0.,
                gcrgg: 0.,
                gcrgs: 0.,
                gcrgb: 0.,
            };
        }
        let (drain, source) = if h.mode >= 0 {
            (h.gcrgd, h.gcrgs)
        } else {
            (h.gcrgs, h.gcrgd)
        };
        Self {
            gcrg: h.gcrg,
            gcrgd: drain * voltage,
            gcrgg: h.gcrgg.mul_add(voltage, -h.gcrg),
            gcrgs: source * voltage,
            gcrgb: h.gcrgb * voltage,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct SeriesResistance {
    pub(super) gstot: f64,
    pub(super) gstotd: f64,
    pub(super) gstotg: f64,
    pub(super) gstots: f64,
    pub(super) gstotb: f64,
    pub(super) gdtot: f64,
    pub(super) gdtotd: f64,
    pub(super) gdtotg: f64,
    pub(super) gdtots: f64,
    pub(super) gdtotb: f64,
    pub(super) gdpr: f64,
    pub(super) gspr: f64,
}

impl SeriesResistance {
    #[inline]
    pub(super) const fn new(m: &Model, h: &Instance) -> Self {
        if m.rdsMod == 1 {
            Self {
                gstot: h.gstot,
                gstotd: h.gstotd,
                gstotg: h.gstotg,
                gstots: h.gstots - h.gstot,
                gstotb: h.gstotb,
                gdtot: h.gdtot,
                gdtotd: h.gdtotd - h.gdtot,
                gdtotg: h.gdtotg,
                gdtots: h.gdtots,
                gdtotb: h.gdtotb,
                gdpr: 0.,
                gspr: 0.,
            }
        } else {
            let (drain_conductance, source_conductance) = if m.rdsMod == 0 {
                (h.drainConductance, h.sourceConductance)
            } else {
                (0., 0.)
            };
            Self {
                gstot: 0.,
                gstotd: 0.,
                gstotg: 0.,
                gstots: 0.,
                gstotb: 0.,
                gdtot: 0.,
                gdtotd: 0.,
                gdtotg: 0.,
                gdtots: 0.,
                gdtotb: 0.,
                gdpr: drain_conductance,
                gspr: source_conductance,
            }
        }
    }
}

/// AC receives already omega-scaled charges, whereas PZ receives the
/// coefficient of s. Static dispatch eliminates a branch per stamp.
pub(super) trait ChargeProjection {
    const PENCIL: bool;
    fn stamp(ckt: &mut dyn SmallSignalCkt, row: i32, col: i32, value: f64);
    fn prescale(value: f64, omega: f64) -> f64;
}

pub(super) struct Ac;
impl ChargeProjection for Ac {
    const PENCIL: bool = false;
    #[inline]
    fn stamp(ckt: &mut dyn SmallSignalCkt, row: i32, col: i32, value: f64) {
        ckt.imag(row, col, value);
    }
    #[inline]
    fn prescale(value: f64, omega: f64) -> f64 {
        value * omega
    }
}

pub(super) struct Pencil;
impl ChargeProjection for Pencil {
    const PENCIL: bool = true;
    #[inline]
    fn stamp(ckt: &mut dyn SmallSignalCkt, row: i32, col: i32, value: f64) {
        ckt.cap(row, col, value);
    }
    #[inline]
    fn prescale(value: f64, _omega: f64) -> f64 {
        value
    }
}

/// Symmetric middle-gate overlap charge. The PZ NQS state has a
/// different charge model and does not use these coefficients.
#[derive(Clone, Copy, Default)]
pub(super) struct MidGateCharge {
    pub(super) diagonal: f64,
    pub(super) drain: f64,
    pub(super) source: f64,
    pub(super) bulk: f64,
}

impl MidGateCharge {
    #[inline]
    pub(super) fn new<P: ChargeProjection>(
        h: &Instance,
        p: &super::fields::SizeParam,
        omega: f64,
    ) -> Self {
        if h.rgateMod != 3 || (P::PENCIL && h.acnqsMod != 0) {
            return Self::default();
        }
        Self {
            diagonal: P::prescale(h.cgdo + h.cgso + p.cgbo, omega),
            drain: P::prescale(-h.cgdo, omega),
            source: P::prescale(-h.cgso, omega),
            bulk: P::prescale(-p.cgbo, omega),
        }
    }
}

/// The gate charge row and the optional middle-gate overlap network.
/// Prime terminal order is gate, drain, source, bulk.
pub(super) struct GateStamp {
    pub(super) real: [f64; 4],
    pub(super) charge: [f64; 4],
    pub(super) mid: MidGateCharge,
}

impl GateStamp {
    #[inline]
    pub(super) fn emit<P: ChargeProjection>(
        self,
        h: &Instance,
        resistance: &GateResistance,
        ckt: &mut dyn SmallSignalCkt,
    ) {
        let (dp, gp, gm, sp, bp) = (
            h.dNodePrime,
            h.gNodePrime,
            h.gNodeMid,
            h.sNodePrime,
            h.bNodePrime,
        );
        let ge = h.gNodeExt;
        let mult_i = h.mult_i * h.m;
        let mult_q = h.mult_q * h.m;
        let geltd = h.grgeltd;
        let GateResistance {
            gcrg,
            gcrgd,
            gcrgg,
            gcrgs,
            gcrgb,
        } = *resistance;
        match h.rgateMod {
            1 => {
                ckt.real(ge, ge, mult_i * geltd);
                ckt.real(gp, ge, -(mult_i * geltd));
                ckt.real(ge, gp, -(mult_i * geltd));
            }
            2 => {
                ckt.real(ge, ge, mult_i * gcrg);
                ckt.real(ge, gp, mult_i * gcrgg);
                ckt.real(ge, dp, mult_i * gcrgd);
                ckt.real(ge, sp, mult_i * gcrgs);
                ckt.real(ge, bp, mult_i * gcrgb);
                ckt.real(gp, ge, -(mult_i * gcrg));
            }
            3 => {
                ckt.real(ge, ge, mult_i * geltd);
                ckt.real(ge, gm, -(mult_i * geltd));
                ckt.real(gm, ge, -(mult_i * geltd));
                ckt.real(gm, gm, mult_i * (geltd + gcrg));
                P::stamp(ckt, gm, gm, mult_q * self.mid.diagonal);

                ckt.real(gm, dp, mult_i * gcrgd);
                P::stamp(ckt, gm, dp, mult_q * self.mid.drain);
                ckt.real(gm, gp, mult_i * gcrgg);
                ckt.real(gm, sp, mult_i * gcrgs);
                P::stamp(ckt, gm, sp, mult_q * self.mid.source);
                ckt.real(gm, bp, mult_i * gcrgb);
                P::stamp(ckt, gm, bp, mult_q * self.mid.bulk);

                P::stamp(ckt, dp, gm, mult_q * self.mid.drain);
                ckt.real(gp, gm, -(mult_i * gcrg));
                P::stamp(ckt, sp, gm, mult_q * self.mid.source);
                P::stamp(ckt, bp, gm, mult_q * self.mid.bulk);
            }
            _ => {}
        }
        // C PZ emits the drain column before the gate column without a
        // gate-resistance network. The middle-gate mode emits real first.
        if h.rgateMod == 3 {
            for (index, col) in [gp, dp, sp, bp].into_iter().enumerate() {
                ckt.real(gp, col, self.real[index]);
                P::stamp(ckt, gp, col, mult_q * self.charge[index]);
            }
        } else {
            let mut emit = |index: usize, col| {
                P::stamp(ckt, gp, col, mult_q * self.charge[index]);
                ckt.real(gp, col, self.real[index]);
            };
            if P::PENCIL && !matches!(h.rgateMod, 1..=3) {
                emit(1, dp);
                emit(0, gp);
            } else {
                emit(0, gp);
                emit(1, dp);
            }
            emit(2, sp);
            emit(3, bp);
        }
    }
}

impl SeriesResistance {
    #[inline]
    pub(super) fn emit_external(&self, m: &Model, h: &Instance, ckt: &mut dyn SmallSignalCkt) {
        let (d, s, gp, dp, sp, bp) = (
            h.dNode,
            h.sNode,
            h.gNodePrime,
            h.dNodePrime,
            h.sNodePrime,
            h.bNodePrime,
        );
        let mult_i = h.mult_i * h.m;
        let Self {
            gdtotg,
            gdtots,
            gdtotb,
            gstotd,
            gstotg,
            gstotb,
            ..
        } = *self;
        if m.rdsMod != 0 {
            ckt.real(d, gp, mult_i * gdtotg);
            ckt.real(d, sp, mult_i * gdtots);
            ckt.real(d, bp, mult_i * gdtotb);
            ckt.real(s, dp, mult_i * gstotd);
            ckt.real(s, gp, mult_i * gstotg);
            ckt.real(s, bp, mult_i * gstotb);
        }
    }
}

/// Bulk terminal contributions, then the shared GIDL/GISL rows.
#[inline]
pub(super) fn bulk<P: ChargeProjection>(
    h: &Instance,
    substrate: &SubstrateCurrent,
    gate: &GateCurrent,
    charge: [f64; 4],
    ckt: &mut dyn SmallSignalCkt,
) {
    let (bp, dp, gp, sp) = (h.bNodePrime, h.dNodePrime, h.gNodePrime, h.sNodePrime);
    let mult_i = h.mult_i * h.m;
    let mult_q = h.mult_q * h.m;
    let SubstrateCurrent { gbbdp, gbbsp, .. } = *substrate;

    let (drain_junction, source_junction) = if h.rbodyMod == 0 {
        (h.gbd, h.gbs)
    } else {
        (0., 0.)
    };
    let [bulk_by_drain, bulk_by_gate, bulk_by_source, bulk_diagonal] = charge;
    P::stamp(ckt, bp, dp, mult_q * bulk_by_drain);
    ckt.real(
        bp,
        dp,
        -(mult_i * (drain_junction - gbbdp + gate.bulk.drain)),
    );
    P::stamp(ckt, bp, gp, mult_q * bulk_by_gate);
    ckt.real(bp, gp, -(mult_i * (h.gbgs + gate.bulk.gate)));
    P::stamp(ckt, bp, sp, mult_q * bulk_by_source);
    ckt.real(
        bp,
        sp,
        -(mult_i * (source_junction - gbbsp + gate.bulk.source)),
    );
    P::stamp(ckt, bp, bp, mult_q * bulk_diagonal);
    ckt.real(
        bp,
        bp,
        mult_i * (drain_junction + source_junction - h.gbbs - gate.bulk.bulk),
    );
    leakage(h, mult_i, |row, col, value| ckt.real(row, col, value));
}

/// Distributed body resistances and the two junction charge branches.
#[inline]
pub(super) fn body_network<P: ChargeProjection>(
    h: &Instance,
    charge: [f64; 2],
    ckt: &mut dyn SmallSignalCkt,
) {
    let [xcdbdb, xcsbsb] = charge;
    let (dp, sp, bp, db, sb, b) = (
        h.dNodePrime,
        h.sNodePrime,
        h.bNodePrime,
        h.dbNode,
        h.sbNode,
        h.bNode,
    );
    let mult_i = h.mult_i * h.m;
    let mult_q = h.mult_q * h.m;
    if h.rbodyMod != 0 {
        P::stamp(ckt, dp, db, mult_q * xcdbdb);
        ckt.real(dp, db, -(mult_i * h.gbd));
        P::stamp(ckt, sp, sb, mult_q * xcsbsb);
        ckt.real(sp, sb, -(mult_i * h.gbs));

        P::stamp(ckt, db, dp, mult_q * xcdbdb);
        ckt.real(db, dp, -(mult_i * h.gbd));
        P::stamp(ckt, db, db, -(mult_q * xcdbdb));
        ckt.real(db, db, mult_i * (h.gbd + h.grbpd + h.grbdb));
        ckt.real(db, bp, -(mult_i * h.grbpd));
        ckt.real(db, b, -(mult_i * h.grbdb));

        ckt.real(bp, db, -(mult_i * h.grbpd));
        ckt.real(bp, b, -(mult_i * h.grbpb));
        ckt.real(bp, sb, -(mult_i * h.grbps));
        ckt.real(bp, bp, mult_i * (h.grbpd + h.grbps + h.grbpb));
        // WDLiu: (-here->BSIM4gbbs) already added to BPbpPtr

        P::stamp(ckt, sb, sp, mult_q * xcsbsb);
        ckt.real(sb, sp, -(mult_i * h.gbs));
        ckt.real(sb, bp, -(mult_i * h.grbps));
        ckt.real(sb, b, -(mult_i * h.grbsb));
        P::stamp(ckt, sb, sb, -(mult_q * xcsbsb));
        ckt.real(sb, sb, mult_i * (h.gbs + h.grbps + h.grbsb));

        ckt.real(b, db, -(mult_i * h.grbdb));
        ckt.real(b, bp, -(mult_i * h.grbpb));
        ckt.real(b, sb, -(mult_i * h.grbsb));
        ckt.real(b, b, mult_i * (h.grbsb + h.grbdb + h.grbpb));
    }
}

/// Oriented channel transconductances for either a real or quadrature gain.
#[derive(Clone, Copy)]
pub(super) struct ChannelGain {
    pub(super) gm: f64,
    pub(super) gmbs: f64,
    pub(super) forward: f64,
    pub(super) reverse: f64,
}

impl ChannelGain {
    #[inline]
    pub(super) const fn new(mode: i32, gm: f64, gmbs: f64) -> Self {
        if mode >= 0 {
            Self {
                gm,
                gmbs,
                forward: gm + gmbs,
                reverse: 0.,
            }
        } else {
            let gm = -gm;
            let gmbs = -gmbs;
            Self {
                gm,
                gmbs,
                forward: 0.,
                reverse: -(gm + gmbs),
            }
        }
    }
}

/// Base current terms before the analysis-specific NQS corrections.
/// The sign of each expression follows the enclosing reference FMA;
/// off-diagonal expressions with a leading minus are not negated here.
/// Terminal order within each row: drain, gate, source, bulk.
pub(super) struct ChannelCurrent {
    pub(super) drain: [f64; 4],
    pub(super) source: [f64; 4],
}

impl ChannelCurrent {
    #[inline]
    pub(super) const fn new<P: ChargeProjection>(
        h: &Instance,
        gain: ChannelGain,
        gds: f64,
        substrate: &SubstrateCurrent,
        gate: &GateCurrent,
        series: &SeriesResistance,
    ) -> Self {
        let ChannelGain {
            gm,
            gmbs,
            forward,
            reverse,
        } = gain;
        let SubstrateCurrent {
            gbdpg,
            gbdpdp,
            gbdpb,
            gbdpsp,
            gbspdp,
            gbspg,
            gbspb,
            gbspsp,
            ..
        } = *substrate;

        let SeriesResistance {
            gstotd,
            gstotg,
            gstots,
            gstotb,
            gdtotd,
            gdtotg,
            gdtots,
            gdtotb,
            gdpr,
            gspr,
            ..
        } = *series;
        let (drain_junction, source_junction) = if h.rbodyMod == 0 {
            (h.gbd, h.gbs)
        } else {
            (0., 0.)
        };
        let source_diagonal = if P::PENCIL {
            gspr + gds + h.gbs - gate.source.source - gstots + forward + gbspsp
        } else {
            gspr + gds + h.gbs - gstots + forward + gbspsp - gate.source.source
        };
        Self {
            drain: [
                gdpr + gds + h.gbd - gdtotd + reverse + gbdpdp - gate.drain.drain,
                gm - gdtotg + gbdpg - gate.drain.gate,
                gds + forward + gdtots - gbdpsp + gate.drain.source,
                drain_junction + gdtotb - gmbs - gbdpb + gate.drain.bulk,
            ],
            source: [
                gds + gstotd + reverse - gbspdp + gate.source.drain,
                gm + gstotg - gbspg + gate.source.gate,
                source_diagonal,
                source_junction + gstotb + gmbs - gbspb + gate.source.bulk,
            ],
        }
    }
}
