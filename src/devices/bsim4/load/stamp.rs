//! Ordered nonlinear load stamping from b4ld.c, line900.
use super::{Instance, LoadCkt, Model};
use super::{
    bias::LoadBias,
    charge::{Companion, NqsStamp},
};

use super::reduction::{mixed, residual, sum};

/// Capture the physical static equations before the affine reduction.
/// Keep the nonlinear currents distinct from the embedded resistive paths;
/// otherwise the net current of a prime node hides the scale of its balance.
fn physical_bias(
    model: &Model,
    here: &Instance,
    ckt: &mut dyn LoadCkt,
    cdrain: f64,
    nqs: &NqsStamp,
) {
    if !ckt.capturing_bias_residual() {
        return;
    }
    let [dp, gp, sp, bp] = [
        here.dNodePrime,
        here.gNodePrime,
        here.sNodePrime,
        here.bNodePrime,
    ];
    let mult = here.mult_i * here.m;
    let scale = f64::from(model.r#type) * mult;
    let normal = here.mode >= 0;
    let [drain, source] = if normal { [dp, sp] } else { [sp, dp] };
    let [db, sb] = if here.rbodyMod == 0 {
        [bp, bp]
    } else {
        [here.dbNode, here.sbNode]
    };
    for (p, n, current) in [
        (drain, source, cdrain),
        (drain, bp, here.csub),
        (dp, bp, here.Igidl),
        (sp, bp, here.Igisl),
        (db, dp, here.cbd),
        (sb, sp, here.cbs),
    ] {
        ckt.bias_current_branch(p, n, scale * current);
    }
    if model.igcMod != 0 {
        for (p, n, current) in [
            (gp, sp, here.Igs),
            (gp, dp, here.Igd),
            (gp, source, here.Igcs),
            (gp, drain, here.Igcd),
        ] {
            ckt.bias_current_branch(p, n, scale * current);
        }
    }
    if model.igbMod != 0 {
        ckt.bias_current_branch(gp, bp, scale * here.Igb);
    }
    let [gd, gs] = if model.rdsMod == 0 {
        [here.drainConductance, here.sourceConductance]
    } else {
        [here.gdtot, here.gstot]
    };
    let mut conductance = |p, n, g| {
        let current = mult * g * (ckt.rhs_old(p) - ckt.rhs_old(n));
        ckt.bias_current_branch(p, n, current);
    };
    conductance(here.dNode, dp, gd);
    conductance(here.sNode, sp, gs);
    match here.rgateMod {
        1 => conductance(here.gNodeExt, gp, here.grgeltd),
        2 => conductance(here.gNodeExt, gp, here.gcrg),
        3 => {
            conductance(here.gNodeExt, here.gNodeMid, here.grgeltd);
            conductance(here.gNodeMid, gp, here.gcrg);
        }
        _ => {}
    }
    if here.rbodyMod != 0 {
        for (p, n, g) in [
            (db, bp, here.grbpd),
            (db, here.bNode, here.grbdb),
            (bp, here.bNode, here.grbpb),
            (bp, sb, here.grbps),
            (sb, here.bNode, here.grbsb),
        ] {
            conductance(p, n, g);
        }
    }
    if here.trnqsMod != 0 {
        // The static deficit relaxation row is a charge rate in amperes.
        // Its electrical terminal injections use the same rate and partition.
        let rate = ckt.rhs_old(here.qNode) * here.gtau * here.m;
        ckt.bias_current_equation(here.qNode, rate);
        let terminal_rate = here.mult_q * rate;
        ckt.bias_current_branch(dp, gp, nqs.partition.drain.value * terminal_rate);
        ckt.bias_current_branch(sp, gp, nqs.partition.source.value * terminal_rate);
    }
}

/// A quasi-static or inactive companion has structurally zero partition
/// terms and finite, nonnegative partition weights. Its remaining term is
/// the capacitance, with the original addition's positive-zero identity.
/// Preserve the complete ordered reduction if the NQS terms are active or
/// the charge-deficit product is nonfinite.
#[inline]
fn partition_entry(coupled: bool, capacitance: f64, terms: [(f64, f64); 3]) -> f64 {
    if coupled {
        residual(terms)
    } else {
        capacitance + 0.
    }
}

/// Affine current row in physical gate, drain, source and bulk coordinates.
#[derive(Default)]
struct CurrentRow {
    equivalent: f64,
    gate: f64,
    drain: f64,
    source: f64,
    bulk: f64,
}

struct ChannelRows {
    transconductance: f64,
    body_transconductance: f64,
    forward_sum: f64,
    reverse_sum: f64,
    drain_equivalent: f64,
    drain_bulk_equivalent: f64,
    source_bulk_equivalent: f64,
    bulk_drain: f64,
    bulk_source: f64,
    drain_substrate: CurrentRow,
    source_substrate: CurrentRow,
}

impl ChannelRows {
    fn new(model: &Model, here: &Instance, bias: &LoadBias, current: f64) -> Self {
        let scale = f64::from(model.r#type);
        let substrate = here.gbds + here.gbgs + here.gbbs;
        if here.mode >= 0 {
            Self {
                transconductance: here.gm,
                body_transconductance: here.gmbs,
                forward_sum: here.gm + here.gmbs,
                reverse_sum: 0.,
                drain_equivalent: scale
                    * residual([
                        (current, 1.),
                        (-here.gds, bias.vds),
                        (-here.gm, bias.vgs),
                        (-here.gmbs, bias.vbs),
                    ]),
                drain_bulk_equivalent: scale
                    * residual([
                        (here.csub, 1.),
                        (here.Igidl, 1.),
                        (-(here.gbds + here.ggidld), bias.vds),
                        (-(here.gbgs + here.ggidlg), bias.vgs),
                        (-(here.gbbs + here.ggidlb), bias.vbs),
                    ]),
                source_bulk_equivalent: scale
                    * residual([
                        (here.Igisl, 1.),
                        (here.ggisls, bias.vds),
                        (-here.ggislg, bias.vgd),
                        (-here.ggislb, bias.vbd),
                    ]),
                bulk_drain: -here.gbds,
                bulk_source: substrate,
                drain_substrate: CurrentRow {
                    gate: here.gbgs,
                    drain: here.gbds,
                    bulk: here.gbbs,
                    source: -(here.gbgs + here.gbds + here.gbbs),
                    ..CurrentRow::default()
                },
                source_substrate: CurrentRow::default(),
            }
        } else {
            let transconductance = -here.gm;
            let body_transconductance = -here.gmbs;
            Self {
                transconductance,
                body_transconductance,
                forward_sum: 0.,
                reverse_sum: -(transconductance + body_transconductance),
                drain_equivalent: f64::from(-model.r#type)
                    * residual([
                        (current, 1.),
                        (here.gds, bias.vds),
                        (transconductance, bias.vgd),
                        (body_transconductance, bias.vbd),
                    ]),
                source_bulk_equivalent: scale
                    * residual([
                        (here.csub, 1.),
                        (here.Igisl, 1.),
                        (here.gbds + here.ggisls, bias.vds),
                        (-(here.gbgs + here.ggislg), bias.vgd),
                        (-(here.gbbs + here.ggislb), bias.vbd),
                    ]),
                drain_bulk_equivalent: scale
                    * residual([
                        (here.Igidl, 1.),
                        (-here.ggidld, bias.vds),
                        (-here.ggidlg, bias.vgs),
                        (-here.ggidlb, bias.vbs),
                    ]),
                bulk_drain: substrate,
                bulk_source: -here.gbds,
                drain_substrate: CurrentRow::default(),
                source_substrate: CurrentRow {
                    gate: here.gbgs,
                    source: here.gbds,
                    bulk: here.gbbs,
                    drain: -(here.gbgs + here.gbds + here.gbbs),
                    ..CurrentRow::default()
                },
            }
        }
    }
}

struct GateCurrents {
    source: CurrentRow,
    drain: CurrentRow,
    bulk: CurrentRow,
    total: CurrentRow,
}

impl GateCurrents {
    fn channel(model: &Model, here: &Instance, bias: &LoadBias) -> (CurrentRow, CurrentRow) {
        if model.igcMod == 0 {
            return (CurrentRow::default(), CurrentRow::default());
        }
        let scale = f64::from(model.r#type);
        if here.mode >= 0 {
            let source = CurrentRow {
                gate: here.gIgsg + here.gIgcsg,
                drain: here.gIgcsd,
                source: here.gIgss + here.gIgcss,
                bulk: here.gIgcsb,
                equivalent: scale
                    * residual([
                        (here.Igs, 1.),
                        (here.Igcs, 1.),
                        (-(here.gIgsg + here.gIgcsg), bias.vgs),
                        (-here.gIgcsd, bias.vds),
                        (-here.gIgcsb, bias.vbs),
                    ]),
            };
            let drain = CurrentRow {
                gate: here.gIgdg + here.gIgcdg,
                drain: here.gIgdd + here.gIgcdd,
                source: here.gIgcds,
                bulk: here.gIgcdb,
                equivalent: scale
                    * residual([
                        (here.Igd, 1.),
                        (here.Igcd, 1.),
                        (-here.gIgdg, bias.vgd),
                        (-here.gIgcdg, bias.vgs),
                        (-here.gIgcdd, bias.vds),
                        (-here.gIgcdb, bias.vbs),
                    ]),
            };
            (source, drain)
        } else {
            let source = CurrentRow {
                gate: here.gIgsg + here.gIgcdg,
                drain: here.gIgcds,
                source: here.gIgss + here.gIgcdd,
                bulk: here.gIgcdb,
                equivalent: scale
                    * residual([
                        (here.Igs, 1.),
                        (here.Igcd, 1.),
                        (-here.gIgsg, bias.vgs),
                        (-here.gIgcdg, bias.vgd),
                        (here.gIgcdd, bias.vds),
                        (-here.gIgcdb, bias.vbd),
                    ]),
            };
            let drain = CurrentRow {
                gate: here.gIgdg + here.gIgcsg,
                drain: here.gIgdd + here.gIgcss,
                source: here.gIgcsd,
                bulk: here.gIgcsb,
                equivalent: scale
                    * residual([
                        (here.Igd, 1.),
                        (here.Igcs, 1.),
                        (-(here.gIgdg + here.gIgcsg), bias.vgd),
                        (here.gIgcsd, bias.vds),
                        (-here.gIgcsb, bias.vbd),
                    ]),
            };
            (source, drain)
        }
    }

    fn bulk(model: &Model, here: &Instance, bias: &LoadBias) -> CurrentRow {
        if model.igbMod == 0 {
            return CurrentRow::default();
        }
        let scale = f64::from(model.r#type);
        if here.mode >= 0 {
            CurrentRow {
                gate: here.gIgbg,
                drain: here.gIgbd,
                source: here.gIgbs,
                bulk: here.gIgbb,
                equivalent: scale
                    * residual([
                        (here.Igb, 1.),
                        (-here.gIgbg, bias.vgs),
                        (-here.gIgbd, bias.vds),
                        (-here.gIgbb, bias.vbs),
                    ]),
            }
        } else {
            CurrentRow {
                gate: here.gIgbg,
                drain: here.gIgbs,
                source: here.gIgbd,
                bulk: here.gIgbb,
                equivalent: scale
                    * residual([
                        (here.Igb, 1.),
                        (-here.gIgbg, bias.vgd),
                        (here.gIgbd, bias.vds),
                        (-here.gIgbb, bias.vbd),
                    ]),
            }
        }
    }

    fn new(model: &Model, here: &Instance, bias: &LoadBias) -> Self {
        let (source, drain) = Self::channel(model, here, bias);
        let bulk = Self::bulk(model, here, bias);
        let total = if model.igcMod != 0 || model.igbMod != 0 {
            CurrentRow {
                gate: sum([source.gate, drain.gate, bulk.gate]),
                drain: sum([source.drain, drain.drain, bulk.drain]),
                source: sum([source.source, drain.source, bulk.source]),
                bulk: sum([source.bulk, drain.bulk, bulk.bulk]),
                equivalent: sum([source.equivalent, drain.equivalent, bulk.equivalent]),
            }
        } else {
            CurrentRow::default()
        };
        Self {
            source,
            drain,
            bulk,
            total,
        }
    }
}

#[derive(Default)]
struct GateResistance {
    row: CurrentRow,
    conductance: f64,
}

impl GateResistance {
    fn new(here: &Instance, bias: &LoadBias) -> Self {
        if !matches!(here.rgateMod, 2 | 3) {
            return Self::default();
        }
        let drop = if here.rgateMod == 2 {
            bias.vges - bias.vgs
        } else {
            bias.vgms - bias.vgs
        };
        let (drain, source) = if here.mode >= 0 {
            (here.gcrgd * drop, here.gcrgs * drop)
        } else {
            (here.gcrgs * drop, here.gcrgd * drop)
        };
        let gate = here.gcrgg * drop;
        let bulk = here.gcrgb * drop;
        let equivalent = if here.mode >= 0 {
            -residual([(drain, bias.vds), (gate, bias.vgs), (bulk, bias.vbs)])
        } else {
            -residual([(gate, bias.vgd), (-source, bias.vds), (bulk, bias.vbd)])
        };
        Self {
            row: CurrentRow {
                equivalent,
                gate: gate - here.gcrg,
                drain,
                source,
                bulk,
            },
            conductance: here.gcrg,
        }
    }
}

#[derive(Default)]
struct SeriesResistance {
    source: CurrentRow,
    drain: CurrentRow,
    source_conductance: f64,
    drain_conductance: f64,
    source_contact: f64,
    drain_contact: f64,
}

impl SeriesResistance {
    fn new(model: &Model, here: &Instance, bias: &LoadBias) -> Self {
        if model.rdsMod == 0 {
            return Self {
                source_contact: here.sourceConductance,
                drain_contact: here.drainConductance,
                ..Self::default()
            };
        }
        if model.rdsMod != 1 {
            return Self::default();
        }
        Self {
            source: CurrentRow {
                equivalent: f64::from(model.r#type)
                    * residual([
                        (here.gstotd, bias.vds),
                        (here.gstotg, bias.vgs),
                        (here.gstotb, bias.vbs),
                    ]),
                drain: here.gstotd,
                gate: here.gstotg,
                source: here.gstots - here.gstot,
                bulk: here.gstotb,
            },
            drain: CurrentRow {
                equivalent: f64::from(-model.r#type)
                    * residual([
                        (here.gdtotd, bias.vds),
                        (here.gdtotg, bias.vgs),
                        (here.gdtotb, bias.vbs),
                    ]),
                drain: here.gdtotd - here.gdtot,
                gate: here.gdtotg,
                source: here.gdtots,
                bulk: here.gdtotb,
            },
            source_conductance: here.gstot,
            drain_conductance: here.gdtot,
            ..Self::default()
        }
    }
}

/// Prepared physical rows and companion terms. Emission order is kept separate
/// from the orientation-dependent affine reduction.
struct Stamp<'a> {
    model: &'a Model,
    here: &'a Instance,
    companion: &'a Companion,
    channel: ChannelRows,
    gate: GateCurrents,
    gate_resistance: GateResistance,
    series: SeriesResistance,
    junction_drain: f64,
    junction_source: f64,
    mult_i: f64,
    mult_q: f64,
    deficit: f64,
    coupled: bool,
}

impl<'a> Stamp<'a> {
    fn new(
        model: &'a Model,
        here: &'a Instance,
        bias: &LoadBias,
        current: f64,
        companion: &'a Companion,
    ) -> Self {
        let deficit = bias.qdef * here.gtau;
        let [junction_drain, junction_source] = if here.rbodyMod == 0 {
            [here.gbd, here.gbs]
        } else {
            [0., 0.]
        };
        Self {
            model,
            here,
            companion,
            channel: ChannelRows::new(model, here, bias, current),
            gate: GateCurrents::new(model, here, bias),
            gate_resistance: GateResistance::new(here, bias),
            series: SeriesResistance::new(model, here, bias),
            junction_drain,
            junction_source,
            mult_i: here.mult_i * here.m,
            mult_q: here.mult_q * here.m,
            deficit,
            coupled: companion.nqs.partition_coupled || !deficit.is_finite(),
        }
    }

    fn rhs(&self, ckt: &mut impl LoadCkt, bias: &LoadBias) {
        let here = self.here;
        let model = self.model;
        let mut charge = self.companion.currents;
        let mut equilibrium = self.companion.nqs.cqcheq;
        let mut deficit_current = self.companion.nqs.cqdef;
        let mut gate_equivalent = self.gate_resistance.row.equivalent;
        let junction_source;
        let junction_drain;
        if model.r#type > 0 {
            junction_source = mixed((1., here.cbs), (-here.gbs, bias.vbs_jct));
            junction_drain = mixed((1., here.cbd), (-here.gbd, bias.vbd_jct));
        } else {
            junction_source = -mixed((1., here.cbs), (-here.gbs, bias.vbs_jct));
            junction_drain = -mixed((1., here.cbd), (-here.gbd, bias.vbd_jct));
            charge.ceqqg = -charge.ceqqg;
            charge.ceqqd = -charge.ceqqd;
            charge.ceqqb = -charge.ceqqb;
            gate_equivalent = -gate_equivalent;
            if here.trnqsMod != 0 {
                deficit_current = -deficit_current;
                equilibrium = -equilibrium;
            }
            if here.rbodyMod != 0 {
                charge.ceqqjs = -charge.ceqqjs;
                charge.ceqqjd = -charge.ceqqjd;
            }
            if here.rgateMod == 3 {
                charge.ceqqgmid = -charge.ceqqgmid;
            }
        }
        ckt.rhs(
            here.dNodePrime,
            residual([
                (
                    self.mult_i,
                    sum([
                        junction_drain,
                        -self.channel.drain_bulk_equivalent,
                        self.series.drain.equivalent,
                        -self.channel.drain_equivalent,
                        self.gate.drain.equivalent,
                    ]),
                ),
                (-self.mult_q, charge.ceqqd),
            ]),
        );
        ckt.rhs(
            here.gNodePrime,
            mixed(
                (-self.mult_q, charge.ceqqg),
                (
                    self.mult_i,
                    sum([gate_equivalent, -self.gate.total.equivalent]),
                ),
            ),
        );
        if here.rgateMod == 2 {
            ckt.rhs(here.gNodeExt, -(self.mult_i * gate_equivalent));
        } else if here.rgateMod == 3 {
            ckt.rhs(
                here.gNodeMid,
                -mixed(
                    (self.mult_q, charge.ceqqgmid),
                    (self.mult_i, gate_equivalent),
                ),
            );
        }
        if here.rbodyMod == 0 {
            ckt.rhs(
                here.bNodePrime,
                residual([
                    (
                        self.mult_i,
                        sum([
                            self.channel.drain_bulk_equivalent,
                            self.channel.source_bulk_equivalent,
                            -junction_drain,
                            -junction_source,
                            self.gate.bulk.equivalent,
                        ]),
                    ),
                    (-self.mult_q, charge.ceqqb),
                ]),
            );
            ckt.rhs(
                here.sNodePrime,
                residual([
                    (
                        self.mult_i,
                        sum([
                            self.channel.drain_equivalent,
                            -self.channel.source_bulk_equivalent,
                            junction_source,
                            -self.series.source.equivalent,
                            self.gate.source.equivalent,
                        ]),
                    ),
                    (
                        self.mult_q,
                        sum([charge.ceqqg, charge.ceqqb, charge.ceqqd, charge.ceqqgmid]),
                    ),
                ]),
            );
        } else {
            ckt.rhs(
                here.dbNode,
                -mixed((self.mult_i, junction_drain), (self.mult_q, charge.ceqqjd)),
            );
            ckt.rhs(
                here.bNodePrime,
                residual([
                    (
                        self.mult_i,
                        sum([
                            self.channel.drain_bulk_equivalent,
                            self.channel.source_bulk_equivalent,
                            self.gate.bulk.equivalent,
                        ]),
                    ),
                    (-self.mult_q, charge.ceqqb),
                ]),
            );
            ckt.rhs(
                here.sbNode,
                -mixed((self.mult_i, junction_source), (self.mult_q, charge.ceqqjs)),
            );
            ckt.rhs(
                here.sNodePrime,
                residual([
                    (
                        self.mult_i,
                        sum([
                            self.channel.drain_equivalent,
                            -self.channel.source_bulk_equivalent,
                            junction_source,
                            -self.series.source.equivalent,
                            self.gate.source.equivalent,
                        ]),
                    ),
                    (
                        self.mult_q,
                        sum([
                            charge.ceqqd,
                            charge.ceqqg,
                            charge.ceqqb,
                            charge.ceqqjd,
                            charge.ceqqjs,
                            charge.ceqqgmid,
                        ]),
                    ),
                ]),
            );
        }
        if model.rdsMod != 0 {
            ckt.rhs(here.dNode, -(self.mult_i * self.series.drain.equivalent));
            ckt.rhs(here.sNode, self.mult_i * self.series.source.equivalent);
        }
        if here.trnqsMod != 0 {
            ckt.rhs(here.qNode, here.m * (equilibrium - deficit_current));
        }
    }

    fn gate_prime_matrix(&self, ckt: &mut impl LoadCkt, conductances: [f64; 4]) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        let nqs = &self.companion.nqs;
        for (column, charge, current) in [
            (here.gNodePrime, cap.gcggb - nqs.ggtg, conductances[0]),
            (here.dNodePrime, cap.gcgdb - nqs.ggtd, conductances[1]),
            (here.sNodePrime, cap.gcgsb - nqs.ggts, conductances[2]),
            (here.bNodePrime, cap.gcgbb - nqs.ggtb, conductances[3]),
        ] {
            ckt.matrix(
                here.gNodePrime,
                column,
                mixed((self.mult_q, charge), (self.mult_i, current)),
            );
        }
    }

    fn gate_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        if here.rgateMod == 1 {
            ckt.matrix(here.gNodeExt, here.gNodeExt, self.mult_i * here.grgeltd);
            ckt.matrix(
                here.gNodePrime,
                here.gNodeExt,
                -(self.mult_i * here.grgeltd),
            );
            ckt.matrix(
                here.gNodeExt,
                here.gNodePrime,
                -(self.mult_i * here.grgeltd),
            );
            self.gate_prime_matrix(
                ckt,
                [
                    here.grgeltd + self.gate.total.gate,
                    self.gate.total.drain,
                    self.gate.total.source,
                    self.gate.total.bulk,
                ],
            );
        } else if here.rgateMod == 2 {
            ckt.matrix(
                here.gNodeExt,
                here.gNodeExt,
                self.mult_i * self.gate_resistance.conductance,
            );
            ckt.matrix(
                here.gNodeExt,
                here.gNodePrime,
                self.mult_i * self.gate_resistance.row.gate,
            );
            ckt.matrix(
                here.gNodeExt,
                here.dNodePrime,
                self.mult_i * self.gate_resistance.row.drain,
            );
            ckt.matrix(
                here.gNodeExt,
                here.sNodePrime,
                self.mult_i * self.gate_resistance.row.source,
            );
            ckt.matrix(
                here.gNodeExt,
                here.bNodePrime,
                self.mult_i * self.gate_resistance.row.bulk,
            );
            ckt.matrix(
                here.gNodePrime,
                here.gNodeExt,
                -(self.mult_i * self.gate_resistance.conductance),
            );
            self.gate_prime_matrix(
                ckt,
                [
                    self.gate.total.gate - self.gate_resistance.row.gate,
                    self.gate.total.drain - self.gate_resistance.row.drain,
                    self.gate.total.source - self.gate_resistance.row.source,
                    self.gate.total.bulk - self.gate_resistance.row.bulk,
                ],
            );
        } else if here.rgateMod == 3 {
            ckt.matrix(here.gNodeExt, here.gNodeExt, self.mult_i * here.grgeltd);
            ckt.matrix(here.gNodeExt, here.gNodeMid, -(self.mult_i * here.grgeltd));
            ckt.matrix(here.gNodeMid, here.gNodeExt, -(self.mult_i * here.grgeltd));
            ckt.matrix(
                here.gNodeMid,
                here.gNodeMid,
                mixed(
                    (self.mult_i, here.grgeltd + self.gate_resistance.conductance),
                    (self.mult_q, cap.gcgmgmb),
                ),
            );
            ckt.matrix(
                here.gNodeMid,
                here.dNodePrime,
                mixed(
                    (self.mult_i, self.gate_resistance.row.drain),
                    (self.mult_q, cap.gcgmdb),
                ),
            );
            ckt.matrix(
                here.gNodeMid,
                here.gNodePrime,
                self.mult_i * self.gate_resistance.row.gate,
            );
            ckt.matrix(
                here.gNodeMid,
                here.sNodePrime,
                mixed(
                    (self.mult_i, self.gate_resistance.row.source),
                    (self.mult_q, cap.gcgmsb),
                ),
            );
            ckt.matrix(
                here.gNodeMid,
                here.bNodePrime,
                mixed(
                    (self.mult_i, self.gate_resistance.row.bulk),
                    (self.mult_q, cap.gcgmbb),
                ),
            );
            ckt.matrix(here.dNodePrime, here.gNodeMid, self.mult_q * cap.gcdgmb);
            ckt.matrix(
                here.gNodePrime,
                here.gNodeMid,
                -(self.mult_i * self.gate_resistance.conductance),
            );
            ckt.matrix(here.sNodePrime, here.gNodeMid, self.mult_q * cap.gcsgmb);
            ckt.matrix(here.bNodePrime, here.gNodeMid, self.mult_q * cap.gcbgmb);
            self.gate_prime_matrix(
                ckt,
                [
                    self.gate.total.gate - self.gate_resistance.row.gate,
                    self.gate.total.drain - self.gate_resistance.row.drain,
                    self.gate.total.source - self.gate_resistance.row.source,
                    self.gate.total.bulk - self.gate_resistance.row.bulk,
                ],
            );
        } else {
            self.gate_prime_matrix(
                ckt,
                [
                    self.gate.total.gate,
                    self.gate.total.drain,
                    self.gate.total.source,
                    self.gate.total.bulk,
                ],
            );
        }
    }

    fn series_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let model = self.model;
        if model.rdsMod != 0 {
            ckt.matrix(
                here.dNode,
                here.gNodePrime,
                self.mult_i * self.series.drain.gate,
            );
            ckt.matrix(
                here.dNode,
                here.sNodePrime,
                self.mult_i * self.series.drain.source,
            );
            ckt.matrix(
                here.dNode,
                here.bNodePrime,
                self.mult_i * self.series.drain.bulk,
            );
            ckt.matrix(
                here.sNode,
                here.dNodePrime,
                self.mult_i * self.series.source.drain,
            );
            ckt.matrix(
                here.sNode,
                here.gNodePrime,
                self.mult_i * self.series.source.gate,
            );
            ckt.matrix(
                here.sNode,
                here.bNodePrime,
                self.mult_i * self.series.source.bulk,
            );
        }
    }

    fn drain_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        let nqs = &self.companion.nqs;
        ckt.matrix(
            here.dNodePrime,
            here.dNodePrime,
            mixed(
                (
                    self.mult_i,
                    sum([
                        self.series.drain_contact,
                        here.gds,
                        here.gbd,
                        -self.series.drain.drain,
                        self.channel.reverse_sum,
                        self.channel.drain_substrate.drain,
                        -self.gate.drain.drain,
                    ]),
                ),
                (
                    self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcddb,
                        [
                            (self.deficit, nqs.partition.drain.partials.drain),
                            (cap.gcddb, 1.),
                            (nqs.partition.drain.value, nqs.ggtd),
                        ],
                    ),
                ),
            ),
        );
        ckt.matrix(
            here.dNodePrime,
            here.dNode,
            -(self.mult_i * (self.series.drain_contact + self.series.drain_conductance)),
        );
        ckt.matrix(
            here.dNodePrime,
            here.gNodePrime,
            mixed(
                (
                    self.mult_i,
                    sum([
                        self.channel.transconductance,
                        -self.series.drain.gate,
                        self.channel.drain_substrate.gate,
                        -self.gate.drain.gate,
                    ]),
                ),
                (
                    self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcdgb,
                        [
                            (nqs.partition.drain.value, nqs.ggtg),
                            (self.deficit, nqs.partition.drain.partials.gate),
                            (cap.gcdgb, 1.),
                        ],
                    ),
                ),
            ),
        );
        ckt.matrix(
            here.dNodePrime,
            here.sNodePrime,
            -(mixed(
                (
                    self.mult_i,
                    sum([
                        here.gds,
                        self.series.drain.source,
                        self.gate.drain.source,
                        self.channel.forward_sum,
                        -self.channel.drain_substrate.source,
                    ]),
                ),
                (
                    -self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcdsb,
                        [
                            (nqs.partition.drain.value, nqs.ggts),
                            (self.deficit, nqs.partition.drain.partials.source),
                            (cap.gcdsb, 1.),
                        ],
                    ),
                ),
            )),
        );
        ckt.matrix(
            here.dNodePrime,
            here.bNodePrime,
            -(mixed(
                (
                    self.mult_i,
                    sum([
                        self.junction_drain,
                        self.series.drain.bulk,
                        -self.channel.body_transconductance,
                        -self.channel.drain_substrate.bulk,
                        self.gate.drain.bulk,
                    ]),
                ),
                (
                    -self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcdbb,
                        [
                            (nqs.partition.drain.value, nqs.ggtb),
                            (cap.gcdbb, 1.),
                            (self.deficit, nqs.partition.drain.partials.bulk),
                        ],
                    ),
                ),
            )),
        );
        ckt.matrix(
            here.dNode,
            here.dNodePrime,
            -(self.mult_i * (self.series.drain_contact - self.series.drain.drain)),
        );
        ckt.matrix(
            here.dNode,
            here.dNode,
            self.mult_i * (self.series.drain_contact + self.series.drain_conductance),
        );
    }

    fn source_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        let nqs = &self.companion.nqs;
        ckt.matrix(
            here.sNodePrime,
            here.dNodePrime,
            -(mixed(
                (
                    self.mult_i,
                    sum([
                        here.gds,
                        self.series.source.drain,
                        self.channel.reverse_sum,
                        -self.channel.source_substrate.drain,
                        self.gate.source.drain,
                    ]),
                ),
                (
                    -self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcsdb,
                        [
                            (self.deficit, nqs.partition.source.partials.drain),
                            (nqs.partition.source.value, nqs.ggtd),
                            (cap.gcsdb, 1.),
                        ],
                    ),
                ),
            )),
        );
        ckt.matrix(
            here.sNodePrime,
            here.gNodePrime,
            mixed(
                (
                    self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcsgb,
                        [
                            (cap.gcsgb, 1.),
                            (nqs.partition.source.value, nqs.ggtg),
                            (self.deficit, nqs.partition.source.partials.gate),
                        ],
                    ),
                ),
                (
                    self.mult_i,
                    sum([
                        self.channel.source_substrate.gate,
                        -self.channel.transconductance,
                        -self.series.source.gate,
                        -self.gate.source.gate,
                    ]),
                ),
            ),
        );
        ckt.matrix(
            here.sNodePrime,
            here.sNodePrime,
            mixed(
                (
                    self.mult_i,
                    sum([
                        self.series.source_contact,
                        here.gds,
                        here.gbs,
                        -self.gate.source.source,
                        -self.series.source.source,
                        self.channel.forward_sum,
                        self.channel.source_substrate.source,
                    ]),
                ),
                (
                    self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcssb,
                        [
                            (nqs.partition.source.value, nqs.ggts),
                            (self.deficit, nqs.partition.source.partials.source),
                            (cap.gcssb, 1.),
                        ],
                    ),
                ),
            ),
        );
        ckt.matrix(
            here.sNodePrime,
            here.sNode,
            -(self.mult_i * (self.series.source_contact + self.series.source_conductance)),
        );
        ckt.matrix(
            here.sNodePrime,
            here.bNodePrime,
            -(mixed(
                (
                    self.mult_i,
                    sum([
                        self.junction_source,
                        self.series.source.bulk,
                        self.channel.body_transconductance,
                        -self.channel.source_substrate.bulk,
                        self.gate.source.bulk,
                    ]),
                ),
                (
                    -self.mult_q,
                    partition_entry(
                        self.coupled,
                        cap.gcsbb,
                        [
                            (cap.gcsbb, 1.),
                            (nqs.partition.source.value, nqs.ggtb),
                            (self.deficit, nqs.partition.source.partials.bulk),
                        ],
                    ),
                ),
            )),
        );
        ckt.matrix(
            here.sNode,
            here.sNodePrime,
            -(self.mult_i * (self.series.source_contact - self.series.source.source)),
        );
        ckt.matrix(
            here.sNode,
            here.sNode,
            self.mult_i * (self.series.source_contact + self.series.source_conductance),
        );
    }

    fn bulk_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        ckt.matrix(
            here.bNodePrime,
            here.dNodePrime,
            mixed(
                (self.mult_q, cap.gcbdb),
                (
                    -self.mult_i,
                    sum([
                        self.junction_drain,
                        -self.channel.bulk_drain,
                        self.gate.bulk.drain,
                    ]),
                ),
            ),
        );
        ckt.matrix(
            here.bNodePrime,
            here.gNodePrime,
            mixed(
                (self.mult_q, cap.gcbgb),
                (-self.mult_i, here.gbgs + self.gate.bulk.gate),
            ),
        );
        ckt.matrix(
            here.bNodePrime,
            here.sNodePrime,
            mixed(
                (self.mult_q, cap.gcbsb),
                (
                    -self.mult_i,
                    sum([
                        self.junction_source,
                        -self.channel.bulk_source,
                        self.gate.bulk.source,
                    ]),
                ),
            ),
        );
        ckt.matrix(
            here.bNodePrime,
            here.bNodePrime,
            mixed(
                (
                    self.mult_i,
                    sum([
                        self.junction_drain,
                        self.junction_source,
                        -here.gbbs,
                        -self.gate.bulk.bulk,
                    ]),
                ),
                (self.mult_q, cap.gcbbb),
            ),
        );
        super::super::stamp_common::leakage(here, self.mult_i, |row, col, value| {
            ckt.matrix(row, col, value);
        });
    }

    fn body_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let cap = &self.companion.capacitance;
        if here.rbodyMod != 0 {
            ckt.matrix(
                here.dNodePrime,
                here.dbNode,
                mixed((self.mult_q, cap.gcdbdb), (-self.mult_i, here.gbd)),
            );
            ckt.matrix(
                here.sNodePrime,
                here.sbNode,
                -(mixed((self.mult_i, here.gbs), (-self.mult_q, cap.gcsbsb))),
            );
            ckt.matrix(
                here.dbNode,
                here.dNodePrime,
                mixed((self.mult_q, cap.gcdbdb), (-self.mult_i, here.gbd)),
            );
            ckt.matrix(
                here.dbNode,
                here.dbNode,
                mixed(
                    (self.mult_i, here.gbd + here.grbpd + here.grbdb),
                    (-self.mult_q, cap.gcdbdb),
                ),
            );
            ckt.matrix(here.dbNode, here.bNodePrime, -(self.mult_i * here.grbpd));
            ckt.matrix(here.dbNode, here.bNode, -(self.mult_i * here.grbdb));
            ckt.matrix(here.bNodePrime, here.dbNode, -(self.mult_i * here.grbpd));
            ckt.matrix(here.bNodePrime, here.bNode, -(self.mult_i * here.grbpb));
            ckt.matrix(here.bNodePrime, here.sbNode, -(self.mult_i * here.grbps));
            ckt.matrix(
                here.bNodePrime,
                here.bNodePrime,
                self.mult_i * (here.grbpd + here.grbps + here.grbpb),
            );
            ckt.matrix(
                here.sbNode,
                here.sNodePrime,
                mixed((self.mult_q, cap.gcsbsb), (-self.mult_i, here.gbs)),
            );
            ckt.matrix(here.sbNode, here.bNodePrime, -(self.mult_i * here.grbps));
            ckt.matrix(here.sbNode, here.bNode, -(self.mult_i * here.grbsb));
            ckt.matrix(
                here.sbNode,
                here.sbNode,
                mixed(
                    (self.mult_i, here.gbs + here.grbps + here.grbsb),
                    (-self.mult_q, cap.gcsbsb),
                ),
            );
            ckt.matrix(here.bNode, here.dbNode, -(self.mult_i * here.grbdb));
            ckt.matrix(here.bNode, here.bNodePrime, -(self.mult_i * here.grbpb));
            ckt.matrix(here.bNode, here.sbNode, -(self.mult_i * here.grbsb));
            ckt.matrix(
                here.bNode,
                here.bNode,
                self.mult_i * (here.grbsb + here.grbdb + here.grbpb),
            );
        }
    }

    fn nqs_matrix(&self, ckt: &mut impl LoadCkt) {
        let here = self.here;
        let nqs = &self.companion.nqs;
        if here.trnqsMod != 0 {
            ckt.matrix(here.qNode, here.qNode, here.m * (nqs.gqdef + here.gtau));
            ckt.matrix(here.qNode, here.gNodePrime, here.m * (nqs.ggtg - nqs.gcqgb));
            ckt.matrix(here.qNode, here.dNodePrime, here.m * (nqs.ggtd - nqs.gcqdb));
            ckt.matrix(here.qNode, here.sNodePrime, here.m * (nqs.ggts - nqs.gcqsb));
            ckt.matrix(here.qNode, here.bNodePrime, here.m * (nqs.ggtb - nqs.gcqbb));
            ckt.matrix(
                here.dNodePrime,
                here.qNode,
                self.mult_q * (nqs.partition.drain.value * here.gtau),
            );
            ckt.matrix(
                here.sNodePrime,
                here.qNode,
                self.mult_q * (nqs.partition.source.value * here.gtau),
            );
            ckt.matrix(here.gNodePrime, here.qNode, -(self.mult_q * (here.gtau)));
        }
    }
}

/// Emit C line900 RHS and matrix contributions without coalescing or reordering.
pub(super) fn apply(
    model: &Model,
    here: &Instance,
    ckt: &mut impl LoadCkt,
    bias: &LoadBias,
    cdrain: f64,
    companion: &Companion,
) {
    physical_bias(model, here, ckt, cdrain, &companion.nqs);
    let stamp = Stamp::new(model, here, bias, cdrain, companion);
    stamp.rhs(ckt, bias);
    stamp.gate_matrix(ckt);
    stamp.series_matrix(ckt);
    stamp.drain_matrix(ckt);
    stamp.source_matrix(ckt);
    stamp.bulk_matrix(ckt);
    stamp.body_matrix(ckt);
    stamp.nqs_matrix(ckt);
}

#[cfg(test)]
mod tests {
    use super::{partition_entry, residual};

    #[test]
    fn uncoupled_partition_preserves_ordered_capacitance_bits() {
        for deficit in [-f64::MAX, -1., -0., 0., 1., f64::MAX] {
            for cap in [
                -f64::MAX,
                -1.,
                -f64::MIN_POSITIVE,
                -f64::from_bits(1),
                -0.,
                0.,
                f64::from_bits(1),
                f64::MIN_POSITIVE,
                1.,
                f64::MAX,
            ] {
                let a = (deficit, 0.);
                let b = (cap, 1.);
                let c = (0.4, 0.);
                for terms in [
                    [a, b, c],
                    [a, c, b],
                    [b, a, c],
                    [b, c, a],
                    [c, a, b],
                    [c, b, a],
                ] {
                    assert_eq!(
                        partition_entry(false, cap, terms).to_bits(),
                        residual(terms).to_bits()
                    );
                    assert_eq!(
                        partition_entry(true, cap, terms).to_bits(),
                        residual(terms).to_bits()
                    );
                }
            }
        }
        for nonfinite in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert!(partition_entry(true, 1., [(nonfinite, 0.), (1., 1.), (0.4, 0.)]).is_nan());
        }
    }
}
