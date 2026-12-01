//! Ordered nonlinear load stamping from b4ld.c, line900.
#![expect(
    non_snake_case,
    reason = "C-translated equation symbols identify their upstream terms"
)]
#![expect(
    clippy::similar_names,
    reason = "C equation names preserve the reference distinctions"
)]
#![expect(
    unused_mut,
    reason = "reference scratch variables may be assigned on different branches"
)]
#![expect(
    clippy::too_many_lines,
    reason = "preserve cohesive C physics equation sequence"
)]
#![expect(
    clippy::cognitive_complexity,
    reason = "retain version-specific reference physics branches"
)]
use super::{Instance, LoadCkt, Model};
use super::{
    bias::LoadBias,
    charge::{CapacitanceStamp, ChargeCurrents, Companion, NqsStamp},
};

use super::super::nqs_partition::NqsPartition;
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
    let &LoadBias {
        qdef,
        vbd,
        vbd_jct,
        vbs,
        vbs_jct,
        vds,
        vgd,
        vges,
        vgms,
        vgs,
        ..
    } = bias;
    let &Companion {
        currents:
            ChargeCurrents {
                mut ceqqb,
                mut ceqqd,
                mut ceqqg,
                mut ceqqgmid,
                mut ceqqjd,
                mut ceqqjs,
            },
        capacitance:
            CapacitanceStamp {
                gcbbb,
                gcbdb,
                gcbgb,
                gcbgmb,
                gcbsb,
                gcdbb,
                gcdbdb,
                gcddb,
                gcdgb,
                gcdgmb,
                gcdsb,
                gcgbb,
                gcgdb,
                gcggb,
                gcgmbb,
                gcgmdb,
                gcgmgmb,
                gcgmsb,
                gcgsb,
                gcsbb,
                gcsbsb,
                gcsdb,
                gcsgb,
                gcsgmb,
                gcssb,
            },
        nqs:
            NqsStamp {
                mut cqcheq,
                mut cqdef,
                partition_coupled,
                partition: NqsPartition { drain, source },
                gcqbb,
                gcqdb,
                gcqgb,
                gcqsb,
                ggtb,
                ggtd,
                ggtg,
                ggts,
                gqdef,
            },
    } = companion;
    let mut ceqgstot: f64;
    let mut ceqgdtot: f64;
    let mut gstot: f64;
    let mut gstotd: f64;
    let mut gstotg: f64;
    let mut gstots: f64;
    let mut gstotb: f64;
    let mut gspr: f64;
    let mut gdtot: f64;
    let mut gdtotd: f64;
    let mut gdtotg: f64;
    let mut gdtots: f64;
    let mut gdtotb: f64;
    let mut gdpr: f64;
    let mut geltd: f64;
    let mut gcrg: f64;
    let mut gcrgg: f64;
    let mut gcrgd: f64;
    let mut gcrgs: f64;
    let mut gcrgb: f64;
    let mut ceqgcrg: f64;
    let mut ceqdrn: f64;
    let mut ceqbd: f64;
    let mut ceqbs: f64;
    let mut ceqjd: f64;
    let mut ceqjs: f64;
    let mut gjbd: f64;
    let mut gjbs: f64;
    let mut Gmbs: f64;
    let mut FwdSum: f64;
    let mut RevSum: f64;
    let mut Istoteq: f64;
    let mut gIstotg: f64;
    let mut gIstotd: f64;
    let mut gIstots: f64;
    let mut gIstotb: f64;
    let mut Idtoteq: f64;
    let mut gIdtotg: f64;
    let mut gIdtotd: f64;
    let mut gIdtots: f64;
    let mut gIdtotb: f64;
    let mut Ibtoteq: f64;
    let mut gIbtotg: f64;
    let mut gIbtotd: f64;
    let mut gIbtots: f64;
    let mut gIbtotb: f64;
    let mut Igtoteq: f64;
    let mut gIgtotg: f64;
    let mut gIgtotd: f64;
    let mut gIgtots: f64;
    let mut gIgtotb: f64;
    let mut T1: f64;
    let mut Gm: f64;
    let mut gbspsp: f64;
    let mut gbbdp: f64;
    let mut gbbsp: f64;
    let mut gbspg: f64;
    let mut gbspb: f64;
    let mut gbspdp: f64;
    let mut gbdpdp: f64;
    let mut gbdpg: f64;
    let mut gbdpb: f64;
    let mut gbdpsp: f64;
    let mut m: f64;
    let mut mult_i: f64;
    let mut mult_q: f64;
    // C label `line900:`.
    if here.mode >= 0 {
        Gm = here.gm;
        Gmbs = here.gmbs;
        FwdSum = Gm + Gmbs;
        RevSum = 0.0;
        ceqdrn = f64::from(model.r#type)
            * residual([(cdrain, 1.), (-here.gds, vds), (-Gm, vgs), (-Gmbs, vbs)]);
        ceqbd = f64::from(model.r#type)
            * residual([
                (here.csub, 1.),
                (here.Igidl, 1.),
                (-(here.gbds + here.ggidld), vds),
                (-(here.gbgs + here.ggidlg), vgs),
                (-(here.gbbs + here.ggidlb), vbs),
            ]);
        ceqbs = f64::from(model.r#type)
            * residual([
                (here.Igisl, 1.),
                (here.ggisls, vds),
                (-here.ggislg, vgd),
                (-here.ggislb, vbd),
            ]);
        gbbdp = -(here.gbds);
        gbbsp = here.gbds + here.gbgs + here.gbbs;
        gbdpg = here.gbgs;
        gbdpdp = here.gbds;
        gbdpb = here.gbbs;
        gbdpsp = -(gbdpg + gbdpdp + gbdpb);
        gbspg = 0.0;
        gbspdp = 0.0;
        gbspb = 0.0;
        gbspsp = 0.0;
        if model.igcMod != 0 {
            gIstotg = here.gIgsg + here.gIgcsg;
            gIstotd = here.gIgcsd;
            gIstots = here.gIgss + here.gIgcss;
            gIstotb = here.gIgcsb;
            Istoteq = f64::from(model.r#type)
                * residual([
                    (here.Igs, 1.),
                    (here.Igcs, 1.),
                    (-gIstotg, vgs),
                    (-here.gIgcsd, vds),
                    (-here.gIgcsb, vbs),
                ]);
            gIdtotg = here.gIgdg + here.gIgcdg;
            gIdtotd = here.gIgdd + here.gIgcdd;
            gIdtots = here.gIgcds;
            gIdtotb = here.gIgcdb;
            Idtoteq = f64::from(model.r#type)
                * residual([
                    (here.Igd, 1.),
                    (here.Igcd, 1.),
                    (-here.gIgdg, vgd),
                    (-here.gIgcdg, vgs),
                    (-here.gIgcdd, vds),
                    (-here.gIgcdb, vbs),
                ]);
        } else {
            Istoteq = 0.0;
            gIstotb = Istoteq;
            gIstots = gIstotb;
            gIstotd = gIstots;
            gIstotg = gIstotd;
            Idtoteq = 0.0;
            gIdtotb = Idtoteq;
            gIdtots = gIdtotb;
            gIdtotd = gIdtots;
            gIdtotg = gIdtotd;
        }
        if model.igbMod != 0 {
            gIbtotg = here.gIgbg;
            gIbtotd = here.gIgbd;
            gIbtots = here.gIgbs;
            gIbtotb = here.gIgbb;
            Ibtoteq = f64::from(model.r#type)
                * residual([
                    (here.Igb, 1.),
                    (-here.gIgbg, vgs),
                    (-here.gIgbd, vds),
                    (-here.gIgbb, vbs),
                ]);
        } else {
            Ibtoteq = 0.0;
            gIbtotb = Ibtoteq;
            gIbtots = gIbtotb;
            gIbtotd = gIbtots;
            gIbtotg = gIbtotd;
        }
        if (model.igcMod != 0) || (model.igbMod != 0) {
            gIgtotg = sum([gIstotg, gIdtotg, gIbtotg]);
            gIgtotd = sum([gIstotd, gIdtotd, gIbtotd]);
            gIgtots = sum([gIstots, gIdtots, gIbtots]);
            gIgtotb = sum([gIstotb, gIdtotb, gIbtotb]);
            Igtoteq = sum([Istoteq, Idtoteq, Ibtoteq]);
        } else {
            Igtoteq = 0.0;
            gIgtotb = Igtoteq;
            gIgtots = gIgtotb;
            gIgtotd = gIgtots;
            gIgtotg = gIgtotd;
        }
        // Setup guarantees rgateMod is 0..=3; only 2/3 need a gate drop.
        if matches!(here.rgateMod, 2 | 3) {
            let T0 = if here.rgateMod == 2 {
                vges - vgs
            } else {
                vgms - vgs
            };
            gcrgd = here.gcrgd * T0;
            gcrgg = here.gcrgg * T0;
            gcrgs = here.gcrgs * T0;
            gcrgb = here.gcrgb * T0;
            ceqgcrg = -residual([(gcrgd, vds), (gcrgg, vgs), (gcrgb, vbs)]);
            gcrgg -= here.gcrg;
            gcrg = here.gcrg;
        } else {
            gcrgb = 0.0;
            gcrgs = gcrgb;
            gcrgg = gcrgs;
            gcrgd = gcrgg;
            gcrg = gcrgd;
            ceqgcrg = gcrg;
        }
    } else {
        Gm = -here.gm;
        Gmbs = -here.gmbs;
        FwdSum = 0.0;
        RevSum = -(Gm + Gmbs);
        ceqdrn = f64::from(-model.r#type)
            * residual([(cdrain, 1.), (here.gds, vds), (Gm, vgd), (Gmbs, vbd)]);
        ceqbs = f64::from(model.r#type)
            * residual([
                (here.csub, 1.),
                (here.Igisl, 1.),
                ((here.gbds + here.ggisls), vds),
                (-(here.gbgs + here.ggislg), vgd),
                (-(here.gbbs + here.ggislb), vbd),
            ]);
        ceqbd = f64::from(model.r#type)
            * residual([
                (here.Igidl, 1.),
                (-here.ggidld, vds),
                (-here.ggidlg, vgs),
                (-here.ggidlb, vbs),
            ]);
        gbbsp = -(here.gbds);
        gbbdp = here.gbds + here.gbgs + here.gbbs;
        gbdpg = 0.0;
        gbdpsp = 0.0;
        gbdpb = 0.0;
        gbdpdp = 0.0;
        gbspg = here.gbgs;
        gbspsp = here.gbds;
        gbspb = here.gbbs;
        gbspdp = -(gbspg + gbspsp + gbspb);
        if model.igcMod != 0 {
            gIstotg = here.gIgsg + here.gIgcdg;
            gIstotd = here.gIgcds;
            gIstots = here.gIgss + here.gIgcdd;
            gIstotb = here.gIgcdb;
            Istoteq = f64::from(model.r#type)
                * residual([
                    (here.Igs, 1.),
                    (here.Igcd, 1.),
                    (-here.gIgsg, vgs),
                    (-here.gIgcdg, vgd),
                    (here.gIgcdd, vds),
                    (-here.gIgcdb, vbd),
                ]);
            gIdtotg = here.gIgdg + here.gIgcsg;
            gIdtotd = here.gIgdd + here.gIgcss;
            gIdtots = here.gIgcsd;
            gIdtotb = here.gIgcsb;
            Idtoteq = f64::from(model.r#type)
                * residual([
                    (here.Igd, 1.),
                    (here.Igcs, 1.),
                    (-(here.gIgdg + here.gIgcsg), vgd),
                    (here.gIgcsd, vds),
                    (-here.gIgcsb, vbd),
                ]);
        } else {
            Istoteq = 0.0;
            gIstotb = Istoteq;
            gIstots = gIstotb;
            gIstotd = gIstots;
            gIstotg = gIstotd;
            Idtoteq = 0.0;
            gIdtotb = Idtoteq;
            gIdtots = gIdtotb;
            gIdtotd = gIdtots;
            gIdtotg = gIdtotd;
        }
        if model.igbMod != 0 {
            gIbtotg = here.gIgbg;
            gIbtotd = here.gIgbs;
            gIbtots = here.gIgbd;
            gIbtotb = here.gIgbb;
            Ibtoteq = f64::from(model.r#type)
                * residual([
                    (here.Igb, 1.),
                    (-here.gIgbg, vgd),
                    (here.gIgbd, vds),
                    (-here.gIgbb, vbd),
                ]);
        } else {
            Ibtoteq = 0.0;
            gIbtotb = Ibtoteq;
            gIbtots = gIbtotb;
            gIbtotd = gIbtots;
            gIbtotg = gIbtotd;
        }
        if (model.igcMod != 0) || (model.igbMod != 0) {
            gIgtotg = sum([gIstotg, gIdtotg, gIbtotg]);
            gIgtotd = sum([gIstotd, gIdtotd, gIbtotd]);
            gIgtots = sum([gIstots, gIdtots, gIbtots]);
            gIgtotb = sum([gIstotb, gIdtotb, gIbtotb]);
            Igtoteq = sum([Istoteq, Idtoteq, Ibtoteq]);
        } else {
            Igtoteq = 0.0;
            gIgtotb = Igtoteq;
            gIgtots = gIgtotb;
            gIgtotd = gIgtots;
            gIgtotg = gIgtotd;
        }
        // Setup guarantees rgateMod is 0..=3; only 2/3 need a gate drop.
        if matches!(here.rgateMod, 2 | 3) {
            let T0 = if here.rgateMod == 2 {
                vges - vgs
            } else {
                vgms - vgs
            };
            gcrgd = here.gcrgs * T0;
            gcrgg = here.gcrgg * T0;
            gcrgs = here.gcrgd * T0;
            gcrgb = here.gcrgb * T0;
            ceqgcrg = -residual([(gcrgg, vgd), (-gcrgs, vds), (gcrgb, vbd)]);
            gcrgg -= here.gcrg;
            gcrg = here.gcrg;
        } else {
            gcrgb = 0.0;
            gcrgs = gcrgb;
            gcrgg = gcrgs;
            gcrgd = gcrgg;
            gcrg = gcrgd;
            ceqgcrg = gcrg;
        }
    }
    if model.rdsMod == 1 {
        ceqgstot = f64::from(model.r#type)
            * residual([(here.gstotd, vds), (here.gstotg, vgs), (here.gstotb, vbs)]);
        gstot = here.gstot;
        gstotd = here.gstotd;
        gstotg = here.gstotg;
        gstots = here.gstots - gstot;
        gstotb = here.gstotb;
        ceqgdtot = f64::from(-model.r#type)
            * residual([(here.gdtotd, vds), (here.gdtotg, vgs), (here.gdtotb, vbs)]);
        gdtot = here.gdtot;
        gdtotd = here.gdtotd - gdtot;
        gdtotg = here.gdtotg;
        gdtots = here.gdtots;
        gdtotb = here.gdtotb;
    } else {
        ceqgstot = 0.0;
        gstotb = ceqgstot;
        gstots = gstotb;
        gstotg = gstots;
        gstotd = gstotg;
        gstot = gstotd;
        ceqgdtot = 0.0;
        gdtotb = ceqgdtot;
        gdtots = gdtotb;
        gdtotg = gdtots;
        gdtotd = gdtotg;
        gdtot = gdtotd;
    }
    if model.r#type > 0 {
        ceqjs = mixed((1., here.cbs), (-here.gbs, vbs_jct));
        ceqjd = mixed((1., here.cbd), (-here.gbd, vbd_jct));
    } else {
        ceqjs = -mixed((1., here.cbs), (-here.gbs, vbs_jct));
        ceqjd = -mixed((1., here.cbd), (-here.gbd, vbd_jct));
        ceqqg = -ceqqg;
        ceqqd = -ceqqd;
        ceqqb = -ceqqb;
        ceqgcrg = -ceqgcrg;
        if here.trnqsMod != 0 {
            cqdef = -cqdef;
            cqcheq = -cqcheq;
        }
        if here.rbodyMod != 0 {
            ceqqjs = -ceqqjs;
            ceqqjd = -ceqqjd;
        }
        if here.rgateMod == 3 {
            ceqqgmid = -ceqqgmid;
        }
    }
    m = here.m;
    mult_i = here.mult_i * here.m;
    mult_q = here.mult_q * here.m;
    ckt.rhs(
        here.dNodePrime,
        residual([
            (mult_i, sum([ceqjd, -ceqbd, ceqgdtot, -ceqdrn, Idtoteq])),
            (-mult_q, ceqqd),
        ]),
    );
    ckt.rhs(
        here.gNodePrime,
        mixed((-mult_q, ceqqg), (mult_i, sum([ceqgcrg, -Igtoteq]))),
    );
    if here.rgateMod == 2 {
        ckt.rhs(here.gNodeExt, -(mult_i * ceqgcrg));
    } else if here.rgateMod == 3 {
        ckt.rhs(here.gNodeMid, -mixed((mult_q, ceqqgmid), (mult_i, ceqgcrg)));
    }
    if here.rbodyMod == 0 {
        ckt.rhs(
            here.bNodePrime,
            residual([
                (mult_i, sum([ceqbd, ceqbs, -ceqjd, -ceqjs, Ibtoteq])),
                (-mult_q, ceqqb),
            ]),
        );
        ckt.rhs(
            here.sNodePrime,
            residual([
                (mult_i, sum([ceqdrn, -ceqbs, ceqjs, -ceqgstot, Istoteq])),
                (mult_q, sum([ceqqg, ceqqb, ceqqd, ceqqgmid])),
            ]),
        );
    } else {
        ckt.rhs(here.dbNode, -mixed((mult_i, ceqjd), (mult_q, ceqqjd)));
        ckt.rhs(
            here.bNodePrime,
            residual([(mult_i, sum([ceqbd, ceqbs, Ibtoteq])), (-mult_q, ceqqb)]),
        );
        ckt.rhs(here.sbNode, -mixed((mult_i, ceqjs), (mult_q, ceqqjs)));
        ckt.rhs(
            here.sNodePrime,
            residual([
                (mult_i, sum([ceqdrn, -ceqbs, ceqjs, -ceqgstot, Istoteq])),
                (mult_q, sum([ceqqd, ceqqg, ceqqb, ceqqjd, ceqqjs, ceqqgmid])),
            ]),
        );
    }
    if model.rdsMod != 0 {
        ckt.rhs(here.dNode, -(mult_i * ceqgdtot));
        ckt.rhs(here.sNode, mult_i * ceqgstot);
    }
    if here.trnqsMod != 0 {
        ckt.rhs(here.qNode, m * (cqcheq - cqdef));
    }
    if here.rbodyMod == 0 {
        gjbd = here.gbd;
        gjbs = here.gbs;
    } else {
        gjbs = 0.0;
        gjbd = gjbs;
    }
    if model.rdsMod == 0 {
        gdpr = here.drainConductance;
        gspr = here.sourceConductance;
    } else {
        gspr = 0.0;
        gdpr = gspr;
    }
    geltd = here.grgeltd;
    T1 = qdef * here.gtau;
    let coupled = partition_coupled || !T1.is_finite();
    if here.rgateMod == 1 {
        ckt.matrix(here.gNodeExt, here.gNodeExt, mult_i * geltd);
        ckt.matrix(here.gNodePrime, here.gNodeExt, -(mult_i * geltd));
        ckt.matrix(here.gNodeExt, here.gNodePrime, -(mult_i * geltd));
        ckt.matrix(
            here.gNodePrime,
            here.gNodePrime,
            mixed((mult_q, gcggb - ggtg), (mult_i, geltd + gIgtotg)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.dNodePrime,
            mixed((mult_q, gcgdb - ggtd), (mult_i, gIgtotd)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.sNodePrime,
            mixed((mult_q, gcgsb - ggts), (mult_i, gIgtots)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.bNodePrime,
            mixed((mult_q, gcgbb - ggtb), (mult_i, gIgtotb)),
        );
    } else if here.rgateMod == 2 {
        ckt.matrix(here.gNodeExt, here.gNodeExt, mult_i * gcrg);
        ckt.matrix(here.gNodeExt, here.gNodePrime, mult_i * gcrgg);
        ckt.matrix(here.gNodeExt, here.dNodePrime, mult_i * gcrgd);
        ckt.matrix(here.gNodeExt, here.sNodePrime, mult_i * gcrgs);
        ckt.matrix(here.gNodeExt, here.bNodePrime, mult_i * gcrgb);
        ckt.matrix(here.gNodePrime, here.gNodeExt, -(mult_i * gcrg));
        ckt.matrix(
            here.gNodePrime,
            here.gNodePrime,
            mixed((mult_q, gcggb - ggtg), (mult_i, gIgtotg - gcrgg)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.dNodePrime,
            mixed((mult_q, gcgdb - ggtd), (mult_i, gIgtotd - gcrgd)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.sNodePrime,
            mixed((mult_q, gcgsb - ggts), (mult_i, gIgtots - gcrgs)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.bNodePrime,
            mixed((mult_q, gcgbb - ggtb), (mult_i, gIgtotb - gcrgb)),
        );
    } else if here.rgateMod == 3 {
        ckt.matrix(here.gNodeExt, here.gNodeExt, mult_i * geltd);
        ckt.matrix(here.gNodeExt, here.gNodeMid, -(mult_i * geltd));
        ckt.matrix(here.gNodeMid, here.gNodeExt, -(mult_i * geltd));
        ckt.matrix(
            here.gNodeMid,
            here.gNodeMid,
            mixed((mult_i, geltd + gcrg), (mult_q, gcgmgmb)),
        );
        ckt.matrix(
            here.gNodeMid,
            here.dNodePrime,
            mixed((mult_i, gcrgd), (mult_q, gcgmdb)),
        );
        ckt.matrix(here.gNodeMid, here.gNodePrime, mult_i * gcrgg);
        ckt.matrix(
            here.gNodeMid,
            here.sNodePrime,
            mixed((mult_i, gcrgs), (mult_q, gcgmsb)),
        );
        ckt.matrix(
            here.gNodeMid,
            here.bNodePrime,
            mixed((mult_i, gcrgb), (mult_q, gcgmbb)),
        );
        ckt.matrix(here.dNodePrime, here.gNodeMid, mult_q * gcdgmb);
        ckt.matrix(here.gNodePrime, here.gNodeMid, -(mult_i * gcrg));
        ckt.matrix(here.sNodePrime, here.gNodeMid, mult_q * gcsgmb);
        ckt.matrix(here.bNodePrime, here.gNodeMid, mult_q * gcbgmb);
        ckt.matrix(
            here.gNodePrime,
            here.gNodePrime,
            mixed((mult_q, gcggb - ggtg), (mult_i, gIgtotg - gcrgg)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.dNodePrime,
            mixed((mult_q, gcgdb - ggtd), (mult_i, gIgtotd - gcrgd)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.sNodePrime,
            mixed((mult_q, gcgsb - ggts), (mult_i, gIgtots - gcrgs)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.bNodePrime,
            mixed((mult_q, gcgbb - ggtb), (mult_i, gIgtotb - gcrgb)),
        );
    } else {
        ckt.matrix(
            here.gNodePrime,
            here.gNodePrime,
            mixed((mult_q, gcggb - ggtg), (mult_i, gIgtotg)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.dNodePrime,
            mixed((mult_q, gcgdb - ggtd), (mult_i, gIgtotd)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.sNodePrime,
            mixed((mult_q, gcgsb - ggts), (mult_i, gIgtots)),
        );
        ckt.matrix(
            here.gNodePrime,
            here.bNodePrime,
            mixed((mult_q, gcgbb - ggtb), (mult_i, gIgtotb)),
        );
    }
    if model.rdsMod != 0 {
        ckt.matrix(here.dNode, here.gNodePrime, mult_i * gdtotg);
        ckt.matrix(here.dNode, here.sNodePrime, mult_i * gdtots);
        ckt.matrix(here.dNode, here.bNodePrime, mult_i * gdtotb);
        ckt.matrix(here.sNode, here.dNodePrime, mult_i * gstotd);
        ckt.matrix(here.sNode, here.gNodePrime, mult_i * gstotg);
        ckt.matrix(here.sNode, here.bNodePrime, mult_i * gstotb);
    }
    ckt.matrix(
        here.dNodePrime,
        here.dNodePrime,
        mixed(
            (
                mult_i,
                sum([gdpr, here.gds, here.gbd, -gdtotd, RevSum, gbdpdp, -gIdtotd]),
            ),
            (
                mult_q,
                partition_entry(
                    coupled,
                    gcddb,
                    [(T1, drain.partials.drain), (gcddb, 1.), (drain.value, ggtd)],
                ),
            ),
        ),
    );
    ckt.matrix(here.dNodePrime, here.dNode, -(mult_i * (gdpr + gdtot)));
    ckt.matrix(
        here.dNodePrime,
        here.gNodePrime,
        mixed(
            (mult_i, sum([Gm, -gdtotg, gbdpg, -gIdtotg])),
            (
                mult_q,
                partition_entry(
                    coupled,
                    gcdgb,
                    [(drain.value, ggtg), (T1, drain.partials.gate), (gcdgb, 1.)],
                ),
            ),
        ),
    );
    ckt.matrix(
        here.dNodePrime,
        here.sNodePrime,
        -(mixed(
            (mult_i, sum([here.gds, gdtots, gIdtots, FwdSum, -gbdpsp])),
            (
                -mult_q,
                partition_entry(
                    coupled,
                    gcdsb,
                    [
                        (drain.value, ggts),
                        (T1, drain.partials.source),
                        (gcdsb, 1.),
                    ],
                ),
            ),
        )),
    );
    ckt.matrix(
        here.dNodePrime,
        here.bNodePrime,
        -(mixed(
            (mult_i, sum([gjbd, gdtotb, -Gmbs, -gbdpb, gIdtotb])),
            (
                -mult_q,
                partition_entry(
                    coupled,
                    gcdbb,
                    [(drain.value, ggtb), (gcdbb, 1.), (T1, drain.partials.bulk)],
                ),
            ),
        )),
    );
    ckt.matrix(here.dNode, here.dNodePrime, -(mult_i * (gdpr - gdtotd)));
    ckt.matrix(here.dNode, here.dNode, mult_i * (gdpr + gdtot));
    ckt.matrix(
        here.sNodePrime,
        here.dNodePrime,
        -(mixed(
            (mult_i, sum([here.gds, gstotd, RevSum, -gbspdp, gIstotd])),
            (
                -mult_q,
                partition_entry(
                    coupled,
                    gcsdb,
                    [
                        (T1, source.partials.drain),
                        (source.value, ggtd),
                        (gcsdb, 1.),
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
                mult_q,
                partition_entry(
                    coupled,
                    gcsgb,
                    [
                        (gcsgb, 1.),
                        (source.value, ggtg),
                        (T1, source.partials.gate),
                    ],
                ),
            ),
            (mult_i, sum([gbspg, -Gm, -gstotg, -gIstotg])),
        ),
    );
    ckt.matrix(
        here.sNodePrime,
        here.sNodePrime,
        mixed(
            (
                mult_i,
                sum([gspr, here.gds, here.gbs, -gIstots, -gstots, FwdSum, gbspsp]),
            ),
            (
                mult_q,
                partition_entry(
                    coupled,
                    gcssb,
                    [
                        (source.value, ggts),
                        (T1, source.partials.source),
                        (gcssb, 1.),
                    ],
                ),
            ),
        ),
    );
    ckt.matrix(here.sNodePrime, here.sNode, -(mult_i * (gspr + gstot)));
    ckt.matrix(
        here.sNodePrime,
        here.bNodePrime,
        -(mixed(
            (mult_i, sum([gjbs, gstotb, Gmbs, -gbspb, gIstotb])),
            (
                -mult_q,
                partition_entry(
                    coupled,
                    gcsbb,
                    [
                        (gcsbb, 1.),
                        (source.value, ggtb),
                        (T1, source.partials.bulk),
                    ],
                ),
            ),
        )),
    );
    ckt.matrix(here.sNode, here.sNodePrime, -(mult_i * (gspr - gstots)));
    ckt.matrix(here.sNode, here.sNode, mult_i * (gspr + gstot));
    ckt.matrix(
        here.bNodePrime,
        here.dNodePrime,
        mixed((mult_q, gcbdb), (-mult_i, sum([gjbd, -gbbdp, gIbtotd]))),
    );
    ckt.matrix(
        here.bNodePrime,
        here.gNodePrime,
        mixed((mult_q, gcbgb), (-mult_i, here.gbgs + gIbtotg)),
    );
    ckt.matrix(
        here.bNodePrime,
        here.sNodePrime,
        mixed((mult_q, gcbsb), (-mult_i, sum([gjbs, -gbbsp, gIbtots]))),
    );
    ckt.matrix(
        here.bNodePrime,
        here.bNodePrime,
        mixed(
            (mult_i, sum([gjbd, gjbs, -here.gbbs, -gIbtotb])),
            (mult_q, gcbbb),
        ),
    );
    super::super::stamp_common::leakage(here, mult_i, |row, col, value| {
        ckt.matrix(row, col, value);
    });
    if here.rbodyMod != 0 {
        ckt.matrix(
            here.dNodePrime,
            here.dbNode,
            mixed((mult_q, gcdbdb), (-mult_i, here.gbd)),
        );
        ckt.matrix(
            here.sNodePrime,
            here.sbNode,
            -(mixed((mult_i, here.gbs), (-mult_q, gcsbsb))),
        );
        ckt.matrix(
            here.dbNode,
            here.dNodePrime,
            mixed((mult_q, gcdbdb), (-mult_i, here.gbd)),
        );
        ckt.matrix(
            here.dbNode,
            here.dbNode,
            mixed(
                (mult_i, here.gbd + here.grbpd + here.grbdb),
                (-mult_q, gcdbdb),
            ),
        );
        ckt.matrix(here.dbNode, here.bNodePrime, -(mult_i * here.grbpd));
        ckt.matrix(here.dbNode, here.bNode, -(mult_i * here.grbdb));
        ckt.matrix(here.bNodePrime, here.dbNode, -(mult_i * here.grbpd));
        ckt.matrix(here.bNodePrime, here.bNode, -(mult_i * here.grbpb));
        ckt.matrix(here.bNodePrime, here.sbNode, -(mult_i * here.grbps));
        ckt.matrix(
            here.bNodePrime,
            here.bNodePrime,
            mult_i * (here.grbpd + here.grbps + here.grbpb),
        );
        ckt.matrix(
            here.sbNode,
            here.sNodePrime,
            mixed((mult_q, gcsbsb), (-mult_i, here.gbs)),
        );
        ckt.matrix(here.sbNode, here.bNodePrime, -(mult_i * here.grbps));
        ckt.matrix(here.sbNode, here.bNode, -(mult_i * here.grbsb));
        ckt.matrix(
            here.sbNode,
            here.sbNode,
            mixed(
                (mult_i, here.gbs + here.grbps + here.grbsb),
                (-mult_q, gcsbsb),
            ),
        );
        ckt.matrix(here.bNode, here.dbNode, -(mult_i * here.grbdb));
        ckt.matrix(here.bNode, here.bNodePrime, -(mult_i * here.grbpb));
        ckt.matrix(here.bNode, here.sbNode, -(mult_i * here.grbsb));
        ckt.matrix(
            here.bNode,
            here.bNode,
            mult_i * (here.grbsb + here.grbdb + here.grbpb),
        );
    }
    if here.trnqsMod != 0 {
        ckt.matrix(here.qNode, here.qNode, m * (gqdef + here.gtau));
        ckt.matrix(here.qNode, here.gNodePrime, m * (ggtg - gcqgb));
        ckt.matrix(here.qNode, here.dNodePrime, m * (ggtd - gcqdb));
        ckt.matrix(here.qNode, here.sNodePrime, m * (ggts - gcqsb));
        ckt.matrix(here.qNode, here.bNodePrime, m * (ggtb - gcqbb));
        ckt.matrix(
            here.dNodePrime,
            here.qNode,
            mult_q * (drain.value * here.gtau),
        );
        ckt.matrix(
            here.sNodePrime,
            here.qNode,
            mult_q * (source.value * here.gtau),
        );
        ckt.matrix(here.gNodePrime, here.qNode, -(mult_q * (here.gtau)));
    }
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
