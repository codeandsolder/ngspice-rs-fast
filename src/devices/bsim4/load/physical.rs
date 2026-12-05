//! Physical branch incidence, independent of companion integration.
//! All constitutive laws are shared with the reference DC/transient load.
use super::super::{
    host::node,
    nqs_partition::{NQS_SCALE, local_drain_fraction, oxide_area},
};
use super::{Instance, Model, SizeParam, channel, charge, junction, leakage, state};
use crate::devices::bsim_physics::overlap;
use crate::maths::taylor::Constitutive;
use crate::primitives::{Real, SpiceResult};

/// Independent physical histories are the node charges stored by the
/// reference load, not separate copies of the junction charge on both sides.
/// QD includes the negative drain junction charge even with body resistance.
pub(in crate::devices::bsim4) fn charge_layout(
    here: &Instance,
) -> impl Iterator<Item = (usize, [i32; 2])> {
    let source = here.sNodePrime;
    [
        Some((state::QB, [here.bNodePrime, source])),
        Some((state::QG, [here.gNodePrime, source])),
        Some((state::QD, [here.dNodePrime, source])),
        (here.rgateMod == 3).then_some((state::QGMID, [here.gNodeMid, source])),
        (here.rbodyMod != 0).then_some((state::QBS, [here.sbNode, source])),
        (here.rbodyMod != 0).then_some((state::QBD, [here.dbNode, source])),
        (here.trnqsMod != 0).then_some((state::QSTATE, [here.qNode, node::GROUND])),
    ]
    .into_iter()
    .flatten()
}

/// The hidden charge-deficit equation is normalized independently of the
/// electrical terminal currents and charges.
pub(in crate::devices::bsim4) const fn charge_multiplier(here: &Instance, slot: usize) -> Real {
    match slot {
        state::QSTATE => here.m,
        _ => here.mult_q * here.m,
    }
}

pub(in crate::devices::bsim4) const fn hidden_history(slot: usize) -> bool {
    slot == state::QSTATE
}

pub(in crate::devices::bsim4) struct PhysicalPoint<S> {
    pub(in crate::devices::bsim4) currents: Vec<([i32; 2], S, Real)>,
    pub(in crate::devices::bsim4) charges: Vec<(usize, [i32; 2], S)>,
    pub(in crate::devices::bsim4) auxiliary: Vec<(usize, Real)>,
    /// Separate reference companion observations; only their signed
    /// difference is independent physical storage.
    pub(in crate::devices::bsim4) nqs_history: Option<[S; 2]>,
}

/// Evaluate at polarity-normalized voltages relative to source prime.
/// The caller maps aliases and applies current and charge multiplicities.
#[expect(
    clippy::too_many_lines,
    reason = "keeps the physical current and charge incidence audit contiguous, including shared prime-node orientation and independent histories"
)]
pub(in crate::devices::bsim4) fn evaluate<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &super::LoadParameters,
    gmin: Real,
    voltage: impl Fn(i32) -> S,
) -> SpiceResult<PhysicalPoint<S>> {
    let d = here.dNodePrime;
    let g = here.gNodePrime;
    let s = here.sNodePrime;
    let b = here.bNodePrime;
    let de = here.dNode;
    let ge = here.gNodeExt;
    let se = here.sNode;
    let be = here.bNode;
    let gm = here.gNodeMid;
    let db = if here.rbodyMod == 0 { b } else { here.dbNode };
    let sb = if here.rbodyMod == 0 { b } else { here.sbNode };
    let drop = |a, b| voltage(a).add(&voltage(b).scale(-1.));
    let vd = drop(d, s);
    let vg = drop(g, s);
    let vb = drop(b, s);
    let external_drain = drop(de, s);
    let external_source = drop(se, s);
    let junction_bias = junction::JunctionBias {
        source: drop(sb, s),
        drain: drop(db, d),
    };
    let [ibs, ibd] = parameters
        .junctions
        .current_constitutive(here, gmin, &junction_bias)?;
    let electro = channel::electrostatics_constitutive(
        model,
        here,
        size,
        &parameters.electrostatics,
        vb.clone(),
        vg.clone(),
        vd.clone(),
    )?;
    let transport = channel::transport_constitutive(
        model,
        here,
        size,
        &parameters.transport,
        [
            vb.clone(),
            vg.clone(),
            vd.clone(),
            external_drain.clone(),
            external_source.clone(),
        ],
        &electro,
    )?;
    let currents = leakage::evaluate_constitutive(
        model,
        here,
        size,
        [vb.clone(), vg.clone(), vd.clone()],
        &electro,
        &transport,
    )?;
    let intrinsic = charge::intrinsic_constitutive(model, here, size, true, &electro, &transport)?;
    let [qbs, qbd] = parameters
        .junctions
        .charge_constitutive(here, &junction_bias, |_, _| {})?;
    let (fd, fs) = if here.mode > 0 { (d, s) } else { (s, d) };
    let current_scale = here.mult_i * here.m;
    let mut currents: Vec<_> = [
        ([fd, fs], currents.channel),
        ([fd, b], currents.substrate),
        ([d, b], currents.gidl),
        ([s, b], currents.gisl),
        ([g, fs], currents.igcs),
        ([g, fd], currents.igcd),
        ([g, s], currents.igs),
        ([g, d], currents.igd),
        ([g, b], currents.igb),
        ([sb, s], ibs),
        ([db, d], ibd),
    ]
    .into_iter()
    .map(|(rows, law)| (rows, law, current_scale))
    .collect();
    let mut resistor = |a, b, conductance: S| {
        if a != b {
            currents.push(([a, b], drop(a, b).multiply(&conductance), current_scale));
        }
    };
    let constant = |value| vd.constant(value);
    if model.rdsMod == 0 {
        resistor(de, d, constant(here.drainConductance));
        resistor(se, s, constant(here.sourceConductance));
    } else {
        resistor(de, d, transport.drain_conductance);
        resistor(se, s, transport.source_conductance);
    }
    match here.rgateMod {
        1 => resistor(ge, g, constant(here.grgeltd)),
        2 => resistor(ge, g, transport.gate_conductance.clone()),
        3 => {
            resistor(ge, gm, constant(here.grgeltd));
            resistor(gm, g, transport.gate_conductance.clone());
        }
        _ => {}
    }
    if here.rbodyMod != 0 {
        for (a, b, conductance) in [
            (db, b, here.grbpd),
            (sb, b, here.grbps),
            (b, be, here.grbpb),
            (db, be, here.grbdb),
            (sb, be, here.grbsb),
        ] {
            resistor(a, b, constant(conductance));
        }
    }

    // Intrinsic charges are oriented by the channel, whereas overlap
    // and junction charges are attached to the physical terminal sides.
    let mut qg = intrinsic.qgate;
    let mut qb = intrinsic.qbulk;
    let qdef = if here.trnqsMod != 0 {
        voltage(here.qNode)
    } else {
        constant(0.)
    };
    let mut nqs_history = None;
    let mut qd = if here.trnqsMod != 0 {
        let qcheq = qg.clone().add(&qb).scale(-1.);
        let qdump = qdef.clone().scale(NQS_SCALE);
        let oxide = oxide_area(model, size, here);
        let fraction = local_drain_fraction(model.xpart, oxide, &qcheq, intrinsic.qdrn)?;
        let relaxation = if model.xpart < 0. {
            constant(0.)
        } else {
            transport
                .gate_conductance
                .divide_constant(oxide)?
                .multiply(&qdump)
        };
        let local_drain = relaxation.clone().multiply(&fraction);
        let local_source = relaxation.clone().add(&local_drain.clone().scale(-1.));
        let terminal_scale = here.mult_q * here.m;
        currents.extend([
            ([fd, g], local_drain, terminal_scale),
            ([fs, g], local_source, terminal_scale),
            ([here.qNode, node::GROUND], relaxation, here.m),
        ]);
        nqs_history = Some([qcheq, qdump]);
        // Intrinsic channel charge is represented by the augmented equation,
        // not by an additional quasi-static terminal capacitance.
        qg = constant(0.);
        qb = constant(0.);
        constant(0.)
    } else if here.mode > 0 {
        intrinsic.qdrn
    } else {
        qg.clone().add(&qb).add(&intrinsic.qdrn).scale(-1.)
    };
    let overlap_gate = if here.rgateMod == 3 { gm } else { g };
    let ov = |v: S, base, extra, kappa| -> SpiceResult<S> {
        if model.capMod == 0 {
            Ok(v.scale(base * here.nf))
        } else {
            Ok(overlap(v, base, extra, kappa)?.1.scale(here.nf))
        }
    };
    let qgd = ov(
        drop(overlap_gate, d),
        size.cgdo,
        size.weffCV * size.cgdl,
        size.ckappad,
    )?;
    let qgs = ov(
        drop(overlap_gate, s),
        size.cgso,
        size.weffCV * size.cgsl,
        size.ckappas,
    )?;
    let qgb = drop(overlap_gate, b).scale(size.cgbo);
    let overlap_charge = qgd.clone().add(&qgs).add(&qgb);
    let qmid = if here.rgateMod == 3 {
        overlap_charge
    } else {
        qg = qg.add(&overlap_charge);
        constant(0.)
    };
    qb = qb.add(&qgb.scale(-1.));
    qd = qd.add(&qgd.scale(-1.)).add(&qbd.clone().scale(-1.));
    if here.rbodyMod == 0 {
        qb = qb.add(&qbs).add(&qbd);
    }
    let mut qs = qg.clone().add(&qb).add(&qd).add(&qmid).scale(-1.);
    if here.rbodyMod != 0 {
        qs = qs.add(&qbs.clone().scale(-1.)).add(&qbd.clone().scale(-1.));
    }
    let auxiliary = vec![
        (state::VDS, vd.primal()),
        (state::VGS, vg.primal()),
        (state::VBS, vb.primal()),
        (state::VBD, drop(b, d).primal()),
        (state::VGES, drop(ge, s).primal()),
        (state::VGMS, drop(gm, s).primal()),
        (state::VDBS, drop(db, s).primal()),
        (state::VDBD, drop(db, d).primal()),
        (state::VSBS, drop(sb, s).primal()),
        (state::VSES, external_source.primal()),
        (state::VDES, external_drain.primal()),
        (state::QDEF, qdef.primal()),
        (state::QS, qs.primal()),
    ];
    let mut point = PhysicalPoint {
        currents,
        charges: Vec::new(),
        auxiliary,
        nqs_history,
    };
    if here.rbodyMod == 0 {
        point
            .auxiliary
            .extend([(state::QBS, qbs.primal()), (state::QBD, qbd.primal())]);
    }
    // One incidence declaration for both storage binding and evaluation.
    for (slot, rows) in charge_layout(here) {
        let law = match slot {
            state::QB => qb.clone(),
            state::QG => qg.clone(),
            state::QD => qd.clone(),
            state::QGMID => qmid.clone(),
            state::QBS => qbs.clone(),
            state::QBD => qbd.clone(),
            state::QSTATE => {
                let [qeq, qdump] = point.nqs_history.as_ref().ok_or_else(|| {
                    crate::primitives::SpiceError::circuit("missing BSIM4 NQS history")
                })?;
                qdump.clone().add(&qeq.clone().scale(-1.))
            }
            _ => unreachable!("BSIM4 physical charge layout"),
        };
        point.charges.push((slot, rows, law));
    }
    Ok(point)
}
