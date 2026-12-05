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

#[derive(Clone, Copy)]
struct PhysicalNodes {
    drain: i32,
    gate: i32,
    source: i32,
    body: i32,
    drain_external: i32,
    gate_external: i32,
    source_external: i32,
    body_external: i32,
    gate_middle: i32,
    drain_body: i32,
    source_body: i32,
}

impl PhysicalNodes {
    const fn new(here: &Instance) -> Self {
        let body = here.bNodePrime;
        Self {
            drain: here.dNodePrime,
            gate: here.gNodePrime,
            source: here.sNodePrime,
            body,
            drain_external: here.dNode,
            gate_external: here.gNodeExt,
            source_external: here.sNode,
            body_external: here.bNode,
            gate_middle: here.gNodeMid,
            drain_body: if here.rbodyMod == 0 {
                body
            } else {
                here.dbNode
            },
            source_body: if here.rbodyMod == 0 {
                body
            } else {
                here.sbNode
            },
        }
    }

    const fn oriented(self, mode: i32) -> (i32, i32) {
        if mode > 0 {
            (self.drain, self.source)
        } else {
            (self.source, self.drain)
        }
    }
}

struct PhysicalBias<S> {
    drain: S,
    gate: S,
    body: S,
    external_drain: S,
    external_source: S,
}

type BranchCurrents<S> = Vec<([i32; 2], S, Real)>;

/// Intrinsic storage and its optional independent charge-deficit equation.
struct ChannelStorage<S> {
    gate: S,
    bulk: S,
    drain: S,
    deficit: S,
    nqs_history: Option<[S; 2]>,
}

/// Terminal charges after attaching physical overlap and junction charge.
struct TerminalStorage<S> {
    gate: S,
    bulk: S,
    drain: S,
    middle: S,
    source: S,
    junctions: [S; 2],
    deficit: S,
    nqs_history: Option<[S; 2]>,
}

struct PhysicalAssembly<'a, S, F> {
    model: &'a Model,
    here: &'a Instance,
    size: &'a SizeParam,
    nodes: PhysicalNodes,
    bias: PhysicalBias<S>,
    voltage: &'a F,
}

impl<S: Constitutive, F: Fn(i32) -> S> PhysicalAssembly<'_, S, F> {
    fn drop(&self, a: i32, b: i32) -> S {
        (self.voltage)(a).add(&(self.voltage)(b).scale(-1.))
    }

    fn constant(&self, value: Real) -> S {
        self.bias.drain.constant(value)
    }

    fn currents(
        &self,
        leakage: leakage::Leakage<S>,
        [ibs, ibd]: [S; 2],
        [drain_conductance, source_conductance]: [S; 2],
        gate_conductance: &S,
    ) -> BranchCurrents<S> {
        let PhysicalNodes {
            drain: d,
            gate: g,
            source: s,
            body: b,
            drain_external: de,
            gate_external: ge,
            source_external: se,
            body_external: be,
            gate_middle: gm,
            drain_body: db,
            source_body: sb,
        } = self.nodes;
        let here = self.here;
        let (fd, fs) = self.nodes.oriented(here.mode);
        let current_scale = here.mult_i * here.m;
        let mut currents: BranchCurrents<S> = [
            ([fd, fs], leakage.channel),
            ([fd, b], leakage.substrate),
            ([d, b], leakage.gidl),
            ([s, b], leakage.gisl),
            ([g, fs], leakage.igcs),
            ([g, fd], leakage.igcd),
            ([g, s], leakage.igs),
            ([g, d], leakage.igd),
            ([g, b], leakage.igb),
            ([sb, s], ibs),
            ([db, d], ibd),
        ]
        .into_iter()
        .map(|(rows, law)| (rows, law, current_scale))
        .collect();
        let mut resistor = |a, b, conductance: S| {
            if a != b {
                currents.push((
                    [a, b],
                    self.drop(a, b).multiply(&conductance),
                    current_scale,
                ));
            }
        };
        if self.model.rdsMod == 0 {
            resistor(de, d, self.constant(here.drainConductance));
            resistor(se, s, self.constant(here.sourceConductance));
        } else {
            resistor(de, d, drain_conductance);
            resistor(se, s, source_conductance);
        }
        match here.rgateMod {
            1 => resistor(ge, g, self.constant(here.grgeltd)),
            2 => resistor(ge, g, gate_conductance.clone()),
            3 => {
                resistor(ge, gm, self.constant(here.grgeltd));
                resistor(gm, g, gate_conductance.clone());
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
                resistor(a, b, self.constant(conductance));
            }
        }
        currents
    }

    fn channel_storage(
        &self,
        intrinsic: charge::IntrinsicCharges<S>,
        gate_conductance: S,
        currents: &mut BranchCurrents<S>,
    ) -> SpiceResult<ChannelStorage<S>> {
        let here = self.here;
        let model = self.model;
        let mut gate = intrinsic.qgate;
        let mut bulk = intrinsic.qbulk;
        let deficit = if here.trnqsMod != 0 {
            (self.voltage)(here.qNode)
        } else {
            self.constant(0.)
        };
        let mut nqs_history = None;
        let drain = if here.trnqsMod != 0 {
            let qcheq = gate.clone().add(&bulk).scale(-1.);
            let qdump = deficit.clone().scale(NQS_SCALE);
            let oxide = oxide_area(model, self.size, here);
            let fraction = local_drain_fraction(model.xpart, oxide, &qcheq, intrinsic.qdrn)?;
            let relaxation = if model.xpart < 0. {
                self.constant(0.)
            } else {
                gate_conductance.divide_constant(oxide)?.multiply(&qdump)
            };
            let local_drain = relaxation.clone().multiply(&fraction);
            let local_source = relaxation.clone().add(&local_drain.clone().scale(-1.));
            let (fd, fs) = self.nodes.oriented(here.mode);
            let terminal_scale = here.mult_q * here.m;
            currents.extend([
                ([fd, self.nodes.gate], local_drain, terminal_scale),
                ([fs, self.nodes.gate], local_source, terminal_scale),
                ([here.qNode, node::GROUND], relaxation, here.m),
            ]);
            nqs_history = Some([qcheq, qdump]);
            // Intrinsic channel charge is represented by the augmented equation,
            // not by an additional quasi-static terminal capacitance.
            gate = self.constant(0.);
            bulk = self.constant(0.);
            self.constant(0.)
        } else if here.mode > 0 {
            intrinsic.qdrn
        } else {
            gate.clone().add(&bulk).add(&intrinsic.qdrn).scale(-1.)
        };
        Ok(ChannelStorage {
            gate,
            bulk,
            drain,
            deficit,
            nqs_history,
        })
    }

    fn terminal_storage(
        &self,
        intrinsic: ChannelStorage<S>,
        [qbs, qbd]: [S; 2],
    ) -> SpiceResult<TerminalStorage<S>> {
        let ChannelStorage {
            mut gate,
            mut bulk,
            mut drain,
            deficit,
            nqs_history,
        } = intrinsic;
        let here = self.here;
        let size = self.size;
        let nodes = self.nodes;
        let overlap_gate = if here.rgateMod == 3 {
            nodes.gate_middle
        } else {
            nodes.gate
        };
        let ov = |v: S, base, extra, kappa| -> SpiceResult<S> {
            if self.model.capMod == 0 {
                Ok(v.scale(base * here.nf))
            } else {
                Ok(overlap(v, base, extra, kappa)?.1.scale(here.nf))
            }
        };
        let qgd = ov(
            self.drop(overlap_gate, nodes.drain),
            size.cgdo,
            size.weffCV * size.cgdl,
            size.ckappad,
        )?;
        let qgs = ov(
            self.drop(overlap_gate, nodes.source),
            size.cgso,
            size.weffCV * size.cgsl,
            size.ckappas,
        )?;
        let qgb = self.drop(overlap_gate, nodes.body).scale(size.cgbo);
        let overlap_charge = qgd.clone().add(&qgs).add(&qgb);
        let middle = if here.rgateMod == 3 {
            overlap_charge
        } else {
            gate = gate.add(&overlap_charge);
            self.constant(0.)
        };
        bulk = bulk.add(&qgb.scale(-1.));
        drain = drain.add(&qgd.scale(-1.)).add(&qbd.clone().scale(-1.));
        if here.rbodyMod == 0 {
            bulk = bulk.add(&qbs).add(&qbd);
        }
        let mut source = gate.clone().add(&bulk).add(&drain).add(&middle).scale(-1.);
        if here.rbodyMod != 0 {
            source = source
                .add(&qbs.clone().scale(-1.))
                .add(&qbd.clone().scale(-1.));
        }
        Ok(TerminalStorage {
            gate,
            bulk,
            drain,
            middle,
            source,
            junctions: [qbs, qbd],
            deficit,
            nqs_history,
        })
    }

    fn point(
        &self,
        storage: TerminalStorage<S>,
        currents: BranchCurrents<S>,
    ) -> SpiceResult<PhysicalPoint<S>> {
        let TerminalStorage {
            gate,
            bulk,
            drain,
            middle,
            source,
            junctions: [qbs, qbd],
            deficit,
            nqs_history,
        } = storage;
        let here = self.here;
        let nodes = self.nodes;
        let bias = &self.bias;
        let auxiliary = vec![
            (state::VDS, bias.drain.primal()),
            (state::VGS, bias.gate.primal()),
            (state::VBS, bias.body.primal()),
            (state::VBD, self.drop(nodes.body, nodes.drain).primal()),
            (
                state::VGES,
                self.drop(nodes.gate_external, nodes.source).primal(),
            ),
            (
                state::VGMS,
                self.drop(nodes.gate_middle, nodes.source).primal(),
            ),
            (
                state::VDBS,
                self.drop(nodes.drain_body, nodes.source).primal(),
            ),
            (
                state::VDBD,
                self.drop(nodes.drain_body, nodes.drain).primal(),
            ),
            (
                state::VSBS,
                self.drop(nodes.source_body, nodes.source).primal(),
            ),
            (state::VSES, bias.external_source.primal()),
            (state::VDES, bias.external_drain.primal()),
            (state::QDEF, deficit.primal()),
            (state::QS, source.primal()),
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
                state::QB => bulk.clone(),
                state::QG => gate.clone(),
                state::QD => drain.clone(),
                state::QGMID => middle.clone(),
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
}

/// Evaluate at polarity-normalized voltages relative to source prime.
/// The caller maps aliases and applies current and charge multiplicities.
pub(in crate::devices::bsim4) fn evaluate<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &super::LoadParameters,
    gmin: Real,
    voltage: impl Fn(i32) -> S,
) -> SpiceResult<PhysicalPoint<S>> {
    let nodes = PhysicalNodes::new(here);
    let drop = |a, b| voltage(a).add(&voltage(b).scale(-1.));
    let bias = PhysicalBias {
        drain: drop(nodes.drain, nodes.source),
        gate: drop(nodes.gate, nodes.source),
        body: drop(nodes.body, nodes.source),
        external_drain: drop(nodes.drain_external, nodes.source),
        external_source: drop(nodes.source_external, nodes.source),
    };
    let junction_bias = junction::JunctionBias {
        source: drop(nodes.source_body, nodes.source),
        drain: drop(nodes.drain_body, nodes.drain),
    };
    let junction_currents =
        parameters
            .junctions
            .current_constitutive(here, gmin, &junction_bias)?;
    let electro = channel::electrostatics_constitutive(
        model,
        here,
        size,
        &parameters.electrostatics,
        bias.body.clone(),
        bias.gate.clone(),
        bias.drain.clone(),
    )?;
    let transport = channel::transport_constitutive(
        model,
        here,
        size,
        &parameters.transport,
        [
            bias.body.clone(),
            bias.gate.clone(),
            bias.drain.clone(),
            bias.external_drain.clone(),
            bias.external_source.clone(),
        ],
        &electro,
    )?;
    let leakage = leakage::evaluate_constitutive(
        model,
        here,
        size,
        [bias.body.clone(), bias.gate.clone(), bias.drain.clone()],
        &electro,
        &transport,
    )?;
    let intrinsic = charge::intrinsic_constitutive(model, here, size, true, &electro, &transport)?;
    let junction_charges =
        parameters
            .junctions
            .charge_constitutive(here, &junction_bias, |_, _| {})?;
    let assembly = PhysicalAssembly {
        model,
        here,
        size,
        nodes,
        bias,
        voltage: &voltage,
    };
    let mut currents = assembly.currents(
        leakage,
        junction_currents,
        [transport.drain_conductance, transport.source_conductance],
        &transport.gate_conductance,
    );
    let channel = assembly.channel_storage(intrinsic, transport.gate_conductance, &mut currents)?;
    let storage = assembly.terminal_storage(channel, junction_charges)?;
    assembly.point(storage, currents)
}
