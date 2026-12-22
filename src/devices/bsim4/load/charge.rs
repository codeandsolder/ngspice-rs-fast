//! Intrinsic charge and transient companion stages of b4ld.c.
use super::super::nqs_partition::{NQS_SCALE, NqsPartition, Orientation, oxide_area};
use super::{
    DELTA_3, DELTA_4, EXP_THRESHOLD, Instance, LoadCkt, MAX_EXP, MIN_EXP, Model, SizeParam,
    depletion_charge, mode, smooth_local_drain, smooth_positive, state,
};
use super::{
    bias::LoadBias,
    channel::{Electrostatics, Transport},
};
use crate::devices::bsim_physics::{
    CapZeroBias, CapZeroParameters, cap_zero, channel_inversion, charge_overdrive,
    effective_overdrive, thermal_softplus,
};
use crate::maths::taylor::{Constitutive, Local, branch_call};
use crate::primitives::SpiceResult;
use std::cmp::Ordering;

/// Intrinsic terminal charges before extrinsic overlap and junction assembly.
pub(super) struct IntrinsicCharges<S = f64> {
    pub(super) qbulk: S,
    pub(super) qdrn: S,
    pub(super) qgate: S,
}

/// Evaluate the intrinsic C-V model and charge-deficit equilibrium.
#[inline(never)]
pub(super) fn intrinsic(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    ckt: &mut dyn LoadCkt,
    bias: &LoadBias,
    electrostatics: &Electrostatics,
    transport: &Transport,
) -> SpiceResult<IntrinsicCharges> {
    let charges = intrinsic_constitutive(
        model,
        here,
        size,
        bias.charge_needed,
        electrostatics,
        transport,
    )?;
    if model.xpart >= 0. && bias.charge_needed && (here.trnqsMod != 0 || here.acnqsMod != 0) {
        let qcheq = -(charges.qbulk + charges.qgate);
        here.qchqs = qcheq;
        here.cqgb = -(here.cggb + here.cbgb);
        here.cqdb = -(here.cgdb + here.cbdb);
        here.cqsb = -(here.cgsb + here.cbsb);
        here.cqbb = -(here.cqgb + here.cqdb + here.cqsb);
        let coxwl = oxide_area(model, size, here);
        let rate = here.gcrg / coxwl;
        here.gtau = rate * NQS_SCALE;
        if here.acnqsMod != 0 {
            here.taunet = rate.recip();
        }
        ckt.set_state0(state::QCHEQ, qcheq);
        if ckt.mode() & mode::MODEINITTRAN != 0 {
            ckt.set_state1(state::QCHEQ, ckt.state0(state::QCHEQ));
        }
        if here.trnqsMod != 0 {
            ckt.integrate(0., state::QCHEQ)?;
        }
    }
    Ok(charges)
}

/// Constitutive intrinsic terminal charges. The only history-dependent
/// operation, the NQS equilibrium companion, belongs to the scalar host
/// wrapper rather than the shared quasi-static value law.
pub(super) fn intrinsic_constitutive<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    p: &SizeParam,
    compute: bool,
    electro: &Electrostatics<S>,
    transport: &Transport<S>,
) -> SpiceResult<IntrinsicCharges<S>> {
    if model.xpart < 0. || !compute {
        clear_intrinsic_state(here);
        return Ok(IntrinsicCharges {
            qgate: electro.gate_overdrive.constant(0.),
            qbulk: electro.gate_overdrive.constant(0.),
            qdrn: electro.gate_overdrive.constant(0.),
        });
    }

    let coordinates = CvCoordinates::new(model, here, p, electro, transport);
    let charges = if model.capMod == 0 {
        coordinates.cap_zero(p, model.xpart)?
    } else {
        coordinates.inversion(model, here, p, electro)?
    };
    Ok(publish_intrinsic_state(here, charges))
}

const fn clear_intrinsic_state(here: &mut Instance) {
    here.cgdb = 0.;
    here.cgsb = 0.;
    here.cggb = 0.;
    here.cddb = 0.;
    here.cdsb = 0.;
    here.cdgb = 0.;
    here.cbdb = 0.;
    here.cbsb = 0.;
    here.cbgb = 0.;
    here.csdb = 0.;
    here.cssb = 0.;
    here.csgb = 0.;
    here.cbbb = 0.;
    here.cdbb = 0.;
    here.csbb = 0.;
    here.cgbb = 0.;
    here.cqbb = 0.;
    here.cqgb = 0.;
    here.cqsb = 0.;
    here.cqdb = 0.;
    here.gtau = 0.;
}

fn terminal_charge_row([gate, drain, body]: [f64; 3]) -> [f64; 3] {
    [gate, drain, -(gate + drain + body)]
}

fn publish_intrinsic_state<S: Constitutive>(
    here: &mut Instance,
    [qgate, qbulk, qdrn]: [Local<S, 3>; 3],
) -> IntrinsicCharges<S> {
    [here.cggb, here.cgdb, here.cgsb] = terminal_charge_row(qgate.partials);
    [here.cbgb, here.cbdb, here.cbsb] = terminal_charge_row(qbulk.partials);
    [here.cdgb, here.cddb, here.cdsb] = terminal_charge_row(qdrn.partials);
    here.csgb = -here.cggb - here.cdgb - here.cbgb;
    here.csdb = -here.cgdb - here.cddb - here.cbdb;
    here.cssb = -here.cgsb - here.cdsb - here.cbsb;
    here.cgbb = -here.cgdb - here.cggb - here.cgsb;
    here.cdbb = -here.cddb - here.cdgb - here.cdsb;
    here.cbbb = -here.cbgb - here.cbdb - here.cbsb;
    here.csbb = -here.cgbb - here.cdbb - here.cbbb;
    here.qgate = qgate.primal();
    here.qbulk = qbulk.primal();
    here.qdrn = qdrn.primal();
    here.qsrc = -(here.qgate + here.qbulk + here.qdrn);
    IntrinsicCharges {
        qgate: qgate.value,
        qbulk: qbulk.value,
        qdrn: qdrn.value,
    }
}

/// Reference C-V coordinates carry the effective-body chain at their input.
struct CvCoordinates<S> {
    gate: Local<S, 3>,
    body_cv: Local<S, 3>,
    root: Local<S, 3>,
    drain: Local<S, 3>,
    bulk: Local<S, 3>,
    area: f64,
}

impl<S: Constitutive> CvCoordinates<S> {
    fn new(
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &Electrostatics<S>,
        transport: &Transport<S>,
    ) -> Self {
        // Reference C-V coordinate basis: oriented physical gate, drain and
        // body voltages (the effective-body chain is included at the input).
        let body_partial = electro.effective_body_partial;
        let body = Local::new(
            electro.effective_body_voltage.clone(),
            [0., 0., body_partial],
        );
        let raw_body = Local::new(electro.oriented_body_voltage.clone(), [0., 0., 1.]);
        let surface = Local::new(
            electro.surface_potential_value.clone(),
            [0., 0., electro.surface_body_partial * body_partial],
        );
        let root = Local::new(
            electro.surface_root.clone(),
            [0., 0., electro.surface_root_body_partial * body_partial],
        );
        let gate = Local::new(
            electro.effective_gate_voltage.clone(),
            [electro.effective_gate_partial, 0., 0.],
        );
        let drain = Local::new(electro.oriented_drain_voltage.clone(), [0., 1., 0.]);
        let bulk = Local::new(
            transport.charge_bulk_factor.clone(),
            [0., 0., transport.charge_bulk_body_partial * body_partial],
        )
        .scale(p.abulkCVfactor);
        let area = model.coxe * p.weffCV * p.leffCV * here.nf;
        let body_cv = if body.compare(0.) == Some(Ordering::Less) {
            if model.capMod == 0 { raw_body } else { body }
        } else {
            surface.scale(-1.).offset(p.phi)
        };
        Self {
            gate,
            body_cv,
            root,
            drain,
            bulk,
            area,
        }
    }

    fn cap_zero(self, p: &SizeParam, partition: f64) -> SpiceResult<[Local<S, 3>; 3]> {
        let Self {
            gate,
            body_cv,
            root,
            drain,
            bulk,
            area,
        } = self;
        let surface = root.scale(p.k1ox);
        let parts = cap_zero(
            &CapZeroBias {
                gate: gate.value.clone(),
                body_cv: body_cv.value.clone(),
                surface: surface.value.clone(),
                drain: drain.value.clone(),
                bulk_factor: bulk.value.clone(),
            },
            CapZeroParameters {
                flatband: p.vfbcv,
                phi: p.phi,
                body_effect: p.k1ox,
                oxide_area: area,
                partition,
            },
        )?;
        Ok(parts.map(|part| part.into_local([&gate, &body_cv, &surface, &drain, &bulk])))
    }

    fn inversion(
        self,
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &Electrostatics<S>,
    ) -> SpiceResult<[Local<S, 3>; 3]> {
        let Self {
            gate,
            body_cv,
            drain,
            bulk,
            area,
            ..
        } = self;
        let overdrive = cv_overdrive(model, p, electro)?;
        let flatband_argument = gate
            .clone()
            .scale(-1.)
            .add(&body_cv)
            .offset(here.vfbzb - DELTA_3);
        let (flatband_shift, _) = branch_call!(
            flatband_argument,
            smooth_positive(flatband_argument, DELTA_3 * here.vfbzb.abs())
        )?;
        let flatband = flatband_shift.clone().scale(-1.).offset(here.vfbzb);
        let effective_area = accumulation_area(model, here, p, electro, &gate, &body_cv, area)?;
        let accumulation = effective_area.clone().multiply(&flatband_shift).scale(-1.);
        let depletion_argument = gate
            .add(&flatband.scale(-1.))
            .add(&body_cv.scale(-1.))
            .add(&overdrive.clone().scale(-1.));
        let (depletion, _) = branch_call!(
            depletion_argument,
            depletion_charge(p.k1ox, depletion_argument)
        )?;
        let depletion = effective_area.clone().multiply(&depletion);
        let (inversion_overdrive, inversion_area) =
            inversion_area(model, here, p, electro, overdrive, effective_area, area)?;
        let saturation = inversion_overdrive.clone().divide(&bulk)?;
        let effective = branch_call!(saturation, smooth_local_drain(saturation, drain, DELTA_4))?
            .effective()?;
        let [inversion, bulk, source] = channel_inversion(
            &inversion_overdrive.value,
            &effective.value,
            &bulk.value,
            &inversion_area.value,
            model.xpart,
            1e-20,
        )?
        .map(|part| part.into_local([&inversion_overdrive, &effective, &bulk, &inversion_area]));
        let accumulated = accumulation.add(&depletion);
        let qbulk = bulk.add(&accumulated.scale(-1.));
        let qgate = inversion.clone().add(&qbulk.clone().scale(-1.));
        let qdrn = inversion.add(&source).scale(-1.);
        Ok([qgate, qbulk, qdrn])
    }
}

fn cv_overdrive<S: Constitutive>(
    model: &Model,
    p: &SizeParam,
    electro: &Electrostatics<S>,
) -> SpiceResult<Local<S, 3>> {
    let body_partial = electro.effective_body_partial;
    let vgst = Local::new(
        electro.gate_overdrive.clone(),
        [
            electro.effective_gate_partial,
            -electro.threshold_drain_partial,
            -electro.threshold_body_partial * body_partial,
        ],
    );
    let slope = Local::new(
        electro.n.clone(),
        [
            0.,
            electro.slope_drain_partial,
            electro.slope_body_partial * body_partial,
        ],
    );
    let (overdrive, _, _) = if model.cvchargeMod == 0 {
        branch_call!(
            vgst,
            thermal_softplus(
                &vgst.offset(-p.voffcv),
                &slope.scale(p.noff),
                electro.thermal_voltage
            )
        )?
    } else {
        branch_call!(
            vgst,
            effective_overdrive(
                &vgst,
                &slope,
                electro.thermal_voltage,
                p.mstarcv,
                p.voffcbncv,
                model.coxe / p.cdep0,
            )
        )?
    };
    Ok(overdrive)
}

/// Accumulation/depletion charge centroid, including the clamp continuations.
fn accumulation_area<S: Constitutive>(
    model: &Model,
    here: &Instance,
    p: &SizeParam,
    electro: &Electrostatics<S>,
    gate: &Local<S, 3>,
    body_cv: &Local<S, 3>,
    area: f64,
) -> SpiceResult<Local<S, 3>> {
    let c = |x| Local::new(electro.gate_overdrive.constant(x), [0.; 3]);
    let effective_area = if model.capMod == 1 {
        c(area)
    } else {
        let field = gate
            .clone()
            .add(&body_cv.clone().scale(-1.))
            .offset(-here.vfbzb)
            .scale(p.acde / (1e8 * here.toxp));
        let centroid = if field.compare(-EXP_THRESHOLD) != Some(Ordering::Greater) {
            c(p.ldeb * MIN_EXP)
        } else if field.compare(EXP_THRESHOLD) != Some(Ordering::Less) {
            c(p.ldeb * MAX_EXP)
        } else {
            field.exp().scale(p.ldeb)
        };
        let centroid = branch_call!(
            centroid,
            smooth_local_drain(c(p.ldeb), centroid, 1e-3 * here.toxp)
        )?
        .effective()?;
        let oxide = centroid
            .scale(here.coxp)
            .offset(electro.epssub)
            .scaled_reciprocal(electro.epssub * here.coxp)?;
        oxide.scale(area / model.coxe)
    };
    Ok(effective_area)
}

/// Inversion centroid and quantum overdrive share the same oxide law.
fn inversion_area<S: Constitutive>(
    model: &Model,
    here: &Instance,
    p: &SizeParam,
    electro: &Electrostatics<S>,
    overdrive: Local<S, 3>,
    effective_area: Local<S, 3>,
    area: f64,
) -> SpiceResult<(Local<S, 3>, Local<S, 3>)> {
    let (inversion_overdrive, inversion_area) = if model.capMod == 1 {
        (overdrive, effective_area)
    } else {
        let field = overdrive
            .clone()
            .offset(here.vtfbphi2)
            .scale(1. / (2e8 * here.toxp));
        let power = field.ln()?.scale(model.bdos * 0.7).exp();
        let centroid = power.offset(1.).scaled_reciprocal(model.ados * 1.9e-9)?;
        let oxide = centroid
            .scale(here.coxp)
            .offset(electro.epssub)
            .scaled_reciprocal(electro.epssub * here.coxp)?;
        let (adjusted, _) = charge_overdrive(
            overdrive,
            p.k1ox,
            p.moin,
            electro.thermal_voltage,
            p.sqrtPhi,
        )?;
        (adjusted, oxide.scale(area / model.coxe))
    };
    Ok((inversion_overdrive, inversion_area))
}

/// Charge companion RHS current contributions.
#[derive(Clone, Copy, Default)]
pub(super) struct ChargeCurrents {
    pub(super) ceqqb: f64,
    pub(super) ceqqd: f64,
    pub(super) ceqqg: f64,
    pub(super) ceqqgmid: f64,
    pub(super) ceqqjd: f64,
    pub(super) ceqqjs: f64,
}

/// Terminal and internal-node companion conductances.
#[derive(Default)]
pub(super) struct CapacitanceStamp {
    pub(super) gcbbb: f64,
    pub(super) gcbdb: f64,
    pub(super) gcbgb: f64,
    pub(super) gcbgmb: f64,
    pub(super) gcbsb: f64,
    pub(super) gcdbb: f64,
    pub(super) gcdbdb: f64,
    pub(super) gcddb: f64,
    pub(super) gcdgb: f64,
    pub(super) gcdgmb: f64,
    pub(super) gcdsb: f64,
    pub(super) gcgbb: f64,
    pub(super) gcgdb: f64,
    pub(super) gcggb: f64,
    pub(super) gcgmbb: f64,
    pub(super) gcgmdb: f64,
    pub(super) gcgmgmb: f64,
    pub(super) gcgmsb: f64,
    pub(super) gcgsb: f64,
    pub(super) gcsbb: f64,
    pub(super) gcsbsb: f64,
    pub(super) gcsdb: f64,
    pub(super) gcsgb: f64,
    pub(super) gcsgmb: f64,
    pub(super) gcssb: f64,
}

/// Non-quasi-static charge-deficit conductances and partition derivatives.
#[derive(Default)]
pub(super) struct NqsStamp {
    pub(super) partition_coupled: bool,
    pub(super) partition: NqsPartition,
    pub(super) cqcheq: f64,
    pub(super) cqdef: f64,
    pub(super) gcqbb: f64,
    pub(super) gcqdb: f64,
    pub(super) gcqgb: f64,
    pub(super) gcqsb: f64,
    pub(super) ggtb: f64,
    pub(super) ggtd: f64,
    pub(super) ggtg: f64,
    pub(super) ggts: f64,
    pub(super) gqdef: f64,
}

/// Companion terms required for the final ordered stamp.
pub(super) struct Companion {
    pub(super) currents: ChargeCurrents,
    pub(super) capacitance: CapacitanceStamp,
    pub(super) nqs: NqsStamp,
}

impl Companion {
    /// C line850: no time-dependent companion contributions. DC sweep
    /// callers still prepare and store the intrinsic/extrinsic charge state
    /// before entering this path. NQS keeps its equilibrium rate.
    fn inactive(model: &Model, here: &mut Instance, size: &SizeParam) -> Self {
        here.gtau = if here.trnqsMod != 0 {
            let oxide_area = oxide_area(model, size, here);
            (here.gcrg / oxide_area) * NQS_SCALE
        } else {
            0.
        };
        let partition = NqsPartition::quasi_static(Orientation::from_forward(here.mode > 0));
        Self {
            currents: ChargeCurrents::default(),
            capacitance: CapacitanceStamp::default(),
            nqs: NqsStamp {
                partition,
                ..NqsStamp::default()
            },
        }
    }
}

/// Overlap derivatives and charges in physical drain/source coordinates.
struct OverlapCharges {
    drain_capacitance: f64,
    source_capacitance: f64,
    drain_charge: f64,
    source_charge: f64,
}

impl OverlapCharges {
    #[expect(
        clippy::float_cmp,
        reason = "The single-finger multiplicative identity is exact; nearby fractional finger counts must still scale charge and capacitance."
    )]
    fn evaluate(
        model: &Model,
        here: &mut Instance,
        size: &SizeParam,
        bias: &LoadBias,
    ) -> SpiceResult<Self> {
        let (gate_drain_voltage, gate_source_voltage) = if here.rgateMod == 3 {
            (bias.vgmd, bias.vgms)
        } else {
            (bias.vgd, bias.vgs)
        };
        let (mut drain_capacitance, mut drain_charge, mut source_capacitance, mut source_charge);
        if model.capMod == 0 {
            drain_capacitance = size.cgdo;
            drain_charge = size.cgdo * gate_drain_voltage;
            source_capacitance = size.cgso;
            source_charge = size.cgso * gate_source_voltage;
        } else {
            (drain_capacitance, drain_charge) = crate::devices::bsim_physics::overlap(
                gate_drain_voltage,
                size.cgdo,
                size.weffCV * size.cgdl,
                size.ckappad,
            )?;
            (source_capacitance, source_charge) = crate::devices::bsim_physics::overlap(
                gate_source_voltage,
                size.cgso,
                size.weffCV * size.cgsl,
                size.ckappas,
            )?;
        }
        if here.nf != 1.0 {
            drain_capacitance *= here.nf;
            source_capacitance *= here.nf;
            drain_charge *= here.nf;
            source_charge *= here.nf;
        }
        here.cgdo = drain_capacitance;
        here.qgdo = drain_charge;
        here.cgso = source_capacitance;
        here.qgso = source_charge;
        Ok(Self {
            drain_capacitance,
            source_capacitance,
            drain_charge,
            source_charge,
        })
    }
}

/// Physical terminal charges after orientation and overlap assembly.
struct TerminalCharges {
    gate: f64,
    bulk: f64,
    drain: f64,
    source: f64,
    mid_gate: f64,
}

impl From<&IntrinsicCharges> for TerminalCharges {
    fn from(charges: &IntrinsicCharges) -> Self {
        Self {
            gate: charges.qgate,
            bulk: charges.qbulk,
            drain: charges.qdrn,
            source: 0.,
            mid_gate: 0.,
        }
    }
}

impl TerminalCharges {
    fn publish(&self, here: &Instance, ckt: &mut dyn LoadCkt, qdef: f64) -> SpiceResult<()> {
        if here.trnqsMod != 0 {
            ckt.set_state0(state::QCDUMP, qdef * NQS_SCALE);
            if (ckt.mode() & mode::MODEINITTRAN) != 0 {
                ckt.set_state1(state::QCDUMP, ckt.state0(state::QCDUMP));
            }
            ckt.integrate(0.0, state::QCDUMP)?;
        }
        ckt.set_state0(state::QG, self.gate);
        ckt.set_state0(state::QD, self.drain - ckt.state0(state::QBD));
        ckt.set_state0(state::QS, self.source - ckt.state0(state::QBS));
        if here.rgateMod == 3 {
            ckt.set_state0(state::QGMID, self.mid_gate);
        }
        if here.rbodyMod == 0 {
            ckt.set_state0(
                state::QB,
                self.bulk + ckt.state0(state::QBD) + ckt.state0(state::QBS),
            );
        } else {
            ckt.set_state0(state::QB, self.bulk);
        }
        Ok(())
    }
}

/// Retain the C accumulation order, including orientation-specific sums.
/// In particular the forward NQS source charge is a conservation residual,
/// not an independent negation of the source overlap charge.
struct ChargeAssembly<'a> {
    capacitance: CapacitanceStamp,
    nqs: NqsStamp,
    charges: TerminalCharges,
    overlap: &'a OverlapCharges,
    bias: &'a LoadBias,
    ag0: f64,
    cgbo: f64,
}

impl ChargeAssembly<'_> {
    fn middle_gate(&mut self) -> f64 {
        let cap = &mut self.capacitance;
        let OverlapCharges {
            drain_capacitance,
            source_capacitance,
            drain_charge,
            source_charge,
        } = *self.overlap;
        let ag0 = self.ag0;
        cap.gcgmgmb = (drain_capacitance + source_capacitance + self.cgbo) * ag0;
        cap.gcgmdb = -drain_capacitance * ag0;
        cap.gcgmsb = -source_capacitance * ag0;
        cap.gcgmbb = -self.cgbo * ag0;
        cap.gcdgmb = cap.gcgmdb;
        cap.gcsgmb = cap.gcgmsb;
        cap.gcbgmb = cap.gcgmbb;
        let qgmb = self.cgbo * self.bias.vgmb;
        self.charges.mid_gate = drain_charge + source_charge + qgmb;
        qgmb
    }

    fn quasi_static(&mut self, here: &Instance, forward: bool) {
        let OverlapCharges {
            drain_capacitance,
            source_capacitance,
            drain_charge,
            source_charge,
        } = *self.overlap;
        let ag0 = self.ag0;
        let (drain_gate_partial, source_gate_partial) = if forward {
            (here.cgdb, here.cgsb)
        } else {
            (here.cgsb, here.cgdb)
        };
        if forward {
            self.charges.drain -= drain_charge;
        } else {
            self.charges.source = self.charges.drain - source_charge;
        }
        if here.rgateMod == 3 {
            self.charges.bulk -= self.middle_gate();
            let cap = &mut self.capacitance;
            cap.gcggb = here.cggb * ag0;
            cap.gcgdb = drain_gate_partial * ag0;
            cap.gcgsb = source_gate_partial * ag0;
            cap.gcgbb = -(cap.gcggb + cap.gcgdb + cap.gcgsb);
            if forward {
                cap.gcdgb = here.cdgb * ag0;
                cap.gcsgb = -(here.cggb + here.cbgb + here.cdgb) * ag0;
            } else {
                cap.gcdgb = -(here.cggb + here.cbgb + here.cdgb) * ag0;
                cap.gcsgb = here.cdgb * ag0;
            }
            cap.gcbgb = here.cbgb * ag0;
            let charge = &mut self.charges;
            if forward {
                charge.source = -(charge.gate + charge.mid_gate + charge.bulk + charge.drain);
            } else {
                charge.drain = -(charge.gate + charge.mid_gate + charge.bulk + charge.source);
            }
        } else {
            let cap = &mut self.capacitance;
            cap.gcggb = (here.cggb + drain_capacitance + source_capacitance + self.cgbo) * ag0;
            cap.gcgdb = (drain_gate_partial - drain_capacitance) * ag0;
            cap.gcgsb = (source_gate_partial - source_capacitance) * ag0;
            cap.gcgbb = -(cap.gcggb + cap.gcgdb + cap.gcgsb);
            if forward {
                cap.gcdgb = (here.cdgb - drain_capacitance) * ag0;
                cap.gcsgb = -(here.cggb + here.cbgb + here.cdgb + source_capacitance) * ag0;
            } else {
                cap.gcdgb = -(here.cggb + here.cbgb + here.cdgb + drain_capacitance) * ag0;
                cap.gcsgb = (here.cdgb - source_capacitance) * ag0;
            }
            cap.gcbgb = (here.cbgb - self.cgbo) * ag0;
            let qgb = self.cgbo * self.bias.vgb;
            let charge = &mut self.charges;
            charge.gate += drain_charge + source_charge + qgb;
            charge.bulk -= qgb;
            if forward {
                charge.source = -(charge.gate + charge.bulk + charge.drain);
            } else {
                charge.drain = -(charge.gate + charge.bulk + charge.source);
            }
        }
        self.quasi_static_junctions(here, forward);
    }

    #[expect(
        clippy::suboptimal_flops,
        reason = "Body resistance moves separately rounded junction terms between companion rows in the established reference accumulation order."
    )]
    fn quasi_static_junctions(&mut self, here: &Instance, forward: bool) {
        let cap = &mut self.capacitance;
        let ag0 = self.ag0;
        let OverlapCharges {
            drain_capacitance,
            source_capacitance,
            ..
        } = *self.overlap;
        if forward {
            cap.gcddb = (here.cddb + here.capbd + drain_capacitance) * ag0;
            cap.gcdsb = here.cdsb * ag0;
            cap.gcsdb = -(here.cgdb + here.cbdb + here.cddb) * ag0;
            cap.gcssb =
                (here.capbs + source_capacitance - (here.cgsb + here.cbsb + here.cdsb)) * ag0;
        } else {
            cap.gcddb =
                (here.capbd + drain_capacitance - (here.cgsb + here.cbsb + here.cdsb)) * ag0;
            cap.gcdsb = -(here.cgdb + here.cbdb + here.cddb) * ag0;
            cap.gcsdb = here.cdsb * ag0;
            cap.gcssb = (here.cddb + here.capbs + source_capacitance) * ag0;
        }
        let (bulk_drain_partial, bulk_source_partial) = if forward {
            (here.cbdb, here.cbsb)
        } else {
            (here.cbsb, here.cbdb)
        };
        if here.rbodyMod == 0 {
            cap.gcdbb = -(cap.gcdgb + cap.gcddb + cap.gcdsb + cap.gcdgmb);
            cap.gcsbb = -(cap.gcsgb + cap.gcsdb + cap.gcssb + cap.gcsgmb);
            cap.gcbdb = (bulk_drain_partial - here.capbd) * ag0;
            cap.gcbsb = (bulk_source_partial - here.capbs) * ag0;
        } else {
            if forward {
                cap.gcdbb = -(here.cddb + here.cdgb + here.cdsb) * ag0;
                cap.gcsbb = -(cap.gcsgb + cap.gcsdb + cap.gcssb + cap.gcsgmb) + here.capbs * ag0;
            } else {
                cap.gcdbb = -(cap.gcdgb + cap.gcddb + cap.gcdsb + cap.gcdgmb) + here.capbd * ag0;
                cap.gcsbb = -(here.cddb + here.cdgb + here.cdsb) * ag0;
            }
            cap.gcbdb = bulk_drain_partial * ag0;
            cap.gcbsb = bulk_source_partial * ag0;
            cap.gcdbdb = -here.capbd * ag0;
            cap.gcsbsb = -here.capbs * ag0;
        }
        let (first, second) = if forward {
            (cap.gcbdb, cap.gcbgb)
        } else {
            (cap.gcbgb, cap.gcbdb)
        };
        cap.gcbbb = -(first + second + cap.gcbsb + cap.gcbgmb);
    }

    fn non_quasi_static(&mut self, here: &mut Instance, forward: bool, nqs_scale: f64) {
        let ag0 = self.ag0;
        let nqs = &mut self.nqs;
        here.gtg = nqs_scale * here.gcrgg;
        nqs.ggtg = here.gtg;
        if forward {
            here.gtd = nqs_scale * here.gcrgd;
            nqs.ggtd = here.gtd;
            here.gts = nqs_scale * here.gcrgs;
            nqs.ggts = here.gts;
        } else {
            here.gts = nqs_scale * here.gcrgd;
            nqs.ggts = here.gts;
            here.gtd = nqs_scale * here.gcrgs;
            nqs.ggtd = here.gtd;
        }
        here.gtb = nqs_scale * here.gcrgb;
        nqs.ggtb = here.gtb;
        nqs.gqdef = NQS_SCALE * ag0;
        nqs.gcqgb = here.cqgb * ag0;
        let (equilibrium_drain_partial, equilibrium_source_partial) = if forward {
            (here.cqdb, here.cqsb)
        } else {
            (here.cqsb, here.cqdb)
        };
        nqs.gcqdb = equilibrium_drain_partial * ag0;
        nqs.gcqsb = equilibrium_source_partial * ag0;
        nqs.gcqbb = here.cqbb * ag0;
        let OverlapCharges {
            drain_capacitance,
            source_capacitance,
            drain_charge,
            source_charge,
        } = *self.overlap;
        self.charges.gate = 0.;
        self.charges.bulk = 0.;
        if here.rgateMod == 3 {
            self.charges.bulk = -self.middle_gate();
        } else {
            let cap = &mut self.capacitance;
            cap.gcggb = (drain_capacitance + source_capacitance + self.cgbo) * ag0;
            cap.gcgdb = -drain_capacitance * ag0;
            cap.gcgsb = -source_capacitance * ag0;
            cap.gcgbb = -self.cgbo * ag0;
            cap.gcdgb = cap.gcgdb;
            cap.gcsgb = cap.gcgsb;
            cap.gcbgb = cap.gcgbb;
            let qgb = self.cgbo * self.bias.vgb;
            self.charges.gate = drain_charge + source_charge + qgb;
            self.charges.bulk = -qgb;
        }
        let charge = &mut self.charges;
        charge.drain = -drain_charge;
        charge.source = if !forward {
            -source_charge
        } else if here.rgateMod == 3 {
            -(charge.mid_gate + charge.bulk + charge.drain)
        } else {
            -(charge.gate + charge.bulk + charge.drain)
        };
        let cap = &mut self.capacitance;
        cap.gcddb = (here.capbd + drain_capacitance) * ag0;
        cap.gcssb = (here.capbs + source_capacitance) * ag0;
        if here.rbodyMod == 0 {
            cap.gcdbb = -(cap.gcdgb + cap.gcddb + cap.gcdgmb);
            cap.gcsbb = -(cap.gcsgb + cap.gcssb + cap.gcsgmb);
            cap.gcbdb = -here.capbd * ag0;
            cap.gcbsb = -here.capbs * ag0;
        } else {
            cap.gcdbdb = -here.capbd * ag0;
            cap.gcsbsb = -here.capbs * ag0;
        }
        cap.gcbbb = -(cap.gcbdb + cap.gcbgb + cap.gcbsb + cap.gcbgmb);
    }

    /// C line860: turn the integrated histories into the ordered RHS terms.
    #[expect(
        clippy::suboptimal_flops,
        reason = "Preserve the audited order and separate product rounding of the affine companion and NQS charge-current reductions."
    )]
    fn finish(mut self, here: &Instance, ckt: &mut dyn LoadCkt) -> Companion {
        let &LoadBias {
            qdef,
            vbd,
            vbd_jct,
            vbs,
            vbs_jct,
            vgb,
            vgmb,
            ..
        } = self.bias;
        let cap = &self.capacitance;
        let nqs = &mut self.nqs;
        let cqgate = ckt.state0(state::CQG);
        let cqbody = ckt.state0(state::CQB);
        let cqdrn = ckt.state0(state::CQD);
        let mut currents = ChargeCurrents {
            ceqqg: cqgate - cap.gcggb * vgb + cap.gcgdb * vbd + cap.gcgsb * vbs,
            ceqqd: cqdrn - cap.gcdgb * vgb - cap.gcdgmb * vgmb + (cap.gcddb + cap.gcdbdb) * vbd
                - cap.gcdbdb * vbd_jct
                + cap.gcdsb * vbs,
            ceqqb: cqbody - cap.gcbgb * vgb - cap.gcbgmb * vgmb + cap.gcbdb * vbd + cap.gcbsb * vbs,
            ..ChargeCurrents::default()
        };
        if here.rgateMod == 3 {
            currents.ceqqgmid = ckt.state0(state::CQGMID) + cap.gcgmdb * vbd + cap.gcgmsb * vbs
                - cap.gcgmgmb * vgmb;
        }
        if here.rbodyMod != 0 {
            currents.ceqqjs = ckt.state0(state::CQBS) + cap.gcsbsb * vbs_jct;
            currents.ceqqjd = ckt.state0(state::CQBD) + cap.gcdbdb * vbd_jct;
        }
        if here.trnqsMod != 0 {
            let gate_current = nqs.ggtg * vgb - nqs.ggtd * vbd - nqs.ggts * vbs;
            currents.ceqqg += gate_current;
            let relaxation = qdef * here.gtau;
            currents.ceqqd -= nqs.partition.drain.value * gate_current
                + relaxation
                    * (nqs.partition.drain.partials.gate * vgb
                        - nqs.partition.drain.partials.drain * vbd
                        - nqs.partition.drain.partials.source * vbs);
            nqs.cqdef = ckt.state0(state::CQCDUMP) - nqs.gqdef * qdef;
            nqs.cqcheq = ckt.state0(state::CQCHEQ)
                - (nqs.gcqgb * vgb - nqs.gcqdb * vbd - nqs.gcqsb * vbs)
                + gate_current;
        }
        copy_companion_history(here, ckt, true);
        Companion {
            currents,
            capacitance: self.capacitance,
            nqs: self.nqs,
        }
    }
}

/// Reference order is bulk, gate, drain, optional middle gate, then junctions.
fn companion_slots(here: &Instance) -> impl Iterator<Item = (usize, usize)> {
    [
        Some((state::QB, state::CQB)),
        Some((state::QG, state::CQG)),
        Some((state::QD, state::CQD)),
        (here.rgateMod == 3).then_some((state::QGMID, state::CQGMID)),
        (here.rbodyMod != 0).then_some((state::QBS, state::CQBS)),
        (here.rbodyMod != 0).then_some((state::QBD, state::CQBD)),
    ]
    .into_iter()
    .flatten()
}

fn copy_companion_history(here: &Instance, ckt: &mut dyn LoadCkt, derivative: bool) {
    if (ckt.mode() & mode::MODEINITTRAN) != 0 {
        for (charge, current) in companion_slots(here) {
            let slot = if derivative { current } else { charge };
            ckt.set_state1(slot, ckt.state0(slot));
        }
    }
}

/// Assemble overlap, junction and NQS companions; small-signal initialization returns no stamp.
pub(super) fn companion(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    ckt: &mut dyn LoadCkt,
    bias: &LoadBias,
    charges: &IntrinsicCharges,
) -> SpiceResult<Option<Companion>> {
    if !bias.charge_needed {
        return Ok(Some(Companion::inactive(model, here, size)));
    }
    let overlap = OverlapCharges::evaluate(model, here, size, bias)?;
    let ag0 = ckt.ag(0);
    let forward = here.mode > 0;
    let orientation = Orientation::from_forward(forward);
    let (partition, nqs_scale) = if here.trnqsMod == 0 {
        (NqsPartition::quasi_static(orientation), 0.)
    } else {
        let coxwl = oxide_area(model, size, here);
        (
            NqsPartition::equilibrium(
                orientation,
                model.xpart,
                coxwl,
                here.qchqs,
                charges.qdrn,
                here,
            ),
            bias.qdef * NQS_SCALE / coxwl,
        )
    };
    let mut assembly = ChargeAssembly {
        capacitance: CapacitanceStamp::default(),
        nqs: NqsStamp {
            partition_coupled: here.trnqsMod != 0,
            partition,
            ..NqsStamp::default()
        },
        charges: charges.into(),
        overlap: &overlap,
        bias,
        ag0,
        cgbo: size.cgbo,
    };
    if here.trnqsMod == 0 {
        assembly.quasi_static(here, forward);
    } else {
        assembly.non_quasi_static(here, forward, nqs_scale);
    }
    assembly.charges.publish(here, ckt, bias.qdef)?;
    if (ckt.mode() & mode::MODEINITSMSIG) != 0 {
        return Ok(None);
    }
    if (ckt.mode() & mode::MODEDCTRANCURVE) != 0 {
        return Ok(Some(Companion::inactive(model, here, size)));
    }
    copy_companion_history(here, ckt, false);
    for (charge, _) in companion_slots(here) {
        ckt.integrate(0.0, charge)?;
    }
    Ok(Some(assembly.finish(here, ckt)))
}
