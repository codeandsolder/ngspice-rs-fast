//! Analytic level-one channel and gate-junction Taylor equations.
use super::{Jfet, Model, Operating, lifecycle::Loaded, slot};
use crate::devices::nonlinear::taylor::{depletion_differential, junction_differential};
use crate::devices::physical_dae::{TaylorContext, TaylorControl};
use crate::maths::taylor::differential::Differential;
use crate::primitives::SpiceResult;
use std::cmp::Ordering;

type Law = Differential<2>;

// Each junction characteristic reserves two slots; its depletion law has
// a separate identity. Channel branch identities never depend on direction.
const GATE_CURRENT: [usize; 2] = [0, 3];
const GATE_DEPLETION: [usize; 2] = [2, 5];
const DIRECTION: usize = 6;
const CUTOFF: usize = 7;
const SATURATION: usize = 8;

impl Model {
    /// The Sydney channel polynomial, evaluated in the active direction.
    /// The same local differential arithmetic propagates its partials.
    fn channel_germ(
        &self,
        op: &Operating,
        vgs: &Law,
        vgd: &Law,
        context: &mut TaylorContext<'_>,
    ) -> SpiceResult<Law> {
        if op.beta == 0. {
            return Ok(Law::constant(vgs.value.order(), 0.));
        }
        let vds = vgs.clone().add(&vgd.clone().scale(-1.));
        let reverse = vds.value.sign() == Ordering::Less;
        let (gate, drain, direction) = if reverse {
            (vgd, vds.clone().scale(-1.), -1.)
        } else {
            (vgs, vds.clone(), 1.)
        };
        let overdrive = gate.clone().offset(-op.vto);
        if !context.guard_compare(CUTOFF, &overdrive.value, 0., Ordering::Greater)? {
            return Ok(Law::constant(overdrive.value.order(), 0.));
        }
        // Exchanging the source and drain while the channel is cut off
        // does not change any constitutive current or charge law.
        context.guard_compare(DIRECTION, &vds.value, 0., Ordering::Less)?;
        let beta = drain.clone().scale(self.lambda).offset(1.).scale(op.beta);
        let remaining = overdrive.clone().add(&drain.clone().scale(-1.));
        let part = if context.guard_compare(SATURATION, &remaining.value, 0., Ordering::Less)? {
            let shape = overdrive.clone().scale(op.bfac).offset(self.b);
            overdrive.clone().multiply(&overdrive).multiply(&shape)
        } else {
            let apart = remaining.scale(3. * op.bfac).offset(2. * self.b);
            let shape = drain.clone().scale(op.bfac).offset(-self.b);
            drain
                .clone()
                .multiply(&drain.multiply(&shape).add(&overdrive.multiply(&apart)))
        };
        Ok(beta.multiply(&part).scale(direction))
    }
}

impl Jfet {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let op = self.operating(context.model)?;
        let [drain, gate, source] = self.inner.map(|node| context.unknowns.node_row(node));
        let pol = self.model.pol;
        let m = self.instance.m;
        let controls = [
            TaylorControl {
                rows: [gate, source],
                polarity: pol,
            },
            TaylorControl {
                rows: [gate, drain],
                polarity: pol,
            },
        ];
        let voltage = [
            controls[0].input(0, context)?,
            controls[1].input(1, context)?,
        ];
        let mut gate = [(0., 0.); 2];
        for (index, cap, charge_slot) in [(0, op.czgs, slot::QGS), (1, op.czgd, slot::QGD)] {
            let v = &voltage[index];
            let current = junction_differential(v, op.vt_n, op.csat, context, GATE_CURRENT[index])?
                .add(&v.clone().scale(context.model.gmin));
            gate[index] = (
                current.value.value(),
                current.gradient[index]
                    .as_ref()
                    .map_or(0., crate::maths::taylor::Jet::value),
            );
            context.local_law(controls[index].rows, &current, &controls, pol * m, None)?;
            let charge =
                depletion_differential(v, op.gate_law, cap, context, GATE_DEPLETION[index])?;
            // History is normalized and per-unit M, unlike physical KCL.
            context.local_law(
                controls[index].rows,
                &charge,
                &controls,
                pol * m,
                Some(charge_slot),
            )?;
        }
        let channel = self
            .model
            .channel_germ(&op, &voltage[0], &voltage[1], context)?;
        let [dgs, dgd] = channel
            .gradient
            .each_ref()
            .map(|g| g.as_ref().map_or(0., crate::maths::taylor::Jet::value));
        let loaded = Loaded::from_currents(
            voltage.each_ref().map(|v| v.value.value()),
            (channel.value.value(), dgs + dgd, -dgd),
            gate[0],
            gate[1],
        );
        for (slot, value) in [
            (slot::VGS, loaded.vgs),
            (slot::VGD, loaded.vgd),
            (slot::CG, loaded.cg),
            (slot::CD, loaded.cd),
            (slot::CGD, loaded.cgd),
            (slot::GM, loaded.gm),
            (slot::GDS, loaded.gds),
            (slot::GGS, loaded.ggs),
            (slot::GGD, loaded.ggd),
        ] {
            context.candidate_state(slot, value)?;
        }
        context.local_law([drain, source], &channel, &controls, pol * m, None)?;
        for (outer, inner, conductance) in [
            (self.terminals[0], drain, op.gdpr),
            (self.terminals[2], source, op.gspr),
        ] {
            let outer = context.unknowns.node_row(outer);
            if outer != inner {
                for (row, sign) in [(outer, 1.), (inner, -1.)] {
                    context.linear_static(row, outer, sign * m * conductance)?;
                    context.linear_static(row, inner, -sign * m * conductance)?;
                }
            }
        }
        Ok(())
    }
}
