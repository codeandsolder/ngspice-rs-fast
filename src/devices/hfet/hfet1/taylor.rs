//! HFET1's static value laws, independent prime-prime capacitance drives,
//! and exact drain-source charge in physical Taylor coordinates.
use super::{Hfet1, slot};
use crate::devices::{
    mos::arithmetic::Value,
    physical_dae::{TaylorContext, TaylorControl},
};
use crate::maths::taylor::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::Less;

type Law = Differential<4>;

fn partial(law: &Law, index: usize) -> Real {
    law.gradient[index].as_ref().map_or(0., Jet::value)
}

impl Hfet1 {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let derived = self.derived(context.model.temperature)?;
        let n = self.nodes;
        let model = &self.model;
        let pol = model.pol;
        let m = self.instance.m;
        let scale = pol * m;
        let row = |node| context.unknowns.node_row(node);
        let [drain, gate, source, drain_charge, source_charge] =
            [n.dp, n.gp, n.sp, n.dpp, n.spp].map(row);
        let controls = [source, drain, source_charge, drain_charge].map(|terminal| TaylorControl {
            rows: [gate, terminal],
            polarity: pol,
        });
        let gs = controls[0].input(0, context)?;
        let gd = controls[1].input(1, context)?;
        let gspp: Law = controls[2].input(2, context)?;
        let gdpp: Law = controls[3].input(3, context)?;
        let signed_drain = gs.minus(&gd);
        let inverse = context.guard_compare(0, &signed_drain.value, 0., Less)?;
        let orientation = if inverse { -1. } else { 1. };
        let vds = signed_drain.scaled(orientation);
        let [(cgs, ggs), (cgd, ggd)] = self.gate_leak_law(
            &derived,
            [&gs, &gd],
            context.model.gmin,
            |slot, law, boundary, direction| {
                context.guard_compare(slot, &law.value, boundary, direction)
            },
        )?;
        let mut point = self.hfeta_law(
            &derived,
            &gs,
            &vds,
            (cgd, cgs, ggs),
            context.model.gmin,
            |slot, law, boundary, direction| {
                context.guard_compare(slot, &law.value, boundary, direction)
            },
        )?;
        if inverse {
            std::mem::swap(&mut point.capgs, &mut point.capgd);
        }
        let channel = point.cdrain.scaled(orientation);
        context.local_law([drain, source], &channel, &controls, scale, None)?;
        context.local_law(controls[0].rows, &point.cgs, &controls, scale, None)?;
        context.local_law(controls[1].rows, &point.cgd, &controls, scale, None)?;
        for ((coefficient, control), slot) in [&point.capgs, &point.capgd]
            .into_iter()
            .zip([controls[2], controls[3]])
            .zip([slot::QGS, slot::QGD])
        {
            context.rate_branch(control.rows, coefficient, &controls, control, scale, slot)?;
        }
        let charge = signed_drain.scaled(model.cds);
        if model.cds == 0. {
            context.candidate_pair(slot::QDS, &charge.value)?;
        } else {
            context.local_law([drain, source], &charge, &controls, scale, Some(slot::QDS))?;
        }
        let (ggd, gmg, gmd) = if model.gatemod == 0. {
            (partial(&point.cgd, 1), 0., 0.)
        } else {
            (
                ggd,
                partial(&point.cgd, 0) + partial(&point.cgd, 1),
                -partial(&point.cgd, 1),
            )
        };
        for (slot, value) in [
            (slot::VGS, gs.point()),
            (slot::VGD, gd.point()),
            (slot::VGSPP, gspp.point()),
            (slot::VGDPP, gdpp.point()),
            (slot::CG, point.cgs.point() + point.cgd.point()),
            (slot::CD, channel.point() - point.cgd.point()),
            (slot::CGS, point.cgs.point()),
            (slot::CGD, point.cgd.point()),
            (slot::GM, partial(&channel, 0) + partial(&channel, 1)),
            (slot::GDS, -partial(&channel, 1)),
            (slot::GGS, partial(&point.cgs, 0)),
            (slot::GGD, ggd),
            (slot::GMG, gmg),
            (slot::GMD, gmd),
            (slot::GGSPP, 0.),
            (slot::GGDPP, 0.),
        ] {
            context.candidate_state(slot, value)?;
        }
        for (nodes, conductance) in [
            [n.d, n.dp],
            [n.s, n.sp],
            [n.g, n.gp],
            [n.sp, n.spp],
            [n.dp, n.dpp],
        ]
        .into_iter()
        .zip(n.series(&derived))
        {
            context.linear_resistor(
                nodes.map(|node| context.unknowns.node_row(node)),
                m * conductance,
            )?;
        }
        Ok(())
    }
}
