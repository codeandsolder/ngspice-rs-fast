//! MESA's physical currents and prime-prime independent charge rates.
use super::{Mesa, slot};
use crate::devices::{
    mos::arithmetic::Value,
    physical_dae::{TaylorContext, TaylorControl},
};
use crate::maths::taylor::differential::Differential;
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::Less;

type Law = Differential<3>;

impl Mesa {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let model = context.model;
        let derived = self.derived(model.temperature, model.nominal_temperature)?;
        let n = self.nodes;
        let row = |node| context.unknowns.node_row(node);
        let [drain, gate, source, source_pp, drain_pp] = [n.dp, n.gp, n.sp, n.spp, n.dpp].map(row);
        let controls = [[gate, source], [gate, drain], [source, None]]
            .map(|rows| TaylorControl { rows, polarity: 1. });
        let [vgs, vgd, vs]: [Law; 3] = [
            controls[0].input(0, context)?,
            controls[1].input(1, context)?,
            controls[2].input(2, context)?,
        ];
        let threshold = vs
            .clone()
            .offset(-self.model.vsg)
            .scaled_add(self.model.ks, &vs.constant(derived.tvto));
        let m = self.instance.m;
        let (cgs, ggs) = self.junction(
            &derived,
            &vgs,
            derived.vts,
            derived.vtes,
            derived.csatfs,
            model.gmin,
        );
        let (cgd, ggd) = self.junction(
            &derived,
            &vgd,
            derived.vtd,
            derived.vted,
            derived.csatfd,
            model.gmin,
        );
        context.local_law(controls[0].rows, &cgs, &controls, m, None)?;
        context.local_law(controls[1].rows, &cgd, &controls, m, None)?;
        let vds = vgs.minus(&vgd);
        let inverse = context.guard_compare(0, &vds.value, 0., Less)?;
        let (gate_bias, drain_bias, direction) = if inverse {
            (&vgd, vds.scaled(-1.), -1.)
        } else {
            (&vgs, vds.clone(), 1.)
        };
        let (current, gm, gds, mut source_cap, mut drain_cap) = self.channel_law(
            &derived,
            None,
            gate_bias,
            &drain_bias,
            &threshold,
            |slot, v, boundary, side| context.guard_compare(slot, &v.value, boundary, side),
        )?;
        let current = current.scaled(direction);
        if inverse {
            std::mem::swap(&mut source_cap, &mut drain_cap);
        }
        let corrected = current.minus(&cgs.minus(&cgd).scaled(self.model.ag));
        context.local_law([drain, source], &corrected, &controls, m, None)?;
        let drives =
            [[gate, source_pp], [gate, drain_pp]].map(|rows| TaylorControl { rows, polarity: 1. });
        for ((coefficient, drive), slot) in [&source_cap, &drain_cap]
            .into_iter()
            .zip(drives)
            .zip([slot::QGS, slot::QGD])
        {
            context.rate_branch(drive.rows, coefficient, &controls, drive, m, slot)?;
        }
        let pp_voltage = |other| -> SpiceResult<Real> {
            Ok(context.variable(gate)?.value() - context.variable(other)?.value())
        };
        for (slot, value) in [
            (slot::VGS, vgs.point()),
            (slot::VGD, vgd.point()),
            (slot::VGSPP, pp_voltage(source_pp)?),
            (slot::VGDPP, pp_voltage(drain_pp)?),
            (slot::CG, cgs.point() + cgd.point()),
            (slot::CD, current.point() - cgd.point()),
            (slot::CGS, cgs.point()),
            (slot::CGD, cgd.point()),
            (slot::GM, gm),
            (slot::GDS, gds),
            (slot::GGS, ggs),
            (slot::GGD, ggd),
        ] {
            context.candidate_state(slot, value)?;
        }
        for ((outer, inner), conductance) in [
            (n.d, n.dp),
            (n.s, n.sp),
            (n.g, n.gp),
            (n.sp, n.spp),
            (n.dp, n.dpp),
        ]
        .into_iter()
        .zip(n.series(&derived))
        {
            let [outer, inner] = [outer, inner].map(|node| context.unknowns.node_row(node));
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
