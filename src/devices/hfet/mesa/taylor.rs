//! MESA's three physical channel laws and independent gate charge drives.
use super::{Mesa, slot};
use crate::devices::{
    mos::arithmetic::Value,
    physical_dae::{TaylorContext, TaylorControl},
};
use crate::maths::taylor::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::Less;

type Law = Differential<3>;

fn partial(law: &Law, index: usize) -> Real {
    law.gradient[index].as_ref().map_or(0., Jet::value)
}

impl Mesa {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let derived = self.derived(context.model.temperature, context.model.nominal_temperature)?;
        let n = self.nodes;
        let model = &self.model;
        let m = self.instance.m;
        let row = |node| context.unknowns.node_row(node);
        let [drain, gate, source, drain_charge, source_charge] =
            [n.dp, n.gp, n.sp, n.dpp, n.spp].map(row);
        let controls = [
            TaylorControl {
                rows: [gate, source],
                polarity: 1.,
            },
            TaylorControl {
                rows: [gate, drain],
                polarity: 1.,
            },
            TaylorControl {
                rows: [source, None],
                polarity: 1.,
            },
        ];
        let gs = controls[0].input(0, context)?;
        let gd = controls[1].input(1, context)?;
        let source_voltage = controls[2].input(2, context)?;
        let drives = [source_charge, drain_charge].map(|terminal| TaylorControl {
            rows: [gate, terminal],
            polarity: 1.,
        });
        let signed_drain = gs.minus(&gd);
        let inverse = context.guard_compare(0, &signed_drain.value, 0., Less)?;
        let orientation = if inverse { -1. } else { 1. };
        let vds = signed_drain.scaled(orientation);
        let von = source_voltage
            .offset(-model.vsg)
            .scaled_add(model.ks, &gs.constant(derived.tvto));
        let (cgs, _) = self.junction_law(
            &derived,
            &gs,
            derived.vts,
            derived.vtes,
            derived.csatfs,
            context.model.gmin,
        );
        let (cgd, _) = self.junction_law(
            &derived,
            &gd,
            derived.vtd,
            derived.vted,
            derived.csatfd,
            context.model.gmin,
        );
        let mut law = self.channel_law(
            &derived,
            None,
            if inverse { &gd } else { &gs },
            &vds,
            &von,
            |slot, value, boundary, direction| {
                context.guard_compare(slot, &value.value, boundary, direction)
            },
        )?;
        if inverse {
            law.caps.swap(0, 1);
        }
        let channel = law.current.scaled(orientation);
        // MESAload places AG*(cgs-cgd) on the drain/source RHS. It
        // belongs to the static channel branch with the opposite sign.
        let corrected = channel.minus(&cgs.minus(&cgd).scaled(model.ag));
        context.local_law([drain, source], &corrected, &controls, m, None)?;
        context.local_law(controls[0].rows, &cgs, &controls, m, None)?;
        context.local_law(controls[1].rows, &cgd, &controls, m, None)?;
        for ((coefficient, drive), slot) in law.caps.iter().zip(drives).zip([slot::QGS, slot::QGD])
        {
            context.rate_branch(drive.rows, coefficient, &controls, drive, m, slot)?;
        }
        let drive = |control: TaylorControl| -> SpiceResult<Real> {
            Ok(context.variable(control.rows[0])?.value()
                - context.variable(control.rows[1])?.value())
        };
        let [gspp, gdpp] = [drive(drives[0])?, drive(drives[1])?];
        for (slot, value) in [
            (slot::VGS, gs.point()),
            (slot::VGD, gd.point()),
            (slot::VGSPP, gspp),
            (slot::VGDPP, gdpp),
            (slot::CG, cgs.point() + cgd.point()),
            (slot::CD, channel.point() - cgd.point()),
            (slot::CGS, cgs.point()),
            (slot::CGD, cgd.point()),
            (slot::GM, partial(&channel, 0) + partial(&channel, 1)),
            (slot::GDS, -partial(&channel, 1)),
            (slot::GGS, partial(&cgs, 0)),
            (slot::GGD, partial(&cgd, 1)),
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
