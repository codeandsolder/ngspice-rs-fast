//! Physical incremental gate charge and exact channel current of HFET2.
use super::{Hfet2, slot};
use crate::devices::{
    hfet::channel, jfet::taylor::GateGerm, mos::arithmetic::Value, physical_dae::TaylorContext,
};
use crate::primitives::SpiceResult;
use std::cmp::Ordering::Less;

impl Hfet2 {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let derived = self.derived(context.model.temperature)?;
        let n = self.nodes;
        let germ = GateGerm::new(context, [n.dp, n.g, n.sp], self.model.pol, self.instance.m)?;
        let [vgs, vgd] = &germ.voltage;
        let mut gate = [(0., 0.); 2];
        for (index, v) in germ.voltage.iter().enumerate() {
            let (law, _) = self.gate_law(&derived, v);
            gate[index] = (
                law.point(),
                law.gradient[index]
                    .as_ref()
                    .map_or(0., crate::maths::taylor::Jet::value),
            );
            context.local_law(
                germ.controls[index].rows,
                &law,
                &germ.controls,
                germ.scale,
                None,
            )?;
        }
        let vds = vgs.minus(vgd);
        let inverse = context.guard_compare(0, &vds.value, 0., Less)?;
        // HFET2load first makes VDS nonnegative, then chooses VGS for
        // either nonzero direction. Preserve that reference value law;
        // differentiate the signed current rather than its Newton stamp.
        let (drain, direction) = if inverse {
            (vds.scaled(-1.), -1.)
        } else {
            (vds, 1.)
        };
        let mut point = channel::evaluate_law(
            &self.model.channel,
            &derived.channel,
            &self.instance,
            vgs,
            &drain,
            |slot, argument, boundary, direction| {
                context.guard_compare(slot, &argument.value, boundary, direction)
            },
        )?;
        if inverse {
            std::mem::swap(&mut point.capgs, &mut point.capgd);
        }
        for ((coefficient, control), slot) in [&point.capgs, &point.capgd]
            .into_iter()
            .zip(germ.controls)
            .zip([slot::QGS, slot::QGD])
        {
            context.rate_branch(
                control.rows,
                coefficient,
                &germ.controls,
                control,
                germ.scale,
                slot,
            )?;
        }
        germ.finish(
            context,
            &point.cdrain.scaled(direction),
            gate,
            &self.terminals,
            n.series(&derived),
        )
    }
}
