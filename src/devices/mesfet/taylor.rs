//! Physical Statz one-forms, with separate accumulated charge histories.
use super::{Mesfet, VT0, physics, slot};
use crate::devices::{
    jfet::{series_conductances, taylor::GateGerm},
    physical_dae::TaylorContext,
};
use crate::primitives::SpiceResult;

impl Mesfet {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let op = self.operating()?;
        let germ = GateGerm::new(context, self.inner, self.model.pol, self.instance.m)?;
        let gate = germ.junctions(context, VT0, op.csat)?;
        let [vgs, vgd] = &germ.voltage;
        let (channel, _) = physics::channel(
            &self.model,
            &op,
            vgs,
            vgd,
            |slot, law, boundary, direction| {
                context.guard_compare(slot, &law.value, boundary, direction)
            },
        )?;
        if self.model.has_statz_storage() {
            let (_, caps) = physics::charge(
                &self.model,
                &op,
                vgs,
                vgd,
                |slot, law, boundary, direction| {
                    context.guard_compare(slot, &law.value, boundary, direction)
                },
            )?;
            for ((coefficient, control), slot) in
                caps.iter().zip(germ.controls).zip([slot::QGS, slot::QGD])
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
        }
        germ.finish(
            context,
            &channel,
            gate,
            &self.terminals,
            series_conductances(self.instance.area, self.model.rd, self.model.rs),
        )
    }
}
