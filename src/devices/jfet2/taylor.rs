//! Continuous Parker–Skellern equations with independent gate and power states.
use super::{EMX, FX, Jfet2, MX, Operating, slot};
use crate::devices::{
    jfet::{lifecycle::Loaded, series_conductances},
    mos::arithmetic::Value,
    physical_dae::{TaylorContext, TaylorControl},
};
use crate::maths::taylor::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::{Greater, Less};

type Law = Differential<5>;

fn junction(
    context: &mut TaylorContext<'_>,
    voltage: &Law,
    saturation: Real,
    thermal: Real,
    guard: usize,
) -> SpiceResult<Law> {
    if saturation == 0. {
        return Ok(voltage.constant(0.));
    }
    let argument = voltage.divided_by(thermal);
    if !context.guard_compare(guard, &argument.value, FX, Greater)? {
        return Ok(voltage.constant(-saturation));
    }
    if context.guard_compare(guard + 1, &argument.value, MX, Less)? {
        return Ok(argument.exp_minus_one().scaled(saturation));
    }
    Ok(argument
        .offset(1. - MX)
        .scaled(saturation * EMX)
        .offset(-saturation))
}

fn candidate_pair(context: &mut TaylorContext<'_>, slot: usize, value: &Law) -> SpiceResult<()> {
    context.candidate_state(slot, value.point())?;
    let rate = value.value.coefficients().get(1).copied().unwrap_or(0.)
        / context.time.coefficients().get(1).copied().unwrap_or(1.);
    context.candidate_state(slot + 1, rate)
}

impl Jfet2 {
    fn gate_current(
        &self,
        context: &mut TaylorContext<'_>,
        op: &Operating,
        voltage: &Law,
        guard: usize,
    ) -> SpiceResult<Law> {
        let forward = junction(context, voltage, op.isat, op.nvt, guard)?;
        let reverse = junction(
            context,
            &voltage.scaled(-1.),
            op.ibd,
            self.model.vbd,
            guard + 2,
        )?;
        Ok(forward
            .minus(&reverse)
            .plus(&voltage.scaled(context.model.gmin)))
    }

    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        let op = self.operating(context.model)?;
        let model = &self.model;
        let [drain, gate, source] = self.inner.map(|node| context.unknowns.node_row(node));
        let scale = model.pol * self.instance.m;
        let count = usize::from(model.taug > 0.) * 2 + usize::from(model.taud > 0.);
        if context.auxiliary.len() != count {
            return Err(crate::primitives::SpiceError::circuit(
                "invalid Parker auxiliary layout",
            ));
        }
        let mut auxiliary = context.auxiliary.clone();
        let gate_rows = if model.taug > 0. {
            [auxiliary.next(), auxiliary.next()]
        } else {
            [None, None]
        };
        let power_row = if model.taud > 0. {
            auxiliary.next()
        } else {
            None
        };
        let [gs_control, gd_control] = [
            TaylorControl {
                rows: [gate, source],
                polarity: model.pol,
            },
            TaylorControl {
                rows: [gate, drain],
                polarity: model.pol,
            },
        ];
        let controls = [
            gs_control,
            gd_control,
            TaylorControl {
                rows: [gate_rows[0], None],
                polarity: 1.,
            },
            TaylorControl {
                rows: [gate_rows[1], None],
                polarity: 1.,
            },
            TaylorControl {
                rows: [power_row, None],
                polarity: 1.,
            },
        ];
        let gs = controls[0].input(0, context)?;
        let gd = controls[1].input(1, context)?;
        let signed_drain = gs.minus(&gd);
        let reverse = context.guard_compare(7, &signed_drain.value, 0., Less)?;
        let (high, low, orientation) = if reverse {
            (&gd, &gs, -1.)
        } else {
            (&gs, &gd, 1.)
        };
        let vds = signed_drain.scaled(orientation);

        let trap = if let [Some(high_row), Some(low_row)] = gate_rows {
            let high_state = controls[2].input(2, context)?;
            let low_state = controls[3].input(3, context)?;
            context.relaxation_state(
                high_row,
                slot::TRAP_GS,
                &high_state,
                high,
                &controls,
                model.taug,
            )?;
            context.relaxation_state(
                low_row,
                slot::TRAP_GD,
                &low_state,
                low,
                &controls,
                model.taug,
            )?;
            [high_state, low_state]
        } else {
            [high.clone(), low.clone()]
        };
        let modulation = model.modulation(high, low, &trap[0], &trap[1]);
        let raw = model
            .intrinsic(
                &op,
                &modulation.overdrive,
                &vds,
                |slot, law, boundary, direction| {
                    context.guard_compare(slot, &law.value, boundary, direction)
                },
            )?
            .current
            .times(
                &vds.scaled_add(model.lambda, &vds.constant(1.))
                    .scaled(op.beta),
            );
        let power = vds.times(&raw);
        let average = if let Some(row) = power_row {
            let state = controls[4].input(4, context)?;
            context.relaxation_state(row, slot::POWER, &state, &power, &controls, model.taud)?;
            state
        } else {
            power
        };
        let channel = raw
            .ratio(&average.scaled_add(op.delta, &vds.constant(1.)))?
            .scaled(orientation);
        context.local_law([drain, source], &channel, &controls, scale, None)?;

        let gates = [
            self.gate_current(context, &op, &gs, 8)?,
            self.gate_current(context, &op, &gd, 12)?,
        ];
        for (current, control) in gates.iter().zip([gs_control, gd_control]) {
            context.local_law(control.rows, current, &controls, scale, None)?;
        }
        if model.has_statz_storage() {
            let (_, caps) = model.charge_law(&op, &gs, &gd, |slot, law, boundary, direction| {
                context.guard_compare(slot, &law.value, boundary, direction)
            })?;
            for ((cap, control), slot) in caps
                .iter()
                .zip([gs_control, gd_control])
                .zip([slot::QGS, slot::QGD])
            {
                context.rate_branch(control.rows, cap, &controls, control, scale, slot)?;
            }
        } else {
            for (slot, voltage) in slot::DRIVE.into_iter().zip([&gs, &gd]) {
                candidate_pair(context, slot, voltage)?;
            }
            for slot in [slot::QGS, slot::QGD] {
                candidate_pair(context, slot, &gs.constant(0.))?;
            }
        }
        let drain_charge = signed_drain.scaled(op.capds);
        candidate_pair(context, slot::QDS, &drain_charge)?;
        if model.cds != 0. {
            context.local_law(
                [drain, source],
                &drain_charge,
                &controls,
                scale,
                Some(slot::PHYSICAL_QDS),
            )?;
        } else {
            candidate_pair(context, slot::PHYSICAL_QDS, &drain_charge)?;
        }
        if model.taug == 0. {
            candidate_pair(context, slot::TRAP_GS, &trap[0])?;
            candidate_pair(context, slot::TRAP_GD, &trap[1])?;
        }
        if model.taud == 0. {
            candidate_pair(context, slot::POWER, &average)?;
        }
        let derivative =
            |law: &Law, index: usize| law.gradient[index].as_ref().map_or(0., Jet::value);
        let loaded = Loaded::from_currents(
            [gs.point(), gd.point()],
            (
                channel.point(),
                derivative(&channel, 0) + derivative(&channel, 1),
                -derivative(&channel, 1),
            ),
            (gates[0].point(), derivative(&gates[0], 0)),
            (gates[1].point(), derivative(&gates[1], 1)),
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
            (slot::VGSTRAP, trap[0].point()),
            (slot::VGDTRAP, trap[1].point()),
            (slot::PAVE, average.point()),
            (slot::UNKNOWN, 0.),
        ] {
            context.candidate_state(slot, value)?;
        }
        for ((outer, inner), conductance) in [self.terminals[0], self.terminals[2]]
            .into_iter()
            .zip([drain, source])
            .zip(series_conductances(self.instance.area, model.rd, model.rs))
        {
            let outer = context.unknowns.node_row(outer);
            if outer != inner {
                for (row, sign) in [(outer, 1.), (inner, -1.)] {
                    context.linear_static(row, outer, sign * self.instance.m * conductance)?;
                    context.linear_static(row, inner, -sign * self.instance.m * conductance)?;
                }
            }
        }
        Ok(())
    }
}
