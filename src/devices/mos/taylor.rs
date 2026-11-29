//! Physical classic-MOS germs. The exact depletion charge is independent of
//! the non-exact Meyer gate-current one-form. No integrated companion is
//! differentiated, and no instantaneous C(v)*v potential is fabricated.
use super::{Junction, MAX_EXP_ARG, MosLevel, Mosfet, ReverseLaw, meyer_value, slot};
use crate::devices::nonlinear::{
    cubic_reverse_junction, exponential_junction_at_argument, reverse_depletion,
};
use crate::devices::physical_dae::{TaylorContext, TaylorControl};
use crate::maths::taylor::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::cmp::Ordering::{Greater, Less};

pub(in crate::devices) type Law = Differential<3>;
pub(in crate::devices) struct ChannelGerm {
    pub(in crate::devices) current: Law,
    pub(in crate::devices) von: Law,
    // The raw saturation observable need not itself have an analytic germ.
    pub(in crate::devices) vdsat: Real,
    pub(in crate::devices) meyer_vdsat: Law,
}

fn slope(law: &Law, index: usize) -> Real {
    law.gradient[index].as_ref().map_or(0., Jet::value)
}

impl Junction {
    fn current_germ(
        &self,
        v: &Law,
        vt: Real,
        gmin: Real,
        context: &mut TaylorContext<'_>,
        guard: usize,
    ) -> SpiceResult<Law> {
        let voltage = &v.value;
        let law = if context.guard_compare(guard, voltage, -3. * vt, Greater)? {
            let arg = voltage
                .clone()
                .scale(vt.recip())
                .with_value(voltage.value() / vt);
            let clamped = context.guard_compare(guard + 1, &arg, MAX_EXP_ARG, Greater)?;
            let (value, derivative) =
                exponential_junction_at_argument(arg.value().min(MAX_EXP_ARG), vt, self.saturation);
            if clamped {
                Law::constant(voltage.order(), value)
            } else {
                let gradient = arg.exp_with_value(derivative);
                v.clone()
                    .lift(voltage.compose_derivative(value, &gradient), &gradient)
            }
        } else {
            match self.reverse {
                ReverseLaw::Constant => Law::constant(voltage.order(), -self.saturation),
                ReverseLaw::Cubic => {
                    let (value, derivative) =
                        cubic_reverse_junction(voltage.value(), vt, self.saturation);
                    let relative = voltage
                        .clone()
                        .scale(voltage.value().recip())
                        .with_value(1.);
                    let gradient = relative.integer_power(-4)?.scale(derivative);
                    v.clone()
                        .lift(voltage.compose_derivative(value, &gradient), &gradient)
                }
            }
        };
        Ok(law.add(&v.clone().scale(gmin)))
    }

    fn charge_germ(
        &self,
        v: &Law,
        context: &mut TaylorContext<'_>,
        guard: usize,
    ) -> SpiceResult<Law> {
        let voltage = &v.value;
        let (value, derivative) = self.charge(voltage.value());
        let gradient = if self.bottom == 0. && self.sidewall == 0. {
            Jet::constant(voltage.order(), 0.)
        } else if context.guard_compare(guard, voltage, self.depletion, Less)? {
            let relative = voltage.clone().scale(-self.potential.recip()).offset(1.);
            let relative = relative
                .clone()
                .scale(relative.value().recip())
                .with_value(1.);
            let cap = |zero_bias, grading| -> SpiceResult<Jet> {
                let (_, edge) =
                    reverse_depletion(voltage.value(), zero_bias, self.potential, grading);
                if edge == 0. {
                    Ok(Jet::constant(voltage.order(), 0.))
                } else {
                    Ok(relative
                        .power(&Jet::constant(voltage.order(), -grading))?
                        .scale(edge))
                }
            };
            cap(self.bottom, self.mj)?.add(&cap(self.sidewall, self.mjsw)?)
        } else {
            voltage
                .clone()
                .offset(-voltage.value())
                .scale(self.forward_slope)
                .with_value(derivative)
        };
        Ok(v.clone()
            .lift(voltage.compose_derivative(value, &gradient), &gradient))
    }
}

struct BulkGerm {
    current: Real,
    conductance: Real,
    capacitance: Real,
}

struct BulkBranch<'a> {
    junction: &'a Junction,
    voltage: &'a Law,
    rows: [Option<usize>; 2],
    slot: usize,
    guard: usize,
}

impl BulkBranch<'_> {
    fn stamp(
        &self,
        context: &mut TaylorContext<'_>,
        controls: &[TaylorControl; 3],
        scale: Real,
        vt: Real,
    ) -> SpiceResult<BulkGerm> {
        let current = self.junction.current_germ(
            self.voltage,
            vt,
            context.model.gmin,
            context,
            self.guard,
        )?;
        let charge = self
            .junction
            .charge_germ(self.voltage, context, self.guard + 2)?;
        let values = BulkGerm {
            current: current.value.value(),
            conductance: slope(&current, 0),
            capacitance: slope(&charge, 0),
        };
        context.local_law(self.rows, &current, controls, scale, None)?;
        context.local_law(self.rows, &charge, controls, scale, Some(self.slot))?;
        Ok(values)
    }
}

impl<L: MosLevel> Mosfet<L> {
    pub(super) fn stamp_taylor(&self, context: &mut TaylorContext<'_>) -> SpiceResult<()> {
        if !L::PHYSICAL_RATES {
            return Err(SpiceError::Unsupported {
                feature: format!("physical path-dependent storage for {}", self.name),
                location: None,
            });
        }
        let op = self.operating(context.model)?;
        let [drain, gate, source, bulk] = self.inner.map(|node| context.unknowns.node_row(node));
        let pol = self.model.common().pol;
        let scale = pol * L::MULTIPLICITY.stamp(self.geometry.m);
        let controls = [
            TaylorControl {
                rows: [bulk, source],
                polarity: pol,
            },
            TaylorControl {
                rows: [gate, source],
                polarity: pol,
            },
            TaylorControl {
                rows: [drain, source],
                polarity: pol,
            },
        ];
        let vbs = controls[0].input(0, context)?;
        let vgs = controls[1].input(1, context)?;
        let vds = controls[2].input(2, context)?;
        let vbd = vbs.clone().add(&vds.clone().scale(-1.));
        let vgd = vgs.clone().add(&vds.clone().scale(-1.));
        let reverse = context.guard_compare(6, &vds.value, 0., Less)?;
        let mode = if reverse { -1. } else { 1. };
        let (vgx, vbx) = if reverse { (&vgd, &vbd) } else { (&vgs, &vbs) };
        let channel = self
            .model
            .channel_germ(&op, vgx, &vds.clone().scale(mode), vbx, context)?;
        let mut half = meyer_value(
            vgx,
            if reverse { &vgs } else { &vgd },
            &channel.von,
            &channel.meyer_vdsat,
            op.phi,
            op.oxide,
            |slot, law, boundary, direction| {
                context.guard_compare(20 + slot, &law.value, boundary, direction)
            },
        )?;
        if reverse {
            half.swap(0, 1);
        }
        for (index, node) in [source, drain, bulk].into_iter().enumerate() {
            let coefficient = half[index].clone().scale(2.).offset(op.overlap[index]);
            let drive = TaylorControl {
                rows: [gate, node],
                polarity: pol,
            };
            if self.model.gate_rate_present(index) {
                context.rate_branch(
                    drive.rows,
                    &coefficient,
                    &controls,
                    drive,
                    scale,
                    slot::QG[index],
                )?;
            } else {
                // No physical storage law exists for an identically zero
                // branch. Do not constrain its voltage across an event.
                let voltage = context
                    .variable(drive.rows[0])?
                    .add(&context.variable(drive.rows[1])?.scale(-1.))
                    .scale(pol);
                let rate = if voltage.order() > 0 {
                    voltage.coefficients()[1] / context.time.coefficients()[1]
                } else {
                    0.
                };
                for (slot, value) in [
                    (slot::QG[index], 0.),
                    (slot::QG[index] + 1, 0.),
                    (slot::DRIVE[index], voltage.value()),
                    (slot::DRIVE[index] + 1, rate),
                ] {
                    context.candidate_state(slot, value)?;
                }
            }
            context.candidate_state(slot::CAPG[index], half[index].value.value())?;
        }
        let drain_bulk = BulkBranch {
            junction: &op.drain,
            voltage: &vbd,
            rows: [bulk, drain],
            slot: slot::QBD,
            guard: 0,
        }
        .stamp(context, &controls, scale, op.vt)?;
        let source_bulk = BulkBranch {
            junction: &op.source,
            voltage: &vbs,
            rows: [bulk, source],
            slot: slot::QBS,
            guard: 3,
        }
        .stamp(context, &controls, scale, op.vt)?;
        context.local_law(
            [drain, source],
            &channel.current.clone().scale(mode),
            &controls,
            scale,
            None,
        )?;
        let gm = slope(&channel.current, 1);
        let gmbs = slope(&channel.current, 0);
        let gds = if reverse {
            -slope(&channel.current, 2) - gm - gmbs
        } else {
            slope(&channel.current, 2)
        };
        for (slot, value) in [
            (slot::VBS, vbs.value.value()),
            (slot::VBD, vbd.value.value()),
            (slot::VGS, vgs.value.value()),
            (slot::VDS, vds.value.value()),
            (slot::VON, pol * channel.von.value.value()),
            (slot::VDSAT, pol * channel.vdsat),
            (slot::MODE, mode),
            (
                slot::CD,
                mode.mul_add(channel.current.value.value(), -drain_bulk.current),
            ),
            (slot::CBS, source_bulk.current),
            (slot::CBD, drain_bulk.current),
            (slot::GM, gm),
            (slot::GDS, gds),
            (slot::GMBS, gmbs),
            (slot::GBD, drain_bulk.conductance),
            (slot::GBS, source_bulk.conductance),
            (slot::CAPBD, drain_bulk.capacitance),
            (slot::CAPBS, source_bulk.capacitance),
        ] {
            context.candidate_state(slot, value)?;
        }
        for (outer, inner, conductance) in [
            (self.terminals[0], drain, self.series[0]),
            (self.terminals[2], source, self.series[1]),
        ] {
            let outer = context.unknowns.node_row(outer);
            if outer != inner {
                for (row, sign) in [(outer, 1.), (inner, -1.)] {
                    context.linear_static(
                        row,
                        outer,
                        sign * L::MULTIPLICITY.stamp(self.geometry.m) * conductance,
                    )?;
                    context.linear_static(
                        row,
                        inner,
                        -sign * L::MULTIPLICITY.stamp(self.geometry.m) * conductance,
                    )?;
                }
            }
        }
        Ok(())
    }
}
