//! Shared Parker–Skellern channel value equations and reference slopes.
//! The companion retains its analytic scalar Jacobian and recurrence, while
//! differentiable physical evaluations use the same constitutive values.

use super::{EMX, FX, MX, Model, Operating};
use crate::devices::mos::arithmetic::Value;
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

pub(super) struct Modulation<T> {
    pub(super) overdrive: T,
    pub(super) eta: T,
    pub(super) gamma: T,
    pub(super) delta_gs: T,
    pub(super) delta_gd: T,
}

pub(super) struct Intrinsic<T> {
    pub(super) current: T,
    /// Reference scalar derivative at fixed normalized drain voltage.
    pub(super) gm: Real,
    /// Reference scalar derivative at fixed modulated gate voltage.
    pub(super) gds: Real,
}

impl Model {
    pub(super) fn modulation<T: Value>(
        &self,
        gs: &T,
        gd: &T,
        source_trap: &T,
        drain_trap: &T,
    ) -> Modulation<T> {
        let overdrive = gs.offset(-self.vto);
        let low = drain_trap.scaled_add(
            self.lfg2,
            &source_trap.scaled_add(-self.lfg1, &gs.constant(self.lfgam)),
        );
        let overdrive = low.product_add(&drain_trap.scaled(-1.), &overdrive);
        let eta = source_trap.scaled_add(
            self.hfe2,
            &drain_trap.scaled_add(-self.hfe1, &gs.constant(self.hfeta)),
        );
        let source_trap_delta = source_trap.minus(gs);
        let overdrive = eta.product_add(&source_trap_delta, &overdrive);
        let gamma = drain_trap.scaled_add(
            self.hfg2,
            &source_trap.scaled_add(-self.hfg1, &gs.constant(self.hfgam)),
        );
        let drain_trap_delta = drain_trap.minus(gd);
        let overdrive = gamma.product_add(&drain_trap_delta, &overdrive);
        Modulation {
            overdrive,
            eta,
            gamma,
            delta_gs: source_trap_delta,
            delta_gd: drain_trap_delta,
        }
    }

    /// The unscaled intrinsic current and historical scalar slopes.
    /// The guarded branches are the actual constitutive pieces, not the
    /// numerically equivalent small-ratio evaluation strategy.
    pub(super) fn intrinsic<T: Value>(
        &self,
        op: &Operating,
        overdrive: &T,
        drain: &T,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Intrinsic<T>, T::Error> {
        let transition_voltage = drain
            .scaled_add(self.mvst, &drain.constant(1.))
            .scaled(self.vst);
        if !guard(
            3,
            &overdrive.minus(&transition_voltage.scaled(FX)),
            0.,
            Greater,
        )? {
            return Ok(Intrinsic {
                current: drain.constant(0.),
                gm: 0.,
                gds: 0.,
            });
        }
        let large = transition_voltage.scaled(MX);
        let (vgt, derivative) = if guard(4, &overdrive.minus(&large), 0., Greater)? {
            let derivative = EMX / (EMX + 1.);
            (
                overdrive.minus(&large).scaled_add(derivative, &large),
                derivative,
            )
        } else {
            let exp = overdrive.ratio(&transition_voltage)?.exponential();
            let derivative = exp.point() / (1. + exp.point());
            (
                transition_voltage.times(&exp.logarithm_one_plus()?),
                derivative,
            )
        };
        let p_m_q = self.p - self.q;
        let drain_scale = vgt.power(p_m_q)?.scaled(op.d3);
        let vdp = drain.times(&drain_scale);
        let vsat_fac = vgt.ratio(&vgt.scaled_add(self.mxi, &drain.constant(op.xi_woo)))?;
        let saturation_voltage = vgt.ratio(&vsat_fac.offset(1.))?;
        let half = saturation_voltage.scaled(0.5);
        let aa = vdp.scaled_add(op.za, &half);
        let a_aa = vdp.scaled_add(op.za, &half.scaled(-1.));
        let knee = half.scaled(self.z.sqrt());
        let rpt = saturation_norm(&aa, &knee, self.z == 0., 5, &mut guard)?;
        let a_rpt = saturation_norm(&a_aa, &knee, self.z == 0., 6, &mut guard)?;
        let vdt = saturation_voltage.times(&vdp.scaled(op.za).ratio(&rpt.midpoint(&a_rpt))?);
        let exponent = self.q - 1.;
        let full = vgt.power(exponent)?;
        let ratio = vdt.ratio(&vgt)?;
        let (drain_term, gate_term) = if ratio.point().abs() < 0.5 {
            let increment = ratio
                .scaled(-1.)
                .logarithm_one_plus()?
                .scaled(exponent)
                .exp_minus_one();
            (
                full.product_add(&increment, &full),
                full.scaled(-1.).times(&increment),
            )
        } else {
            let drain_term = vgt.minus(&vdt).power(exponent)?;
            let gate_term = full.minus(&drain_term);
            (drain_term, gate_term)
        };
        let current = vdt.product_add(&drain_term, &vgt.times(&gate_term));

        // Preserve the reference scalar Jacobian evaluation order. These
        // slopes are independent of the exact derivatives carried by T.
        let dvdt_dvdp = op.za * (aa.point() / rpt.point() - a_aa.point() / a_rpt.point());
        let dvdt_dvgt = vdp.point().mul_add(-dvdt_dvdp, vdt.point())
            * (self.mxi * vsat_fac.point()).mul_add(vsat_fac.point(), 1.)
            / (1. + vsat_fac.point())
            / vgt.point();
        let mut gds = drain_term.point() * self.q;
        let mut gm = gate_term.point() * self.q;
        gm = gds.mul_add(dvdt_dvgt, gm);
        gds *= dvdt_dvdp;
        gm += gds * p_m_q * vdp.point() / vgt.point();
        gds *= drain_scale.point();
        if transition_voltage.point() != 0. {
            gds += gm * self.vst * self.mvst * overdrive.point().mul_add(-derivative, vgt.point())
                / transition_voltage.point();
        }
        gm *= derivative;
        Ok(Intrinsic { current, gm, gds })
    }
}

fn saturation_norm<T: Value>(
    value: &T,
    knee: &T,
    nonsmoothed: bool,
    slot: usize,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<T, T::Error> {
    if nonsmoothed {
        // With zero smoothing the saturation norm is exactly abs. Its
        // moving zero requires a physical one-sided selection.
        if guard(slot, value, 0., Less)? {
            Ok(value.scaled(-1.))
        } else {
            Ok(value.clone())
        }
    } else {
        value.hypot(knee)
    }
}
