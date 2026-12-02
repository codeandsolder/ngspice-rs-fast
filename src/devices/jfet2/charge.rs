//! Shared Parker–Skellern Statz total-charge and branch rate coefficients.
//! The scalar companion and physical differential germs use the same law.
use super::{Model, Operating};
use crate::devices::{
    jfet::{SmoothedExtrema, smoothed_extrema_law},
    mos::arithmetic::Value,
};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

/// Preserve the symmetric scalar convention at an exactly stationary tie,
/// but select the actual one-sided branch of a nonsmoothed moving germ.
fn gate_extrema<T: Value>(
    gs: &T,
    gd: &T,
    width: Real,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<SmoothedExtrema<T>, T::Error> {
    if width == 0. {
        let difference = gs.minus(gd);
        let forward = guard(0, &difference, 0., Greater)?;
        let reverse = guard(1, &difference, 0., Less)?;
        if forward || reverse {
            let (high, low) = if forward { (gs, gd) } else { (gd, gs) };
            let weights = if forward { [1., 0.] } else { [0., 1.] };
            return Ok(SmoothedExtrema {
                high: high.clone(),
                low: low.clone(),
                high_weights: weights.map(|weight| gs.constant(weight)),
            });
        }
    }
    if width == 0. {
        let midpoint = gs.midpoint(gd);
        return Ok(SmoothedExtrema {
            high: midpoint.clone(),
            low: midpoint,
            high_weights: [gs.constant(0.5), gs.constant(0.5)],
        });
    }
    smoothed_extrema_law(gs, gd, width)
}

impl Model {
    /// Total gate charge and its voltage partials, which are the coefficients
    /// of the two independent Statz storage one-forms. The extension above
    /// VMAX is quadratic (unlike the linear level-1 MESFET extension).
    pub(super) fn charge_law<T: Value>(
        &self,
        op: &Operating,
        gs: &T,
        gd: &T,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<(T, [T; 2]), T::Error> {
        let [source_zero_cap, drain_zero_cap] = [op.czgs, op.czgd];
        let gamma = self.acgam;
        if source_zero_cap == 0. && drain_zero_cap == 0. {
            let zero = gs.constant(0.);
            return Ok((zero.clone(), [zero.clone(), zero]));
        }
        let vds = gs.minus(gd);
        let gate = gate_extrema(gs, gd, op.alpha.sqrt(), &mut guard)?;
        let [cplus, cminus] = gate.high_weights;
        let low_charge = vds.scaled_add(gamma, &gate.low).scaled(drain_zero_cap);
        let low_caps = [
            cminus.offset(gamma).scaled(drain_zero_cap),
            cplus.offset(-gamma).scaled(drain_zero_cap),
        ];
        if source_zero_cap == 0. {
            return Ok((low_charge, low_caps));
        }
        let d1_xc = 1. - self.xc;
        let veff = vds.scaled_add(gamma, &gate.high);
        let vnr = veff.offset(-self.vto).scaled(d1_xc);
        let threshold = smoothed_extrema_law(&vnr, &gs.constant(0.), 0.2)?;
        // These two expressions are algebraically equivalent; use the
        // scalar reference's cancellation-safe side, not a physical guard.
        let vnew = if vnr.point() < 0. {
            veff.scaled_add(self.xc, &gs.constant(d1_xc * self.vto))
                .plus(&threshold.high)
        } else {
            veff.minus(&threshold.low)
        };
        let derivative = threshold.high_weights[0].scaled_add(d1_xc, &gs.constant(self.xc));
        let below = guard(2, &vnew, op.vmax, Less)?;
        let voltage = if below {
            vnew.clone()
        } else {
            gs.constant(op.vmax)
        };
        let root = gs.constant(1.).minus(&voltage.divided_by(op.pb)).root()?;
        let cap = derivative.scaled(source_zero_cap).ratio(&root)?;
        let (extension, cap) = if below {
            (gs.constant(0.), cap)
        } else {
            let vx = vnew.offset(-op.vmax).scaled(0.5);
            let par = vx.divided_by(op.pb - op.vmax).offset(1.);
            (vx.times(&par.offset(1.)).ratio(&root)?, cap.times(&par))
        };
        let charge = voltage
            .ratio(&gs.constant(1.).midpoint(&root))?
            .plus(&extension)
            .scaled_add(source_zero_cap, &low_charge);
        let caps = [
            cap.product_add(&cplus.offset(gamma), &low_caps[0]),
            cap.product_add(&cminus.offset(-gamma), &low_caps[1]),
        ];
        Ok((charge, caps))
    }
}
