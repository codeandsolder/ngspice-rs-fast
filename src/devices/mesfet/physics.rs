//! Shared scalar and physical Statz channel and gate-charge equations.
use super::{DEL, Model, Operating, VMAX};
use crate::devices::{jfet::smoothed_extrema_law, mos::arithmetic::Value};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

pub(super) fn channel<T: Value>(
    model: &Model,
    op: &Operating,
    vgs: &T,
    vgd: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<(T, [Real; 2]), T::Error> {
    let (alpha, b, lambda, beta) = (model.alpha, model.b, model.lambda, op.beta);
    if beta == 0. {
        return Ok((vgs.constant(0.), [0.; 2]));
    }
    let vds = vgs.minus(vgd);
    let reverse = guard(6, &vds, 0., Less)?;
    let (gate, direction) = if reverse { (vgd, -1.) } else { (vgs, 1.) };
    let overdrive = gate.offset(-model.vto);
    if !guard(7, &overdrive, 0., Greater)? {
        return Ok((gate.constant(0.), [0.; 2]));
    }
    let drain = vds.scaled(direction);
    let prod = drain.scaled_add(lambda, &gate.constant(1.));
    let betap = prod.scaled(beta);
    let denom = overdrive.scaled_add(b, &gate.constant(1.));
    let invdenom = gate.constant(1.).ratio(&denom)?;
    let (lfact, dl_drain) = if guard(8, &drain, 3. / alpha, Less)? {
        let fraction = drain.scaled(alpha).divided_by(3.);
        let complement = gate.constant(1.).minus(&fraction);
        // 1-(1-fraction)^3, without cancellation at tiny drain bias.
        (
            fraction.times(&complement.product_add(&complement, &complement.offset(1.))),
            alpha * complement.point() * complement.point(),
        )
    } else {
        (gate.constant(1.), 0.)
    };
    let intrinsic = overdrive.times(&overdrive).times(&invdenom);
    let current = betap.times(&intrinsic).times(&lfact).scaled(direction);
    let gm = betap.point()
        * overdrive.point()
        * (1. + denom.point())
        * invdenom.point()
        * invdenom.point()
        * lfact.point();
    let gds = beta * intrinsic.point() * dl_drain.mul_add(prod.point(), lambda * lfact.point());
    Ok((
        current,
        [direction * gm, if reverse { gds + gm } else { gds }],
    ))
}

/// The total Statz charge and its two first partials. The latter are
/// differentiated as constitutive coefficients (not as integrated loads).
/// Their two one-forms sum to the exact differential of the total charge.
pub(super) fn charge<T: Value>(
    model: &Model,
    op: &Operating,
    vgs: &T,
    vgd: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<(T, [T; 2]), T::Error> {
    let [cgs, cgd] = [op.czgs, op.czgd];
    if cgs == 0. && cgd == 0. {
        let zero = vgs.constant(0.);
        return Ok((zero.clone(), [zero.clone(), zero]));
    }
    let gate = smoothed_extrema_law(vgs, vgd, model.alpha.recip())?;
    let [cplus, cminus] = gate.high_weights;
    let low_charge = gate.low.scaled(cgd);
    // The lower-gate contribution does not depend on PB. A structurally
    // absent depletion branch must not evaluate an irrelevant square root.
    if cgs == 0. {
        return Ok((low_charge, [cminus.scaled(cgd), cplus.scaled(cgd)]));
    }
    let bounded = smoothed_extrema_law(&gate.high, &vgs.constant(model.vto), DEL)?;
    let below = guard(9, &bounded.high, VMAX, Less)?;
    let voltage = if below {
        bounded.high.clone()
    } else {
        vgs.constant(VMAX)
    };
    let root = vgs
        .constant(1.)
        .minus(&voltage.divided_by(model.pb))
        .root()?;
    let extension = if below {
        vgs.constant(0.)
    } else {
        bounded.high.offset(-VMAX).ratio(&root)?
    };
    let charge = voltage
        .ratio(&vgs.constant(1.).midpoint(&root))?
        .plus(&extension)
        .scaled_add(cgs, &low_charge);
    let cap = vgs
        .constant(cgs)
        .ratio(&root)?
        .times(&bounded.high_weights[0]);
    let caps = [
        cap.product_add(&cplus, &cminus.scaled(cgd)),
        cap.product_add(&cminus, &cplus.scaled(cgd)),
    ];
    Ok((charge, caps))
}
