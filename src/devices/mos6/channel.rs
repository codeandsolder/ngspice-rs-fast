//! Shared Sakurai–Newton channel value equations and exact germs.
use super::Params;
use crate::devices::mos::{
    MEYER_MIN_VDSAT, Operating,
    arithmetic::{Value, classic_body},
};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater};

pub(super) struct Active<T> {
    pub(super) overdrive: T,
    pub(super) idsat: T,
    pub(super) lambda: T,
    pub(super) saturation: T,
    pub(super) linear: Option<(T, T)>,
}

pub(super) struct Channel<T> {
    pub(super) current: T,
    pub(super) von: T,
    pub(super) vdsat: Real,
    pub(super) meyer_vdsat: T,
    pub(super) sarg: T,
    pub(super) active: Option<Active<T>>,
}

pub(super) fn evaluate<T: Value>(
    op: &Operating<Params>,
    pol: Real,
    gate: &T,
    drain: &T,
    body: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Channel<T>, T::Error> {
    let p = &op.params;
    let sarg = classic_body(body, op.phi, &mut guard)?;
    let von = drain.scaled_add(
        -p.sigma,
        &body.scaled_add(
            -p.gamma1,
            &sarg.scaled_add(op.gamma, &gate.constant(op.vbi * pol)),
        ),
    );
    let overdrive = gate.minus(&von);
    if !guard(2, &overdrive, 0., Greater)? {
        return Ok(Channel {
            current: gate.constant(0.),
            von,
            vdsat: 0.,
            meyer_vdsat: gate.constant(0.),
            sarg,
            active: None,
        });
    }
    let (vdsat, meyer_vdsat, linear_voltage) =
        saturation_voltage(op, &overdrive, drain, &mut guard)?;
    let idsat = overdrive.positive_power(p.nc)?.scaled(p.betac);
    let lambda = body.scaled_add(-p.lambda1, &gate.constant(p.lambda0));
    // Preserve the scalar fused multiplication at the saturation factor.
    let saturation = idsat.times(&lambda.scaled_product_add(drain, 1.));
    let linear = if let Some(voltage) = linear_voltage {
        let ratio = drain.ratio(&voltage)?;
        let factor = gate.constant(2.).minus(&ratio).times(&ratio);
        Some((ratio, factor))
    } else {
        None
    };
    let current = linear.as_ref().map_or_else(
        || saturation.clone(),
        |(_, factor)| saturation.times(factor),
    );
    Ok(Channel {
        current,
        von,
        vdsat,
        meyer_vdsat,
        sarg,
        active: Some(Active {
            overdrive,
            idsat,
            lambda,
            saturation,
            linear,
        }),
    })
}

/// At a positive-drain cutoff the fractional saturation voltage can have
/// a singular derivative, but it affects neither the saturated channel
/// current nor the floored Meyer voltage. Compare in overdrive coordinates
/// in that case, where both boundaries are analytic and equivalent. The
/// active linear law still requires an actual analytic saturation voltage.
fn saturation_voltage<T: Value>(
    op: &Operating<Params>,
    overdrive: &T,
    drain: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<(Real, T, Option<T>), T::Error> {
    let p = &op.params;
    if overdrive.point() == 0. && p.nv > 0. && p.kv > 0. && drain.point() > 0. {
        let inverse = p.nv.recip();
        let floor = (MEYER_MIN_VDSAT / p.kv).powf(inverse);
        let drain_threshold = (drain.point() / p.kv).powf(inverse);
        if floor.is_finite() && floor > 0. && drain_threshold.is_finite() && drain_threshold > 0. {
            let threshold = drain.divided_by(p.kv).positive_power(inverse)?;
            // Both are strictly false in an infinitesimal neighbourhood
            // of this point. Their Taylor arguments also predict later
            // crossings of the actual voltage boundaries.
            let linear = guard(3, &overdrive.minus(&threshold), 0., Greater)?;
            let above_floor = guard(4, overdrive, floor, Greater)?;
            if !linear && !above_floor {
                return Ok((0., overdrive.constant(MEYER_MIN_VDSAT), None));
            }
        }
    }
    let voltage = overdrive.positive_power(p.nv)?.scaled(p.kv);
    let linear = guard(3, &voltage.minus(drain), 0., Greater)?;
    let above_floor = guard(4, &voltage, MEYER_MIN_VDSAT, Greater)?;
    let point = voltage.point();
    let effective = if above_floor {
        voltage.clone()
    } else {
        overdrive.constant(MEYER_MIN_VDSAT)
    };
    Ok((point, effective, linear.then_some(voltage)))
}
