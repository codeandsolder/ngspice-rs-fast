//! Shared scalar and differential Shichman-Hodges channel value equations.
use super::Params;
use crate::devices::mos::{
    Operating,
    arithmetic::{Value, classic_body},
};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater};

#[derive(Clone, Copy)]
pub(super) enum Region {
    Off,
    Saturated,
    Linear,
}

pub(super) struct Channel<T> {
    pub(super) current: T,
    pub(super) von: T,
    pub(super) vdsat: T,
    pub(super) sarg: T,
    pub(super) vgst: T,
    pub(super) betap: T,
    pub(super) intrinsic: T,
    pub(super) region: Region,
}

pub(super) fn evaluate<T: Value>(
    op: &Operating<Params>,
    pol: Real,
    vgx: &T,
    vdsm: &T,
    vbx: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Channel<T>, T::Error> {
    let zero = vgx.constant(0.);
    let sarg = classic_body(vbx, op.phi, &mut guard)?;
    let von = sarg.scaled_add(op.gamma, &vgx.constant(op.vbi * pol));
    let vgst = vgx.minus(&von);
    let mut result = Channel {
        current: zero.clone(),
        von,
        vdsat: zero.clone(),
        sarg,
        vgst: vgst.clone(),
        betap: zero.clone(),
        intrinsic: zero,
        region: Region::Off,
    };
    if !guard(2, &vgst, 0., Greater)? {
        return Ok(result);
    }
    result.vdsat = vgst.clone();
    let betap = vdsm
        .scaled_add(op.params.lambda, &vgx.constant(1.))
        .scaled(op.beta);
    if guard(3, &vgst.minus(vdsm), 0., Greater)? {
        let intrinsic = vdsm.times(&vdsm.scaled_add(-0.5, &vgst));
        result.current = betap.times(&intrinsic);
        result.intrinsic = intrinsic;
        result.region = Region::Linear;
    } else {
        result.current = betap.times(&vgst).times(&vgst).scaled(0.5);
        result.region = Region::Saturated;
    }
    result.betap = betap;
    Ok(result)
}
