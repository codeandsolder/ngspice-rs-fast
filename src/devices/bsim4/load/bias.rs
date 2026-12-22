//! C's initial mode selection, predictor and junction voltage limiting.
//! No prepared or live instance fields are modified by this stage.
//! The host history writes remain in their original order.
use super::{CONST_VT0, Instance, LoadCkt, Model, mode, state};
use crate::devices::limiting::{Limited, fetlim, limvds, pnjlim};

/// The selected and limited terminal voltages (polarity normalized), plus
/// the reference charge-computation and convergence decisions.
pub(super) struct LoadBias {
    pub(super) charge_needed: bool,
    pub(super) limited: bool,
    pub(super) qdef: f64,
    pub(super) vbd: f64,
    pub(super) vbd_jct: f64,
    pub(super) vbs: f64,
    pub(super) vbs_jct: f64,
    pub(super) vdbd: f64,
    pub(super) vdbs: f64,
    pub(super) vdes: f64,
    pub(super) vds: f64,
    pub(super) vgb: f64,
    pub(super) vgd: f64,
    pub(super) vges: f64,
    pub(super) vgmb: f64,
    pub(super) vgmd: f64,
    pub(super) vgms: f64,
    pub(super) vgs: f64,
    pub(super) vsbs: f64,
    pub(super) vses: f64,
}

/// First-order extrapolation in differences preserves constant history
/// and avoids cancellation of two large weighted history values.
fn extrapolate(previous: f64, older: f64, ratio: f64) -> f64 {
    ratio.mul_add(previous - older, previous)
}

/// Independent polarity-normalized trial coordinates. Derived voltages
/// are reconstructed only at the reference's observation boundaries.
#[derive(Clone, Copy, Default)]
struct BiasVoltages {
    vds: f64,
    vgs: f64,
    vbs: f64,
    vges: f64,
    vgms: f64,
    vdbs: f64,
    vsbs: f64,
    vses: f64,
    vdes: f64,
    qdef: f64,
}

impl BiasVoltages {
    fn history(read: impl Fn(usize) -> f64) -> Self {
        Self {
            vds: read(state::VDS),
            vgs: read(state::VGS),
            vbs: read(state::VBS),
            vges: read(state::VGES),
            vgms: read(state::VGMS),
            vdbs: read(state::VDBS),
            vsbs: read(state::VSBS),
            vses: read(state::VSES),
            vdes: read(state::VDES),
            qdef: read(state::QDEF),
        }
    }

    fn initial_junction(model: &Model, here: &Instance, load_mode: u32) -> Self {
        let polarity = f64::from(model.r#type);
        let vds = polarity * here.icVDS;
        let gate = polarity * here.icVGS;
        let bulk = polarity * here.icVBS;
        if vds == 0.
            && gate == 0.
            && bulk == 0.
            && (load_mode
                & (mode::MODETRAN | mode::MODEAC | mode::MODEDCOP | mode::MODEDCTRANCURVE)
                != 0
                || load_mode & mode::MODEUIC == 0)
        {
            let startup_gate = polarity.mul_add(here.vth0, 0.1);
            return Self {
                vds: 0.1,
                vdes: 0.11,
                vses: -0.01,
                vgs: startup_gate,
                vges: startup_gate,
                vgms: startup_gate,
                ..Self::default()
            };
        }
        let (external_drain, external_source) = if vds > 0. {
            (vds + 0.01, -0.01)
        } else if vds < 0. {
            (vds - 0.01, 0.01)
        } else {
            (0., 0.)
        };
        Self {
            vds,
            vgs: gate,
            vbs: bulk,
            vges: gate,
            vgms: gate,
            vdbs: bulk,
            vsbs: bulk,
            vses: external_source,
            vdes: external_drain,
            qdef: 0.,
        }
    }

    fn predict(ckt: &mut impl LoadCkt) -> Self {
        let ratio = ckt.delta() / ckt.delta_old(1);
        let mut next = |slot| {
            ckt.set_state0(slot, ckt.state1(slot));
            extrapolate(ckt.state1(slot), ckt.state2(slot), ratio)
        };
        let vds = next(state::VDS);
        let vgs = next(state::VGS);
        let external_gate = next(state::VGES);
        let mid_gate = next(state::VGMS);
        let vbs = next(state::VBS);
        ckt.set_state0(state::VBD, ckt.state0(state::VBS) - ckt.state0(state::VDS));
        ckt.set_state0(state::VDBS, ckt.state1(state::VDBS));
        let drain_bulk = extrapolate(ckt.state1(state::VDBS), ckt.state2(state::VDBS), ratio);
        ckt.set_state0(
            state::VDBD,
            ckt.state0(state::VDBS) - ckt.state0(state::VDS),
        );
        let mut next = |slot| {
            ckt.set_state0(slot, ckt.state1(slot));
            extrapolate(ckt.state1(slot), ckt.state2(slot), ratio)
        };
        Self {
            vds,
            vgs,
            vbs,
            vges: external_gate,
            vgms: mid_gate,
            vdbs: drain_bulk,
            vsbs: next(state::VSBS),
            vses: next(state::VSES),
            vdes: next(state::VDES),
            qdef: next(state::QDEF),
        }
    }

    fn trial(model: &Model, here: &Instance, ckt: &impl LoadCkt) -> Self {
        let source = ckt.rhs_old(here.sNodePrime);
        let polarity = f64::from(model.r#type);
        let relative = |node| polarity * (ckt.rhs_old(node) - source);
        Self {
            vds: relative(here.dNodePrime),
            vgs: relative(here.gNodePrime),
            vbs: relative(here.bNodePrime),
            vges: relative(here.gNodeExt),
            vgms: relative(here.gNodeMid),
            vdbs: relative(here.dbNode),
            vsbs: relative(here.sbNode),
            vses: relative(here.sNode),
            vdes: relative(here.dNode),
            qdef: polarity * ckt.rhs_old(here.qNode),
        }
    }

    fn finish(self, here: &Instance, charge_needed: bool, limited: bool) -> LoadBias {
        let bulk_drain = self.vbs - self.vds;
        let drain_body = self.vdbs - self.vds;
        LoadBias {
            charge_needed,
            limited,
            qdef: self.qdef,
            vbd: bulk_drain,
            vbd_jct: if here.rbodyMod == 0 {
                bulk_drain
            } else {
                drain_body
            },
            vbs: self.vbs,
            vbs_jct: if here.rbodyMod == 0 {
                self.vbs
            } else {
                self.vsbs
            },
            vdbd: drain_body,
            vdbs: self.vdbs,
            vdes: self.vdes,
            vds: self.vds,
            vgb: self.vgs - self.vbs,
            vgd: self.vgs - self.vds,
            vges: self.vges,
            vgmb: self.vgms - self.vbs,
            vgmd: self.vgms - self.vds,
            vgms: self.vgms,
            vgs: self.vgs,
            vsbs: self.vsbs,
            vses: self.vses,
        }
    }
}

/// Track actual limiting separately from the reference diode flags.
#[derive(Default)]
struct TrackingLimiter {
    changed: std::cell::Cell<bool>,
}

impl TrackingLimiter {
    fn track(&self, before: f64, after: f64) -> f64 {
        self.changed
            .set(self.changed.get() || before.to_bits() != after.to_bits());
        after
    }

    fn fet(&self, voltage: f64, previous: f64, threshold: f64) -> f64 {
        self.track(voltage, fetlim(voltage, previous, threshold))
    }

    fn drain(&self, voltage: f64, previous: f64) -> f64 {
        self.track(voltage, limvds(voltage, previous))
    }

    fn junction(&self, voltage: f64, previous: f64, critical: f64) -> Limited {
        let limited = pnjlim(voltage, previous, CONST_VT0, critical);
        self.track(voltage, limited.value);
        limited
    }
}

fn limit_gate_and_series(
    trial: &mut BiasVoltages,
    model: &Model,
    here: &Instance,
    ckt: &impl LoadCkt,
    limiter: &TrackingLimiter,
    previous_drain: f64,
) {
    // All reverse differences are from the original trial and history,
    // before drain-source limiting changes the coordinate system.
    let gate_drain = trial.vgs - trial.vds;
    let external_gate_drain = trial.vges - trial.vds;
    let mid_gate_drain = trial.vgms - trial.vds;
    let previous_gate = ckt.state0(state::VGS) - previous_drain;
    let previous_external_gate = ckt.state0(state::VGES) - previous_drain;
    let previous_mid_gate = ckt.state0(state::VGMS) - previous_drain;
    let threshold = here.von;
    if previous_drain >= 0. {
        trial.vgs = limiter.fet(trial.vgs, ckt.state0(state::VGS), threshold);
        trial.vds = trial.vgs - gate_drain;
        trial.vds = limiter.drain(trial.vds, previous_drain);
        if matches!(here.rgateMod, 1..=3) {
            trial.vges = limiter.fet(trial.vges, ckt.state0(state::VGES), threshold);
            if here.rgateMod == 3 {
                trial.vgms = limiter.fet(trial.vgms, ckt.state0(state::VGMS), threshold);
            }
        }
        if model.rdsMod != 0 {
            trial.vdes = limiter.drain(trial.vdes, ckt.state0(state::VDES));
            trial.vses = -limiter.drain(-trial.vses, -ckt.state0(state::VSES));
        }
    } else {
        let limited_gate = limiter.fet(gate_drain, previous_gate, threshold);
        trial.vds = trial.vgs - limited_gate;
        trial.vds = -limiter.drain(-trial.vds, -previous_drain);
        trial.vgs = limited_gate + trial.vds;
        if matches!(here.rgateMod, 1..=3) {
            trial.vges =
                limiter.fet(external_gate_drain, previous_external_gate, threshold) + trial.vds;
            if here.rgateMod == 3 {
                trial.vgms = limiter.fet(mid_gate_drain, previous_mid_gate, threshold) + trial.vds;
            }
        }
        if model.rdsMod != 0 {
            trial.vdes = -limiter.drain(-trial.vdes, -ckt.state0(state::VDES));
            trial.vses = limiter.drain(trial.vses, ckt.state0(state::VSES));
        }
    }
}

fn limit_junctions(
    trial: &mut BiasVoltages,
    raw: BiasVoltages,
    model: &Model,
    here: &Instance,
    ckt: &impl LoadCkt,
    limiter: &TrackingLimiter,
    previous_drain: f64,
) -> bool {
    if trial.vds >= 0. {
        let intrinsic = limiter.junction(trial.vbs, ckt.state0(state::VBS), model.vcrit);
        trial.vbs = intrinsic.value;
        if here.rbodyMod == 0 {
            intrinsic.limited
        } else {
            let drain = limiter.junction(trial.vdbs, ckt.state0(state::VDBS), model.vcrit);
            trial.vdbs = drain.value;
            let source = limiter.junction(trial.vsbs, ckt.state0(state::VSBS), model.vcrit);
            trial.vsbs = source.value;
            drain.limited || source.limited
        }
    } else {
        // The reference uses the bulk-drain differences from the
        // pre-limited trial for these two junctions.
        let intrinsic = limiter.junction(raw.vbs - raw.vds, ckt.state0(state::VBD), model.vcrit);
        trial.vbs = intrinsic.value + trial.vds;
        if here.rbodyMod == 0 {
            intrinsic.limited
        } else {
            let drain = limiter.junction(raw.vdbs - raw.vds, ckt.state0(state::VDBD), model.vcrit);
            trial.vdbs = drain.value + trial.vds;
            let previous_source = ckt.state0(state::VSBS) - previous_drain;
            let source = limiter.junction(trial.vsbs - trial.vds, previous_source, model.vcrit);
            trial.vsbs = source.value + trial.vds;
            drain.limited || source.limited
        }
    }
}

fn limit_trial(
    trial: &mut BiasVoltages,
    model: &Model,
    here: &Instance,
    ckt: &impl LoadCkt,
) -> bool {
    if !ckt.limiting() {
        return false;
    }
    let raw = *trial;
    let limiter = TrackingLimiter::default();
    let previous_drain = ckt.state0(state::VDS);
    limit_gate_and_series(trial, model, here, ckt, &limiter, previous_drain);
    let junction_changed = limit_junctions(trial, raw, model, here, ckt, &limiter, previous_drain);
    if ckt.capturing_bias_residual() {
        if limiter.changed.get() {
            true
        } else {
            // Keep the physical coordinates when the limiter only
            // reconstructed a rounded difference.
            *trial = raw;
            false
        }
    } else {
        junction_changed
    }
}

/// Select C's prior state or trial voltage, then limit junctions where enabled.
#[inline(never)]
pub(super) fn select(model: &Model, here: &Instance, ckt: &mut impl LoadCkt) -> LoadBias {
    let load_mode = ckt.mode();
    // No integration for a DC sweep, but still evaluate capacitances.
    let charge_needed = load_mode
        & (mode::MODEDCTRANCURVE | mode::MODEAC | mode::MODETRAN | mode::MODEINITSMSIG)
        != 0
        || (load_mode & mode::MODETRANOP != 0 && load_mode & mode::MODEUIC != 0);
    let (trial, limited) = if load_mode & mode::MODEINITSMSIG != 0 {
        (BiasVoltages::history(|slot| ckt.state0(slot)), true)
    } else if load_mode & mode::MODEINITTRAN != 0 {
        (BiasVoltages::history(|slot| ckt.state1(slot)), true)
    } else if load_mode & mode::MODEINITJCT != 0 && here.off == 0 {
        (BiasVoltages::initial_junction(model, here, load_mode), true)
    } else if load_mode & (mode::MODEINITJCT | mode::MODEINITFIX) != 0 && here.off != 0 {
        (BiasVoltages::default(), true)
    } else {
        let mut trial = if load_mode & mode::MODEINITPRED != 0 {
            BiasVoltages::predict(ckt)
        } else {
            BiasVoltages::trial(model, here, ckt)
        };
        let limited = limit_trial(&mut trial, model, here, ckt);
        (trial, limited)
    };
    trial.finish(here, charge_needed, limited)
}

/// Store limited terminal voltages and report limiting in C order.
pub(super) fn commit(here: &Instance, ckt: &mut impl LoadCkt, bias: &LoadBias) {
    if (here.off == 0 || ckt.mode() & mode::MODEINITFIX == 0) && bias.limited {
        ckt.noncon();
    }
    ckt.set_state0(state::VDS, bias.vds);
    ckt.set_state0(state::VGS, bias.vgs);
    ckt.set_state0(state::VBS, bias.vbs);
    ckt.set_state0(state::VBD, bias.vbd);
    ckt.set_state0(state::VGES, bias.vges);
    ckt.set_state0(state::VGMS, bias.vgms);
    ckt.set_state0(state::VDBS, bias.vdbs);
    ckt.set_state0(state::VDBD, bias.vdbd);
    ckt.set_state0(state::VSBS, bias.vsbs);
    ckt.set_state0(state::VSES, bias.vses);
    ckt.set_state0(state::VDES, bias.vdes);
    ckt.set_state0(state::QDEF, bias.qdef);
}

#[cfg(test)]
mod tests {
    use super::extrapolate;

    #[test]
    fn predictor_preserves_constant_and_small_history_changes() {
        for ratio in [0., 0.1, 1., 1e6, 1e16] {
            assert_eq!(extrapolate(0.125, 0.125, ratio), 0.125);
        }
        let older = 1_f64.next_down();
        assert_eq!(extrapolate(1., older, 2_f64.powi(53)), 2.);
        assert_eq!(extrapolate(0.5, 0.25, 2.), 1.);
    }
}
