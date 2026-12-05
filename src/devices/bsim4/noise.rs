//! `b4noi.c` (`BSIM4noise`, `N_CALC`/`N_DENS`): the instance's noise
//! generators at one frequency, from the values the `MODEINITSMSIG` load
//! leaves on the instance.
//!
//! The analysis owns gains, `Nintegrate` and the output columns; this file
//! reproduces what C passes to `NevalSrc`/`NevalSrc2` and the flicker factor
//! it multiplies the `N_GAIN` gain by, in C's order and arithmetic.
// Compact-model noise reductions retain their physical ordering, but use
// fused products and cancellation-free density differences where possible.

use super::fields::{Instance, Model, SizeParam};
use super::host::state;
use crate::devices::noise::{BOLTZMANN, CHARGE};

/// `N_MINLOG` (`noisedef.h`).
const N_MINLOG: f64 = 1E-38;

/// C's `MAX` macro.
fn max(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

/// One generator, on BSIM4-local nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Source {
    /// `NevalSrc(..., THERMNOISE, a, b, conductance)`.
    Thermal(i32, i32, f64),
    /// `NevalSrc(..., SHOTNOISE, a, b, current)`.
    Shot(i32, i32, f64),
    /// `NevalSrc(..., N_GAIN, a, b, 0)` then `noizDens *= factor`.
    Gain(i32, i32, f64),
    /// `noizDens = 0.0` without evaluating a source.
    Zero,
    /// `NevalSrc2(..., THERMNOISE, a, b, g1, c, d, g2, phase)`.
    Correlated {
        /// C's `node1`, `node2`.
        first: (i32, i32),
        /// C's `param1`.
        g1: f64,
        /// C's `node3`, `node4`.
        second: (i32, i32),
        /// C's `param2`.
        g2: f64,
        /// C's `phi21`.
        phase: f64,
    },
}

/// `BSIM4nNames`, in C's order (the instance total `""` follows).
pub(super) const NAMES: [&str; 14] = [
    ".rd", ".rs", ".rg", ".rbps", ".rbpd", ".rbpb", ".rbsb", ".rbdb", ".id", ".1overf", ".igs",
    ".igd", ".igb", ".corl",
];

/// `Eval1ovFNoise`: the unified flicker-noise density.
fn eval_1ov_f_noise(
    drain_voltage: f64,
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    freq: f64,
    temp: f64,
) -> f64 {
    let drain_current = instance.cd.abs();
    let effective_length = 2.0f64.mul_add(-model.lintnoi, size.leff);
    let length_squared = effective_length * effective_length;
    let esat = 2.0 * instance.vsattemp / instance.ueff;
    let channel_length_modulation = if model.em <= 0.0 {
        // Flicker noise modified (JX).
        0.0
    } else {
        let field_ratio = (((drain_voltage - instance.Vdseff) / size.litl) + model.em) / esat;
        let channel_length_modulation = size.litl * max(field_ratio, N_MINLOG).ln();
        // Bugfix in C.
        if channel_length_modulation < 0.0 {
            0.0
        } else {
            channel_length_modulation
        }
    };
    let frequency_power = freq.powf(model.ef);
    let channel_numerator = CHARGE * CHARGE * BOLTZMANN * drain_current * temp * instance.ueff;
    let channel_denominator =
        1.0e10 * frequency_power * instance.Abulk * model.coxe * length_squared;
    let source_density = model.coxe * instance.Vgsteff / CHARGE;
    let depletion = instance.AbovVgst2Vtm * instance.Vdseff;
    let drain_density =
        model.coxe * instance.Vgsteff * instance.AbovVgst2Vtm.mul_add(-instance.Vdseff, 1.0)
            / CHARGE;
    // source_density-drain_density rounds to zero when the channel depletion is below one ULP
    // of 1-depletion. Recover the physical difference from its *factor*,
    // while preserving the independent difference for large depletions.
    let density_drop = if depletion.is_finite() && depletion.abs() <= 0.5 {
        source_density * depletion
    } else {
        source_density - drain_density
    };
    let numerator = source_density + instance.nstar;
    let denominator = drain_density + instance.nstar;
    let ratio = numerator / denominator;
    let log_trap_ratio = if numerator.is_finite()
        && numerator > 0.
        && denominator.is_finite()
        && denominator > 0.
        && ratio >= N_MINLOG
    {
        let relative_drop = density_drop / denominator;
        if relative_drop.is_finite() && relative_drop > -1. {
            relative_drop.ln_1p()
        } else {
            numerator.ln() - denominator.ln()
        }
    } else {
        max(ratio, N_MINLOG).ln()
    };
    let log_trap = model.oxideTrapDensityA * log_trap_ratio;
    let linear_trap = model.oxideTrapDensityB * density_drop;
    // Factored difference of squares prevents N0² and Nl² from
    // independently rounding to the same large value (or overflowing).
    let quadratic_trap =
        (model.oxideTrapDensityC * 0.5) * (density_drop * (source_density + drain_density));

    let modulation_numerator = BOLTZMANN * temp * drain_current * drain_current;
    let modulation_denominator =
        1.0e10 * frequency_power * length_squared * size.weff * instance.nf;
    let trap_at_drain = (model.oxideTrapDensityC * drain_density).mul_add(
        drain_density,
        model
            .oxideTrapDensityB
            .mul_add(drain_density, model.oxideTrapDensityA),
    );
    let drain_density_squared = (drain_density + instance.nstar) * (drain_density + instance.nstar);
    (channel_numerator / channel_denominator).mul_add(
        log_trap + linear_trap + quadratic_trap,
        modulation_numerator / modulation_denominator * channel_length_modulation * trap_at_drain
            / drain_density_squared,
    )
}

/// Drain/source resistance noise and the mode-1 channel-noise factors.
struct SeriesNoise {
    source_conductance: f64,
    drain_conductance: f64,
    inverse_channel_resistance: f64,
    partition_beta: f64,
    partition_theta: f64,
}

fn series_noise(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    state0: &dyn Fn(usize) -> f64,
) -> SeriesNoise {
    let mut inverse_channel_resistance = 0.0;
    let mut partition_theta = 0.0;
    let mut partition_beta = 0.0;
    let source_conductance;
    let drain_conductance;
    if model.tnoiMod == 0 {
        if model.rdsMod == 0 {
            source_conductance = instance.sourceConductance;
            drain_conductance = instance.drainConductance;
            // `inverse_channel_resistance` is used below.
            inverse_channel_resistance = if instance.grdsw > 0.0 {
                1.0 / instance.grdsw
            } else {
                0.0
            };
        } else {
            source_conductance = instance.gstot;
            drain_conductance = instance.gdtot;
            inverse_channel_resistance = 0.0;
        }
    } else if model.tnoiMod == 1 {
        let mut field_squared = instance.Vgsteff / instance.EsatL;
        field_squared *= field_squared;
        partition_beta = model.rnoia * (field_squared * model.tnoia).mul_add(size.leff, 1.0);
        partition_theta = model.rnoib * (field_squared * model.tnoib).mul_add(size.leff, 1.0);
        if partition_theta > 0.9 {
            partition_theta = 0.9;
        }
        if partition_theta > 0.9 * partition_beta {
            // 4.6.2
            partition_theta = 0.9 * partition_beta;
        }
        let (mut source, mut drain) = if model.rdsMod == 0 {
            (instance.sourceConductance, instance.drainConductance)
        } else {
            (instance.gstot, instance.gdtot)
        };
        if state0(state::VDS) >= 0.0 {
            source *= 1.0 + partition_theta * partition_theta * source / instance.IdovVds;
        } else {
            drain *= 1.0 + partition_theta * partition_theta * drain / instance.IdovVds;
        }
        source_conductance = source;
        drain_conductance = drain;
    } else {
        // tnoiMod=2 (v4.7).
        if model.rdsMod == 0 {
            source_conductance = instance.sourceConductance;
            drain_conductance = instance.drainConductance;
        } else {
            source_conductance = instance.gstot;
            drain_conductance = instance.gdtot;
        }
    }

    SeriesNoise {
        source_conductance,
        drain_conductance,
        inverse_channel_resistance,
        partition_beta,
        partition_theta,
    }
}

/// Resistance generators occupy the first eight entries, in C's order.
fn resistance_generators(
    model: &Model,
    instance: &Instance,
    series: &SeriesNoise,
    mult_i: f64,
    out: &mut [Source; 14],
) {
    out[0] = Source::Thermal(
        instance.dNodePrime,
        instance.dNode,
        series.drain_conductance * mult_i,
    );
    out[1] = Source::Thermal(
        instance.sNodePrime,
        instance.sNode,
        series.source_conductance * mult_i,
    );

    out[2] = if instance.rgateMod == 1 {
        Source::Thermal(
            instance.gNodePrime,
            instance.gNodeExt,
            instance.grgeltd * mult_i,
        )
    } else if instance.rgateMod == 2 {
        let gate_ratio = 1.0 + instance.grgeltd / instance.gcrg;
        let gate_ratio_squared = gate_ratio * gate_ratio;
        Source::Thermal(
            instance.gNodePrime,
            instance.gNodeExt,
            instance.grgeltd * mult_i / gate_ratio_squared,
        )
    } else if instance.rgateMod == 3 {
        Source::Thermal(
            instance.gNodeMid,
            instance.gNodeExt,
            instance.grgeltd * mult_i,
        )
    } else {
        Source::Zero
    };

    let mut bodymode = 5;
    if instance.rbodyMod == 2 {
        if !model.rbps0Given || !model.rbpd0Given {
            bodymode = 1;
        } else if (!model.rbsbx0Given && !model.rbsby0Given)
            || (!model.rbdbx0Given && !model.rbdby0Given)
        {
            bodymode = 3;
        }
    }
    if instance.rbodyMod != 0 {
        if bodymode == 5 {
            out[3] = Source::Thermal(
                instance.bNodePrime,
                instance.sbNode,
                instance.grbps * mult_i,
            );
            out[4] = Source::Thermal(
                instance.bNodePrime,
                instance.dbNode,
                instance.grbpd * mult_i,
            );
            out[5] = Source::Thermal(instance.bNodePrime, instance.bNode, instance.grbpb * mult_i);
            out[6] = Source::Thermal(instance.bNode, instance.sbNode, instance.grbsb * mult_i);
            out[7] = Source::Thermal(instance.bNode, instance.dbNode, instance.grbdb * mult_i);
        }
        if bodymode == 3 {
            out[3] = Source::Thermal(
                instance.bNodePrime,
                instance.sbNode,
                instance.grbps * mult_i,
            );
            out[4] = Source::Thermal(
                instance.bNodePrime,
                instance.dbNode,
                instance.grbpd * mult_i,
            );
            out[5] = Source::Thermal(instance.bNodePrime, instance.bNode, instance.grbpb * mult_i);
        }
        if bodymode == 1 {
            out[5] = Source::Thermal(instance.bNodePrime, instance.bNode, instance.grbpb * mult_i);
        }
    }
}

struct CorrelatedNoise {
    channel_conductance: f64,
    gate_noise_ratio: f64,
    correlation: f64,
}

/// Mode-2 channel and induced-gate noise parameters.
fn correlated_noise(model: &Model, instance: &Instance, size: &SizeParam) -> CorrelatedNoise {
    let depletion = instance.Vdseff * instance.AbovVgst2Vtm;
    let eta = instance.Vdseff.mul_add(-instance.AbovVgst2Vtm, 1.0);
    // 1-(1-depletion) loses sub-ULP depletion and changes correlated
    // channel noise. Preserve the direct physical product when finite.
    let depletion_term = if depletion.is_finite() {
        depletion
    } else {
        1.0 - eta
    };
    let eta_sum = 1.0 + eta;
    let charge_denominator = eta_sum + 2.0 * instance.Abulk * model.vtm / instance.Vgsteff;
    let effective_length = size.leff;
    let saturated_length = effective_length * (1.0 + instance.Vdseff / instance.EsatL);
    let length_ratio = effective_length / saturated_length;
    let mut gamma = length_ratio
        * 0.5f64.mul_add(
            eta_sum,
            depletion_term * depletion_term / (6.0 * charge_denominator),
        );
    let denominator_squared = charge_denominator * charge_denominator;
    let depletion_squared = depletion_term * depletion_term;
    let denominator_fourth = denominator_squared * denominator_squared;
    let mut delta = (eta_sum / denominator_squared
        - 5.0f64.mul_add(eta_sum, charge_denominator) * depletion_squared
            / (15.0 * denominator_fourth)
        + depletion_squared * depletion_squared / (9.0 * denominator_fourth * charge_denominator))
        / (6.0 * length_ratio * length_ratio * length_ratio);
    let charge_ratio = depletion_term / charge_denominator;
    let epsilon =
        (charge_ratio - charge_ratio * charge_ratio * charge_ratio / 3.0) / (6.0 * length_ratio);
    let mut field_squared = instance.Vgsteff / instance.EsatL;
    field_squared *= field_squared;
    let partition_c = model.rnoic * (field_squared * model.tnoic).mul_add(effective_length, 1.0);
    let correlation = if model.v48intVersion <= 480 {
        epsilon / (gamma * delta).sqrt() * (2.5316 * partition_c)
    } else {
        // Limits added for rnoia..tnoic in BSIM4.8.1. NaN and signed zero
        // propagate exactly as in the two ordered C comparisons.
        let gamma_delta = gamma * delta;
        let correlation = if gamma_delta > 0.0 {
            epsilon / (gamma * delta).sqrt() * (2.5316 * partition_c)
        } else {
            1.0
        };
        correlation.clamp(0., 1.)
    };

    let partition_beta = model.rnoia * (field_squared * model.tnoia).mul_add(effective_length, 1.0);
    let partition_theta =
        model.rnoib * (field_squared * model.tnoib).mul_add(effective_length, 1.0);
    gamma *= 3.0 * partition_beta * partition_beta;
    delta *= 3.75 * partition_theta * partition_theta;

    let channel_conductance = gamma * instance.noiGd0;
    let oxide_capacitance = instance.Coxeff * size.weffCV * instance.nf * size.leffCV;
    let capacitance_ratio = oxide_capacitance / instance.noiGd0;
    // Earlier models did not guard the ratio, including nonfinite inputs.
    let gate_noise_ratio = if model.v48intVersion <= 480 || (gamma > 0.0 && delta > 0.0) {
        capacitance_ratio * (delta / gamma).sqrt()
    } else {
        0.0
    };
    CorrelatedNoise {
        channel_conductance,
        gate_noise_ratio,
        correlation,
    }
}

fn channel_generators(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    series: &SeriesNoise,
    freq: f64,
    mult_i: f64,
    out: &mut [Source; 14],
) {
    match model.tnoiMod {
        0 => {
            // Both C version branches load the same `.id` source; the 4.8.0
            // branch leaves `noizDens[BSIM4CORLNOIZ]` unassigned (an
            // indeterminate stack value C adds to the total). The port uses
            // zero there.
            let mobility_charge = instance.ueff * instance.qinv.abs();
            let leff_squared = size.leff * size.leff;
            let channel_denominator =
                mobility_charge.mul_add(series.inverse_channel_resistance, leff_squared);
            out[8] = Source::Thermal(
                instance.dNodePrime,
                instance.sNodePrime,
                (mobility_charge / channel_denominator) * model.ntnoi * mult_i,
            );
        }
        1 => {
            let mut transconductance_squared = instance.gm + instance.gmbs + instance.gds;
            transconductance_squared *= transconductance_squared;
            let gate_noise =
                series.partition_theta * series.partition_theta * transconductance_squared
                    / instance.IdovVds;
            let partitioned_transconductance = f64::mul_add(
                series.partition_beta,
                instance.gm + instance.gmbs,
                instance.gds,
            );
            let channel_noise =
                partitioned_transconductance * partitioned_transconductance / instance.IdovVds;
            out[8] = Source::Thermal(
                instance.dNodePrime,
                instance.sNodePrime,
                (channel_noise - gate_noise) * mult_i,
            );
        }
        2 => {
            let correlated = correlated_noise(model, instance, size);
            let channel_conductance = correlated.channel_conductance;
            let correlation_squared = correlated.correlation * correlated.correlation;
            let uncorrelated_fraction = 1.0 - correlation_squared;
            out[8] = Source::Thermal(
                instance.dNodePrime,
                instance.sNodePrime,
                channel_conductance * uncorrelated_fraction * mult_i,
            );

            // Output noise due to two correlated noise sources.
            let omega = 2.0 * std::f64::consts::PI * freq;
            let frequency_ratio = omega * correlated.gate_noise_ratio;
            let frequency_ratio_squared = frequency_ratio * frequency_ratio;
            let gate_fraction = frequency_ratio_squared / (1.0 + frequency_ratio_squared);
            out[13] = if instance.mode >= 0 {
                Source::Correlated {
                    first: (instance.dNodePrime, instance.sNodePrime),
                    g1: channel_conductance * correlation_squared * mult_i,
                    second: (instance.gNodePrime, instance.sNodePrime),
                    g2: channel_conductance * gate_fraction * mult_i,
                    phase: 0.5 * std::f64::consts::PI,
                }
            } else {
                Source::Correlated {
                    first: (instance.sNodePrime, instance.dNodePrime),
                    g1: channel_conductance * correlation_squared * mult_i,
                    second: (instance.gNodePrime, instance.dNodePrime),
                    g2: channel_conductance * gate_fraction * mult_i,
                    phase: 0.5 * std::f64::consts::PI,
                }
            };
        }
        // C's switch has no default: the caller rejects unsupported modes.
        _ => {}
    }
}

/// `BSIM4noise`'s `N_DENS` evaluation for one instance at `freq` (Hz):
/// the 14 generators in [`NAMES`] order. `state0` is C's `CKTstates[0]` at
/// the operating point, `temp` is `CKTtemp` (K).
pub(super) fn generators(
    model: &Model,
    instance: &Instance,
    size: &SizeParam,
    state0: &dyn Fn(usize) -> f64,
    freq: f64,
    temp: f64,
) -> [Source; 14] {
    let mut out = [Source::Zero; 14];
    let mult_i = instance.mult_i * instance.m;
    let mult_fn = instance.mult_fn * instance.m;
    let series = series_noise(model, instance, size, state0);
    resistance_generators(model, instance, &series, mult_i, &mut out);
    channel_generators(model, instance, size, &series, freq, mult_i, &mut out);

    let factor = match model.fnoiMod {
        0 => {
            mult_fn * model.kf * (model.af * max(instance.cd.abs(), N_MINLOG).ln()).exp()
                / (freq.powf(model.ef) * size.leff * size.leff * model.coxe)
        }
        1 => {
            let mut drain_voltage = state0(state::VDS);
            if drain_voltage < 0.0 {
                drain_voltage = -drain_voltage;
            }
            let strong_inversion =
                eval_1ov_f_noise(drain_voltage, model, instance, size, freq, temp);
            let weak_numerator = model.oxideTrapDensityA * BOLTZMANN * temp;
            let weak_denominator = size.weff
                * instance.nf
                * size.leff
                * freq.powf(model.ef)
                * 1.0e10
                * instance.nstar
                * instance.nstar;
            let weak_inversion = weak_numerator / weak_denominator * instance.cd * instance.cd;
            let total = weak_inversion + strong_inversion;
            if total > 0.0 {
                mult_fn * (strong_inversion * weak_inversion) / total
            } else {
                0.0
            }
        }
        // No C case: the gain stays unmultiplied.
        _ => 1.0,
    };
    out[9] = Source::Gain(instance.dNodePrime, instance.sNodePrime, factor);

    if instance.mode >= 0 {
        // Bugfix in C.
        out[10] = Source::Shot(
            instance.gNodePrime,
            instance.sNodePrime,
            mult_i * (instance.Igs + instance.Igcs),
        );
        out[11] = Source::Shot(
            instance.gNodePrime,
            instance.dNodePrime,
            mult_i * (instance.Igd + instance.Igcd),
        );
    } else {
        out[10] = Source::Shot(
            instance.gNodePrime,
            instance.sNodePrime,
            mult_i * (instance.Igs + instance.Igcd),
        );
        out[11] = Source::Shot(
            instance.gNodePrime,
            instance.dNodePrime,
            mult_i * (instance.Igd + instance.Igcs),
        );
    }
    out[12] = Source::Shot(
        instance.gNodePrime,
        instance.bNodePrime,
        mult_i * instance.Igb,
    );
    out
}

#[cfg(test)]
mod tests {
    use super::{BOLTZMANN, CHARGE, Instance, Model, SizeParam, eval_1ov_f_noise};

    /// In strong inversion, a representable sub-ULP depletion still changes
    /// trap density. Both N0-Nl and N0²-Nl² in the old form round to zero,
    /// incorrectly erasing both the B/C and logarithmic A flicker terms.
    #[test]
    fn flicker_trap_noise_retains_sub_ulp_charge_depletion() {
        let nominal = 4e18;
        let fraction = 2_f64.powi(-55);
        let mut model = Model {
            coxe: 1.,
            em: 0.,
            ef: 1.,
            lintnoi: 0.,
            oxideTrapDensityC: 1.,
            ..Model::default()
        };
        let device = Instance {
            Vgsteff: nominal * CHARGE,
            Vdseff: 1.,
            AbovVgst2Vtm: fraction,
            cd: 1.,
            ueff: 0.1,
            Abulk: 1.,
            nf: 1.,
            nstar: 1.,
            ..Instance::default()
        };
        let size = SizeParam {
            leff: 1e-6,
            weff: 1e-6,
            ..SizeParam::default()
        };
        let n0 = model.coxe * device.Vgsteff / CHARGE;
        let nl = model.coxe * device.Vgsteff * (1. - fraction) / CHARGE;
        assert_eq!(n0.to_bits(), nl.to_bits());
        let scaling = CHARGE * CHARGE * BOLTZMANN * device.cd * 300. * device.ueff
            / (1e10 * device.Abulk * model.coxe * size.leff * size.leff);
        let recovered = n0 * fraction;
        let wants = [
            0.5 * recovered * (n0 + nl),
            (recovered / (nl + device.nstar)).ln_1p(),
        ];
        for (case, expected_trap) in wants.into_iter().enumerate() {
            model.oxideTrapDensityA = if case == 1 { 1. } else { 0. };
            model.oxideTrapDensityC = if case == 0 { 1. } else { 0. };
            let expected = scaling * expected_trap;
            let got = eval_1ov_f_noise(1., &model, &device, &size, 1., 300.);
            assert!(
                got.is_finite() && got > 0. && (got - expected).abs() <= expected * 3e-14,
                "trap case {case}: expected {expected:.17e}, got {got:.17e}"
            );
        }
    }
}
