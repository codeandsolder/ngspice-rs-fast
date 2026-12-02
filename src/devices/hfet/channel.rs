//! Common intrinsic HFET channel equations from hfeta and hfeta2.
//! Family-specific temperature preparation and gate currents stay with the devices.

use super::HfetInstance;
use crate::devices::{
    jfet::{self, CHARGE},
    mos::arithmetic::Value,
};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

/// Carrier-density cutoff shared by both C devices.
const N_MIN: Real = 1e-38;

#[derive(Debug, Clone, Copy)]
pub(super) struct ChannelModel {
    pub(super) eta: Real,
    pub(super) vs: Real,
    pub(super) rsi: Real,
    pub(super) rdi: Real,
    pub(super) vsigmat: Real,
    pub(super) vsigma: Real,
    pub(super) sigma0: Real,
    pub(super) eta2: Real,
    pub(super) gamma: Real,
    pub(super) m: Real,
    pub(super) eta1: Real,
    pub(super) d1: Real,
    pub(super) epsi: Real,
    pub(super) mc: Real,
    pub(super) pm: Real,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct ChannelTemperature {
    pub(super) vt: Real,
    pub(super) tmu: Real,
    pub(super) tvto: Real,
    pub(super) delta_sqr: Real,
    pub(super) n0: Real,
    pub(super) two_exponentials: bool,
    pub(super) n02: Real,
    pub(super) vt2: Real,
    pub(super) nmax: Real,
    pub(super) gchi0: Real,
    pub(super) imax: Real,
    pub(super) tlambda: Real,
    pub(super) vt1: Real,
    pub(super) cf: Real,
}

/// Active-channel intermediates needed by HFET1's gate and drain corrections.
#[derive(Debug, Clone, Copy)]
pub(super) struct Saturation<T> {
    pub(super) vsate: T,
    pub(super) delvsatevgt: Real,
    pub(super) delvgtvgs: Real,
    pub(super) sigma: Real,
    pub(super) vgte: T,
    pub(super) delvgtevgt: Real,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct IntrinsicChannel<T = Real> {
    pub(super) cdrain: T,
    pub(super) gm: Real,
    pub(super) gds: Real,
    pub(super) capgs: T,
    pub(super) capgd: T,
    pub(super) saturation: Option<Saturation<T>>,
}

impl IntrinsicChannel {
    /// The C cutoff returns before checking active-channel quantities.
    pub(super) fn is_finite(self) -> bool {
        [self.cdrain, self.gm, self.gds, self.capgs, self.capgd]
            .iter()
            .all(|v| v.is_finite())
    }
}

/// Ordinary C-compatible load: the scalar instance of the same value law.
#[inline]
pub(super) fn evaluate(
    model: &ChannelModel,
    derived: &ChannelTemperature,
    instance: &HfetInstance,
    vgs: Real,
    vds: Real,
) -> IntrinsicChannel {
    match evaluate_law(
        model,
        derived,
        instance,
        &vgs,
        &vds,
        |_, argument, boundary, direction| Ok(argument.partial_cmp(&boundary) == Some(direction)),
    ) {
        Ok(result) => result,
        Err(never) => match never {},
    }
}

pub(super) fn effective_overdrive<T: Value>(
    u: &T,
    width: Real,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<(T, T), T::Error> {
    // DELTA=0 is a genuine piecewise max, not a removable sqrt(0).
    // Record its branch only for the unsmoothed model; positive widths
    // use an algebraically smooth cancellation-safe expression.
    let result = if width == 0. {
        let weight = if guard(2, u, 0., Greater)? {
            1.
        } else if guard(3, u, 0., Less)? {
            0.
        } else {
            0.5
        };
        (u.scaled(weight), u.constant(weight))
    } else {
        let smoothed = jfet::smoothed_extrema_law(u, &u.constant(0.), width)?;
        (smoothed.high, smoothed.high_weights[0].clone())
    };
    Ok(result)
}

/// Carrier population and its physical voltage slopes, shared by transport
/// and capacitance. The latter requires the bias dependence of these slopes.
pub(super) struct Carrier<T> {
    pub(super) density: T,
    pub(super) slope: T,
    pub(super) effective: T,
    pub(super) effective_slope: T,
    pub(super) sigma: T,
    pub(super) gate_slope: T,
}

fn carrier<T: Value>(
    model: &ChannelModel,
    derived: &ChannelTemperature,
    vgs: &T,
    vds: &T,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Carrier<T>, T::Error> {
    let vt = derived.vt;
    let etavth = model.eta * vt;
    let one = vgs.constant(1.);
    let overdrive = vgs.offset(-derived.tvto);
    let (rolloff, rolloff_slope) =
        super::rolloff_law(&overdrive.offset(-model.vsigmat).divided_by(model.vsigma))?;
    let sigma = rolloff.scaled(model.sigma0);
    let vgt = sigma.product_add(vds, &overdrive);
    let u = vgt.scaled(0.5).divided_by(vt).offset(-1.);
    let (effective, delvgtevgt) = effective_overdrive(&u, derived.delta_sqr.sqrt(), guard)?;
    let effective_voltage = effective.offset(1.).scaled(2. * vt);
    let (nsn, slope) = super::soft_density_law(derived.n0, &vgt, etavth)?;
    let (nsm, delnsmvgt) = if derived.two_exponentials {
        let thermal = model.eta2 * vt;
        let argument = vgt
            .offset(derived.tvto)
            .offset(-derived.vt2)
            .divided_by(thermal);
        // If the second population overflows, form its ratio from the
        // reciprocal exponential instead of passing an infinite germ.
        let second = argument.scaled_exponential(derived.n02);
        if second.point().is_infinite() && nsn.point().is_finite() {
            let ratio = nsn.times(&argument.scaled(-1.).scaled_exponential(derived.n02.recip()));
            let fraction = one.ratio(&ratio.offset(1.))?;
            let density = nsn.times(&fraction);
            let derivative = fraction.times(&fraction).product_add(
                &slope,
                &density.divided_by(thermal).times(&ratio.times(&fraction)),
            );
            (density, derivative)
        } else {
            super::series_density_law(&nsn, &slope, &second, thermal)?
        }
    } else {
        (nsn, slope)
    };
    let gate_slope = vds
        .scaled(model.sigma0)
        .divided_by(model.vsigma)
        .product_add(&rolloff_slope.scaled(-1.), &one);
    Ok(Carrier {
        density: nsm,
        slope: delnsmvgt,
        effective: effective_voltage,
        effective_slope: delvgtevgt,
        sigma,
        gate_slope,
    })
}

/// The exact value and capacitance laws, with the historical scalar Newton
/// partials separately retained for the ordinary load and HFET1 correction.
pub(super) fn evaluate_law<T: Value>(
    model: &ChannelModel,
    derived: &ChannelTemperature,
    instance: &HfetInstance,
    vgs: &T,
    vds: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<IntrinsicChannel<T>, T::Error> {
    let Carrier {
        density: nsm,
        slope: delnsmvgt,
        effective: vgte,
        effective_slope: delvgtevgt,
        sigma,
        gate_slope: delvgtvgs,
    } = carrier(model, derived, vgs, vds, &mut guard)?;
    if guard(1, &nsm, N_MIN, Less)? {
        return Ok(IntrinsicChannel {
            cdrain: vgs.constant(0.),
            gm: 0.,
            gds: 0.,
            capgs: vgs.constant(derived.cf),
            capgd: vgs.constant(derived.cf),
            saturation: None,
        });
    }
    let parameters = GammaParameters {
        nmax: derived.nmax,
        gamma: model.gamma,
        gchi0: derived.gchi0,
        imax: derived.imax,
        rsi: model.rsi,
        root_rsi: model.rsi,
        rdi: model.rdi,
        velocity_length: model.vs / derived.tmu * instance.l,
        m: model.m,
        lambda: derived.tlambda,
    };
    let result = gamma_transport(
        &parameters,
        vds,
        Carrier {
            density: nsm,
            slope: delnsmvgt,
            effective: vgte,
            effective_slope: delvgtevgt,
            sigma,
            gate_slope: delvgtvgs,
        },
    )?;
    let GammaResult {
        cdrain,
        gm,
        gds,
        saturation,
        vsate,
        drain_ratio,
        channel_slope,
        ..
    } = result;
    let cgc = gate_capacitance(model, derived, instance, vgs, &channel_slope)?;
    let [source_capacitance, drain_capacitance] = partition_capacitances(
        Partition {
            mc: model.mc,
            pm: model.pm,
            fringe: derived.cf,
        },
        vds,
        &vsate,
        &drain_ratio,
        &cgc,
    )?;
    Ok(IntrinsicChannel {
        cdrain,
        gm,
        gds,
        capgs: source_capacitance,
        capgd: drain_capacitance,
        saturation: Some(saturation),
    })
}

/// Shared gamma-limited HFET/MESA transport; MESA level 4 retains its
/// reference distinction between unscaled and temperature-scaled RSI.
pub(super) struct GammaParameters {
    pub(super) nmax: Real,
    pub(super) gamma: Real,
    pub(super) gchi0: Real,
    pub(super) imax: Real,
    pub(super) rsi: Real,
    pub(super) root_rsi: Real,
    pub(super) rdi: Real,
    pub(super) velocity_length: Real,
    pub(super) m: Real,
    pub(super) lambda: Real,
}
pub(super) struct GammaResult<T> {
    pub(super) cdrain: T,
    pub(super) gm: Real,
    pub(super) gds: Real,
    pub(super) saturation: Saturation<T>,
    pub(super) vsate: T,
    pub(super) drain_ratio: T,
    pub(super) channel_slope: T,
    pub(super) normalized_density: T,
}
pub(super) fn gamma_transport<T: Value>(
    parameters: &GammaParameters,
    vds: &T,
    carrier: Carrier<T>,
) -> Result<GammaResult<T>, T::Error> {
    let Carrier {
        density: nsm,
        slope: delnsmvgt,
        effective: vgte,
        effective_slope: delvgtevgt,
        sigma,
        gate_slope: delvgtvgs,
    } = carrier;
    let vl = parameters.velocity_length;
    let rt = parameters.rsi + parameters.rdi;
    let one = vds.constant(1.);
    let density_power = nsm.divided_by(parameters.nmax).power(parameters.gamma)?;
    let density_scale = density_power.offset(1.).power(parameters.gamma.recip())?;
    let ns = nsm.ratio(&density_scale)?;
    let gchi = ns.scaled(parameters.gchi0);
    let resistive_scale = gchi.scaled_add(rt, &one);
    let gch = gchi.ratio(&resistive_scale)?;
    let gchim = nsm.scaled(parameters.gchi0);
    let saturation_root = gchim
        .scaled(2.)
        .scaled_add(parameters.root_rsi, &one)
        .plus(&vgte.times(&vgte).divided_by(vl * vl))
        .root()?;
    let saturation_denominator = gchim
        .scaled_add(parameters.rsi, &one)
        .plus(&saturation_root);
    let isatm = gchim.times(&vgte).ratio(&saturation_denominator)?;
    let current_power = isatm.divided_by(parameters.imax).power(parameters.gamma)?;
    let isat = isatm.ratio(&current_power.offset(1.).power(parameters.gamma.recip())?)?;
    let vsate = isat.ratio(&gch)?;
    let drain_ratio = vds.ratio(&vsate)?;
    let drain_power = drain_ratio.power(parameters.m)?;
    let drain_scale = drain_power.offset(1.).power(parameters.m.recip())?;
    let delidgch = vds
        .times(&vds.scaled_add(parameters.lambda, &one))
        .ratio(&drain_scale)?;
    let cdrain = gch.times(&delidgch);
    // These scalar partials are the original C load convention, independent
    // of the exact multivariate derivatives propagated by T.
    let delidvsate =
        cdrain.point() * drain_power.point() / vsate.point() / (1. + drain_power.point());
    let delidvds = gch.point() / drain_scale.point()
        * parameters.lambda.mul_add(
            vds.point(),
            parameters.lambda.mul_add(vds.point(), 1.) / (1. + drain_power.point()),
        );
    let delgchgchi = 1. / (resistive_scale.point() * resistive_scale.point());
    let delnsnsm = ns.ratio(&nsm)?.ratio(&density_power.offset(1.))?;
    let delvsateisat = 1. / gch.point();
    let delisatisatm = isat.point() / isatm.point() / (1. + current_power.point());
    let delisatmvgte = gchim.point()
        * (saturation_denominator.point()
            - vgte.point() * vgte.point() / (vl * vl * saturation_root.point()))
        / (saturation_denominator.point() * saturation_denominator.point());
    let delvsategch = -vsate.point() / gch.point();
    let delisatmgchim = vgte.point()
        * (gchim.point() * parameters.rsi).mul_add(
            -(1. + 1. / saturation_root.point()),
            saturation_denominator.point(),
        )
        / (saturation_denominator.point() * saturation_denominator.point());
    let conductance_gate_slope =
        delgchgchi * parameters.gchi0 * delnsnsm.point() * delnsmvgt.point();
    let delvsatevgt = delvsategch.mul_add(
        conductance_gate_slope,
        delvsateisat
            * delisatisatm
            * (delisatmgchim * parameters.gchi0)
                .mul_add(delnsmvgt.point(), delisatmvgte * delvgtevgt.point()),
    );
    let current_gate_slope =
        delidvsate.mul_add(delvsatevgt, delidgch.point() * conductance_gate_slope);
    let gm = current_gate_slope * delvgtvgs.point();
    let gds = current_gate_slope.mul_add(sigma.point(), delidvds);
    let channel_slope = delnsnsm.times(&delnsmvgt).times(&delvgtvgs);
    Ok(GammaResult {
        cdrain,
        gm,
        gds,
        saturation: Saturation {
            vsate: vsate.clone(),
            delvsatevgt,
            delvgtvgs: delvgtvgs.point(),
            sigma: sigma.point(),
            vgte,
            delvgtevgt: delvgtevgt.point(),
        },
        vsate,
        drain_ratio,
        channel_slope,
        normalized_density: density_power,
    })
}

/// Partition the sheet and depletion capacitance using the shared channel voltage.
#[derive(Clone, Copy)]
pub(super) struct Partition {
    pub(super) mc: Real,
    pub(super) pm: Real,
    pub(super) fringe: Real,
}
pub(super) fn partition_capacitances<T: Value>(
    partition: Partition,
    vds: &T,
    vsate: &T,
    drain_ratio: &T,
    cgc: &T,
) -> Result<[T; 2], T::Error> {
    let one = vds.constant(1.);
    let vdse = vds.times(
        &drain_ratio
            .power(partition.mc)?
            .offset(1.)
            .power(-partition.mc.recip())?,
    );
    let denominator = vsate.scaled_add(2., &vdse.scaled(-1.));
    let a = vsate.minus(&vdse).ratio(&denominator)?;
    let a = a.times(&a);
    let third = 2. / 3.;
    let p = drain_ratio
        .scaled(-1.)
        .exponential()
        .scaled_add(1. - partition.pm, &vds.constant(partition.pm));
    let source_capacitance = cgc
        .scaled(2. * third)
        .times(&one.minus(&a))
        .ratio(&p.offset(1.))?
        .offset(partition.fringe);
    let a = vsate.ratio(&denominator)?;
    let a = a.times(&a);
    let drain_capacitance = p
        .scaled(2.)
        .scaled(third)
        .times(cgc)
        .times(&one.minus(&a))
        .ratio(&p.offset(1.))?
        .offset(partition.fringe);
    Ok([source_capacitance, drain_capacitance])
}

/// The common sheet-density and depletion contribution to gate capacitance.
fn gate_capacitance<T: Value>(
    model: &ChannelModel,
    derived: &ChannelTemperature,
    instance: &HfetInstance,
    vgs: &T,
    channel_slope: &T,
) -> Result<T, T::Error> {
    let one = vgs.constant(1.);
    let temp = model.eta1 * derived.vt;
    let argument = vgs.offset(-derived.vt1).scaled(-1.).divided_by(temp);
    let cg1 = if argument.point() > 0. {
        // Scale numerator and denominator by exp(-argument); the
        // depletion contribution tends smoothly to zero, not infinity.
        let inverse = argument.scaled(-1.).exponential();
        inverse.ratio(&inverse.scaled_add(model.d1 / model.epsi, &vgs.constant(temp)))?
    } else {
        one.ratio(
            &argument
                .exponential()
                .scaled_add(temp, &vgs.constant(model.d1 / model.epsi)),
        )?
    };
    Ok(channel_slope
        .scaled(CHARGE)
        .plus(&cg1)
        .scaled(instance.w * instance.l))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::maths::taylor::{Jet, differential::Differential};
    use crate::primitives::SpiceResult;

    #[test]
    fn zero_smoothing_uses_the_one_sided_maximum_germ() -> SpiceResult<()> {
        for direction in [-1., 1.] {
            let u = Differential::<1>::variable(0, Jet::affine(12, 0., direction))?;
            let (value, slope) = effective_overdrive(&u, 0., &mut |_, v, boundary, side| {
                Ok(v.value.compare(boundary) == Some(side))
            })?;
            let expected = if direction > 0. { 1. } else { 0. };
            assert_eq!(slope.point(), expected);
            assert_eq!(value.value.coefficients()[1], expected * direction);
            assert_eq!(value.gradient[0].as_ref().map_or(0., Jet::value), expected);
        }
        Ok(())
    }
}
