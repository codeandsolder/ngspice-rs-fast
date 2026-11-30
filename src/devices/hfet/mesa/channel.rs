//! Shared scalar and physical MESA channel values. The scalar reference
//! Newton/AC derivatives remain separate from the exact differential germ.
use super::{Derived, EPSILON_GAAS, Mesa, N_MIN, SpectralLambda};
use crate::devices::{
    hfet::{Model, channel::effective_overdrive},
    mos::arithmetic::Value,
};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::{self, Greater, Less};

pub(super) struct ChannelLaw<T> {
    pub(super) current: T,
    gm: Real,
    gds: Real,
    pub(super) caps: [T; 2],
}

impl<T: Value> ChannelLaw<T> {
    fn cutoff(input: &T, cap: Real) -> Self {
        Self {
            current: input.constant(0.),
            gm: 0.,
            gds: 0.,
            caps: [input.constant(cap), input.constant(cap)],
        }
    }
}

struct Bias<T> {
    vgt: T,
    vgte: T,
    sigma: T,
    rolloff_slope: T,
    delvgtevgt: T,
}

fn bias<T: Value>(
    model: &Model,
    derived: &Derived,
    vgs: &T,
    vds: &T,
    von: &T,
    factor: Real,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Bias<T>, T::Error> {
    let vgt0 = vgs.minus(von);
    let (rolloff, rolloff_slope) =
        super::super::rolloff_law(&vgt0.offset(-model.vsigmat).divided_by(model.vsigma))?;
    let sigma = rolloff.scaled(model.sigma0);
    let vgt = sigma.product_add(vds, &vgt0);
    let u = vgt.scaled(factor).divided_by(derived.vts).offset(-1.);
    let (effective, delvgtevgt) = effective_overdrive(&u, derived.delta_sqr.sqrt(), guard)?;
    let vgte = effective.offset(1.).scaled(derived.vts / factor);
    Ok(Bias {
        vgt,
        vgte,
        sigma,
        rolloff_slope,
        delvgtevgt,
    })
}

/// Shared MESA charge partition. It has no HFET-specific empirical split.
fn partition<T: Value>(
    model: &Model,
    derived: &Derived,
    vds: &T,
    vsate: &T,
    cgc: &T,
) -> Result<[T; 2], T::Error> {
    let vdse = vds.times(
        &vds.ratio(vsate)?
            .power(model.mc)?
            .offset(1.)
            .power(-model.mc.recip())?,
    );
    let denominator = vsate.scaled_add(2., &vdse.scaled(-1.));
    let source = vsate.minus(&vdse).ratio(&denominator)?;
    let drain = vsate.ratio(&denominator)?;
    Ok([source, drain].map(|ratio| {
        cgc.scaled(2. / 3.).product_add(
            &ratio.times(&ratio).scaled(-1.).offset(1.),
            &vds.constant(derived.cf),
        )
    }))
}

/// The common two-population harmonic saturation-current law.
fn saturation<T: Value>(
    a: &T,
    vgte: &T,
    isatb: &T,
    source_resistance: Real,
    tc: Real,
) -> Result<(T, T, T, T, T), T::Error> {
    let f = a
        .scaled(2.)
        .scaled_add(source_resistance, &a.constant(1.))
        .root()?;
    let d = a.scaled_add(source_resistance, &a.constant(1.)).plus(&f);
    let e = vgte.scaled_add(tc, &a.constant(1.));
    let isata = a.times(vgte).ratio(&d)?.ratio(&e)?;
    let isat = isata.times(isatb).ratio(&isata.plus(isatb))?;
    Ok((f, d, e, isata, isat))
}

impl Mesa {
    pub(super) fn channel(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: Real,
        vds: Real,
        von: Real,
    ) -> SpiceResult<(Real, Real, Real, Real, Real)> {
        let law = match self.channel_law(
            derived,
            spectral,
            &vgs,
            &vds,
            &von,
            |_, value, boundary, direction| Ok(value.partial_cmp(&boundary) == Some(direction)),
        ) {
            Ok(law) => law,
            Err(never) => match never {},
        };
        let [capgs, capgd] = law.caps;
        let values = [law.current, law.gm, law.gds, capgs, capgd];
        if values.iter().any(|value| !value.is_finite()) {
            return Err(self.numerical("nonfinite MESA channel equations"));
        }
        Ok((law.current, law.gm, law.gds, capgs, capgd))
    }

    pub(super) fn channel_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: &T,
        vds: &T,
        von: &T,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<ChannelLaw<T>, T::Error> {
        if self.level == 2. {
            self.mesa1_law(derived, spectral, vgs, vds, von, &mut guard)
        } else if self.level == 3. {
            self.mesa2_law(derived, spectral, vgs, vds, von, &mut guard)
        } else if self.level == 4. {
            self.mesa3_law(derived, vgs, vds, von, &mut guard)
        } else {
            Ok(ChannelLaw::cutoff(vgs, 0.))
        }
    }

    /// mesa1 (level 2): mobility, depletion density and bias-dependent
    /// transport exponent. Preserve the reference spectral slope algebra.
    fn mesa1_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: &T,
        vds: &T,
        von: &T,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<ChannelLaw<T>, T::Error> {
        let model = &self.model;
        let lambda = derived.tlambda;
        let eta = derived.teta;
        let vt = derived.vts;
        let etavth = eta * vt;
        let rt = derived.trsi + derived.trdi;
        let Bias {
            vgt,
            vgte,
            sigma,
            rolloff_slope,
            delvgtevgt,
        } = bias(model, derived, vgs, vds, von, 1., guard)?;
        let exponent = vgt.divided_by(etavth);
        let sqrt1 = if guard(4, &vgte, derived.vpo, Greater)? {
            vgs.constant(0.)
        } else {
            vgte.divided_by(-derived.vpo).offset(1.).root()?
        };
        let denom = vgs
            .constant(1. / model.nd / model.d)
            .ratio(&sqrt1.scaled(-1.).offset(1.))?;
        // Evaluate the carrier density using the bounded exponential in
        // either direction. A deep cutoff must not evaluate exp(-vgt/Vt)
        // to infinity before the cutoff guard can be reached.
        let (ns, delnsvgt) = if exponent.point() < 0. {
            let thermal_density = exponent.scaled_exponential(derived.n0);
            let normalizer = denom.product_add(&thermal_density, &vgs.constant(1.));
            let ns = thermal_density.ratio(&normalizer)?;
            let slope = ns.point() / normalizer.point() / etavth;
            (ns, slope)
        } else {
            let inverse = exponent.scaled(-1.).scaled_exponential(derived.n0.recip());
            let ns = vgs.constant(1.).ratio(&inverse.plus(&denom))?;
            let slope = ns.point() * (ns.point() * inverse.point()) / etavth;
            (ns, slope)
        };
        if guard(1, &ns, N_MIN, Less)? {
            return Ok(ChannelLaw::cutoff(vgs, derived.cf));
        }
        let mu = vgt.scaled_add(model.theta, &vgs.constant(derived.tmu));
        let vl = vgs.constant(model.vs).ratio(&mu)?.scaled(self.instance.l);
        let beta = vgs
            .constant(derived.beta)
            .ratio(&vl.scaled_add(3., &vgs.constant(derived.vpo)))?;
        let a = beta.scaled(2.).times(&vgte);
        let gchi = mu.scaled(derived.gchi0).times(&ns);
        let gch = gchi.ratio(&gchi.scaled_add(rt, &vgs.constant(1.)))?;
        let isatb = mu.times(&exponent.scaled_exponential(derived.isatb0));
        let (f, d, e, isata, isat) = saturation(&a, &vgte, &isatb, derived.trsi, model.tc)?;
        let vsate = isat.ratio(&gch)?;
        let m = vgte.scaled_add(model.alpha, &vgs.constant(model.m));
        let g = vds.ratio(&vsate)?.variable_power(&m)?;
        let h = g.offset(1.).variable_power(&vgs.constant(1.).ratio(&m)?)?;
        let delidgch0 = vds.ratio(&h)?;
        let delidgch = delidgch0.times(&vds.scaled_add(lambda, &vgs.constant(1.)));
        let cdrain = gch.times(&delidgch);
        let temp = if guard(5, &vgt, derived.vpo, Greater)? {
            vgs.constant(0.)
        } else {
            vgt.divided_by(-derived.vpo).offset(1.).root()?
        };
        let area_cap = self.instance.w * self.instance.l * EPSILON_GAAS;
        let cgc = if exponent.point() < 0. {
            let thermal = exponent.exponential();
            exponent
                .scaled_exponential(area_cap)
                .ratio(&temp.product_add(&thermal, &vgs.constant(1.)))?
        } else {
            vgs.constant(area_cap)
                .ratio(&temp.plus(&exponent.scaled(-1.).exponential()))?
        }
        .divided_by(model.d);
        let caps = partition(model, derived, vds, &vsate, &cgc)?;
        let current = cdrain.clone();
        let vds = vds.point();
        let sigma = sigma.point();
        let rolloff_slope = rolloff_slope.point();
        let delvgtevgt = delvgtevgt.point();
        let vgte = vgte.point();
        let mu = mu.point();
        let vl = vl.point();
        let beta = beta.point();
        let a = a.point();
        let sqrt1 = sqrt1.point();
        let ns = ns.point();
        let gchi = gchi.point();
        let gch = gch.point();
        let isatb = isatb.point();
        let f = f.point();
        let d = d.point();
        let e = e.point();
        let isata = isata.point();
        let vsate = vsate.point();
        let m = m.point();
        let g = g.point();
        let h = h.point();
        let delidgch0 = delidgch0.point();
        let delidgch = delidgch.point();
        let cdrain = cdrain.point();
        let temp = gchi.mul_add(rt, 1.);
        let delgchgchi = 1. / (temp * temp);
        let delgchins = derived.gchi0 * mu;
        let q = 1. - sqrt1;
        let delnsvgte = if sqrt1 == 0. {
            0.
        } else {
            0.5 * ns * ns / (derived.vpo * model.nd * model.d * sqrt1 * q * q)
        };
        let delidvds0 = gch / h;
        let delidvds1 = if vds == 0. {
            0.
        } else {
            cdrain * (vds / vsate).powf(m - 1.) / (vsate * (1. + g))
        };
        let delidvds = delidvds0.mul_add((2. * lambda).mul_add(vds, 1.), -delidvds1);
        let delidvsate = cdrain * g / (vsate * (1. + g));
        let delvsateisat = 1. / gch;
        let r = isata + isatb;
        let r = r * r;
        let delisatisata = isatb * isatb / r;
        let v = 1. + 1. / f;
        let ddevgte = d.mul_add(model.tc, 2. * beta * derived.trsi * v * e);
        let temp = d * d * e * e;
        let delisatavgte = (a * vgte).mul_add(-ddevgte, 2. * a * d * e) / temp;
        let delisatabeta = 2. * vgte * vgte * (a * e * derived.trsi).mul_add(-v, d * e) / temp;
        let delisatisatb = isata * isata / r;
        let delvsategch = -vsate / gch;
        let dvgtvgs = (vds * model.sigma0 / model.vsigma).mul_add(-rolloff_slope, 1.);
        let temp = derived.gchi0 * ns * model.theta;
        let dgchivgt = delgchins.mul_add(f64::mul_add(delnsvgte, delvgtevgt, delnsvgt), temp);
        let dvgtevds = delvgtevgt * sigma;
        let dgchivds = temp.mul_add(
            sigma,
            delgchins * delnsvgt.mul_add(sigma, delnsvgte * dvgtevds),
        );
        let temp2 =
            delisatabeta * 3. * beta * vl * model.theta / (mu * 3.0f64.mul_add(vl, derived.vpo));
        let disatavgt = delisatavgte.mul_add(delvgtevgt, temp2);
        let disatavds = temp2.mul_add(sigma, delisatavgte * dvgtevds);
        let disatbvgt = (isatb / mu).mul_add(model.theta, isatb / etavth);
        let p = delgchgchi * dgchivgt;
        let w = delgchgchi * dgchivds;
        let dvsatevgt = delvsategch.mul_add(
            p,
            delvsateisat * delisatisatb.mul_add(disatbvgt, delisatisata * disatavgt),
        );
        let dvsatevds = delvsategch.mul_add(
            w,
            delvsateisat * (delisatisatb * disatbvgt).mul_add(sigma, delisatisata * disatavds),
        );
        let (gmmadd, gdsmadd) = if model.alpha == 0. {
            (0., 0.)
        } else {
            let gmmadd = if vds == 0. {
                0.
            } else {
                cdrain
                    * (g.ln_1p() / (m * m) - g * (vds / vsate).ln() / (m * (1. + g)))
                    * model.alpha
                    * delvgtevgt
            };
            (gmmadd, gmmadd * sigma)
        };
        let gm1 = delidvsate * dvsatevgt;
        let g = delidvsate.mul_add(dvsatevgt, delidgch * p);
        let (gm, gds) = spectral.map_or_else(
            || {
                (
                    (g + gmmadd) * dvgtvgs,
                    delidgch.mul_add(w, delidvsate.mul_add(dvsatevds, delidvds)) + gdsmadd,
                )
            },
            |ac| {
                // The DC load records these terms before the lambda blend. The
                // AC load only substitutes the two direct lambda factors and
                // does not add the DC-only exponent derivative to gm.
                let gds0 = delidvsate.mul_add(dvsatevds, delidgch * w) + gdsmadd;
                let ac_gch = delidgch0 * ac.lambda.mul_add(ac.vds, 1.);
                let ac_vds = delidvds0.mul_add((2. * ac.lambda).mul_add(ac.vds, 1.), -delidvds1);
                (ac_gch.mul_add(p, gm1) * dvgtvgs, ac_vds + gds0)
            },
        );
        Ok(ChannelLaw {
            current,
            gm,
            gds,
            caps,
        })
    }

    /// mesa2 (level 3): donor regions, two carrier populations and the
    /// same MESA charge partition.
    fn mesa2_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: &T,
        vds: &T,
        von: &T,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<ChannelLaw<T>, T::Error> {
        let model = &self.model;
        let lambda = derived.tlambda;
        let vt = derived.vts;
        let etavth = derived.teta * vt;
        let rt = derived.trsi + derived.trdi;
        let Bias {
            vgt,
            vgte,
            sigma,
            rolloff_slope,
            delvgtevgt,
        } = bias(model, derived, vgs, vds, von, 1., guard)?;
        let a = vgte.scaled(2. * model.beta);
        let [nsa, ca, delnsavgte] = if guard(4, &vgt, derived.vpod, Greater)? {
            if guard(5, &vgte, derived.vpo, Greater)? {
                [
                    vgs.constant(model.ndu.mul_add(model.du, model.ndelta * model.th)),
                    vgs.constant(EPSILON_GAAS / model.du),
                    vgs.constant(0.),
                ]
            } else {
                let r = vgte
                    .scaled(-1.)
                    .offset(derived.vpo)
                    .divided_by(derived.vpou)
                    .root()?;
                [
                    r.scaled(-1.)
                        .offset(1.)
                        .scaled_add(model.ndu * model.du, &vgs.constant(model.ndelta * model.th)),
                    vgs.constant(EPSILON_GAAS / model.du).ratio(&r)?,
                    vgs.constant(model.ndu * model.du / derived.vpou / 2.)
                        .ratio(&r)?,
                ]
            }
        } else if guard(6, &vgte, derived.vpod, Greater)? {
            [
                vgs.constant(model.ndelta * model.th * (1. - model.du / model.th)),
                vgs.constant(EPSILON_GAAS / model.du),
                vgs.constant(0.),
            ]
        } else {
            let r = vgte
                .scaled(-1.)
                .offset(derived.vpod)
                .divided_by(derived.vpou)
                .scaled_add(model.ndu / model.ndelta, &vgs.constant(1.))
                .root()?;
            [
                r.offset(-1.)
                    .scaled_add(-model.du / model.th, &vgs.constant(1.))
                    .scaled(model.ndelta * model.th),
                vgs.constant(EPSILON_GAAS / model.du).ratio(&r)?,
                vgs.constant(model.du * model.ndu / 2. / derived.vpou)
                    .ratio(&r)?,
            ]
        };
        let b = vgt.divided_by(etavth).exponential();
        let cb = b.scaled(EPSILON_GAAS / (model.du + model.th));
        let nsb = b.scaled(derived.nsb0);
        let delnsbvgt = nsb.divided_by(etavth);
        let ns = nsa.times(&nsb).ratio(&nsa.plus(&nsb))?;
        if guard(1, &ns, N_MIN, Less)? {
            return Ok(ChannelLaw::cutoff(vgs, derived.cf));
        }
        let gchi = ns.scaled(derived.gchi0);
        let gch = gchi.ratio(&gchi.scaled_add(rt, &vgs.constant(1.)))?;
        let isatb = b.scaled(derived.isatb0);
        let (f, d, e, isata, isat) = saturation(&a, &vgte, &isatb, derived.trsi, model.tc)?;
        let vsate = isat.ratio(&gch)?;
        let g = vds.ratio(&vsate)?.power(model.m)?;
        let h = g.offset(1.).power(model.m.recip())?;
        let delidgch0 = vds.ratio(&h)?;
        let delidgch = delidgch0.times(&vds.scaled_add(lambda, &vgs.constant(1.)));
        let cdrain = gch.times(&delidgch);
        let cgc = ca
            .scaled(self.instance.w * self.instance.l)
            .times(&cb)
            .ratio(&ca.plus(&cb))?;
        let caps = partition(model, derived, vds, &vsate, &cgc)?;
        let current = cdrain.clone();
        let vds = vds.point();
        let sigma = sigma.point();
        let rolloff_slope = rolloff_slope.point();
        let delvgtevgt = delvgtevgt.point();
        let vgte = vgte.point();
        let a = a.point();
        let nsa = nsa.point();
        let delnsavgte = delnsavgte.point();
        let nsb = nsb.point();
        let delnsbvgt = delnsbvgt.point();
        let gchi = gchi.point();
        let gch = gch.point();
        let f = f.point();
        let d = d.point();
        let e = e.point();
        let isata = isata.point();
        let isatb = isatb.point();
        let vsate = vsate.point();
        let g = g.point();
        let h = h.point();
        let delidgch0 = delidgch0.point();
        let delidgch = delidgch.point();
        let cdrain = cdrain.point();
        let delidvds0 = gch / h;
        let delidvds1 = if vds == 0. {
            0.
        } else {
            cdrain * (vds / vsate).powf(model.m - 1.) / vsate / (1. + g)
        };
        let delidvds = delidvds0.mul_add((2. * lambda).mul_add(vds, 1.), -delidvds1);
        let delgchgchi = 1. / gchi.mul_add(rt, 1.) / gchi.mul_add(rt, 1.);
        let delgchins = derived.gchi0;
        let r = nsa + nsb;
        let r = r * r;
        let delnsvgt = f64::mul_add(nsa * nsa, delnsbvgt, nsb * nsb * delvgtevgt * delnsavgte) / r;
        let delidvsate = cdrain * g / vsate / (1. + g);
        let delvsateisat = 1. / gch;
        let r = isata + isatb;
        let r = r * r;
        let delisatisata = isatb * isatb / r;
        let ddevgte = d.mul_add(model.tc, 2. * model.beta * derived.trsi * (1. + 1. / f) * e);
        let delisatavgte = (a * vgte).mul_add(-ddevgte, 2. * a * d * e) / d / d / e / e;
        let delisatisatb = isata * isata / r;
        let delisatbvgt = isatb / etavth;
        let delvsategch = -vsate / gch;
        let delvgtvgs = (vds * model.sigma0 / model.vsigma).mul_add(-rolloff_slope, 1.);
        let p = delgchgchi * delgchins * delnsvgt;
        let delvsatevgt = delvsategch.mul_add(
            p,
            delvsateisat
                * delisatisatb.mul_add(delisatbvgt, delisatisata * delisatavgte * delvgtevgt),
        );
        let gm1 = delidvsate * delvsatevgt;
        let g = delidgch.mul_add(p, gm1);
        let (gm, gds) = spectral.map_or_else(
            || (g * delvgtvgs, g.mul_add(sigma, delidvds)),
            |ac| {
                let ac_gch = delidgch0 * ac.lambda.mul_add(ac.vds, 1.);
                let ac_vds = delidvds0.mul_add((2. * ac.lambda).mul_add(ac.vds, 1.), -delidvds1);
                // The DC load stores gds0 before the AC lambda substitution.
                let gds0 = g * sigma;
                (ac_gch.mul_add(p, gm1) * delvgtvgs, ac_vds + gds0)
            },
        );
        Ok(ChannelLaw {
            current,
            gm,
            gds,
            caps,
        })
    }

    /// mesa3 (level 4): saturation density and the cas/cbs capacitance.
    fn mesa3_law<T: Value>(
        &self,
        derived: &Derived,
        vgs: &T,
        vds: &T,
        von: &T,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<ChannelLaw<T>, T::Error> {
        let model = &self.model;
        let lambda = derived.tlambda;
        let vt = derived.vts;
        let etavth = derived.teta * vt;
        let vl = model.vs / derived.tmu * self.instance.l;
        let rt = derived.trsi + derived.trdi;
        let Bias {
            vgt,
            vgte,
            sigma,
            rolloff_slope,
            delvgtevgt,
        } = bias(model, derived, vgs, vds, von, 0.5, guard)?;
        let (nsm, delnsmvgt) = super::super::soft_density_law(derived.n0, &vgt, etavth)?;
        if guard(1, &nsm, N_MIN, Less)? {
            return Ok(ChannelLaw::cutoff(vgs, derived.cf));
        }
        let c = nsm.divided_by(model.nmax).power(model.gamma)?;
        let q = c.offset(1.).power(model.gamma.recip())?;
        let ns = nsm.ratio(&q)?;
        let gchi = ns.scaled(derived.gchi0);
        let gch = gchi.ratio(&gchi.scaled_add(rt, &vgs.constant(1.)))?;
        let gchim = nsm.scaled(derived.gchi0);
        let h = gchim
            .scaled(2.)
            .scaled_add(model.rsi, &vgs.constant(1.))
            .plus(&vgte.times(&vgte).divided_by(vl * vl))
            .root()?;
        let p = gchim.scaled_add(derived.trsi, &vgs.constant(1.)).plus(&h);
        let isatm = gchim.times(&vgte).ratio(&p)?;
        let g = isatm.divided_by(derived.imax).power(model.gamma)?;
        let isat = isatm.ratio(&g.offset(1.).power(model.gamma.recip())?)?;
        let vsate = isat.ratio(&gch)?;
        let d = vds.ratio(&vsate)?.power(model.m)?;
        let e = d.offset(1.).power(model.m.recip())?;
        let delidgch = vds
            .times(&vds.scaled_add(lambda, &vgs.constant(1.)))
            .ratio(&e)?;
        let cdrain = gch.times(&delidgch);
        let cgcm = vgs
            .constant(1.)
            .ratio(&vgt.divided_by(-etavth).exponential().scaled_add(
                1. / model.cbs * etavth / crate::devices::jfet::CHARGE / derived.n0,
                &vgs.constant(1. / model.cas * model.d / model.epsi),
            ))?;
        let cgc = cgcm
            .scaled(self.instance.w * self.instance.l)
            .ratio(&c.offset(1.).power(1. + model.gamma.recip())?)?;
        let caps = partition(model, derived, vds, &vsate, &cgc)?;
        let current = cdrain.clone();
        let vds = vds.point();
        let sigma = sigma.point();
        let rolloff_slope = rolloff_slope.point();
        let delvgtevgt = delvgtevgt.point();
        let vgte = vgte.point();
        let nsm = nsm.point();
        let delnsmvgt = delnsmvgt.point();
        let c = c.point();
        let ns = ns.point();
        let gchi = gchi.point();
        let gch = gch.point();
        let gchim = gchim.point();
        let h = h.point();
        let p = p.point();
        let isatm = isatm.point();
        let g = g.point();
        let isat = isat.point();
        let vsate = vsate.point();
        let d = d.point();
        let e = e.point();
        let delidgch = delidgch.point();
        let cdrain = cdrain.point();
        let delidvsate = cdrain * d / vsate / (1. + d);
        let delidvds = gch / e * lambda.mul_add(vds, lambda.mul_add(vds, 1.) / (1. + d));
        let a = gchi.mul_add(rt, 1.);
        let delgchgchi = 1. / (a * a);
        let delgchins = derived.gchi0;
        let delnsnsm = ns / nsm / (1. + c);
        let delvsateisat = 1. / gch;
        let delisatisatm = isat / isatm / (1. + g);
        let delisatmvgte = gchim * (p - vgte * vgte / (vl * vl * h)) / (p * p);
        let delvsategch = -vsate / gch;
        let delisatmgchim = vgte * (gchim * derived.trsi).mul_add(-(1. + 1. / h), p) / (p * p);
        let delvgtvgs = (vds * model.sigma0 / model.vsigma).mul_add(-rolloff_slope, 1.);
        let p = delgchgchi * delgchins * delnsnsm * delnsmvgt;
        let delvsatevgt = delvsategch.mul_add(
            p,
            delvsateisat
                * delisatisatm
                * (delisatmgchim * derived.gchi0).mul_add(delnsmvgt, delisatmvgte * delvgtevgt),
        );
        let g = delidvsate.mul_add(delvsatevgt, delidgch * p);
        let gm = g * delvgtvgs;
        let gds = g.mul_add(sigma, delidvds);
        Ok(ChannelLaw {
            current,
            gm,
            gds,
            caps,
        })
    }
}
