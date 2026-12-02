//! The MESA scalar and differential channel value laws. The scalar Newton
//! and frequency-domain partials retain the reference conventions.
use super::{ChannelLevel, Derived, EPSILON_GAAS, Mesa, N_MIN, SpectralLambda};
use crate::devices::{
    hfet::{
        self,
        channel::{self, Carrier, GammaParameters, Partition},
    },
    jfet::CHARGE,
    mos::arithmetic::Value,
};
use crate::primitives::{Real, SpiceResult};
use std::cmp::Ordering::{self, Greater, Less};

type Channel<T> = (T, Real, Real, T, T);

struct Bias<T> {
    overdrive: T,
    effective: T,
    effective_slope: T,
    sigma: T,
    gate_slope: T,
}

/// The smoothed overdrive in MESA1/2 is on VT, and in MESA3 on 2 VT.
fn bias<T: Value>(
    device: &Mesa,
    derived: &Derived,
    level: ChannelLevel,
    gate: &T,
    drain: &T,
    threshold: &T,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Bias<T>, T::Error> {
    let model = &device.model;
    let overdrive = gate.minus(threshold);
    let (rolloff, slope) =
        hfet::rolloff_law(&overdrive.offset(-model.vsigmat).divided_by(model.vsigma))?;
    let sigma = rolloff.scaled(model.sigma0);
    let vgt = sigma.product_add(drain, &overdrive);
    let thermal = derived.vts * if level == ChannelLevel::Three { 2. } else { 1. };
    let u = vgt.divided_by(thermal).offset(-1.);
    let (effective, effective_slope) =
        channel::effective_overdrive(&u, derived.delta_sqr.sqrt(), guard)?;
    let gate_slope = drain
        .scaled(model.sigma0)
        .divided_by(model.vsigma)
        .product_add(&slope.scaled(-1.), &gate.constant(1.));
    Ok(Bias {
        overdrive: vgt,
        effective: effective.offset(1.).scaled(thermal),
        effective_slope,
        sigma,
        gate_slope,
    })
}

fn cutoff<T: Value>(reference: &T, cap: Real) -> Channel<T> {
    (
        reference.constant(0.),
        0.,
        0.,
        reference.constant(cap),
        reference.constant(cap),
    )
}

/// Parallel population limitation, using the smaller operand as numerator.
/// No intermediate product of two densities or saturation currents is needed.
fn harmonic<T: Value>(first: &T, second: &T) -> Result<T, T::Error> {
    if first.is_zero() && second.is_zero() {
        return Ok(first.constant(0.));
    }
    let (small, large) = if first.point().abs() <= second.point().abs() {
        (first, second)
    } else {
        (second, first)
    };
    small.ratio(&small.ratio(large)?.offset(1.))
}

/// Stable harmonic combination with an exponential population. Use the
/// reciprocal population directly if the exponential itself exceeds range.
fn harmonic_exponential<T: Value>(
    first: &T,
    argument: &T,
    amplitude: Real,
) -> Result<(T, T), T::Error> {
    let second = argument.scaled_exponential(amplitude);
    let density = if second.point().is_infinite() && first.point().is_finite() {
        let ratio = first.times(&argument.scaled(-1.).scaled_exponential(amplitude.recip()));
        first.ratio(&ratio.offset(1.))?
    } else {
        harmonic(first, &second)?
    };
    Ok((density, second))
}

/// MESA1/2 share the velocity-saturation and resistive channel equations.
struct Transport<T> {
    gchi: T,
    gch: T,
    f: T,
    d: T,
    e: T,
    isata: T,
    isatb: T,
    vsate: T,
    drain_ratio: T,
    g: T,
    h: T,
    delidgch0: T,
    delidgch: T,
    cdrain: T,
}

impl<T: Value> Transport<T> {
    fn scalar(&self) -> Transport<Real> {
        Transport {
            gchi: self.gchi.point(),
            gch: self.gch.point(),
            f: self.f.point(),
            d: self.d.point(),
            e: self.e.point(),
            isata: self.isata.point(),
            isatb: self.isatb.point(),
            vsate: self.vsate.point(),
            drain_ratio: self.drain_ratio.point(),
            g: self.g.point(),
            h: self.h.point(),
            delidgch0: self.delidgch0.point(),
            delidgch: self.delidgch.point(),
            cdrain: self.cdrain.point(),
        }
    }
}

/// Shared scalar Newton partials. These are deliberately not the physical
/// differential law: MESA's reference load stores these intermediate values
/// for the empirical frequency-domain lambda substitution.
struct DirectPartials {
    delidvds0: Real,
    delidvds1: Real,
    delidvds: Real,
    delidvsate: Real,
    delgchgchi: Real,
    delvsateisat: Real,
    delisatisata: Real,
    delisatisatb: Real,
    delvsategch: Real,
}
impl Transport<Real> {
    fn direct_partials(&self, vds: Real, m: Real, lambda: Real, rt: Real) -> DirectPartials {
        let delidvds0 = self.gch / self.h;
        let delidvds1 = if vds == 0. {
            0.
        } else {
            self.cdrain * self.drain_ratio.powf(m - 1.) / (self.vsate * (1. + self.g))
        };
        let sum = self.isata + self.isatb;
        let (wa, wb) = if sum.is_finite() {
            (self.isatb / sum, self.isata / sum)
        } else if self.isatb.is_infinite() && self.isata.is_finite() {
            (1., 0.)
        } else {
            (0., 1.)
        };
        let a = self.gchi.mul_add(rt, 1.);
        DirectPartials {
            delidvds0,
            delidvds1,
            delidvds: delidvds0.mul_add((2. * lambda).mul_add(vds, 1.), -delidvds1),
            delidvsate: self.cdrain * self.g / (self.vsate * (1. + self.g)),
            delgchgchi: 1. / (a * a),
            delvsateisat: self.gch.recip(),
            delisatisata: wa * wa,
            delisatisatb: wb * wb,
            delvsategch: -self.vsate / self.gch,
        }
    }
    fn saturation_partials(&self, beta: Real, vgte: Real, rsi: Real, tc: Real) -> (Real, Real) {
        let a = 2. * beta * vgte;
        let v = 1. + self.f.recip();
        let ddevgte = self.d.mul_add(tc, 2. * beta * rsi * v * self.e);
        let denominator = self.d * self.d * self.e * self.e;
        let gate = (a * vgte).mul_add(-ddevgte, 2. * a * self.d * self.e) / denominator;
        let beta = 2. * vgte * vgte * (a * self.e * rsi).mul_add(-v, self.d * self.e) / denominator;
        (gate, beta)
    }
}

struct TransportInput<'a, T> {
    effective: &'a T,
    saturation: &'a T,
    conductance: T,
    exponential: T,
    exponent: &'a T,
}
fn classic_transport<T: Value>(
    device: &Mesa,
    derived: &Derived,
    vds: &T,
    input: TransportInput<'_, T>,
) -> Result<Transport<T>, T::Error> {
    let TransportInput {
        effective: vgte,
        saturation: saturation_prefactor,
        conductance: gchi,
        exponential: exponential_saturation,
        exponent: transport_exponent,
    } = input;
    let model = &device.model;
    let one = vds.constant(1.);
    let gch = gchi.ratio(&gchi.scaled_add(derived.trsi + derived.trdi, &one))?;
    let resistance_root = saturation_prefactor
        .scaled(2.)
        .scaled_add(derived.trsi, &one)
        .root()?;
    let resistance_factor = saturation_prefactor
        .scaled_add(derived.trsi, &one)
        .plus(&resistance_root);
    let mobility_factor = vgte.scaled_add(model.tc, &one);
    let drift_saturation = saturation_prefactor
        .times(vgte)
        .ratio(&resistance_factor)?
        .ratio(&mobility_factor)?;
    let isat = harmonic(&drift_saturation, &exponential_saturation)?;
    let vsate = isat.ratio(&gch)?;
    let drain_ratio = vds.ratio(&vsate)?;
    let drain_power = drain_ratio.variable_power(transport_exponent)?;
    let drain_scale = drain_power
        .offset(1.)
        .variable_power(&one.ratio(transport_exponent)?)?;
    let delidgch0 = vds.ratio(&drain_scale)?;
    let delidgch = delidgch0.times(&vds.scaled_add(derived.tlambda, &one));
    let cdrain = gch.times(&delidgch);
    Ok(Transport {
        gchi,
        gch,
        f: resistance_root,
        d: resistance_factor,
        e: mobility_factor,
        isata: drift_saturation,
        isatb: exponential_saturation,
        vsate,
        drain_ratio,
        g: drain_power,
        h: drain_scale,
        delidgch0,
        delidgch,
        cdrain,
    })
}

fn partition<T: Value>(
    device: &Mesa,
    derived: &Derived,
    vds: &T,
    vsate: &T,
    drain_ratio: &T,
    cgc: &T,
) -> Result<[T; 2], T::Error> {
    channel::partition_capacitances(
        Partition {
            mc: device.model.mc,
            pm: 1.,
            fringe: derived.cf,
        },
        vds,
        vsate,
        drain_ratio,
        cgc,
    )
}

/// The zero branch is the reference value of sqrt(max(1-v/VPO,0)).
/// At a singular boundary the requested nonanalytic germ remains an error.
fn depletion_root<T: Value>(
    voltage: &T,
    boundary: Real,
    slot: usize,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<T, T::Error> {
    if guard(slot, voltage, boundary, Greater)? {
        Ok(voltage.constant(0.))
    } else {
        voltage.divided_by(boundary).scaled(-1.).offset(1.).root()
    }
}

/// Level 3's four donor-density regions, including the reference choice of
/// raw versus smoothed overdrive at the two interfaces.
struct Donors<T> {
    density: T,
    capacitance: T,
    slope: Real,
}
fn donors<T: Value>(
    device: &Mesa,
    derived: &Derived,
    vgt: &T,
    vgte: &T,
    guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Donors<T>, T::Error> {
    let model = &device.model;
    let n_delta = model.ndelta * model.th;
    let donor = model.ndu * model.du;
    let capacitance = EPSILON_GAAS / model.du;
    if guard(4, vgt, derived.vpod, Greater)? {
        if guard(5, vgte, derived.vpo, Greater)? {
            Ok(Donors {
                density: vgte.constant(model.ndu.mul_add(model.du, n_delta)),
                capacitance: vgte.constant(capacitance),
                slope: 0.,
            })
        } else {
            let root = vgte
                .scaled(-1.)
                .offset(derived.vpo)
                .divided_by(derived.vpou)
                .root()?;
            Ok(Donors {
                density: root
                    .scaled(-1.)
                    .offset(1.)
                    .scaled_add(donor, &vgte.constant(n_delta)),
                capacitance: vgte.constant(capacitance).ratio(&root)?,
                slope: donor / derived.vpou / 2. / root.point(),
            })
        }
    } else if guard(6, vgte, derived.vpod, Greater)? {
        Ok(Donors {
            density: vgte.constant(n_delta * (1. - model.du / model.th)),
            capacitance: vgte.constant(capacitance),
            slope: 0.,
        })
    } else {
        let root = vgte
            .scaled(-1.)
            .offset(derived.vpod)
            .scaled(model.ndu / model.ndelta)
            .divided_by(derived.vpou)
            .offset(1.)
            .root()?;
        Ok(Donors {
            density: root
                .offset(-1.)
                .scaled_add(-model.du / model.th, &vgte.constant(1.))
                .scaled(n_delta),
            capacitance: vgte.constant(capacitance).ratio(&root)?,
            slope: donor / 2. / derived.vpou / root.point(),
        })
    }
}

impl Mesa {
    pub(super) fn channel_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: &T,
        vds: &T,
        von: &T,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Channel<T>, T::Error> {
        let Some(level) = ChannelLevel::from_raw(self.level) else {
            return Ok(cutoff(vgs, 0.));
        };
        let bias = bias(self, derived, level, vgs, vds, von, &mut guard)?;
        match level {
            ChannelLevel::One => self.mesa1_law(derived, spectral, vds, bias, &mut guard),
            ChannelLevel::Two => self.mesa2_law(derived, spectral, vds, bias, &mut guard),
            ChannelLevel::Three => self.mesa3_law(derived, vds, bias, &mut guard),
        }
    }

    fn mesa3_law<T: Value>(
        &self,
        derived: &Derived,
        vds: &T,
        bias: Bias<T>,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Channel<T>, T::Error> {
        let model = &self.model;
        let thermal = derived.teta * derived.vts;
        let (density, slope) = hfet::soft_density_law(derived.n0, &bias.overdrive, thermal)?;
        if guard(1, &density, N_MIN, Less)? {
            return Ok(cutoff(vds, derived.cf));
        }
        let parameters = GammaParameters {
            nmax: model.nmax,
            gamma: model.gamma,
            gchi0: derived.gchi0,
            imax: derived.imax,
            rsi: derived.trsi,
            root_rsi: model.rsi,
            rdi: derived.trdi,
            velocity_length: model.vs / derived.tmu * self.instance.l,
            m: model.m,
            lambda: derived.tlambda,
        };
        let transport = channel::gamma_transport(
            &parameters,
            vds,
            Carrier {
                density,
                slope,
                effective: bias.effective,
                effective_slope: bias.effective_slope,
                sigma: bias.sigma,
                gate_slope: bias.gate_slope,
            },
        )?;
        let argument = bias.overdrive.divided_by(thermal).scaled(-1.);
        let exponential_factor = 1. / model.cbs * thermal / CHARGE / derived.n0;
        let fixed_factor = 1. / model.cas * model.d / model.epsi;
        let capacitance = if argument.point() > 0. {
            let inverse = argument.scaled(-1.).exponential();
            inverse.ratio(&inverse.scaled_add(fixed_factor, &vds.constant(exponential_factor)))?
        } else {
            vds.constant(1.).ratio(
                &argument
                    .exponential()
                    .scaled_add(exponential_factor, &vds.constant(fixed_factor)),
            )?
        };
        let cgc = capacitance
            .scaled(self.instance.w * self.instance.l)
            .ratio(
                &transport
                    .normalized_density
                    .offset(1.)
                    .power(1. + model.gamma.recip())?,
            )?;
        let [source_cap, drain_cap] = partition(
            self,
            derived,
            vds,
            &transport.vsate,
            &transport.drain_ratio,
            &cgc,
        )?;
        Ok((
            transport.cdrain,
            transport.gm,
            transport.gds,
            source_cap,
            drain_cap,
        ))
    }

    fn mesa2_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vds: &T,
        bias: Bias<T>,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Channel<T>, T::Error> {
        let model = &self.model;
        let lambda = derived.tlambda;
        let etavth = derived.teta * derived.vts;
        let rt = derived.trsi + derived.trdi;
        let Bias {
            overdrive: vgt,
            effective: vgte,
            effective_slope,
            sigma,
            gate_slope,
        } = bias;
        let a = vgte.scaled(2. * model.beta);
        let Donors {
            density: nsa,
            capacitance: ca,
            slope: delnsavgte,
        } = donors(self, derived, &vgt, &vgte, guard)?;
        let argument = vgt.divided_by(etavth);
        let (ns, nsb) = harmonic_exponential(&nsa, &argument, derived.nsb0)?;
        if guard(1, &ns, N_MIN, Less)? {
            return Ok(cutoff(vds, derived.cf));
        }
        let gchi = ns.scaled(derived.gchi0);
        let isatb = argument.scaled_exponential(derived.isatb0);
        let transport = classic_transport(
            self,
            derived,
            vds,
            TransportInput {
                effective: &vgte,
                saturation: &a,
                conductance: gchi,
                exponential: isatb,
                exponent: &vds.constant(model.m),
            },
        )?;
        let (cgc, _) = harmonic_exponential(&ca, &argument, EPSILON_GAAS / (model.du + model.th))?;
        let cgc = cgc.scaled(self.instance.w * self.instance.l);
        let [source_cap, drain_cap] = partition(
            self,
            derived,
            vds,
            &transport.vsate,
            &transport.drain_ratio,
            &cgc,
        )?;
        let delvgtevgt = effective_slope.point();
        let delvgtvgs = gate_slope.point();
        let second_density_slope = nsb.point() / etavth;
        let (nsa, nsb, vgte, vds, sigma) = (
            nsa.point(),
            nsb.point(),
            vgte.point(),
            vds.point(),
            sigma.point(),
        );
        let scalar = transport.scalar();
        let DirectPartials {
            delidvds0,
            delidvds1,
            delidvds,
            delidvsate,
            delgchgchi,
            delvsateisat,
            delisatisata,
            delisatisatb,
            delvsategch,
        } = scalar.direct_partials(vds, model.m, lambda, rt);
        let (delisatavgte, _) =
            scalar.saturation_partials(model.beta, vgte, derived.trsi, model.tc);
        let delgchins = derived.gchi0;
        let r = nsa + nsb;
        let r = r * r;
        let density_gate_slope = f64::mul_add(
            nsa * nsa,
            second_density_slope,
            nsb * nsb * delvgtevgt * delnsavgte,
        ) / r;
        let delisatbvgt = scalar.isatb / etavth;
        let p = delgchgchi * delgchins * density_gate_slope;
        let delvsatevgt = delvsategch.mul_add(
            p,
            delvsateisat
                * delisatisatb.mul_add(delisatbvgt, delisatisata * delisatavgte * delvgtevgt),
        );
        let gm1 = delidvsate * delvsatevgt;
        let g = scalar.delidgch.mul_add(p, gm1);
        let (gm, gds) = spectral.map_or_else(
            || (g * delvgtvgs, g.mul_add(sigma, delidvds)),
            |ac| {
                let ac_gch = scalar.delidgch0 * ac.lambda.mul_add(ac.vds, 1.);
                let ac_vds = delidvds0.mul_add((2. * ac.lambda).mul_add(ac.vds, 1.), -delidvds1);
                // The DC load stores gds0 before the AC lambda substitution.
                let gds0 = g * sigma;
                (ac_gch.mul_add(p, gm1) * delvgtvgs, ac_vds + gds0)
            },
        );
        Ok((transport.cdrain, gm, gds, source_cap, drain_cap))
    }

    #[expect(
        clippy::too_many_lines,
        reason = "keep coupled reference channel current and its analytic derivatives in one law"
    )]
    fn mesa1_law<T: Value>(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vds: &T,
        bias: Bias<T>,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Channel<T>, T::Error> {
        let model = &self.model;
        let lambda = derived.tlambda;
        let etavth = derived.teta * derived.vts;
        let rt = derived.trsi + derived.trdi;
        let Bias {
            overdrive: vgt,
            effective: vgte,
            effective_slope,
            sigma,
            gate_slope,
        } = bias;
        let sqrt1 = depletion_root(&vgte, derived.vpo, 4, guard)?;
        let argument = vgt.divided_by(etavth);
        // Rationalize the depletion term to avoid subtracting nearly
        // identical values in weak inversion.
        let donor = if sqrt1.point() == 0. {
            vds.constant(model.nd * model.d)
        } else {
            vgte.divided_by(derived.vpo)
                .ratio(&sqrt1.offset(1.))?
                .scaled(model.nd * model.d)
        };
        let (ns, _) = harmonic_exponential(&donor, &argument, derived.n0)?;
        if guard(1, &ns, N_MIN, Less)? {
            return Ok(cutoff(vds, derived.cf));
        }
        let mu = vgt.scaled_add(model.theta, &vds.constant(derived.tmu));
        let vl = vds.constant(model.vs).ratio(&mu)?.scaled(self.instance.l);
        let beta = vds
            .constant(derived.beta)
            .ratio(&vl.scaled_add(3., &vds.constant(derived.vpo)))?;
        let saturation_prefactor = beta.scaled(2.).times(&vgte);
        let weak_inversion_factor = argument.scaled(-1.).exponential();
        let gchi = mu.times(&ns).scaled(derived.gchi0);
        let isatb = argument.scaled_exponential(derived.isatb0).times(&mu);
        let transport_exponent = vgte.scaled_add(model.alpha, &vds.constant(model.m));
        let transport = classic_transport(
            self,
            derived,
            vds,
            TransportInput {
                effective: &vgte,
                saturation: &saturation_prefactor,
                conductance: gchi,
                exponential: isatb,
                exponent: &transport_exponent,
            },
        )?;
        let temp = depletion_root(&vgt, derived.vpo, 5, guard)?;
        let cgc = vds
            .constant(self.instance.w * self.instance.l * EPSILON_GAAS)
            .ratio(&temp.plus(&weak_inversion_factor))?
            .divided_by(model.d);
        let [source_cap, drain_cap] = partition(
            self,
            derived,
            vds,
            &transport.vsate,
            &transport.drain_ratio,
            &cgc,
        )?;
        let delvgtevgt = effective_slope.point();
        let dvgtvgs = gate_slope.point();
        let (mu, vl, beta, weak_inversion_factor, sqrt1, ns, vgte, vds, sigma, transport_exponent) = (
            mu.point(),
            vl.point(),
            beta.point(),
            weak_inversion_factor.point(),
            sqrt1.point(),
            ns.point(),
            vgte.point(),
            vds.point(),
            sigma.point(),
            transport_exponent.point(),
        );
        let scalar = transport.scalar();
        let DirectPartials {
            delidvds0,
            delidvds1,
            delidvds,
            delidvsate,
            delgchgchi,
            delvsateisat,
            delisatisata,
            delisatisatb,
            delvsategch,
        } = scalar.direct_partials(vds, transport_exponent, lambda, rt);
        let (delisatavgte, delisatabeta) =
            scalar.saturation_partials(beta, vgte, derived.trsi, model.tc);
        let delgchins = derived.gchi0 * mu;
        let delnsvgt = ns * ns / derived.n0 / etavth * weak_inversion_factor;
        let depletion_fraction = 1. - sqrt1;
        let delnsvgte = if sqrt1 == 0. {
            0.
        } else {
            0.5 * ns * ns
                / (derived.vpo
                    * model.nd
                    * model.d
                    * sqrt1
                    * depletion_fraction
                    * depletion_fraction)
        };
        let temp = derived.gchi0 * ns * model.theta;
        let dgchivgt = delgchins.mul_add(f64::mul_add(delnsvgte, delvgtevgt, delnsvgt), temp);
        let dvgtevds = delvgtevgt * sigma;
        let dgchivds = temp.mul_add(
            sigma,
            delgchins * delnsvgt.mul_add(sigma, delnsvgte * dvgtevds),
        );
        let temp2 =
            delisatabeta * 3. * beta * vl * model.theta / (mu * 3.0f64.mul_add(vl, derived.vpo));
        let drift_current_slope = delisatavgte.mul_add(delvgtevgt, temp2);
        let drift_drain_slope = temp2.mul_add(sigma, delisatavgte * dvgtevds);
        let exponential_current_slope =
            (scalar.isatb / mu).mul_add(model.theta, scalar.isatb / etavth);
        let conductance_gate_slope = delgchgchi * dgchivgt;
        let conductance_drain_slope = delgchgchi * dgchivds;
        let dvsatevgt = delvsategch.mul_add(
            conductance_gate_slope,
            delvsateisat
                * delisatisatb.mul_add(
                    exponential_current_slope,
                    delisatisata * drift_current_slope,
                ),
        );
        let dvsatevds = delvsategch.mul_add(
            conductance_drain_slope,
            delvsateisat
                * (delisatisatb * exponential_current_slope)
                    .mul_add(sigma, delisatisata * drift_drain_slope),
        );
        let (gmmadd, gdsmadd) = if model.alpha == 0. {
            (0., 0.)
        } else {
            let gmmadd = if vds == 0. {
                0.
            } else {
                scalar.cdrain
                    * (scalar.g.ln_1p() / (transport_exponent * transport_exponent)
                        - scalar.g * scalar.drain_ratio.ln()
                            / (transport_exponent * (1. + scalar.g)))
                    * model.alpha
                    * delvgtevgt
            };
            (gmmadd, gmmadd * sigma)
        };
        let gm1 = delidvsate * dvsatevgt;
        let current_gate_slope =
            delidvsate.mul_add(dvsatevgt, scalar.delidgch * conductance_gate_slope);
        let (gm, gds) = spectral.map_or_else(
            || {
                (
                    (current_gate_slope + gmmadd) * dvgtvgs,
                    scalar.delidgch.mul_add(
                        conductance_drain_slope,
                        delidvsate.mul_add(dvsatevds, delidvds),
                    ) + gdsmadd,
                )
            },
            |ac| {
                // The DC load records these terms before the lambda blend. The
                // AC load only substitutes the two direct lambda factors and
                // does not add the DC-only exponent derivative to gm.
                let gds0 = delidvsate.mul_add(dvsatevds, scalar.delidgch * conductance_drain_slope)
                    + gdsmadd;
                let ac_gch = scalar.delidgch0 * ac.lambda.mul_add(ac.vds, 1.);
                let ac_vds = delidvds0.mul_add((2. * ac.lambda).mul_add(ac.vds, 1.), -delidvds1);
                (
                    ac_gch.mul_add(conductance_gate_slope, gm1) * dvgtvgs,
                    ac_vds + gds0,
                )
            },
        );
        Ok((transport.cdrain, gm, gds, source_cap, drain_cap))
    }

    pub(super) fn scalar_channel(
        &self,
        derived: &Derived,
        spectral: Option<SpectralLambda>,
        vgs: Real,
        vds: Real,
        von: Real,
    ) -> SpiceResult<Channel<Real>> {
        let result = match self.channel_law(
            derived,
            spectral,
            &vgs,
            &vds,
            &von,
            |_, argument, boundary, direction| {
                Ok(argument.partial_cmp(&boundary) == Some(direction))
            },
        ) {
            Ok(result) => result,
            Err(never) => match never {},
        };
        if <[Real; 5]>::from(result).iter().any(|v| !v.is_finite()) {
            return Err(self.numerical("nonfinite MESA channel equations"));
        }
        Ok(result)
    }
}
