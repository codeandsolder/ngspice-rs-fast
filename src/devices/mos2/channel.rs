//! Shared Grove–Frohman/Baum channel value laws and scalar load derivatives.
//! The physical path propagates the actual constitutive partials, including
//! the implicit Baum root, not the approximate reference Newton slopes.
use super::{BaumInputs, EPSILON_SI, Level2, Params};
use crate::devices::mos::{CHARGE, Operating, arithmetic::Value};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

type Guard<'a, T> = dyn FnMut(usize, &T, Real, Ordering) -> Result<bool, <T as Value>::Error> + 'a;

pub(super) struct Channel<T> {
    pub(super) current: T,
    pub(super) von: T,
    pub(super) vdsat: T,
    pub(super) reference: [Real; 3],
}

/// The rational body root and its first two bias partials. The first
/// partial is itself part of the NFS threshold value equation.
struct Body<T> {
    root: T,
    slope: T,
    curvature: Real,
}
fn body<T: Value>(
    phi: Real,
    bias: &T,
    potential: &T,
    slot: usize,
    guard: &mut Guard<'_, T>,
) -> Result<Body<T>, T::Error> {
    if guard(slot, bias, 0., Greater)? {
        let sphi = phi.sqrt();
        let sphi3 = phi * sphi;
        let root = bias
            .constant(sphi)
            .ratio(&bias.scaled(0.5).divided_by(phi).offset(1.))?;
        let tmp = root.divided_by(sphi3);
        let slope = root.scaled(-0.5).times(&tmp);
        let curvature = -slope.point() * tmp.point();
        Ok(Body {
            root,
            slope,
            curvature,
        })
    } else {
        let root = potential.root()?;
        let slope = bias.constant(-0.5).ratio(&root)?;
        let curvature = 0.5 * slope.point() / potential.point();
        Ok(Body {
            root,
            slope,
            curvature,
        })
    }
}

/// Rationalize the difference of the body-root cubes before multiplying.
/// The bias sidecar is 1/3 of the derivative of this difference.
pub(super) fn integral<T: Value>(
    phi: Real,
    vbs: &T,
    vds: &T,
    source: &T,
    drain: &T,
    slot: usize,
    guard: &mut Guard<'_, T>,
) -> Result<(T, Real), T::Error> {
    let root = phi.sqrt();
    let (delta, bias) = if !guard(slot, vbs, 0., Greater)? {
        let delta = vds.ratio(&source.plus(drain))?;
        let bias = -delta.point();
        (delta, bias)
    } else if guard(slot + 1, &vbs.minus(vds), 0., Greater)? {
        let delta = source
            .times(&drain.divided_by(root))
            .times(&vds.scaled(0.5).divided_by(phi));
        let quartic = (source.point() + drain.point())
            * drain
                .point()
                .mul_add(drain.point(), source.point() * source.point());
        let bias = -(delta.point() / root) * (quartic / phi);
        (delta, bias)
    } else {
        let source_delta = source.times(&vbs.scaled(0.5).divided_by(phi));
        let drain_delta = vds.minus(vbs).ratio(&drain.offset(root))?;
        let quartic = (source.point() + root) * source.point().mul_add(source.point(), phi);
        let bias = (-(source_delta.point() / root)).mul_add(quartic / phi, -drain_delta.point());
        (source_delta.plus(&drain_delta), bias)
    };
    let polynomial = drain.product_add(drain, &source.product_add(drain, &source.times(source)));
    Ok((delta.times(&polynomial), bias))
}

struct Short<T> {
    gamma: T,
    slope: T,
    drain_slope: Real,
    curvature: Real,
}
/// Short-channel threshold and the bias derivative in the weak-inversion law.
fn short_channel<T: Value>(
    model: &Level2,
    op: &Operating<Params>,
    source: &Body<T>,
    drain: &Body<T>,
    one: &T,
) -> Result<Short<T>, T::Error> {
    let p = &op.params;
    let gamma = op.gamma;
    if (gamma <= 0. && !p.doped) || model.xj == 0. {
        return Ok(Short {
            gamma: one.constant(gamma),
            slope: one.constant(0.),
            drain_slope: 0.,
            curvature: 0.,
        });
    }
    let xd = p.xd;
    let length = p.length;
    let xj = model.xj;
    let contribution = |body: &Body<T>| -> Result<(T, T, Real), T::Error> {
        let xw = body.root.scaled(xd);
        let argument = xw.scaled_add(2. / xj, one);
        let root = argument.root()?;
        let value = xw.divided_by(length).ratio(&root.offset(1.))?;
        let dxw = body.slope.scaled(xd);
        let slope = dxw.scaled(0.5 / length).ratio(&root)?;
        let curvature = -xd
            * (body.curvature
                + body.slope.point() * body.slope.point() * xd / (xj * argument.point()))
            / (length * root.point());
        Ok((value, slope, curvature))
    };
    let (source_value, source_slope, source_curvature) = contribution(source)?;
    let (drain_value, drain_slope, drain_curvature) = contribution(drain)?;
    Ok(Short {
        gamma: one.minus(&source_value).minus(&drain_value).scaled(gamma),
        slope: source_slope.plus(&drain_slope).scaled(-gamma),
        drain_slope: gamma * drain_slope.point(),
        curvature: -0.5 * gamma * (source_curvature + drain_curvature),
    })
}

/// The reference zero-drain branch is a Newton approximation, not the
/// continuous channel law. Preserve it in ordinary C-compatible loads;
/// the physical path uses the removable limit of the value expression.
#[expect(
    clippy::too_many_lines,
    reason = "keeps the staged reference derivative sidecar beside the shared constitutive equations"
)]
#[expect(
    clippy::similar_names,
    reason = "reference equation variables retain distinct model names"
)]
pub(super) fn evaluate<T: Value>(
    model: &Level2,
    op: &Operating<Params>,
    gate: &T,
    drain: &T,
    bulk: &T,
    reference_load: bool,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Channel<T>, T::Error> {
    let p = &op.params;
    let vt = op.vt;
    let phi = op.phi;
    let length = p.length;
    let xd = p.xd;
    let one = gate.constant(1.);
    let zero = gate.constant(0.);
    let nfs = model.nfs != 0.;
    let phi_min = gate.constant(phi).minus(bulk);
    let source_body = body(phi, bulk, &phi_min, 0, &mut guard)?;
    let drain_body = body(phi, &bulk.minus(drain), &phi_min.plus(drain), 1, &mut guard)?;
    let sarg1 = &source_body.root;
    let dsrgdb = source_body.slope.point();
    let factor =
        0.125 * model.delta * 2. * std::f64::consts::PI * EPSILON_SI / p.unscaled_oxide * length;
    let eta = 1. + factor;
    let vbin = phi_min.scaled_add(factor, &gate.constant(op.vbi * model.common.pol));
    let short = short_channel(model, op, &source_body, &drain_body, &one)?;
    let gamasd = &short.gamma;
    let dgddvb = short.slope.point();
    let dgdvds = short.drain_slope;
    let mut von = gamasd.product_add(sarg1, &vbin);
    let off = |von: T, vdsat: T, gds: Real| Channel {
        current: zero.clone(),
        von,
        vdsat,
        reference: [0., gds, 0.],
    };
    let xn = if nfs {
        let cfs = CHARGE * model.nfs * 1e4;
        let cdonco = short
            .slope
            .product_add(sarg1, &gamasd.times(&source_body.slope))
            .scaled(-1.)
            .offset(factor);
        let xn = cdonco.offset((cfs / p.unscaled_oxide * p.width).mul_add(length, 1.));
        von = von.plus(&xn.scaled(vt));
        xn
    } else {
        if !guard(2, &gate.minus(&vbin), 0., Greater)? {
            return Ok(off(von, zero.clone(), 0.));
        }
        zero.clone()
    };
    let vgst = gate.minus(&von);
    let mut dodvbs = gamasd
        .point()
        .mul_add(dsrgdb, dgddvb.mul_add(sarg1.point(), -factor));
    let (mut dxndvb, mut dxndvd, mut dodvds) = (0., 0., 0.);
    if nfs {
        dxndvb = short.curvature.mul_add(
            sarg1.point(),
            gamasd
                .point()
                .mul_add(source_body.curvature, 2. * dgddvb * dsrgdb),
        );
        dodvbs = vt.mul_add(dxndvb, dodvbs);
        dxndvd = dgdvds * dsrgdb;
        dodvds = vt.mul_add(dxndvd, dgdvds * sarg1.point());
    }
    let critical = model.ucrit * 100. * EPSILON_SI / p.cox;
    let (ufact, dudvgs, dudvbs) = if guard(3, &vgst, critical, Greater)? {
        let ufact = gate
            .constant(critical)
            .ratio(&vgst)?
            .positive_power(model.uexp)?;
        let dudvgs = -ufact.point() * model.uexp / vgst.point();
        let dudvbs = model.uexp * ufact.point() * dodvbs / vgst.point();
        (ufact, dudvgs, dudvbs)
    } else {
        (one.clone(), 0., 0.)
    };
    let ueff = ufact.scaled(p.mobility * 1e-4);
    let weak = nfs && !guard(4, &vgst, 0., Greater)?;
    let gate_effective = if weak { &von } else { gate };
    let overdrive = gate_effective.minus(&vbin).divided_by(eta);
    let argv = overdrive.plus(&phi_min);
    let gamma = gamasd.divided_by(eta);
    let (mut vdsat, mut dsdvgs, mut dsdvbs) = if guard(5, &gamma, 0., Greater)? {
        if !guard(6, &argv, 0., Greater)? {
            (zero.clone(), 0., 0.)
        } else {
            // Algebraically equivalent form also regular when gamma tends
            // to zero on the positive side of the branch.
            let norm = gamma.hypot_root(&argv.scaled(4.))?;
            let voltage =
                overdrive.minus(&argv.scaled(2.).times(&gamma).ratio(&gamma.plus(&norm))?);
            let arg1 = norm.point() / gamma.point();
            let increment = 4. * argv.point() / (gamma.point() * gamma.point()) / (1. + arg1);
            let dg = increment / arg1 / eta;
            let db = factor.mul_add(
                dg,
                ((-gamma.point()).mul_add(increment, 2. * argv.point() / (gamma.point() * arg1))
                    / eta)
                    .mul_add(dgddvb, 1. / arg1),
            );
            (voltage, dg, db)
        }
    } else {
        (overdrive.clone(), 1., 0.)
    };
    if !guard(7, &vdsat, 0., Greater)? {
        vdsat = zero.clone();
    }
    if model.vmax > 0. {
        if let Some(root) = (BaumInputs {
            v1: argv,
            v2: phi_min.clone(),
            xv: gate.constant(model.vmax * length).ratio(&ueff)?,
            gammad: gamma,
            sarg3: sarg1.times(sarg1).times(sarg1),
        })
        .root(reference_load, &mut guard)?
        {
            vdsat = root.product_add(&root, &phi_min.scaled(-1.));
        }
    }
    let (drain_integral, drain_bias) =
        integral(phi, bulk, drain, sarg1, &drain_body.root, 8, &mut guard)?;
    let mut xlamda = model.lambda;
    let mut shortening = drain.scaled(model.lambda);
    let mut saturated_body = zero.clone();
    let mut saturated_root = zero.clone();
    let mut saturated_bias = 0.;
    let mut dldsat = None;
    if !reference_load || drain.point() != 0. {
        let sat = body(
            phi,
            &bulk.minus(&vdsat),
            &vdsat.plus(&phi_min),
            10,
            &mut guard,
        )?;
        let (integral, bias) = integral(phi, bulk, &vdsat, sarg1, &sat.root, 11, &mut guard)?;
        saturated_body = integral;
        saturated_bias = gamasd.point() * bias;
        saturated_root = sat.root;
        let derived = p.doped && xlamda <= 0.;
        if model.vmax <= 0. {
            if derived {
                let argv = drain.minus(&vdsat).divided_by(4.);
                let sargv = argv.product_add(&argv, &one).root()?;
                let arg1 = if argv.point() < 0. {
                    one.ratio(&sargv.minus(&argv).root()?)?
                } else {
                    argv.plus(&sargv).root()?
                };
                // The product lambda*VDS has a regular limit at zero.
                shortening = arg1.scaled(xd / length);
                if drain.point() != 0. {
                    xlamda = xd / (length * drain.point()) * arg1.point();
                    dldsat = Some(drain.point() * xlamda / (8. * sargv.point()));
                    if reference_load {
                        shortening = drain.scaled(xlamda);
                    }
                }
            }
        } else {
            let xdv = xd / model.neff.sqrt();
            let xlv = gate.constant(model.vmax * xdv / 2.).ratio(&ueff)?;
            let vqchan = gamasd
                .point()
                .mul_add(-saturated_root.point(), overdrive.point() - vdsat.point());
            let dqdsat = gamasd.point().mul_add(sat.slope.point(), -1.);
            let vl = model.vmax * length;
            let dfunds = ueff.point().mul_add(-vqchan, vl * dqdsat);
            let dfundg = ueff.point().mul_add(-vdsat.point(), vl) / eta;
            let dfundb = (-vl).mul_add(
                1. + dqdsat - factor / eta,
                ueff.point() * (saturated_bias - dgddvb * saturated_body.point() / 1.5) / eta,
            );
            dsdvgs = -dfundg / dfunds;
            dsdvbs = -dfundb / dfunds;
            if derived {
                let excess = drain.minus(&vdsat);
                let argv = if guard(13, &excess, 0., Greater)? {
                    excess
                } else {
                    zero.clone()
                };
                let xls = xlv.product_add(&xlv, &argv).root()?;
                let denominator = xls.plus(&xlv);
                let increment = if denominator.is_zero() {
                    zero.clone()
                } else {
                    argv.ratio(&denominator)?
                };
                shortening = increment.scaled(xdv / length);
                if drain.point() != 0. {
                    xlamda = xdv / (length * drain.point()) * increment.point();
                    dldsat = Some(xdv / (2. * xls.point()) / length);
                    if reference_load {
                        shortening = drain.scaled(xlamda);
                    }
                }
            }
        }
    }
    let (mut dldvgs, mut dldvds, mut dldvbs) =
        dldsat.map_or((0., 0., 0.), |d| (d * dsdvgs, -xlamda + d, d * dsdvbs));
    let mut xwb = xd * p.bulk_potential.sqrt();
    let xld = length - xwb;
    let mut clfact = if reference_load {
        drain.scaled_add(-xlamda, &one)
    } else {
        one.minus(&shortening)
    };
    dldvds = -xlamda - dldvds;
    let xleff = clfact.scaled(length);
    let deltal = shortening.scaled(length);
    if !p.doped {
        xwb = 0.25e-6;
    }
    if guard(14, &xleff, xwb, Less)? {
        let xleff = gate
            .constant(xwb)
            .ratio(&deltal.offset(-xld).divided_by(xwb).offset(1.))?;
        clfact = xleff.divided_by(length);
        let dfact = xleff.point() * xleff.point() / (xwb * xwb);
        dldvgs *= dfact;
        dldvds *= dfact;
        dldvbs *= dfact;
    }
    let beta1 = ufact.scaled(p.beta).ratio(&clfact)?;
    let gammad = gamasd.point();
    let vds = drain.point();
    let vgs = gate.point();
    let vth = von.point();
    let vbase = vbin.point();
    let vsat = vdsat.point();
    let argg = if nfs { (vt * xn.point()).recip() } else { 0. };
    if reference_load && vds <= 1e-10 {
        let gds = if vgs <= vth {
            if nfs {
                beta1.point()
                    * gammad.mul_add(-sarg1.point(), vth - vbase)
                    * (argg * (vgs - vth)).exp()
            } else {
                0.
            }
        } else {
            beta1.point() * gammad.mul_add(-sarg1.point(), vgs - vbase)
        };
        return Ok(off(von, vdsat, gds));
    }
    let saturated = guard(15, &drain.minus(&vdsat), 0., Greater)?;
    let channel_voltage = if saturated { &vdsat } else { drain };
    let (body_value, root, bias) = if saturated {
        (&saturated_body, &saturated_root, saturated_bias)
    } else {
        (&drain_integral, &drain_body.root, gammad * drain_bias)
    };
    let voltage = channel_voltage.point();
    let beta = beta1.point();
    let length_factor = clfact.point();
    let body_point = body_value.point();
    let inversion_gate = if weak { &von } else { gate };
    if weak && !guard(16, &vdsat, 0., Greater)? {
        return Ok(off(von, vdsat, 0.));
    }
    // C groups the subthreshold quadratic differently from strong inversion.
    let linear = if weak {
        channel_voltage
            .scaled(eta)
            .scaled_add(-0.5, &inversion_gate.minus(&vbin))
    } else {
        inversion_gate
            .minus(&vbin)
            .minus(&channel_voltage.scaled(eta).divided_by(2.))
    };
    let channel_current = beta1.times(&linear.product_add(
        channel_voltage,
        &gamasd.times(body_value).divided_by(1.5).scaled(-1.),
    ));
    let didvds = beta
        * gammad.mul_add(
            -root.point(),
            eta.mul_add(-voltage, inversion_gate.point() - vbase),
        );
    let current = channel_current.point();
    if weak {
        let mut gdson = -current * dldvds / length_factor - beta * dgdvds * body_point / 1.5;
        if vds < vsat {
            gdson += didvds;
        }
        let mut gbson = beta.mul_add(
            factor.mul_add(voltage, dodvbs * voltage) - dgddvb * body_point / 1.5 - bias,
            -current * dldvbs / length_factor,
        );
        if saturated {
            gbson = didvds.mul_add(dsdvbs, gbson);
        }
        let expg = vgst.times(&one.ratio(&xn.scaled(vt))?).exponential();
        let cdrain = channel_current.times(&expg);
        let gmw = cdrain.point() * argg;
        let gm = if saturated {
            (didvds * dsdvgs).mul_add(expg.point(), gmw)
        } else {
            gmw
        };
        let tmp = gmw * (vgs - vth) / xn.point();
        let gds = tmp.mul_add(-dxndvd, gm.mul_add(-dodvds, gdson * expg.point()));
        let gmbs = tmp.mul_add(-dxndvb, gm.mul_add(-dodvbs, gbson * expg.point()));
        return Ok(Channel {
            current: cdrain,
            von,
            vdsat,
            reference: [gm, gds, gmbs],
        });
    }
    let arg_gate = current * (dudvgs / ufact.point() - dldvgs / length_factor);
    let arg_body = current * (dudvbs / ufact.point() - dldvbs / length_factor);
    let gm = if saturated {
        didvds.mul_add(dsdvgs, beta.mul_add(voltage, arg_gate))
    } else {
        beta.mul_add(voltage, arg_gate)
    };
    let gds = if saturated {
        -current * dldvds / length_factor - beta * dgdvds * body_point / 1.5
    } else {
        beta.mul_add(
            gammad.mul_add(-root.point(), eta.mul_add(-voltage, vgs - vbase))
                - dgdvds * body_point / 1.5,
            -current * dldvds / length_factor,
        )
    };
    let gmbs = beta.mul_add(
        -factor.mul_add(-voltage, bias + dgddvb * body_point / 1.5),
        arg_body,
    );
    let gmbs = if saturated {
        didvds.mul_add(dsdvbs, gmbs)
    } else {
        gmbs
    };
    Ok(Channel {
        current: channel_current,
        von,
        vdsat,
        reference: [gm, gds, gmbs],
    })
}
