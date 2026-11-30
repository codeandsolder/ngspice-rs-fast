//! Shared level-3/9 channel values, with the original C load Jacobian kept
//! as a scalar sidecar. The physical specialization differentiates the
//! value laws themselves; it never differentiates the C Jacobian.
use super::{Level3, Params};
use crate::devices::mos::{Operating, arithmetic::Value};
use crate::primitives::Real;
use std::cmp::Ordering::{self, Greater, Less};

pub(super) struct Channel<T> {
    pub(super) current: T,
    pub(super) von: T,
    pub(super) vdsat: T,
    pub(super) reference: [Real; 3],
}

/// The scalar sidecar preserves the statement and rounding order of the
/// reference derivatives, including intentionally approximate terms.
#[expect(
    clippy::too_many_lines,
    reason = "keeps shared channel value and reference derivative stages together"
)]
#[expect(
    clippy::similar_names,
    reason = "reference equation variables retain their distinct model names"
)]
pub(super) fn evaluate<T: Value>(
    model: &Level3,
    op: &Operating<Params>,
    vgs: &T,
    vds: &T,
    vbs: &T,
    mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
) -> Result<Channel<T>, T::Error> {
    const COEFF0: Real = 0.063_135_3e0;
    const COEFF1: Real = 0.801_329_2e0;
    const COEFF2: Real = -0.011_107_77e0;
    let p = &op.params;
    let (length, width) = (p.length, p.width);
    let vt = op.vt;
    let phi = op.phi;
    let oneoverxl = length.recip();
    let one = vgs.constant(1.);
    // Body potential and C's body derivative.
    let (phibs, sqphbs, dsqdvb) = if guard(0, vbs, 0., Greater)? {
        let sqphis = phi.sqrt();
        let sqphs3 = phi * sqphis;
        let root = vgs
            .constant(sqphis)
            .ratio(&vbs.divided_by(phi + phi).offset(1.))?;
        let potential = root.times(&root);
        let derivative = -potential.point() / (sqphs3 + sqphs3);
        (potential, root, derivative)
    } else {
        let potential = vgs.constant(phi).minus(vbs);
        let root = potential.root()?;
        let derivative = -0.5 / root.point();
        (potential, root, derivative)
    };
    // Short channel effect.
    let (fshort, dfsdvb) = if model.xj != 0. && p.depletion != 0. {
        let wps = sqphbs.scaled(p.depletion);
        let oneoverxj = model.xj.recip();
        let xjonxl = model.xj * oneoverxl;
        let djonxj = model.common.ld * oneoverxj;
        let wponxj = wps.scaled(oneoverxj);
        let wconxj = wponxj
            .scaled_add(COEFF2, &vgs.constant(COEFF1))
            .product_add(&wponxj, &vgs.constant(COEFF0));
        let arga = wconxj.offset(djonxj);
        let denominator = wponxj.offset(1.);
        let argc = wponxj.ratio(&denominator)?;
        let complement = one.ratio(&denominator)?;
        let argb = complement.times(&argc.offset(1.)).root()?;
        let fshort = arga
            .product_add(&argb, &vgs.constant(-djonxj))
            .scaled_add(-xjonxl, &one);
        let dwpdvb = p.depletion * dsqdvb;
        let dadvb = COEFF2.mul_add(wponxj.point() + wponxj.point(), COEFF1) * dwpdvb * oneoverxj;
        let dbdvb = -argc.point() * argc.point() * complement.point() * dwpdvb
            / (argb.point() * wps.point());
        let derivative = -xjonxl * arga.point().mul_add(dbdvb, dadvb * argb.point());
        (fshort, derivative)
    } else {
        (one.clone(), 0.)
    };
    let gamma = op.gamma;
    let gammas = fshort.scaled(gamma);
    let fbodys = gammas.scaled(0.5).ratio(&sqphbs.plus(&sqphbs))?;
    let fbody = fbodys.offset(p.narrow / width);
    let onfbdy = one.ratio(&fbody.offset(1.))?;
    let dfbdvb =
        -fbodys.point() * dsqdvb / sqphbs.point() + fbodys.point() * dfsdvb / fshort.point();
    let qbonco = gammas.product_add(&sqphbs, &phibs.scaled(p.narrow).divided_by(width));
    let dqbdvb =
        (gamma * dfsdvb).mul_add(sqphbs.point(), gammas.point() * dsqdvb) - p.narrow / width;
    let vbix = vds.scaled_add(-p.eta, &vgs.constant(op.vbi * model.common.pol));
    let vth = vbix.plus(&qbonco);
    let dvtdvd = -p.eta;
    let dvtdvb = dqbdvb;
    // Joint weak and strong inversion.
    let (von, xn, dxndvb, dvodvd, dvodvb) = if model.nfs == 0. {
        if !guard(1, &vgs.minus(&vth), 0., Greater)? {
            return Ok(Channel {
                current: vgs.constant(0.),
                von: vth,
                vdsat: vgs.constant(0.),
                reference: [0.; 3],
            });
        }
        (vth.clone(), vgs.constant(0.), 0., 0., 0.)
    } else {
        let cdonco = qbonco.ratio(&phibs.plus(&phibs))?;
        let xn = cdonco.offset(1. + p.csonco);
        let von = xn.scaled_add(vt, &vth);
        let dxndvb = dqbdvb / (phibs.point() + phibs.point())
            - qbonco.point() * dsqdvb / (phibs.point() * sqphbs.point());
        (von, xn, dxndvb, dvtdvd, vt.mul_add(dxndvb, dvtdvb))
    };
    let weak = guard(2, &vgs.minus(&von), 0., Less)?;
    let vgsx = if weak { &von } else { vgs };
    let overdrive = vgsx.minus(&vth);
    let onfg = overdrive.scaled_add(model.theta, &one);
    let fgate = one.ratio(&onfg)?;
    let us = fgate.scaled(p.mobility * 1e-4);
    let dfgdvg = -model.theta * fgate.point() * fgate.point();
    let dfgdvd = -dfgdvg * dvtdvd;
    let dfgdvb = -dfgdvg * dvtdvb;
    let arga = overdrive.times(&onfbdy);
    // Velocity-limited saturation. The ratio representation is an
    // arithmetic choice, not a physical branch; its two forms agree.
    let (vdsat, dvsdvg, dvsdvd, dvsdvb, onvdsc) = if model.vmax <= 0. {
        let dvsdvg = onfbdy.point();
        let dvsdvd = -dvsdvg * dvtdvd;
        let dvsdvb = (arga.point() * dfbdvb).mul_add(-onfbdy.point(), -dvsdvg * dvtdvb);
        (arga, dvsdvg, dvsdvd, dvsdvb, vgs.constant(0.))
    } else {
        let vdsc = vgs.constant(length * model.vmax).ratio(&us)?;
        let onvdsc = one.ratio(&vdsc)?;
        let (large, small) = if arga.point() >= vdsc.point() {
            (&arga, &vdsc)
        } else {
            (&vdsc, &arga)
        };
        let vdsat = if large.is_zero() {
            vgs.constant(0.)
        } else {
            let ratio = small.ratio(large)?;
            small
                .ratio(&ratio.offset(1.).plus(&one.hypot(&ratio)?))?
                .scaled(2.)
        };
        let norm = arga.point().hypot(vdsc.point());
        let gate_ratio = arga.point() / norm;
        let velocity_ratio = vdsc.point() / norm;
        let dvsdga = velocity_ratio * velocity_ratio / (1. + gate_ratio) * onfbdy.point();
        let velocity_complement = gate_ratio * gate_ratio / (1. + velocity_ratio);
        let dvsdvg = (velocity_complement * vdsc.point() * dfgdvg).mul_add(-onfg.point(), dvsdga);
        let dvsdvd = -dvsdvg * dvtdvd;
        let dvsdvb = (arga.point() * dvsdga).mul_add(-dfbdvb, -dvsdvg * dvtdvb);
        (vdsat, dvsdvg, dvsdvd, dvsdvb, onvdsc)
    };
    let saturated = guard(3, &vds.minus(&vdsat), 0., Greater)?;
    let vdsx = if saturated { &vdsat } else { vds };
    let beta = fgate.scaled(op.beta);
    // The C zero-drain scalar special case. For a varying germ or a
    // nonzero local partial, zero bias is not a constant-zero law.
    if vdsx.is_zero() {
        let mut gds = beta.point() * overdrive.point();
        if model.nfs != 0. && weak {
            gds *= ((vgs.point() - von.point()) / (vt * xn.point())).exp();
        }
        return Ok(Channel {
            current: vgs.constant(0.),
            von,
            vdsat,
            reference: [0., gds, 0.],
        });
    }
    let cdo = one
        .midpoint(&fbody)
        .product_add(&vdsx.scaled(-1.), &overdrive);
    let dcodvb = (0.5 * dfbdvb).mul_add(-vdsx.point(), -dvtdvb);
    let cdnorm = cdo.times(vdsx);
    let mut gm = vdsx.point();
    let mut gds = if saturated {
        -dvtdvd * vdsx.point()
    } else {
        (1. + fbody.point() + dvtdvd).mul_add(-vdsx.point(), overdrive.point())
    };
    let mut gmbs = dcodvb * vdsx.point();
    let cd1 = op.beta * cdnorm.point();
    let mut cdrain = beta.times(&cdnorm);
    gm = dfgdvg.mul_add(cd1, beta.point() * gm);
    gds = dfgdvd.mul_add(cd1, beta.point() * gds);
    gmbs = dfgdvb.mul_add(cd1, beta.point() * gmbs);
    // Velocity saturation factor.
    let (mut fdrain, mut dfddvg, mut dfddvd, mut dfddvb) = (vgs.constant(0.), 0., 0., 0.);
    if model.vmax > 0. {
        fdrain = one.ratio(&vdsx.product_add(&onvdsc, &one))?;
        let fd2 = fdrain.point() * fdrain.point();
        let arga = fd2 * vdsx.point() * onvdsc.point() * onfg.point();
        dfddvg = -dfgdvg * arga;
        dfddvd = if saturated {
            -dfgdvd * arga
        } else {
            fd2.mul_add(-onvdsc.point(), -dfgdvd * arga)
        };
        dfddvb = -dfgdvb * arga;
        gm = dfddvg.mul_add(cdrain.point(), fdrain.point() * gm);
        gds = dfddvd.mul_add(cdrain.point(), fdrain.point() * gds);
        gmbs = dfddvb.mul_add(cdrain.point(), fdrain.point() * gmbs);
        cdrain = cdrain.times(&fdrain);
    }
    // Channel length modulation, with its scalar reference partials.
    let (kappa, alpha) = (model.kappa, p.alpha);
    let modulation = if kappa == 0. {
        None
    } else if !saturated {
        if model.vmax > 0. || alpha == 0. {
            None
        } else {
            let ratio = vds.ratio(&vdsat)?;
            let edge = vdsat.scaled(kappa * alpha).divided_by(8.).root()?;
            let dldvd =
                4. * edge.point() * ratio.point() * ratio.point() * ratio.point() / vdsat.point();
            let squared = ratio.times(&ratio);
            let delxl = edge.times(&squared.times(&squared));
            Some((delxl, dldvd, 0., -dldvd, 0.))
        }
    } else if model.vmax <= 0. {
        let span = vds.minus(&vdsat).plus(&vdsat.divided_by(8.));
        let delxl = span.scaled(kappa * alpha).root()?;
        let dldvd = 0.5 * delxl.point() / span.point();
        Some((delxl, dldvd, 0., -dldvd, 0.))
    } else if alpha == 0. {
        None
    } else {
        let cdsat = &cdrain;
        let drain_complement = vdsx.times(&onvdsc).times(&fdrain);
        let raw_gdsat = cdsat.times(&drain_complement).times(&onvdsc);
        let gdsat = if guard(4, &raw_gdsat, 1e-12, Greater)? {
            raw_gdsat
        } else {
            vgs.constant(1e-12)
        };
        let gdoncd = gdsat.point() / cdsat.point();
        let gdonfd = gdsat.point() / drain_complement.point();
        let gdonfg = gdsat.point() * onfg.point();
        let dgdvg = gdonfg.mul_add(dfgdvg, gdonfd.mul_add(-dfddvg, gdoncd * gm));
        let dgdvd = gdonfg.mul_add(dfgdvd, gdonfd.mul_add(-dfddvd, gdoncd * gds));
        let dgdvb = gdonfg.mul_add(dfgdvb, gdonfd.mul_add(-dfddvb, gdoncd * gmbs));
        let emax = cdsat.scaled(kappa).scaled(oneoverxl).ratio(&gdsat)?;
        let emoncd = emax.point() / cdsat.point();
        let emongd = emax.point() / gdsat.point();
        let demdvg = emongd.mul_add(-dgdvg, emoncd * gm);
        let demdvd = emongd.mul_add(-dgdvd, emoncd * gds);
        let demdvb = emongd.mul_add(-dgdvb, emoncd * gmbs);
        let arga = emax.scaled(0.5).scaled(alpha);
        let argc = kappa * alpha;
        let excess = vds.minus(&vdsat).scaled(argc);
        let argb = arga.hypot_root(&excess)?;
        let denominator = argb.plus(&arga);
        let delxl = if denominator.is_zero() {
            vgs.constant(0.)
        } else {
            excess.ratio(&denominator)?
        };
        let (dldvd, dldem) = if argb.point() == 0. {
            (0., 0.)
        } else {
            (
                argc / (argb.point() + argb.point()),
                -0.5 * (delxl.point() / argb.point()) * alpha,
            )
        };
        Some((
            delxl,
            dldvd,
            dldem * demdvg,
            dldem.mul_add(demdvd, -dldvd),
            dldem * demdvb,
        ))
    };
    let mut gds0 = 0.;
    if let Some((mut delxl, mut dldvd, mut ddldvg, mut ddldvd, mut ddldvb)) = modulation {
        if guard(5, &delxl, 0.5 * length, Greater)? {
            delxl = vgs
                .constant(length)
                .minus(&vgs.constant(length * length).ratio(&delxl.scaled(4.))?);
            let arga = 4. * (length - delxl.point()) * (length - delxl.point()) / (length * length);
            ddldvg *= arga;
            ddldvd *= arga;
            ddldvb *= arga;
            dldvd *= arga;
        }
        let xlfact = one.ratio(&one.minus(&delxl.scaled(oneoverxl)))?;
        cdrain = cdrain.times(&xlfact);
        let diddl = cdrain.point() / (length - delxl.point());
        gm = diddl.mul_add(ddldvg, gm * xlfact.point());
        gmbs = diddl.mul_add(ddldvb, gmbs * xlfact.point());
        gds0 = diddl * ddldvd;
        gm = gds0.mul_add(dvsdvg, gm);
        gmbs = gds0.mul_add(dvsdvb, gmbs);
        gds = gds0.mul_add(dvsdvd, diddl.mul_add(dldvd, gds * xlfact.point()));
    }
    if weak {
        let onxn = one.ratio(&xn)?;
        let ondvt = onxn.divided_by(vt);
        let wfact = vgs.minus(&von).times(&ondvt).exponential();
        cdrain = cdrain.times(&wfact);
        let gms = gm * wfact.point();
        let gmw = cdrain.point() * ondvt.point();
        gm = gmw;
        if saturated {
            gm = (gds0 * dvsdvg).mul_add(wfact.point(), gm);
        }
        gds = (gms - gmw).mul_add(dvodvd, gds * wfact.point());
        gmbs = (gmw * (vgs.point() - von.point()) * onxn.point())
            .mul_add(-dxndvb, (gms - gmw).mul_add(dvodvb, gmbs * wfact.point()));
    }
    Ok(Channel {
        current: cdrain,
        von,
        vdsat,
        reference: [gm, gds, gmbs],
    })
}
