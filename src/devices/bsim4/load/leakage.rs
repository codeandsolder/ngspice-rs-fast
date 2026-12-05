//! Leakage and final current scaling in original C statement order.
use super::{
    DELTA_3, DELTA_4, EXP_THRESHOLD, EXPL_THRESHOLD, Instance, MAX_EXP, MAX_EXPL, MIN_EXP,
    MIN_EXPL, Model, SizeParam,
};
use super::{
    bias::LoadBias,
    channel::{Electrostatics, Transport},
    reduction::residual,
};
use crate::devices::bsim_physics::thermal_softplus;
use crate::maths::taylor::{Constitutive, Local, branch_call};
use crate::primitives::SpiceResult;
use std::cmp::Ordering;

/// Source/drain tunneling fractions. The two regularized fractions are
/// not renormalized: terminal incidence conserves each physical current.
fn gate_partition<S: Constitutive>(argument: S) -> SpiceResult<[S; 2]> {
    const REGULARIZATION: f64 = 1e-4;
    let above = argument.compare(EXP_THRESHOLD) == Some(Ordering::Greater);
    let below = argument.compare(-EXP_THRESHOLD) == Some(Ordering::Less);
    let c = |x| argument.constant(x);
    let (source, drain, source_slope, drain_slope) =
        if argument.primal().is_finite() && (above || below) {
            let exponential = if above { MAX_EXP } else { MIN_EXP };
            let difference = exponential - 1.;
            let inverse = argument.scaled_reciprocal(1.)?;
            let normalized = inverse
                .clone()
                .scale(2. * REGULARIZATION)
                .mul_add(&inverse, &c(1.));
            let source_scaled = inverse
                .clone()
                .scale(difference + REGULARIZATION)
                .offset(-1.)
                .divide(&normalized)?;
            let drain_scaled = inverse
                .clone()
                .scale(REGULARIZATION - difference)
                .offset(exponential)
                .divide(&normalized)?;
            let slope_factor = inverse.clone().multiply(&inverse).divide(&normalized)?;
            let source_slope = source_scaled
                .clone()
                .scale(-2.)
                .offset(-1.)
                .multiply(&slope_factor);
            let drain_slope = drain_scaled
                .clone()
                .scale(-2.)
                .offset(exponential)
                .multiply(&slope_factor);
            (
                source_scaled.multiply(&inverse),
                drain_scaled.multiply(&inverse),
                source_slope,
                drain_slope,
            )
        } else {
            let denominator = argument.clone().mul_add(&argument, &c(2. * REGULARIZATION));
            if argument.primal().abs() <= 0.5 {
                small_gate_partition(&argument, &denominator)?
            } else {
                let (exponential, derivative) = if above {
                    (c(MAX_EXP), c(0.))
                } else if below {
                    (c(MIN_EXP), c(0.))
                } else {
                    let exponential = argument.clone().exp();
                    (exponential.clone(), exponential)
                };
                let difference = exponential.clone().offset(-1.);
                let source = difference
                    .clone()
                    .add(&argument.clone().scale(-1.))
                    .offset(REGULARIZATION)
                    .divide(&denominator)?;
                let drain = argument
                    .clone()
                    .mul_add(&exponential, &difference.scale(-1.).offset(REGULARIZATION))
                    .divide(&denominator)?;
                let source_slope = argument
                    .clone()
                    .scale(-2.)
                    .mul_add(&source, &derivative.clone().offset(-1.))
                    .divide(&denominator)?;
                let drain_numerator = argument
                    .clone()
                    .offset(-1.)
                    .mul_add(&derivative, &exponential);
                let drain_slope = argument
                    .clone()
                    .scale(-2.)
                    .mul_add(&drain, &drain_numerator)
                    .divide(&denominator)?;
                (source, drain, source_slope, drain_slope)
            }
        };
    Ok([
        argument
            .clone()
            .compose_derivative(source.primal(), &source_slope),
        argument.compose_derivative(drain.primal(), &drain_slope),
    ])
}

/// Third-order exponential remainder x³ P(x). At |x|<=1/2 the error
/// after 15! is below binary64 rounding. The local slopes retain the
/// quadratic zero at equilibrium without subtracting nearly equal terms.
fn small_gate_partition<S: Constitutive>(
    argument: &S,
    denominator: &S,
) -> SpiceResult<(S, S, S, S)> {
    const COEFFICIENTS: [f64; 13] = [
        1. / 1_307_674_368_000.,
        1. / 87_178_291_200.,
        1. / 6_227_020_800.,
        1. / 479_001_600.,
        1. / 39_916_800.,
        1. / 3_628_800.,
        1. / 362_880.,
        1. / 40_320.,
        1. / 5_040.,
        1. / 720.,
        1. / 120.,
        1. / 24.,
        1. / 6.,
    ];
    let remainder = COEFFICIENTS
        .into_iter()
        .fold(argument.constant(0.), |acc, coefficient| {
            if cfg!(target_feature = "fma") {
                acc.mul_add(argument, &argument.constant(coefficient))
            } else {
                acc.multiply(argument).offset(coefficient)
            }
        });
    let square = argument.clone().divide(denominator)?.multiply(argument);
    let second = argument
        .clone()
        .mul_add(&remainder, &argument.constant(0.5));
    let drain_remainder = argument
        .clone()
        .offset(-1.)
        .mul_add(&remainder, &argument.constant(0.5));
    let source = argument
        .clone()
        .multiply(&square)
        .mul_add(&remainder, &argument.constant(0.5));
    let drain = argument
        .clone()
        .multiply(&square)
        .mul_add(&drain_remainder, &argument.constant(0.5));
    let source_slope = square
        .clone()
        .scale(-2.)
        .mul_add(&remainder, &second)
        .multiply(&square);
    let drain_slope = square
        .clone()
        .scale(-2.)
        .mul_add(
            &drain_remainder,
            &argument.clone().multiply(&second).offset(1.),
        )
        .multiply(&square);
    Ok((source, drain, source_slope, drain_slope))
}

/// Oxide tunneling exponent scale * (a-b*v)*(1+c*v). Factoring retains
/// both exact roots. Preserve the reference IEEE propagation for
/// nonfinite scalar inputs and the exact clipped physical derivatives.
fn tunneling_barrier<S: Constitutive>(
    voltage: S,
    scale: f64,
    a: f64,
    b: f64,
    c: f64,
) -> (S, Option<S>) {
    let (argument, polynomial_slope) = if [voltage.primal(), scale, a, b, c]
        .iter()
        .all(|v| v.is_finite())
    {
        let left = voltage.constant(-b).mul_add(&voltage, &voltage.constant(a));
        let right = voltage.constant(c).mul_add(&voltage, &voltage.constant(1.));
        let slope = voltage.constant(c).mul_add(&left, &right.clone().scale(-b));
        (left.multiply(&right).scale(scale), slope)
    } else {
        let linear = a.mul_add(c, -b);
        let quadratic = b * c;
        let argument = voltage
            .clone()
            .scale(-quadratic)
            .multiply(&voltage)
            .add(&voltage.clone().scale(linear))
            .offset(a)
            .scale(scale);
        let slope = voltage.clone().scale(-2. * quadratic).offset(linear);
        (argument, slope)
    };
    if argument.compare(EXP_THRESHOLD) == Some(Ordering::Greater) {
        (argument.constant(MAX_EXP), None)
    } else if argument.compare(-EXP_THRESHOLD) == Some(Ordering::Less) {
        (argument.constant(MIN_EXP), None)
    } else {
        let exponential = argument.exp();
        let slope = polynomial_slope.multiply(&exponential).scale(scale);
        (
            voltage.compose_derivative(exponential.primal(), &slope),
            Some(slope),
        )
    }
}

/// One edge's GIDL/GISL model coefficients.
#[derive(Clone, Copy)]
struct EdgeLeakage {
    amplitude: f64,
    field: f64,
    body: f64,
    offset: f64,
    gate: f64,
    shift: f64,
    exponent: f64,
}

/// Condition the affine oxide-field numerator before selecting its active
/// branch. The analytic slope is constant, including for a Taylor germ
/// centered at a cancellation-sensitive zero-field boundary.
fn edge_field<S: Constitutive>(
    drain: &S,
    gate: &S,
    gate_factor: f64,
    offset: f64,
    material_shift: f64,
    oxide: f64,
) -> S {
    let numerator = residual([
        (drain.primal(), 1.),
        (-gate_factor, gate.primal()),
        (-offset, 1.),
        (material_shift, 1.),
    ]);
    drain.constant(numerator / oxide).with_partials(
        [drain, gate],
        [
            &drain.constant(oxide.recip()),
            &gate.constant(-gate_factor / oxide),
        ],
    )
}

fn edge_leakage<S: Constitutive>(
    model: &Model,
    p: &SizeParam,
    voltage: &S,
    (gate, gate_partial): (S, f64),
    junction: S,
    parameters: EdgeLeakage,
    oxide: f64,
) -> SpiceResult<Local<S, 3>> {
    let c = |x| Local::new(voltage.constant(x), [0.; 3]);
    let EdgeLeakage {
        amplitude,
        field,
        body,
        offset,
        gate: gate_factor,
        shift,
        exponent,
    } = parameters;
    if amplitude <= 0.
        || field <= 0.
        || if model.gidlMod == 0 {
            body <= 0.
        } else {
            body < 0.
        }
    {
        return Ok(c(0.));
    }
    let old_model = model.gidlMod == 0;
    let raw = Local::new(voltage.clone(), [0., 1., 0.]);
    let gate = Local::new(gate, [gate_partial, 0., 0.]);
    let gate_factor = if old_model { 1. } else { gate_factor };
    let material_shift = if model.mtrlMod == 0 { 0. } else { p.vfbsd };
    let drive = edge_field(&raw, &gate, gate_factor, offset, material_shift, oxide);
    if drive.compare(0.) != Some(Ordering::Greater) {
        return Ok(c(0.));
    }
    let junction = Local::new(junction, [0., if old_model { -1. } else { 0. }, 1.]);
    if old_model && junction.compare(0.) == Some(Ordering::Greater) {
        return Ok(c(0.));
    }
    let limit = if old_model { 100. } else { EXPL_THRESHOLD };
    let min_exp = if old_model {
        3.720_075_976e-44
    } else {
        MIN_EXPL
    };
    let base = if drive.compare(field / limit) == Some(Ordering::Greater) {
        let field_exponential = drive.scaled_reciprocal(field)?;
        drive
            .multiply(&field_exponential.scale(-1.).exp())
            .scale(amplitude * p.weffCJ)
    } else {
        drive.scale(amplitude * p.weffCJ * min_exp)
    };
    if old_model {
        let cubic = junction
            .clone()
            .multiply(&junction)
            .multiply(&junction)
            .scale(-1.);
        let factor = cubic.clone().divide(&cubic.offset(body))?;
        return Ok(base.multiply(&factor));
    }

    let mut body_argument = junction.offset(-shift);
    if body_argument.compare(model.gidlclamp) == Some(Ordering::Greater) {
        // The reference stamp retains the body partial at the clamp;
        // the actual physical germ is constant there.
        body_argument.value = body_argument.value.constant(model.gidlclamp);
    }
    let sign = body_argument.compare(0.);
    let enhancement = if body_argument.primal() == 0. {
        // At a one-sided zero crossing the reciprocal exponential has
        // either a clipped upper limit or a flat zero germ.
        match sign {
            Some(Ordering::Less) if exponent > 0. => c(0.),
            Some(Ordering::Greater) if exponent < 0. => c(0.),
            Some(Ordering::Less | Ordering::Greater) if exponent == 0. => c(1.),
            _ => c(MAX_EXPL),
        }
    } else {
        let argument = body_argument.scaled_reciprocal(exponent)?;
        if argument.compare(EXPL_THRESHOLD) == Some(Ordering::Less) {
            argument.exp()
        } else {
            c(MAX_EXPL)
        }
    };
    Ok(base.multiply(&enhancement))
}

fn edge_tunneling<S: Constitutive>(
    voltage: S,
    shift: f64,
    amplitude: f64,
    exponent: f64,
    barrier: [f64; 3],
) -> SpiceResult<Local<S, 1>> {
    let voltage = Local::new(voltage, [1.]);
    let offset = voltage.clone().offset(-shift);
    let scale = offset.primal().abs().max(0.01);
    let normalized = offset.scale(scale.recip());
    let softened = normalized
        .clone()
        .multiply(&normalized)
        .offset((0.01 / scale).powi(2))
        .sqrt()?
        .scale(scale);
    let [a, b, c] = barrier;
    let (transmission, _) = branch_call!(
        softened,
        tunneling_barrier(softened.clone(), exponent, a, b, c)
    );
    Ok(voltage
        .multiply(&softened)
        .multiply(&transmission)
        .scale(amplitude))
}

/// Currents in the reference orientation, including physical finger
/// multiplicity. Gate-edge and GIDL/GISL currents keep their raw side
/// orientation; channel and bulk tunneling use the selected source.
pub(super) struct Leakage<S> {
    pub(super) channel: S,
    pub(super) substrate: S,
    pub(super) gidl: S,
    pub(super) gisl: S,
    pub(super) igcs: S,
    pub(super) igcd: S,
    pub(super) igs: S,
    pub(super) igd: S,
    pub(super) igb: S,
}

/// Reference load wrapper; all physical current values come from the
/// constitutive stage shared with Taylor evaluation.
#[inline(never)]
pub(super) fn evaluate(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    bias: &LoadBias,
    electrostatics: &Electrostatics,
    transport: &Transport,
) -> SpiceResult<f64> {
    Ok(evaluate_constitutive(
        model,
        here,
        size,
        [bias.vbs, bias.vgs, bias.vds],
        electrostatics,
        transport,
    )?
    .channel)
}

fn body_edge_currents<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    p: &SizeParam,
    [vbs, vds, vbd]: [S; 3],
    electro: &Electrostatics<S>,
) -> SpiceResult<[S; 2]> {
    let nf = here.nf;
    let oxide = if model.mtrlMod == 0 {
        3. * electro.toxe
    } else {
        model.epsrsub * electro.toxe / electro.epsrox
    };
    let drain_body_leakage = branch_call!(
        vds,
        edge_leakage(
            model,
            p,
            &vds,
            (electro.vgs_eff_raw.clone(), here.dvgs_eff_dvg),
            vbd,
            EdgeLeakage {
                amplitude: p.agidl,
                field: p.bgidl,
                body: p.cgidl,
                offset: p.egidl,
                gate: p.rgidl,
                shift: p.fgidl,
                exponent: p.kgidl,
            },
            oxide,
        )
    )?
    .scale(nf);
    let source_body_leakage = branch_call!(
        vds,
        edge_leakage(
            model,
            p,
            &vds.scale(-1.),
            (electro.vgd_eff_raw.clone(), here.dvgd_eff_dvg),
            vbs,
            EdgeLeakage {
                amplitude: p.agisl,
                field: p.bgisl,
                body: p.cgisl,
                offset: p.egisl,
                gate: p.rgisl,
                shift: p.fgisl,
                exponent: p.kgisl,
            },
            oxide,
        )
    )?
    .scale(nf);
    [here.ggidlg, here.ggidld, here.ggidlb] = drain_body_leakage.partials;
    [here.ggislg, here.ggisls, here.ggislb] = source_body_leakage.partials;
    here.ggidls = -(here.ggidlg + here.ggidld + here.ggidlb);
    here.ggisld = -(here.ggislg + here.ggisls + here.ggislb);
    Ok([drain_body_leakage.value, source_body_leakage.value])
}

struct GateTunnelingBias<S> {
    gate: Local<S, 3>,
    gate_effective: Local<S, 3>,
    body: Local<S, 3>,
    raw_body: Local<S, 3>,
    overdrive: Local<S, 3>,
    acc: Local<S, 3>,
    inv: Local<S, 3>,
    thermal: f64,
}

impl<S: Constitutive> GateTunnelingBias<S> {
    fn new(
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &Electrostatics<S>,
    ) -> SpiceResult<Self> {
        let c = |x| Local::new(electro.gate_overdrive.constant(x), [0.; 3]);
        let thermal = if model.tempMod < 2 {
            electro.thermal_voltage
        } else {
            electro.nominal_thermal_voltage
        };
        let gate = Local::new(electro.oriented_gate_voltage.clone(), [1., 0., 0.]);
        let gate_effective = Local::new(
            electro.effective_gate_voltage.clone(),
            [electro.effective_gate_partial, 0., 0.],
        );
        let body = Local::new(electro.effective_body_voltage.clone(), [0., 0., 1.]);
        let raw_body = Local::new(electro.oriented_body_voltage.clone(), [0., 0., 1.]);
        let overdrive = Local::new(
            electro.effective_overdrive_voltage.clone(),
            [
                electro.overdrive_gate_partial,
                electro.overdrive_drain_partial,
                electro.overdrive_body_partial,
            ],
        );
        let mut acc = c(0.);
        let mut inv = c(0.);
        if model.igcMod != 0 || model.igbMod != 0 {
            let flatband = here.vfbzb;
            let argument = body
                .clone()
                .add(&gate_effective.clone().scale(-1.))
                .offset(flatband - DELTA_3);
            (acc, _) = branch_call!(
                argument,
                super::smooth_positive(argument, DELTA_3 * flatband.abs())
            )?;
            if acc.compare(0.) == Some(Ordering::Less) {
                acc = c(0.);
            }
            let argument = gate_effective
                .clone()
                .add(&body.clone().scale(-1.))
                .add(&overdrive.clone().scale(-1.))
                .add(&acc)
                .offset(-flatband);
            inv = if p.k1ox == 0. {
                c(0.)
            } else if argument.compare(0.) == Some(Ordering::Less) {
                argument.scale(-1.)
            } else {
                branch_call!(argument, super::depletion_charge(p.k1ox, argument))?.0
            };
            inv = inv.add(&overdrive);
        }
        Ok(Self {
            gate,
            gate_effective,
            body,
            raw_body,
            overdrive,
            acc,
            inv,
            thermal,
        })
    }

    fn channel_currents(
        &self,
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &Electrostatics<S>,
        transport: &Transport<S>,
    ) -> SpiceResult<[Local<S, 3>; 2]> {
        let c = |x| Local::new(electro.gate_overdrive.constant(x), [0.; 3]);
        if model.igcMod == 0 {
            return Ok([c(0.), c(0.)]);
        }
        let Self {
            gate,
            gate_effective,
            overdrive,
            inv,
            thermal,
            ..
        } = self;
        let thermal = *thermal;
        let nf = here.nf;
        let auxiliary_argument = if model.igcMod == 1 {
            gate_effective
                .clone()
                .offset(-f64::from(model.r#type) * here.vth0)
        } else {
            let threshold = Local::new(
                electro.threshold_voltage.clone(),
                [
                    0.,
                    electro.threshold_drain_partial,
                    electro.threshold_body_partial,
                ],
            );
            gate_effective.clone().add(&threshold.scale(-1.))
        };
        let (auxiliary, _, _) = branch_call!(
            auxiliary_argument,
            thermal_softplus(&auxiliary_argument, &c(1.), thermal * p.nigc)
        )?;
        let (barrier, _) = branch_call!(
            inv,
            tunneling_barrier(inv.clone(), p.Bechvb, p.aigc, p.bigc, p.cigc)
        );
        let igc = gate
            .clone()
            .multiply(&auxiliary)
            .multiply(&barrier)
            .scale(p.Aechvb * nf);
        let effective = Local::new(
            transport.effective_drain_voltage.clone(),
            [
                transport.effective_drain_gate_partial * electro.overdrive_gate_partial,
                transport.effective_drain_gate_partial.mul_add(
                    electro.overdrive_drain_partial,
                    transport.effective_drain_drain_partial,
                ),
                transport.effective_drain_gate_partial.mul_add(
                    electro.overdrive_body_partial,
                    transport.effective_drain_body_partial,
                ),
            ],
        );
        let partition_coefficient = if model.pigcdGiven {
            c(p.pigcd)
        } else {
            let width = overdrive.clone().offset(1e-20);
            let coefficient = width.scaled_reciprocal(-p.Bechvb)?.divide(&width)?;
            coefficient.multiply(&effective.clone().scale(-0.5).divide(&width)?.offset(1.))
        };
        let [source_fraction, drain_fraction] =
            gate_partition(partition_coefficient.multiply(&effective).scale(-1.))?;
        let source = igc.clone().multiply(&source_fraction);
        let drain = igc.multiply(&drain_fraction);
        Ok([source, drain])
    }

    fn bulk_current(
        self,
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &Electrostatics<S>,
    ) -> SpiceResult<Local<S, 3>> {
        let c = |x| Local::new(electro.gate_overdrive.constant(x), [0.; 3]);
        let Self {
            gate,
            raw_body,
            body,
            gate_effective,
            acc,
            inv,
            thermal,
            ..
        } = self;
        let nf = here.nf;
        let igb = if model.igbMod != 0 {
            let gate_bulk = gate.add(&raw_body.scale(-1.));
            let accumulation_argument = body.add(&gate_effective.scale(-1.)).offset(here.vfbzb);
            let (acc_auxiliary, _, _) = branch_call!(
                accumulation_argument,
                thermal_softplus(&accumulation_argument, &c(1.), thermal * p.nigbacc)
            )?;
            let prefactor = 4.97232e-7 * p.weff * p.leff * p.ToxRatio * nf;
            let exponent = -7.45669e11 * electro.toxe;
            let (barrier, _) = branch_call!(
                acc,
                tunneling_barrier(acc, exponent, p.aigbacc, p.bigbacc, p.cigbacc)
            );
            let accumulation = gate_bulk
                .clone()
                .multiply(&acc_auxiliary)
                .multiply(&barrier)
                .scale(prefactor);
            let inversion_argument = inv.clone().offset(-p.eigbinv);
            let (inv_auxiliary, _, _) = branch_call!(
                inversion_argument,
                thermal_softplus(&inversion_argument, &c(1.), thermal * p.nigbinv)
            )?;
            let (barrier, _) = branch_call!(
                inv,
                tunneling_barrier(inv, exponent * 1.31724, p.aigbinv, p.bigbinv, p.cigbinv)
            );
            accumulation.add(
                &gate_bulk
                    .multiply(&inv_auxiliary)
                    .multiply(&barrier)
                    .scale(prefactor * 0.75610),
            )
        } else {
            c(0.)
        };
        Ok(igb)
    }
}

fn gate_edge_currents<S: Constitutive>(
    model: &Model,
    here: &Instance,
    p: &SizeParam,
    [vgs, vgd]: [S; 2],
    electro: &Electrostatics<S>,
) -> SpiceResult<[Local<S, 1>; 2]> {
    if model.igcMod == 0 {
        return Ok([
            Local::new(electro.gate_overdrive.constant(0.), [0.]),
            Local::new(electro.gate_overdrive.constant(0.), [0.]),
        ]);
    }
    let nf = here.nf;
    let shift = p.vfbsd + p.vfbsdoff;
    let source_edge_gate = branch_call!(
        vgs,
        edge_tunneling(
            vgs,
            shift,
            p.AechvbEdgeS * nf,
            p.BechvbEdge,
            [p.aigs, p.bigs, p.cigs],
        )
    )?;
    let drain_edge_gate = branch_call!(
        vgd,
        edge_tunneling(
            vgd,
            shift,
            p.AechvbEdgeD * nf,
            p.BechvbEdge,
            [p.aigd, p.bigd, p.cigd],
        )
    )?;
    Ok([source_edge_gate, drain_edge_gate])
}

fn publish_gate_partials<S>(
    here: &mut Instance,
    [source_channel_gate, drain_channel_gate]: [&Local<S, 3>; 2],
    [source_edge_gate, drain_edge_gate]: [&Local<S, 1>; 2],
    body_derivative: f64,
) {
    let [here_g, here_d, here_b] = source_channel_gate.partials;
    here.gIgcsg = here_g;
    here.gIgcsd = here_d;
    here.gIgcsb = here_b * body_derivative;
    let [here_g, here_d, here_b] = drain_channel_gate.partials;
    here.gIgcdg = here_g;
    here.gIgcdd = here_d;
    here.gIgcdb = here_b * body_derivative;
    here.gIgcss = -(here.gIgcsg + here.gIgcsd + here.gIgcsb);
    here.gIgcds = -(here.gIgcdg + here.gIgcdd + here.gIgcdb);
    here.gIgsg = source_edge_gate.partials[0];
    here.gIgss = -here.gIgsg;
    here.gIgdg = drain_edge_gate.partials[0];
    here.gIgdd = -here.gIgdg;
}

fn observe_noise<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    p: &SizeParam,
    electro: &Electrostatics<S>,
    transport: &Transport<S>,
) -> SpiceResult<()> {
    let nf = here.nf;
    // Noise auxiliaries are observations, not part of F or Q.
    if model.tnoiMod == 0 {
        let bulk = transport.charge_bulk_factor.primal() * p.abulkCVfactor;
        let overdrive = electro.effective_overdrive_voltage.primal();
        let saturation = overdrive / bulk;
        let drain = electro.oriented_drain_voltage.primal();
        let effective = if drain == 0. {
            0.
        } else {
            super::smooth_drain(saturation, drain, DELTA_4)?.effective()?
        };
        let weighted = bulk * effective;
        let width = 12. * ((-0.5_f64).mul_add(weighted, overdrive) + 1e-20);
        let correction = weighted * (effective / width);
        here.qinv = transport.effective_oxide_capacitance.primal()
            * p.weffCV
            * nf
            * p.leffCV
            * residual([(overdrive, 1.), (-0.5, weighted), (bulk, correction)]);
    } else if model.tnoiMod == 2 {
        here.noiGd0 = nf * transport.beta.primal() * electro.effective_overdrive_voltage.primal()
            / transport
                .gche
                .primal()
                .mul_add(transport.intrinsic_resistance.primal(), 1.);
    }
    Ok(())
}

pub(super) fn evaluate_constitutive<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    p: &SizeParam,
    [vbs, vgs, vds]: [S; 3],
    electro: &Electrostatics<S>,
    transport: &Transport<S>,
) -> SpiceResult<Leakage<S>> {
    let nf = here.nf;
    let vbd = vbs.clone().add(&vds.clone().scale(-1.));
    let vgd = vgs.clone().add(&vds.clone().scale(-1.));
    let [drain_body_leakage, source_body_leakage] =
        body_edge_currents(model, here, p, [vbs, vds, vbd], electro)?;
    let gate_bias = GateTunnelingBias::new(model, here, p, electro)?;
    let [source_channel_gate, drain_channel_gate] =
        gate_bias.channel_currents(model, here, p, electro, transport)?;
    let [source_edge_gate, drain_edge_gate] =
        gate_edge_currents(model, here, p, [vgs, vgd], electro)?;
    publish_gate_partials(
        here,
        [&source_channel_gate, &drain_channel_gate],
        [&source_edge_gate, &drain_edge_gate],
        electro.effective_body_partial,
    );
    let igb = gate_bias.bulk_current(model, here, p, electro)?;
    let [gg, gd, gb] = igb.partials;
    here.gIgbg = gg;
    here.gIgbd = gd;
    here.gIgbb = gb * electro.effective_body_partial;
    here.gIgbs = -(here.gIgbg + here.gIgbd + here.gIgbb);
    let result = Leakage {
        channel: transport.unscaled_drain_current.clone().scale(nf),
        substrate: transport.substrate_current.clone().scale(nf),
        gidl: drain_body_leakage,
        gisl: source_body_leakage,
        igcs: source_channel_gate.value,
        igcd: drain_channel_gate.value,
        igs: source_edge_gate.value,
        igd: drain_edge_gate.value,
        igb: igb.value,
    };
    here.cd = result.channel.primal();
    here.csub = result.substrate.primal();
    here.Igidl = result.gidl.primal();
    here.Igisl = result.gisl.primal();
    here.Igcs = result.igcs.primal();
    here.Igcd = result.igcd.primal();
    here.Igs = result.igs.primal();
    here.Igd = result.igd.primal();
    here.Igb = result.igb.primal();
    here.gds *= nf;
    here.gm *= nf;
    here.gmbs *= nf;
    here.IdovVds *= nf;
    here.gbbs *= nf;
    here.gbgs *= nf;
    here.gbds *= nf;
    observe_noise(model, here, p, electro, transport)?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use ngspice_conformance::arithmetic as oracle_math;

    use super::*;

    #[test]
    fn tunneling_barrier_preserves_both_quadratic_roots_and_clamps() {
        let epsilon = f64::EPSILON;
        let voltage = 1. - epsilon;
        let scale = 1e30;
        // Exact (1+epsilon)*(1-epsilon) = 1-epsilon². The
        // expanded quadratic rounds away the residual at either root.
        let residual_factor = epsilon * epsilon;
        for (a, b, c, other_factor, polynomial_slope) in [
            (
                1.,
                1. + epsilon,
                1.5,
                oracle_math::add_product(1., 1.5, voltage),
                oracle_math::product_sub(
                    1.5,
                    residual_factor,
                    (1. + epsilon) * (oracle_math::add_product(1., 1.5, voltage)),
                ),
            ),
            (
                2.,
                1.,
                -(1. + epsilon),
                2. - voltage,
                oracle_math::product_sub(-(1. + epsilon), (2. - voltage), residual_factor),
            ),
        ] {
            let expected = (scale * residual_factor * other_factor).exp();
            let (exponential, slope) = tunneling_barrier(voltage, scale, a, b, c);
            assert!((exponential / expected - 1.).abs() < 8. * f64::EPSILON);
            assert!(
                (slope.unwrap() / (expected * scale * polynomial_slope) - 1.).abs()
                    < 16. * f64::EPSILON
            );
        }
        assert_eq!(tunneling_barrier(0., 100., 1., 1., 1.), (MAX_EXP, None));
        assert_eq!(tunneling_barrier(0., -100., 1., 1., 1.), (MIN_EXP, None));
        let (exponential, slope) = tunneling_barrier(f64::INFINITY, 1., 1., 0., 1.);
        assert!(exponential.is_nan());
        assert!(slope.unwrap().is_nan());
    }

    #[test]
    fn edge_field_preserves_conditioned_primal_and_affine_germ() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        let epsilon = f64::EPSILON;
        let factor = 1. - epsilon;
        let gate = 1. + epsilon;
        for (offset, material) in [(0., 0.), (0.25, 0.25)] {
            let expected = epsilon * epsilon * 0.5;
            assert_eq!(
                edge_field(&1., &gate, factor, offset, material, 2.),
                expected
            );
            let drain = Differential::<2>::variable(0, Jet::affine(8, 1., 0.125))?;
            let gate = Differential::<2>::variable(1, Jet::affine(8, gate, -0.25))?;
            let field = edge_field(&drain, &gate, factor, offset, material, 2.);
            let coefficients = field.value.coefficients();
            assert_eq!(coefficients[0], expected);
            assert_eq!(
                coefficients[1],
                oracle_math::add_product(0.0625, factor, 0.125)
            );
            assert!(coefficients[2..].iter().all(|&value| value == 0.));
            for (gradient, expected) in field.gradient.iter().zip([0.5, -factor * 0.5]) {
                let coefficients = gradient.as_ref().unwrap().coefficients();
                assert_eq!(coefficients[0], expected);
                assert!(coefficients[1..].iter().all(|&value| value == 0.));
            }
        }
        Ok(())
    }

    #[test]
    fn partition_retains_the_tiny_derivative_at_half_partition() {
        for argument in [-1e-18, 1e-18] {
            let [source, drain] = gate_partition(Local::new(argument, [1.])).unwrap();
            assert_eq!(source.value, 0.5);
            assert_eq!(drain.value, 0.5);
            assert!((source.partials[0] / 2.5e-33 - 1.).abs() < 8. * f64::EPSILON);
            assert!((drain.partials[0] / 5e-33 - 1.).abs() < 8. * f64::EPSILON);
        }
    }

    #[test]
    fn partition_matches_independent_derivatives_across_clamp_regions() {
        for argument in [
            -100., -35., -33., -0.51, -0.49, -0.1, 0., 0.1, 0.49, 0.51, 33., 35., 100.,
        ] {
            let [source, drain] = gate_partition(Local::new(argument, [1.])).unwrap();
            let h = 1e-5;
            let [lo, hi, lo_half, hi_half] =
                [-h, h, -0.5 * h, 0.5 * h].map(|delta| gate_partition(argument + delta).unwrap());
            for (index, slope) in [source.partials[0], drain.partials[0]]
                .into_iter()
                .enumerate()
            {
                let difference = (4. * (hi_half[index] - lo_half[index]) / h
                    - (hi[index] - lo[index]) / (2. * h))
                    / 3.;
                assert!(
                    (slope - difference).abs() < oracle_math::product_add(1e-6, slope.abs(), 1e-8),
                    "{argument}: {slope:e}, {difference:e}"
                );
            }
        }
        let [source, drain] = gate_partition(1e200).unwrap();
        assert!(source.is_finite() && source < 0.);
        assert!(drain.is_finite() && drain > 0.);
    }
}

#[cfg(test)]
mod edge_tests;
