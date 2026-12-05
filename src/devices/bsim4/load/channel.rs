//! Intrinsic electrostatics and channel transport from b4ld.c.
use super::bias::LoadBias;
use super::{
    CHARGE, EPS0, EPSSI, EXP_THRESHOLD, Instance, MAX_EXP, MIN_EXP, MM, MODEL_CHARGE, Model,
    SizeParam, limited_exponential, smooth_positive, sqrt,
};

use crate::devices::bsim_physics::{
    SlopeParameters, ThresholdParameters, bsim4_body_limit, channel_conductance, channel_rolloff,
    dibl_early_voltage, effective_overdrive, impact_ionization, poly_depletion, rational_floor,
    reciprocal_floor, saturation_early_voltage, saturation_shape, saturation_voltage,
    series_conductance, smooth_local_drain, substrate_early_voltage, surface_potential,
};
use crate::maths::taylor::{Constitutive, Local, branch_call};
use crate::primitives::SpiceResult;
use std::cmp::Ordering;

/// Body potential, threshold, effective gate bias and their independent derivatives.
pub(super) struct Electrostatics<S = f64> {
    pub(super) surface_potential_value: S,
    pub(super) oriented_body_voltage: S,
    pub(super) effective_body_voltage: S,
    pub(super) oriented_drain_voltage: S,
    pub(super) oriented_gate_voltage: S,
    pub(super) effective_gate_voltage: S,
    pub(super) vgs_eff_raw: S,
    pub(super) vgd_eff_raw: S,
    pub(super) gate_overdrive: S,
    pub(super) effective_overdrive_voltage: S,
    pub(super) threshold_voltage: S,
    pub(super) thermal_voltage: f64,
    pub(super) nominal_thermal_voltage: f64,
    pub(super) depletion_depth: S,
    pub(super) surface_body_partial: f64,
    pub(super) effective_body_partial: f64,
    pub(super) effective_gate_partial: f64,
    pub(super) overdrive_body_partial: f64,
    pub(super) overdrive_drain_partial: f64,
    pub(super) overdrive_gate_partial: f64,
    pub(super) threshold_body_partial: f64,
    pub(super) threshold_drain_partial: f64,
    pub(super) depth_body_partial: f64,
    pub(super) slope_body_partial: f64,
    pub(super) slope_drain_partial: f64,
    pub(super) surface_root_body_partial: f64,
    pub(super) epsrox: f64,
    pub(super) epssub: f64,
    pub(super) n: S,
    pub(super) surface_root: S,
    pub(super) toxe: f64,
}

/// Unscaled channel current, effective drain voltage, bulk charge factor and transport quantities used by leakage/C-V.
pub(super) struct Transport<S = f64> {
    pub(super) charge_bulk_factor: S,
    pub(super) effective_oxide_capacitance: S,
    pub(super) intrinsic_resistance: S,
    pub(super) effective_drain_voltage: S,
    pub(super) beta: S,
    pub(super) unscaled_drain_current: S,
    pub(super) charge_bulk_body_partial: f64,
    pub(super) effective_drain_body_partial: f64,
    pub(super) effective_drain_drain_partial: f64,
    pub(super) effective_drain_gate_partial: f64,
    pub(super) gche: S,
    pub(super) substrate_current: S,
    pub(super) gate_conductance: S,
    pub(super) source_conductance: S,
    pub(super) drain_conductance: S,
}

/// Temperature- and geometry-bound electrostatic coefficients. These
/// belong to the same immutable preparation snapshot as the junctions.
pub(super) struct ElectrostaticParameters {
    epsrox: f64,
    toxe: f64,
    epssub: f64,
    depth_factor: f64,
    narrow_width: f64,
    length_body: f64,
    threshold: ThresholdParameters,
    slope: SlopeParameters,
    rolloff_short: f64,
    rolloff_narrow: f64,
    poly_threshold: f64,
    poly_permittivity: f64,
    oxide_ratio: f64,
}

impl ElectrostaticParameters {
    pub(super) fn new(model: &Model, here: &Instance, p: &SizeParam, temperature: f64) -> Self {
        let (epsrox, toxe, epssub) = if model.mtrlMod != 0 {
            (3.9, model.eot, EPS0 * model.epsrsub)
        } else {
            (model.epsrox, model.toxe, EPSSI)
        };
        let leff = p.leff;
        let temp_ratio = temperature / model.tnom - 1.;
        let length_ratio = p.lpe0 / leff;
        let root_offset = length_ratio / ((1. + length_ratio).sqrt() + 1.);
        let temperature_offset =
            (p.kt1 + p.kt1l / leff).mul_add(temp_ratio, p.k1ox * root_offset * p.sqrtPhi);
        let narrow_width = toxe * p.phi / (p.weff + p.w0);
        let length_body = sqrt(1. + p.lpeb / leff);
        let built_in = p.vbi - p.phi;
        let threshold = ThresholdParameters {
            fixed: p.k3.mul_add(
                narrow_width,
                (p.k1 * length_body).mul_add(-p.sqrtPhi, f64::from(model.r#type) * here.vth0)
                    + temperature_offset,
            ),
            surface: p.k1ox * length_body,
            body: p
                .kt2
                .mul_add(temp_ratio, p.k3b.mul_add(narrow_width, -here.k2ox)),
            short: -p.dvt0 * built_in,
            narrow: -p.dvt0w * built_in,
            eta0: here.eta0,
            etab: p.etab,
            theta0vb0: p.theta0vb0,
        };
        let slope = SlopeParameters {
            depletion: p.nfactor * epssub,
            coupling: [p.cdsc, p.cdscb, p.cdscd],
            interface: p.cit,
            oxide: model.coxe,
        };
        Self {
            epsrox,
            toxe,
            epssub,
            depth_factor: p.Xdep0 / p.sqrtPhi,
            narrow_width,
            length_body,
            threshold,
            slope,
            rolloff_short: p.dvt1 * leff,
            rolloff_narrow: p.dvt1w * p.weff * leff,
            poly_threshold: here.vfb + p.phi,
            poly_permittivity: if model.mtrlMod == 0 {
                EPSSI
            } else {
                model.epsrgate * EPS0
            },
            oxide_ratio: model.coxe / p.cdep0,
        }
    }
}

/// Bias-independent transport coefficients of the same prepared occurrence.
/// Keep the original operation order when binding them; the shared scalar and
/// differential value laws consume the same coefficients.
pub(super) struct TransportParameters {
    body_factor: f64,
    body_offset: f64,
    bulk_width: f64,
    bulk_correction: f64,
    resistance_width: f64,
    field_scale: f64,
    centroid_scale: f64,
    centroid_exponent: f64,
    centroid_numerator: f64,
    oxide_numerator: f64,
    inverse_length: f64,
    overshoot_scale: f64,
    overshoot_ratio: f64,
    rout_scale: f64,
    clm_scale: f64,
    dits_scale: f64,
    dits_inverse: f64,
    scbe_scale: f64,
    impact_scale: f64,
    velocity_scale: f64,
    gate_thermal_scale: f64,
    gate_width_scale: f64,
}

impl TransportParameters {
    #[expect(
        clippy::suboptimal_flops,
        reason = "Prepared body offset and DITS coefficient retain the existing binary64 binding order used by the independently qualified transport law."
    )]
    pub(super) fn new(
        model: &Model,
        here: &Instance,
        p: &SizeParam,
        electro: &ElectrostaticParameters,
    ) -> Self {
        let leff = p.leff;
        Self {
            body_factor: 0.5 * p.k1ox * electro.length_body,
            body_offset: here.k2ox - p.k3b * electro.narrow_width,
            bulk_width: p.b0 / (p.weff + p.b1),
            bulk_correction: -p.ags * p.a0,
            resistance_width: here.vsattemp * model.coxe,
            field_scale: 2. * here.vsattemp * leff,
            centroid_scale: 1. / (2e8 * here.toxp),
            centroid_exponent: model.bdos * 0.7,
            centroid_numerator: model.ados * 1.9e-9,
            oxide_numerator: electro.epssub * here.coxp,
            inverse_length: leff.recip(),
            overshoot_scale: p.lambda / leff,
            overshoot_ratio: leff / p.litl,
            rout_scale: p.fprout * sqrt(leff),
            clm_scale: 1. / (p.pclm * p.litl),
            dits_scale: 1. + model.pditsl * leff,
            dits_inverse: p.pdits.recip(),
            scbe_scale: p.pscbe1 * p.litl,
            impact_scale: p.alpha1.mul_add(leff, p.alpha0) / leff,
            velocity_scale: 1. / (p.vtl * p.tfactor),
            gate_thermal_scale: p.xrcrg2 * model.vtm,
            gate_width_scale: p.xrcrg1 * here.nf,
        }
    }
}

/// Threshold and effective gate-voltage equations, in the reference orientation.
#[inline(never)]
pub(super) fn electrostatics(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &ElectrostaticParameters,
    bias: &LoadBias,
) -> SpiceResult<Electrostatics> {
    electrostatics_constitutive(model, here, size, parameters, bias.vbs, bias.vgs, bias.vds)
}

/// Exact electrostatics for both ordinary reference loading and physical jets.
/// Instance fields record only the primal operating point, never a derivative
/// or an alternate physical value path.
pub(super) fn electrostatics_constitutive<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &ElectrostaticParameters,
    vbs: S,
    vgs: S,
    vds: S,
) -> SpiceResult<Electrostatics<S>> {
    let [
        oriented_drain_voltage,
        oriented_gate_voltage,
        oriented_body_voltage,
        vgd,
    ] = orient_bias(here, vbs, &vgs, vds);
    let body =
        BodyElectrostatics::new(&oriented_body_voltage, here, size, parameters.depth_factor)?;
    let threshold = ThresholdSlope::evaluate(
        model,
        here,
        size,
        parameters,
        &body,
        &oriented_drain_voltage,
    )?
    .pocket_shifts(model, size, &oriented_drain_voltage)?;
    let BodyElectrostatics {
        effective_body_voltage,
        surface_potential_value,
        surface_root,
        depletion_depth,
        effective_body_partial,
        surface_body_partial,
        surface_root_body_partial,
        depth_body_partial,
    } = body;
    let thermal_voltage = model.vtm;
    let nominal_thermal_voltage = model.vtm0;
    here.von = threshold.threshold_voltage.primal();
    let [source_gate, drain_gate] = gate_depletion(model, here, size, parameters, vgs, vgd)?;
    let (effective_gate_voltage, effective_gate_partial) = if here.mode > 0 {
        (source_gate.clone(), here.dvgs_eff_dvg)
    } else {
        (drain_gate.clone(), here.dvgd_eff_dvg)
    };
    let OverdriveState {
        gate_overdrive,
        effective_overdrive_voltage,
        partials:
            [
                overdrive_gate_partial,
                overdrive_drain_partial,
                overdrive_body_partial,
            ],
    } = threshold.overdrive(
        here,
        size,
        parameters,
        &effective_gate_voltage,
        effective_gate_partial,
        thermal_voltage,
    )?;
    let ThresholdSlope {
        threshold_voltage,
        threshold_drain_partial,
        threshold_body_partial,
        n,
        slope_drain_partial,
        slope_body_partial,
    } = threshold;
    Ok(Electrostatics {
        surface_potential_value,
        oriented_body_voltage,
        effective_body_voltage,
        oriented_drain_voltage,
        oriented_gate_voltage,
        effective_gate_voltage,
        vgs_eff_raw: source_gate,
        vgd_eff_raw: drain_gate,
        gate_overdrive,
        effective_overdrive_voltage,
        threshold_voltage,
        thermal_voltage,
        nominal_thermal_voltage,
        depletion_depth,
        surface_body_partial,
        effective_body_partial,
        effective_gate_partial,
        overdrive_body_partial,
        overdrive_drain_partial,
        overdrive_gate_partial,
        threshold_body_partial,
        threshold_drain_partial,
        depth_body_partial,
        slope_body_partial,
        slope_drain_partial,
        surface_root_body_partial,
        epsrox: parameters.epsrox,
        epssub: parameters.epssub,
        n,
        surface_root,
        toxe: parameters.toxe,
    })
}

/// Preserve both physical gate voltages while orienting the intrinsic channel.
fn orient_bias<S: Constitutive>(here: &mut Instance, vbs: S, vgs: &S, vds: S) -> [S; 4] {
    let vbd = vbs.clone().add(&vds.clone().scale(-1.));
    let vgd = vgs.clone().add(&vds.clone().scale(-1.));
    if vds.compare(0.) == Some(Ordering::Less) {
        here.mode = -1;
        [vds.scale(-1.), vgd.clone(), vbd, vgd]
    } else {
        here.mode = 1;
        [vds, vgs.clone(), vbs, vgd]
    }
}

/// Effective body coordinate, depletion geometry and reference partials.
struct BodyElectrostatics<S> {
    effective_body_voltage: S,
    surface_potential_value: S,
    surface_root: S,
    depletion_depth: S,
    effective_body_partial: f64,
    surface_body_partial: f64,
    surface_root_body_partial: f64,
    depth_body_partial: f64,
}

impl<S: Constitutive> BodyElectrostatics<S> {
    fn new(
        oriented_body_voltage: &S,
        here: &Instance,
        size: &SizeParam,
        depth_factor: f64,
    ) -> SpiceResult<Self> {
        let (effective_body_voltage, body_partial) =
            bsim4_body_limit(oriented_body_voltage, here.vbsc, size.phi)?;
        let effective_body_partial = body_partial.primal();
        let surface = surface_potential(&effective_body_voltage, size.phi)?;
        let surface_potential_value = surface.potential;
        let surface_root = surface.root;
        let surface_body_partial = surface.potential_partial.primal();
        let surface_root_body_partial = surface.root_partial.primal();
        let depletion_depth = surface_root.clone().scale(depth_factor);
        let depth_body_partial = depth_factor * surface_root_body_partial;
        Ok(Self {
            effective_body_voltage,
            surface_potential_value,
            surface_root,
            depletion_depth,
            effective_body_partial,
            surface_body_partial,
            surface_root_body_partial,
            depth_body_partial,
        })
    }
}

/// Short/narrow-channel threshold and subthreshold slope in the two
/// independent reference Newton coordinates.
struct ThresholdSlope<S> {
    threshold_voltage: S,
    threshold_drain_partial: f64,
    threshold_body_partial: f64,
    n: S,
    slope_drain_partial: f64,
    slope_body_partial: f64,
}

impl<S: Constitutive> ThresholdSlope<S> {
    fn evaluate(
        model: &Model,
        here: &mut Instance,
        size: &SizeParam,
        parameters: &ElectrostaticParameters,
        body: &BodyElectrostatics<S>,
        oriented_drain_voltage: &S,
    ) -> SpiceResult<Self> {
        let BodyElectrostatics {
            effective_body_voltage,
            depletion_depth,
            surface_root,
            surface_root_body_partial,
            depth_body_partial,
            ..
        } = body;
        let (surface_root_body_partial, depth_body_partial) =
            (*surface_root_body_partial, *depth_body_partial);
        let thermal_voltage = model.vtm;
        let depletion_root = depletion_depth.clone().sqrt()?;
        let short = branch_call!(
            effective_body_voltage,
            channel_rolloff(
                effective_body_voltage,
                depletion_depth,
                &depletion_root,
                size.dvt2,
                model.factor1,
                parameters.rolloff_short,
            )
        )?;
        let narrow = branch_call!(
            effective_body_voltage,
            channel_rolloff(
                effective_body_voltage,
                depletion_depth,
                &depletion_root,
                size.dvt2w,
                model.factor1,
                parameters.rolloff_narrow,
            )
        )?;
        let body_depth = [[0., 1.], [0., depth_body_partial]];
        let short_slopes = short.project(&body_depth);
        let narrow_slopes = narrow.project(&body_depth);
        let short_channel_factor = short.value;
        here.thetavth = size.dvt0 * short_channel_factor.primal();
        let threshold = parameters.threshold.evaluate(
            effective_body_voltage,
            oriented_drain_voltage,
            surface_root,
            &short_channel_factor,
            &narrow.value,
        )?;
        let [threshold_drain_partial, threshold_body_partial] = threshold.project(&[
            [0., 1.],
            [1., 0.],
            [0., surface_root_body_partial],
            short_slopes,
            narrow_slopes,
        ]);
        let threshold_voltage = threshold.value;
        here.nstar = thermal_voltage / MODEL_CHARGE
            * (model.coxe + parameters.epssub / depletion_depth.primal() + size.cit);
        let slope = parameters.slope.evaluate(
            effective_body_voltage,
            oriented_drain_voltage,
            depletion_depth,
            &short_channel_factor,
        )?;
        let [slope_drain_partial, slope_body_partial] =
            slope.project(&[[0., 1.], [1., 0.], [0., depth_body_partial], short_slopes]);
        let n = slope.value;
        Ok(Self {
            threshold_voltage,
            threshold_drain_partial,
            threshold_body_partial,
            n,
            slope_drain_partial,
            slope_body_partial,
        })
    }

    #[expect(
        clippy::suboptimal_flops,
        reason = "The pocket-shift Newton partials retain the established two-product reduction and subtraction; the cancellation-sensitive quotient laws were qualified separately in the BSIM rounding audit."
    )]
    fn pocket_shifts(
        self,
        model: &Model,
        size: &SizeParam,
        oriented_drain_voltage: &S,
    ) -> SpiceResult<Self> {
        let Self {
            mut threshold_voltage,
            mut threshold_drain_partial,
            mut threshold_body_partial,
            n,
            slope_drain_partial,
            slope_body_partial,
        } = self;
        let channel_length = size.leff;
        let thermal_voltage = model.vtm;
        let nominal_thermal_voltage = model.vtm0;
        if size.dvtp0 > 0. {
            let exponent = oriented_drain_voltage.clone().scale(-size.dvtp1);
            let (factor, factor_partial) =
                if exponent.compare(-EXP_THRESHOLD) == Some(Ordering::Less) {
                    (exponent.constant(MIN_EXP), 0.)
                } else {
                    let value = exponent.exp();
                    let partial = -size.dvtp1 * value.primal();
                    (value, partial)
                };
            let length_ratio = factor.offset(1.).scale(size.dvtp0 / channel_length);
            let thermal = if model.tempMod < 2 {
                thermal_voltage
            } else {
                nominal_thermal_voltage
            };
            let shift = length_ratio.clone().ln_1p()?.scale(-thermal);
            let shift_partial = -thermal * size.dvtp0 * factor_partial
                / (channel_length * (1. + length_ratio.primal()));
            threshold_drain_partial -=
                slope_drain_partial * shift.primal() + n.primal() * shift_partial;
            threshold_body_partial -= shift.primal() * slope_body_partial;
            threshold_voltage = threshold_voltage.add(&n.clone().multiply(&shift).scale(-1.));
        }
        if size.dvtp4 != 0. && size.dvtp2factor != 0. {
            let (factor, partial) = branch_call!(
                oriented_drain_voltage,
                limited_exponential(oriented_drain_voltage.clone().scale(2. * size.dvtp4))
            );
            let den = factor.clone().offset(1.);
            let shift = factor.offset(-1.).divide(&den)?.scale(size.dvtp2factor);
            threshold_drain_partial -=
                size.dvtp2factor * size.dvtp4 * 4. * partial.primal() / den.primal().powi(2);
            threshold_voltage = threshold_voltage.add(&shift.scale(-1.));
        }
        Ok(Self {
            threshold_voltage,
            threshold_drain_partial,
            threshold_body_partial,
            n,
            slope_drain_partial,
            slope_body_partial,
        })
    }
}

/// Effective gate overdrive and its conventional Newton-coordinate derivatives.
struct OverdriveState<S> {
    gate_overdrive: S,
    effective_overdrive_voltage: S,
    partials: [f64; 3],
}

impl<S: Constitutive> ThresholdSlope<S> {
    fn overdrive(
        &self,
        here: &mut Instance,
        size: &SizeParam,
        parameters: &ElectrostaticParameters,
        effective_gate_voltage: &S,
        effective_gate_partial: f64,
        thermal_voltage: f64,
    ) -> SpiceResult<OverdriveState<S>> {
        let gate_overdrive = effective_gate_voltage
            .clone()
            .add(&self.threshold_voltage.clone().scale(-1.));
        let (effective_overdrive_voltage, voltage_partial, factor_partial) = branch_call!(
            gate_overdrive,
            effective_overdrive(
                &gate_overdrive,
                &self.n,
                thermal_voltage,
                size.mstar,
                size.voffcbn,
                parameters.oxide_ratio,
            )
        )?;
        here.Vgsteff = effective_overdrive_voltage.primal();
        let gate = voltage_partial.primal() * effective_gate_partial;
        let drain = factor_partial.primal().mul_add(
            self.slope_drain_partial,
            -voltage_partial.primal() * self.threshold_drain_partial,
        );
        let body = factor_partial.primal().mul_add(
            self.slope_body_partial,
            -voltage_partial.primal() * self.threshold_body_partial,
        );
        Ok(OverdriveState {
            gate_overdrive,
            effective_overdrive_voltage,
            partials: [gate, drain, body],
        })
    }
}

fn gate_depletion<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &ElectrostaticParameters,
    vgs: S,
    vgd: S,
) -> SpiceResult<[S; 2]> {
    let poly = |voltage: S| {
        branch_call!(
            voltage,
            poly_depletion(
                voltage,
                parameters.poly_threshold,
                size.ngate,
                parameters.poly_permittivity,
                model.coxe,
                CHARGE
            )
        )
    };
    let (source_gate, source_slope) = poly(vgs)?;
    let (drain_gate, drain_slope) = poly(vgd)?;
    here.vgs_eff = source_gate.primal();
    here.vgd_eff = drain_gate.primal();
    here.dvgs_eff_dvg = source_slope.primal();
    here.dvgd_eff_dvg = drain_slope.primal();
    Ok([source_gate, drain_gate])
}

/// Mobility degradation, before the rational denominator continuation.
/// The local coordinates are effective gate overdrive, threshold, and body
/// potential. Reference load partials use these coordinates, whereas physical
/// Taylor arithmetic differentiates the same value law through terminal bias.
#[expect(
    clippy::suboptimal_flops,
    reason = "Preserve the audited field and Coulomb derivative product sums and their rounding; the portable non-fused paths avoid unneeded software FMA."
)]
fn mobility_degradation<S: Constitutive>(
    model: &Model,
    here: &Instance,
    p: &SizeParam,
    electro: &Electrostatics<S>,
) -> SpiceResult<(S, [f64; 3])> {
    let v = &electro.effective_overdrive_voltage;
    let threshold = &electro.threshold_voltage;
    let body = &electro.effective_body_voltage;
    let tox = electro.toxe;
    let material_shift = if model.mtrlMod != 0 && model.mtrlCompatMod == 0 {
        2. * f64::from(model.r#type) * (model.phig - model.easub - 0.5 * model.Eg0 + 0.45)
    } else {
        0.
    };
    let ua = p.ua;
    let ub = p.ub;
    let uc = p.uc;
    let ud = p.ud;
    if model.mobMod == 3 || !(0..=6).contains(&model.mobMod) {
        return mobility_family_three(here, p, electro);
    }
    let fixed_threshold = model.mobMod >= 4;
    let family = if fixed_threshold {
        model.mobMod - 4
    } else {
        model.mobMod
    };
    // UD is a prepared model coefficient. An absent scattering term has
    // neither a value nor derivatives, independently of terminal bias.
    let (coulomb, coulomb_gate, coulomb_threshold_partial) = if ud == 0. {
        (v.constant(0.), 0., 0.)
    } else {
        let coulomb_threshold = if fixed_threshold {
            v.constant(here.vtfbphi1)
        } else {
            threshold.clone()
        };
        let softened = coulomb_threshold
            .clone()
            .multiply(&coulomb_threshold)
            .offset(0.0001)
            .sqrt()?;
        let screening = v.clone().add(&softened.clone().scale(2.));
        let scaled_threshold = coulomb_threshold.clone().scale(tox).divide(&screening)?;
        let coulomb = scaled_threshold
            .clone()
            .multiply(&scaled_threshold)
            .scale(ud);
        let coulomb_gate = -2. * coulomb.primal() / screening.primal();
        let coulomb_threshold_partial = if fixed_threshold {
            0.
        } else {
            let threshold = coulomb_threshold.primal();
            let ratio = tox / screening.primal();
            2. * (ud * ratio * ratio * threshold + coulomb_gate * threshold / softened.primal())
        };
        (coulomb, coulomb_gate, coulomb_threshold_partial)
    };
    let (field_term, gate_partial, threshold_partial, body_partial) = if family == 2 {
        let field = v.clone().offset(here.vtfbphi1).scale(tox.recip());
        let power = field.clone().ln()?.scale(p.eu).exp();
        let coefficient = body.clone().scale(uc).offset(ua);
        let gate_partial = coefficient.primal() * power.primal() * p.eu / field.primal() / tox;
        let body_partial = power.primal() * uc;
        (power.multiply(&coefficient), gate_partial, 0., body_partial)
    } else {
        let field = if fixed_threshold {
            v.clone().offset(here.vtfbphi1 - material_shift)
        } else {
            v.clone()
                .add(&threshold.clone().scale(2.))
                .offset(-material_shift)
        }
        .scale(tox.recip());
        let (term, gate, bulk) = if family == 0 {
            let coefficient = body.clone().scale(uc).offset(ua);
            let slope = (coefficient.primal() + 2. * ub * field.primal()) / tox;
            let bulk = uc * field.primal();
            let term = field.clone().multiply(&field.scale(ub).add(&coefficient));
            (term, slope, bulk)
        } else {
            let coefficient = body.clone().scale(uc).offset(1.);
            let field_term = field.clone().multiply(&field.clone().scale(ub).offset(ua));
            let slope = (ua + 2. * ub * field.primal()) * coefficient.primal() / tox;
            let bulk = uc * field_term.primal();
            (field_term.multiply(&coefficient), slope, bulk)
        };
        (
            term,
            gate,
            if fixed_threshold { 0. } else { 2. * gate },
            bulk,
        )
    };
    Ok((
        field_term.add(&coulomb),
        [
            gate_partial + coulomb_gate,
            threshold_partial + coulomb_threshold_partial,
            body_partial,
        ],
    ))
}

fn mobility_family_three<S: Constitutive>(
    here: &Instance,
    p: &SizeParam,
    electro: &Electrostatics<S>,
) -> SpiceResult<(S, [f64; 3])> {
    let v = &electro.effective_overdrive_voltage;
    let body = &electro.effective_body_voltage;
    let tox = electro.toxe;
    let (ua, uc, ud) = (p.ua, p.uc, p.ud);
    let field_scale = 1e-8 / tox / 6.;
    let field = v.clone().offset(here.vtfbphi1).scale(field_scale);
    let power = field.clone().ln()?.scale(p.eu).exp();
    let coefficient = body.clone().scale(uc).offset(ua);
    let (scattering, scattering_gate) = if ud == 0. {
        (v.constant(0.), 0.)
    } else {
        let denominator = v.clone().scale(0.5 / p.VgsteffVth).offset(0.5);
        let scattering = denominator.clone().ln()?.scale(-p.ucs).exp().scale(ud);
        let derivative = -0.5 * p.ucs * scattering.primal() / denominator.primal() / p.VgsteffVth;
        (scattering, derivative)
    };
    let gate = coefficient.primal() * power.primal() * p.eu * field_scale / field.primal()
        + scattering_gate;
    let bulk = power.primal() * uc;
    Ok((
        power.multiply(&coefficient).add(&scattering),
        [gate, 0., bulk],
    ))
}

/// Channel mobility, saturation, current, substrate current and series resistances.
#[inline(never)]
pub(super) fn transport(
    model: &Model,
    here: &mut Instance,
    size: &SizeParam,
    parameters: &TransportParameters,
    bias: &LoadBias,
    electrostatics: &Electrostatics,
) -> SpiceResult<Transport> {
    transport_constitutive(
        model,
        here,
        size,
        parameters,
        [bias.vbs, bias.vgs, bias.vds, bias.vdes, bias.vses],
        electrostatics,
    )
}

/// Convert reference partials in (effective overdrive, oriented drain,
/// effective body) to normalized terminal partials. This is separate from
/// the exact physical derivatives already present in the generic value.
fn terminal_partials<S>(partials: [f64; 3], electro: &Electrostatics<S>) -> [f64; 3] {
    let [gate, drain, body] = partials;
    [
        gate * electro.overdrive_gate_partial,
        gate.mul_add(electro.overdrive_drain_partial, drain),
        gate.mul_add(electro.overdrive_body_partial, body) * electro.effective_body_partial,
    ]
}

fn external_conductance<S: Constitutive>(
    p: &SizeParam,
    gate: S,
    body: S,
    minimum: f64,
    resistance: f64,
    conductance: f64,
) -> SpiceResult<Local<S, 2>> {
    let gate = Local::new(gate, [1., 0.]);
    let body = Local::new(body, [0., 1.]);
    let (effective, _) = branch_call!(gate, smooth_positive(gate.offset(-p.vfbsd), 2.5e-5))?;
    let argument = effective
        .scale(p.prwg)
        .offset(1.)
        .scaled_reciprocal(1.)?
        .add(&body.scale(-p.prwb));
    let (positive, _) = branch_call!(argument, smooth_positive(argument, 0.0025))?;
    let r = positive.scale(resistance).offset(minimum);
    r.scale(conductance)
        .offset(1.)
        .scaled_reciprocal(conductance)
}

/// Reference and physical transport share the complete value sequence.
/// The stack-only local tangent tracks the three conventional Newton
/// coordinates even when the value is a differential time series.
pub(super) fn transport_constitutive<S: Constitutive>(
    model: &Model,
    here: &mut Instance,
    p: &SizeParam,
    parameters: &TransportParameters,
    bias: [S; 5],
    electro: &Electrostatics<S>,
) -> SpiceResult<Transport<S>> {
    let laws = TransportLaws::new(model, p, parameters, electro);
    let geometry = laws.geometry(here)?;
    let (saturation, mobility) = laws.saturation(here, &geometry)?;
    let ChannelGeometry {
        width,
        rds,
        bulk,
        bulk_cv,
    } = geometry;
    let (conduction, idl) = laws.conduction(here, &bulk, &rds, &saturation, &width, mobility)?;
    let ChannelConduction {
        oxide,
        oxide_width,
        beta,
        gche,
    } = conduction;
    let (ids, substrate, effective) = laws.output_currents(here, &bulk, &rds, saturation, idl)?;
    let current = laws.limited_current(here, &ids, &effective, &oxide_width)?;
    here.IdovVds = ids.primal().max(model.idovvdsc);
    let gate_conductance = laws.gate_conductance(here, &beta, &ids)?;
    let (source_conductance, drain_conductance) = laws.external_series(here, bias)?;
    let result = Transport {
        charge_bulk_body_partial: bulk_cv.partials[2],
        effective_drain_gate_partial: effective.partials[0],
        effective_drain_drain_partial: effective.partials[1],
        effective_drain_body_partial: effective.partials[2],
        charge_bulk_factor: bulk_cv.value,
        effective_oxide_capacitance: oxide.value,
        intrinsic_resistance: rds.value,
        effective_drain_voltage: effective.value,
        beta: beta.value,
        unscaled_drain_current: current.value,
        gche: gche.value,
        substrate_current: substrate.value,
        gate_conductance,
        source_conductance,
        drain_conductance,
    };
    here.csub = result.substrate_current.primal();
    here.gcrg = result.gate_conductance.primal();
    here.gstot = result.source_conductance.primal();
    here.gdtot = result.drain_conductance.primal();
    Ok(result)
}

/// Bias-dependent geometry and bulk charge factors.
struct ChannelGeometry<S> {
    width: Local<S, 3>,
    rds: Local<S, 3>,
    bulk: Local<S, 3>,
    bulk_cv: Local<S, 3>,
}

/// Saturation and channel-length modulation coordinates, before current
/// modulation. Retains the same independent Newton derivatives.
struct SaturationState<S> {
    drive: Local<S, 3>,
    field: Local<S, 3>,
    saturation: Local<S, 3>,
    effective: Local<S, 3>,
    excess: Local<S, 3>,
    vasat: Local<S, 3>,
}

struct ChannelConduction<S> {
    oxide: Local<S, 3>,
    oxide_width: Local<S, 3>,
    beta: Local<S, 3>,
    gche: Local<S, 3>,
}

/// Immutable model coefficients and reference Newton coordinates, shared
/// by the transport stages for a single constitutive evaluation.
struct TransportLaws<'a, S> {
    model: &'a Model,
    p: &'a SizeParam,
    parameters: &'a TransportParameters,
    electro: &'a Electrostatics<S>,
    gate: Local<S, 3>,
    drain: Local<S, 3>,
    body: Local<S, 3>,
}

impl<'a, S: Constitutive> TransportLaws<'a, S> {
    fn new(
        model: &'a Model,
        p: &'a SizeParam,
        parameters: &'a TransportParameters,
        electro: &'a Electrostatics<S>,
    ) -> Self {
        Self {
            model,
            p,
            parameters,
            electro,
            gate: Local::new(electro.effective_overdrive_voltage.clone(), [1., 0., 0.]),
            drain: Local::new(electro.oriented_drain_voltage.clone(), [0., 1., 0.]),
            body: Local::new(electro.effective_body_voltage.clone(), [0., 0., 1.]),
        }
    }

    #[expect(
        clippy::float_cmp,
        reason = "The charge/current body coefficient equality selects exactly shared continuation, including signed-zero equality; a tolerance would merge distinct model coefficients."
    )]
    fn geometry(&self, here: &mut Instance) -> SpiceResult<ChannelGeometry<S>> {
        let Self {
            model,
            p,
            parameters,
            electro,
            gate,
            body,
            ..
        } = self;
        let leff = p.leff;
        let c = |x| Local::new(electro.effective_overdrive_voltage.constant(x), [0.; 3]);
        let root = Local::new(
            electro.surface_root.clone(),
            [0., 0., electro.surface_root_body_partial],
        );
        let depth = Local::new(
            electro.depletion_depth.clone(),
            [0., 0., electro.depth_body_partial],
        );
        let root_shift = root.clone().offset(-p.sqrtPhi);
        let width_argument = gate
            .clone()
            .scale(p.dwg)
            .add(&root_shift.clone().scale(p.dwb))
            .scale(-2.)
            .offset(p.weff);
        let (width, _) = branch_call!(
            width_argument,
            rational_floor(width_argument, 2e-8, 0., 1e8)
        )?;
        let rds = if model.rdsMod == 1 {
            c(0.)
        } else {
            let argument = gate
                .clone()
                .scale(p.prwg)
                .offset(1.)
                .scaled_reciprocal(1.)?
                .add(&root_shift.scale(p.prwb));
            let (positive, _) = branch_call!(argument, smooth_positive(argument, 0.0025))?;
            let r = positive.scale(p.rds0).offset(p.rdswmin);
            here.grdsw = if r.primal() > 0. {
                here.nf / r.primal()
            } else {
                0.
            };
            r
        };
        let body_effect = root
            .scaled_reciprocal(parameters.body_factor)?
            .offset(parameters.body_offset);
        let geometry = depth
            .scale(p.xj)
            .sqrt()?
            .scale(2.)
            .offset(leff)
            .scaled_reciprocal(leff)?;
        let bulk0 = body_effect.clone().mul_add(
            &geometry.clone().scale(p.a0).offset(parameters.bulk_width),
            &c(1.),
        );
        // If the gate-dependent correction is absent, both bulk factors
        // follow the same constitutive continuation, including its guard.
        let correction = parameters.bulk_correction;
        let bulk = if correction == 0. {
            None
        } else {
            let cubic = geometry.clone().multiply(&geometry).multiply(&geometry);
            Some(
                body_effect
                    .multiply(&cubic)
                    .scale(correction)
                    .mul_add(gate, &bulk0),
            )
        };
        let (bulk0, _) = branch_call!(bulk0, rational_floor(bulk0, 0.1, 0., 20.))?;
        let bulk = match bulk {
            Some(bulk) => branch_call!(bulk, rational_floor(bulk, 0.1, 0., 20.))?.0,
            None => bulk0.clone(),
        };
        here.Abulk = bulk.primal();
        let (bulk_scale, _) = branch_call!(
            body,
            reciprocal_floor(body.clone().scale(p.keta), -0.9, 20.)
        )?;
        let bulk = bulk.multiply(&bulk_scale);
        let bulk_cv = if p.ketac == p.keta {
            bulk0.multiply(&bulk_scale)
        } else {
            let (factor, _) = branch_call!(
                body,
                reciprocal_floor(body.clone().scale(p.ketac), -0.9, 20.)
            )?;
            bulk0.multiply(&factor)
        };

        Ok(ChannelGeometry {
            width,
            rds,
            bulk,
            bulk_cv,
        })
    }

    #[expect(
        clippy::float_cmp,
        reason = "The reference Newton stamp discards the overshoot derivative only when its correction rounds exactly to unity, not within a tolerance."
    )]
    fn saturation(
        &self,
        here: &mut Instance,
        geometry: &ChannelGeometry<S>,
    ) -> SpiceResult<(SaturationState<S>, Local<S, 3>)> {
        let Self {
            model,
            p,
            parameters,
            electro,
            gate,
            drain,
            ..
        } = self;
        let ChannelGeometry {
            width, rds, bulk, ..
        } = geometry;
        let vtm = electro.thermal_voltage;
        let c = |x| Local::new(electro.effective_overdrive_voltage.constant(x), [0.; 3]);
        let (degradation, [dg, dt, db]) = mobility_degradation(model, here, p, electro)?;
        let raw = Local::new(
            degradation,
            [
                dg,
                dt * electro.threshold_drain_partial,
                dt.mul_add(electro.threshold_body_partial, db),
            ],
        );
        let (denominator, _) = branch_call!(raw, rational_floor(raw, -0.8, 1., 10.))?;
        let mobility = denominator.scaled_reciprocal(here.u0temp)?;
        here.ueff = mobility.primal();
        let resistance_product = width
            .clone()
            .scale(parameters.resistance_width)
            .multiply(rds);
        let mut field = mobility.scaled_reciprocal(parameters.field_scale)?;
        here.EsatL = field.primal();
        let drive = gate.clone().offset(2. * vtm);
        let (shape, _) = saturation_shape(gate, p.a1, p.a2)?;
        let saturation = saturation_voltage(
            &drive.value,
            &bulk.value,
            &field.value,
            &resistance_product.value,
            &shape.value,
        )?
        .into_local([&drive, bulk, &field, &resistance_product, &shape]);
        here.vdsat = saturation.primal();
        let (effective, excess) = branch_call!(
            saturation,
            smooth_local_drain(saturation.clone(), drain.clone(), p.delta)
        )?
        .effective_and_excess()?;
        here.Vdseff = effective.primal();

        if model.lambdaGiven && model.lambda > 0. {
            let correction = mobility.scaled_reciprocal(parameters.overshoot_scale)?;
            let ratio = excess
                .clone()
                .scale(parameters.overshoot_ratio)
                .divide(&field)?;
            let square = ratio.offset(1.);
            let square = square.clone().multiply(&square);
            let overshoot = c(1.).add(&square.offset(1.).scaled_reciprocal(-2.)?);
            let mut factor = correction.mul_add(&overshoot, &c(1.));
            // Reference Newton stamp discards the slope when the correction
            // rounds to unity; the physical value germ retains it.
            if factor.primal() == 1. {
                factor.partials = [0.; 3];
            }
            field = field.multiply(&factor);
            here.EsatL = field.primal();
        }
        let vasat = saturation_early_voltage(
            &gate.value,
            &bulk.value,
            &saturation.value,
            &field.value,
            &resistance_product.value,
            &shape.value,
            vtm,
        )?
        .into_local([gate, bulk, &saturation, &field, &resistance_product, &shape]);
        Ok((
            SaturationState {
                drive,
                field,
                saturation,
                effective,
                excess,
                vasat,
            },
            mobility,
        ))
    }

    fn conduction(
        &self,
        here: &mut Instance,
        bulk: &Local<S, 3>,
        rds: &Local<S, 3>,
        saturation: &SaturationState<S>,
        width: &Local<S, 3>,
        mobility: Local<S, 3>,
    ) -> SpiceResult<(ChannelConduction<S>, Local<S, 3>)> {
        let Self {
            parameters,
            electro,
            gate,
            ..
        } = self;
        let SaturationState {
            drive,
            field,
            effective,
            ..
        } = saturation;
        let vtm = electro.thermal_voltage;
        let epssub = electro.epssub;
        let centroid_argument = gate
            .clone()
            .offset(here.vtfbphi2)
            .scale(parameters.centroid_scale);
        let centroid_power = centroid_argument
            .ln()?
            .scale(parameters.centroid_exponent)
            .exp();
        let centroid = centroid_power
            .offset(1.)
            .scaled_reciprocal(parameters.centroid_numerator)?;
        let oxide = centroid
            .scale(here.coxp)
            .offset(epssub)
            .scaled_reciprocal(parameters.oxide_numerator)?;
        here.Coxeff = oxide.primal();
        let oxide_width = oxide
            .clone()
            .multiply(width)
            .scale(parameters.inverse_length);
        let beta = mobility.multiply(&oxide_width);
        here.AbovVgst2Vtm = bulk.primal() / drive.primal();
        let gche = channel_conductance(
            &gate.value,
            &bulk.value,
            &effective.value,
            &field.value,
            &beta.value,
            vtm,
        )?
        .into_local([gate, bulk, effective, field, &beta]);
        let idl = series_conductance(&gche.value, &rds.value)?.into_local([&gche, rds]);
        Ok((
            ChannelConduction {
                oxide,
                oxide_width,
                beta,
                gche,
            },
            idl,
        ))
    }

    fn output_currents(
        &self,
        here: &mut Instance,
        bulk: &Local<S, 3>,
        rds: &Local<S, 3>,
        state: SaturationState<S>,
        idl: Local<S, 3>,
    ) -> SpiceResult<(Local<S, 3>, Local<S, 3>, Local<S, 3>)> {
        let Self {
            p,
            parameters,
            electro,
            gate,
            drain,
            body,
            ..
        } = self;
        let SaturationState {
            drive,
            field,
            saturation,
            effective,
            excess,
            vasat,
        } = state;
        let leff = p.leff;
        let c = |x| Local::new(electro.effective_overdrive_voltage.constant(x), [0.; 3]);
        let fp = if p.fprout <= 0. {
            c(1.)
        } else {
            drive
                .scaled_reciprocal(parameters.rout_scale)?
                .offset(1.)
                .scaled_reciprocal(1.)?
        };
        let pvag_argument = gate.clone().scale(p.pvag).divide(&field)?;
        let (pvag, _) = branch_call!(pvag_argument, rational_floor(pvag_argument, -0.9, 1., 20.))?;
        let (cclm, vaclm) = if p.pclm > MIN_EXP && excess.compare(1e-10) == Some(Ordering::Greater)
        {
            let length = saturation.clone().scale(leff).divide(&field)?.offset(leff);
            let resistance_factor = rds.clone().mul_add(&idl, &c(1.));
            let cclm = fp
                .clone()
                .multiply(&pvag)
                .multiply(&resistance_factor)
                .multiply(&length)
                .scale(parameters.clm_scale);
            let vaclm = cclm.clone().multiply(&excess);
            (cclm, vaclm)
        } else {
            (c(MAX_EXP), c(MAX_EXP))
        };
        let vadibl = if p.thetaRout > MIN_EXP {
            dibl_early_voltage(
                &drive.value,
                &bulk.value,
                &saturation.value,
                &body.value,
                p.thetaRout,
                p.pdiblb,
            )?
            .into_local([&drive, bulk, &saturation, body])
            .multiply(&pvag)
        } else {
            c(MAX_EXP)
        };
        let vadits = if p.pdits > MIN_EXP {
            let argument = drain.clone().scale(p.pditsd);
            let exponential = if argument.compare(EXP_THRESHOLD) == Some(Ordering::Greater) {
                c(MAX_EXP)
            } else {
                argument.exp()
            };
            exponential
                .scale(parameters.dits_scale)
                .offset(1.)
                .scale(parameters.dits_inverse)
                .multiply(&fp)
        } else {
            c(MAX_EXP)
        };
        let (vascbe, _) = substrate_early_voltage(
            &excess,
            leff,
            parameters.scbe_scale,
            p.pscbe2,
            p.pscbe2 > 0. && p.pscbe1 >= 0.,
        )?;
        let idsa = idl
            .multiply(&excess.clone().divide(&vadibl)?.offset(1.))
            .multiply(&excess.clone().divide(&vadits)?.offset(1.));
        let length_modulation = vaclm.divide(&vasat)?.ln_1p()?.divide(&cclm)?.offset(1.);
        let idsa = idsa.multiply(&length_modulation);
        let (impact, _) = impact_ionization(&excess, parameters.impact_scale, p.beta0)?;
        let substrate = impact.multiply(&idsa.clone().multiply(&effective));
        [here.gbgs, here.gbds, here.gbbs] = terminal_partials(substrate.partials, electro);
        let ids = idsa.multiply(&excess.divide(&vascbe)?.offset(1.));
        Ok((ids, substrate, effective))
    }

    fn limited_current(
        &self,
        here: &mut Instance,
        ids: &Local<S, 3>,
        effective: &Local<S, 3>,
        oxide_width: &Local<S, 3>,
    ) -> SpiceResult<Local<S, 3>> {
        let Self {
            model,
            parameters,
            electro,
            gate,
            ..
        } = self;
        let c = |x| Local::new(electro.effective_overdrive_voltage.constant(x), [0.; 3]);
        let current = ids.clone().multiply(effective);
        let mut current = Local::new(current.value, terminal_partials(current.partials, electro));
        if model.vtlGiven && model.vtl > 0. {
            // Use the reference stamp's velocity derivative convention while
            // differentiating the actual velocity law in the physical germ.
            let inverse = oxide_width
                .scaled_reciprocal(parameters.inverse_length)?
                .divide(gate)?;
            let velocity = current.value.clone().multiply(&inverse.value);
            let [gm, gd, gb] = current.partials;
            let t11 = inverse.primal();
            let t10 = -t11 / gate.primal() * current.primal();
            let velocity = Local::new(
                velocity,
                [
                    t10.mul_add(electro.overdrive_gate_partial, gm * t11),
                    t10.mul_add(electro.overdrive_drain_partial, gd * t11),
                    t10.mul_add(electro.overdrive_body_partial, gb * t11),
                ],
            );
            let ratio = velocity.scale(parameters.velocity_scale);
            let factor = if ratio.compare(0.) == Some(Ordering::Greater) {
                let exponent = f64::from(2 * MM);
                ratio
                    .ln()?
                    .scale(exponent)
                    .exp()
                    .offset(1.)
                    .ln()?
                    .scale(-1. / exponent)
                    .exp()
            } else {
                c(1.)
            };
            current = current.multiply(&factor);
        }
        [here.gm, here.gds, here.gmbs] = current.partials;
        Ok(current)
    }

    fn gate_conductance(
        &self,
        here: &mut Instance,
        beta: &Local<S, 3>,
        ids: &Local<S, 3>,
    ) -> SpiceResult<S> {
        let Self {
            parameters,
            electro,
            ..
        } = self;
        let gate_conductance = if here.rgateMod > 1 || here.trnqsMod != 0 || here.acnqsMod != 0 {
            let mut law = beta
                .clone()
                .scale(parameters.gate_thermal_scale)
                .add(ids)
                .scale(parameters.gate_width_scale);
            if here.rgateMod == 2 {
                law = law
                    .clone()
                    .scale(here.grgeltd)
                    .divide(&law.offset(here.grgeltd))?;
            }
            [here.gcrgg, here.gcrgd, here.gcrgb] = terminal_partials(law.partials, electro);
            here.gcrgs = -(here.gcrgg + here.gcrgd + here.gcrgb);
            law.value
        } else {
            electro.effective_overdrive_voltage.constant(here.gcrg)
        };
        Ok(gate_conductance)
    }

    fn external_series(
        &self,
        here: &mut Instance,
        [
            vbs,
            vgs,
            vds,
            external_drain_voltage,
            external_source_voltage,
        ]: [S; 5],
    ) -> SpiceResult<(S, S)> {
        let Self {
            model, p, electro, ..
        } = self;
        let (source_conductance, drain_conductance) = if model.rdsMod != 0 {
            let source = branch_call!(
                vgs,
                external_conductance(
                    p,
                    vgs.clone(),
                    vbs.clone(),
                    p.rswmin,
                    p.rs0,
                    here.sourceConductance,
                )
            )?;
            let drain = branch_call!(
                vgs,
                external_conductance(
                    p,
                    vgs.add(&vds.clone().scale(-1.)),
                    vbs.add(&vds.clone().scale(-1.)),
                    p.rdwmin,
                    p.rd0,
                    here.drainConductance,
                )
            )?;
            here.gstotd = 0.;
            here.gstotg = external_source_voltage.primal() * source.partials[0];
            here.gstotb = external_source_voltage.primal() * source.partials[1];
            here.gstots = -(here.gstotg + here.gstotb);
            let drop = external_drain_voltage.primal() - vds.primal();
            here.gdtots = 0.;
            here.gdtotg = drop * drain.partials[0];
            here.gdtotb = drop * drain.partials[1];
            here.gdtotd = -(here.gdtotg + here.gdtotb);
            (source.value, drain.value)
        } else {
            here.gstotd = 0.;
            here.gstotg = 0.;
            here.gstotb = 0.;
            here.gstots = 0.;
            here.gdtotd = 0.;
            here.gdtotg = 0.;
            here.gdtotb = 0.;
            here.gdtots = 0.;
            (
                electro.effective_overdrive_voltage.constant(0.),
                electro.effective_overdrive_voltage.constant(0.),
            )
        };
        Ok((source_conductance, drain_conductance))
    }
}
