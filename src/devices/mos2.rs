//! MOS level 2 (`mos2`): the Grove-Frohman analytical model on the shared
//! [`crate::devices::mos`] shell.
//!
//! C references, read as behaviour only:
//!
//! - `mos2/mos2.c` (`MOS2mPTable`), `mos2mpar.c` (`MOS2mParam`) and
//!   `mos2set.c` (`MOS2setup`): the model setters and defaults;
//! - `mos2/mos2temp.c` (`MOS2temp`): oxide capacitance (TOX defaults to
//!   1e-7 m, so KP is always derived from U0 when not given), process
//!   extraction from NSUB with the fixed intrinsic density `1.45e16 m^-3`,
//!   the depletion width coefficient `XD`, and the temperature scaling of KP,
//!   PHI, VBI, IS/JS, PB and the junction capacitances (as in `mos1temp.c`);
//! - `mos2/mos2load.c` (`MOS2load`, the `moseq2` block): the drain current
//!   with the narrow-width (DELTA) and short-channel (XJ) threshold, weak
//!   inversion (NFS), the UCRIT/UEXP mobility degradation, the Grove-Frohman
//!   saturation voltage, Baum's velocity-saturated saturation voltage (VMAX,
//!   NEFF, the quartic root search), channel-length modulation (LAMBDA, or
//!   derived from XD) and the punch-through limit, with C's derivatives; bulk
//!   junctions with the constant reverse law of `mos1load.c`;
//! - `mos2/mos2acld.c`, `mos2pzld.c`, `mos2trun.c` and `mos2noi.c`, which
//!   equal their level-1 counterparts (effective length `L - 2 LD`, drawn
//!   width `W`).
//!
//! The shell supplies series resistance, junction charges, Meyer gate charge,
//! limiting, the small-signal and pole-zero loads and the instance sweeps.
//!
//! # Deliberate divergences
//!
//! - C warns and continues where the effective length `L - 2 LD` is not
//!   positive and where a value is nonfinite or nonpositive after temperature
//!   scaling; here those are explicit errors, as is `TOX = 0` (an infinite
//!   oxide capacitance in C). UCRIT and NEFF must be positive (C takes a
//!   logarithm and a square root of them), LAMBDA, VMAX, XJ and NFS
//!   nonnegative.
//! - In weak inversion `moseq2` leaves the current, `gm` and `gmbs` of the
//!   previous evaluation in place when the saturation voltage is not positive
//!   while the gate is above the threshold (`goto doneval` without assigning
//!   them). That stale state cannot be reproduced; the port returns no
//!   current there (the case needs NFS with a negative DELTA or a
//!   nonpositive velocity-saturated `vdsat`).
//! - With `GAMMA = 0` and VMAX the velocity-saturation quartic is
//!   biquadratic and one radicand of C's root search is exactly zero; its
//!   computed sign depends on rounding (and on the C compiler's contraction),
//!   and C's `vdsat` becomes NaN at some biases. The port takes a radicand
//!   negative only by rounding as zero ([`rounded_sqrt`]).
//! - `MOS2mPTable`'s computed default of CJ (from NSUB and PB) never reaches
//!   a load, because `mos2temp.c` uses the bottom capacitance only when CJ
//!   was given; the port therefore has no CJ default either.
//! - `.disto` (`mos2dset.c`/`mos2dist.c`) is not ported. DC `.sens` replays
//!   the model records in `sens`; invalid perturbations fail explicitly rather
//!   than continuing with stale temperature fields as C does.

mod channel;
mod sens;

use crate::devices::ModelContext;
use crate::devices::ResolvedModel;
use crate::devices::mos::arithmetic::Value;
use crate::devices::mos::bulk::{BulkJunctions, BulkLaw};
use crate::devices::mos::surface::{Surface, SurfaceCard, SurfaceLaw};
use crate::devices::mos::{
    CELSIUS_TO_KELVIN, CHARGE, Common, DrainCurrent, EPSILON_0, Geometry, MosLevel, Mosfet,
    NoiseShape, Operating, aliased, p, required,
};
use crate::devices::noise::NoiseFamily;
use crate::devices::nonlinear::thermal::SiliconTemperature;
use crate::devices::schema::{
    ScalarDomain as D, ScalarParameter as P, ScalarSchema, ScalarUnit as U,
};
use crate::devices::setup::CDeviceType;
use crate::primitives::{Real, SpiceError, SpiceResult};

/// `EPSSIL` of `mos2temp.c`/`mos2load.c`: the permittivity of silicon (F/m).
const EPSILON_SI: Real = 11.7 * EPSILON_0;

/// The quartic root signs of `mos2load.c` (`sig1`, `sig2`).
const SIG1: [Real; 4] = [1.0, -1.0, 1.0, -1.0];
const SIG2: [Real; 4] = [1.0, 1.0, -1.0, -1.0];

/// The level-2 MOSFET: the shared shell around [`Level2`].
pub(super) type Mos2 = Mosfet<Level2>;

/// Model setters (`MOS2mPTable` as `MOS2mParam` accepts them). Parameters
/// whose *presence* changes C's derivations (`MOS2...Given`) have no schema
/// default; the rest carry `mos2set.c`'s defaults.
const MODEL: &[P] = &[
    p("vto", U::Volt, D::Finite, None),
    p("vt0", U::Volt, D::Finite, None),
    p("kp", U::AmperePerVoltSquared, D::Positive, None),
    p("gamma", U::SquareRootVolt, D::NonNegative, None),
    p("phi", U::Volt, D::Positive, None),
    p("lambda", U::InverseVolt, D::NonNegative, Some(0.)),
    p("rd", U::Ohm, D::NonNegative, None),
    p("rs", U::Ohm, D::NonNegative, None),
    p("cbd", U::Farad, D::NonNegative, None),
    p("cbs", U::Farad, D::NonNegative, None),
    p("is", U::Ampere, D::Positive, Some(1e-14)),
    p("pb", U::Volt, D::Positive, Some(0.8)),
    p("cgso", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("cgdo", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("cgbo", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("rsh", U::Ohm, D::NonNegative, None),
    p("cj", U::FaradPerSquareMetre, D::NonNegative, None),
    p("mj", U::Dimensionless, D::NonNegative, Some(0.5)),
    p("cjsw", U::FaradPerMetre, D::NonNegative, None),
    p("mjsw", U::Dimensionless, D::NonNegative, Some(0.33)),
    p("js", U::AmperePerSquareMetre, D::NonNegative, Some(0.)),
    p("tox", U::Metre, D::Positive, Some(1e-7)),
    p("ld", U::Metre, D::NonNegative, Some(0.)),
    p("u0", U::SquareCentimetrePerVoltSecond, D::Positive, None),
    p("uo", U::SquareCentimetrePerVoltSecond, D::Positive, None),
    p("fc", U::Dimensionless, D::NonNegative, Some(0.5)),
    p("nsub", U::PerCubicCentimetre, D::Positive, None),
    p("tpg", U::Dimensionless, D::Finite, None),
    p("nss", U::PerSquareCentimetre, D::Finite, None),
    p("delta", U::Dimensionless, D::Finite, Some(0.)),
    p("uexp", U::Dimensionless, D::Finite, Some(0.)),
    p("ucrit", U::VoltPerCentimetre, D::Positive, Some(1e4)),
    p("vmax", U::MetrePerSecond, D::NonNegative, Some(0.)),
    p("xj", U::Metre, D::NonNegative, Some(0.)),
    p("neff", U::Dimensionless, D::Positive, Some(1.)),
    p("nfs", U::PerSquareCentimetre, D::NonNegative, Some(0.)),
    p("tnom", U::Celsius, D::Temperature, None),
    // mos2noi.c; mos2set.c defaults KF = 0, AF = 1, NLEV = 2, GDSNOI = 1.
    p("kf", U::Dimensionless, D::Finite, Some(0.)),
    p("af", U::Dimensionless, D::Finite, Some(1.)),
    p("nlev", U::Dimensionless, D::Finite, Some(2.)),
    p("gdsnoi", U::Dimensionless, D::Finite, Some(1.)),
];

/// Validated level-2 model card. `None` records C's "not given".
#[derive(Debug, Clone, Copy)]
pub(super) struct Level2 {
    common: Common,
    surface: SurfaceCard,
    kp: Option<Real>,
    lambda: Real,
    tox: Real,
    u0: Option<Real>,
    delta: Real,
    uexp: Real,
    ucrit: Real,
    vmax: Real,
    xj: Real,
    neff: Real,
    nfs: Real,
}

/// Process-derived model values (`mos2temp.c`, model loop).
#[derive(Debug, Clone, Copy)]
struct Process {
    surface: Surface,
    cox: Real,
    kp: Real,
    u0: Real,

    /// C `MOS2xd` (zero without NSUB).
    xd: Real,
}

/// The level-2 channel parameters of one load (`mos2temp.c` and the start
/// of `mos2load.c`).
#[derive(Debug, Clone, Copy)]
pub(super) struct Params {
    /// Effective length `L - 2 LD` and the drawn width.
    length: Real,
    width: Real,
    /// C `Beta = tKP W m / Leff`.
    beta: Real,
    /// C `MOS2oxideCapFactor` and `unscaledOxideCap = Cox Leff W`.
    cox: Real,
    unscaled_oxide: Real,
    /// C `MOS2surfaceMobility` (cm^2/Vs): `mos2load.c` uses the model value,
    /// not the temperature-scaled `MOS2tSurfMob`.
    mobility: Real,
    /// C `MOS2xd`.
    xd: Real,
    /// Whether NSUB was given (C `MOS2substrateDoping != 0`).
    doped: bool,
    /// C `MOS2tBulkPot`, whose square root bounds the punch-through.
    bulk_potential: Real,
}

impl Level2 {
    /// Effective channel length `L - 2 LD`.
    fn length(&self, geometry: &Geometry) -> Real {
        2.0f64.mul_add(-self.common.ld, geometry.l)
    }

    fn process(&self, tnom: Real) -> SpiceResult<Process> {
        let cox = 3.9 * EPSILON_0 / self.tox;
        let u0 = self.u0.unwrap_or(600.);
        let surface =
            self.surface
                .derive(SurfaceLaw::Classic, "MOS2", tnom, self.common.pol, cox)?;
        let xd = self.surface.nsub.map_or(0., |nsub| {
            let twice_eps_si = EPSILON_SI + EPSILON_SI;
            (twice_eps_si / (CHARGE * nsub * 1e6)).sqrt()
        });
        Ok(Process {
            cox,
            kp: self.kp.unwrap_or(u0 * 1e-4 * cox),
            u0,
            surface,
            xd,
        })
    }
}

impl MosLevel for Level2 {
    type Params = Params;
    const BACKEND: crate::devices::ModelBackend = crate::devices::ModelBackend::Mos2;
    const LABEL: &'static str = "MOS2";
    const DEVICE_TYPE: CDeviceType = CDeviceType::Mos2;
    const NOISE_FAMILY: Option<NoiseFamily> = Some(NoiseFamily::Mos2);
    const PRIME_SUFFIXES: [&'static str; 2] = ["internal#drain", "internal#source"];

    fn model_schema() -> &'static ScalarSchema<'static> {
        &MODEL_SCHEMA
    }

    fn from_card<'a>(
        resolved: &'a ResolvedModel<'_>,
    ) -> SpiceResult<(Self, Vec<&'a crate::netlist::ast::ParameterAssignment>)> {
        let (m, defaults) = Self::model_and_defaults(resolved)?;
        let get = |name: &str| m.get(name).map(|v| v.value);
        let required = |name: &str| required(&m, name, "MOS2");
        let common = Common::from_values(&m, resolved.family(), get("tpg"), "MOS2", "mos2noi.c")?;
        let model = Self {
            common,
            surface: SurfaceCard::from_values(&m),
            kp: get("kp"),
            lambda: required("lambda")?,
            tox: required("tox")?,
            u0: aliased(&m, ["u0", "uo"]),
            delta: required("delta")?,
            uexp: required("uexp")?,
            ucrit: required("ucrit")?,
            vmax: required("vmax")?,
            xj: required("xj")?,
            neff: required("neff")?,
            nfs: required("nfs")?,
        };
        Ok((model, defaults))
    }

    fn common(&self) -> &Common {
        &self.common
    }

    fn sensitivity<'a>(
        device: &'a Mos2,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + 'a>> {
        Ok(Box::new(crate::devices::mos::sens::MosSensitivity {
            device,
            context: *context,
        }))
    }

    /// `mos2temp.c` only warns for a nonpositive effective length; the port
    /// refuses it.
    fn check_geometry(&self, name: &str, geometry: &Geometry) -> SpiceResult<()> {
        let length = self.length(geometry);
        if length <= 0. || !length.is_finite() {
            return Err(SpiceError::circuit(format!(
                "{name}: MOS2 effective channel length L - 2*LD must be positive"
            )));
        }
        Ok(())
    }

    /// `mos2temp.c` and the start of `mos2load.c`.
    fn operating(
        &self,
        name: &str,
        geometry: &Geometry,
        context: &ModelContext,
    ) -> SpiceResult<Operating<Params>> {
        let model = &self.common;
        let tnom = model.tnom.unwrap_or(context.nominal_temperature) + CELSIUS_TO_KELVIN;
        let temp = geometry.kelvin(context);
        if !(tnom.is_finite() && tnom > 0. && temp.is_finite() && temp > 0.) {
            return Err(SpiceError::circuit(format!(
                "{name}: invalid MOS2 temperature"
            )));
        }
        let process = self.process(tnom)?;
        let nominal = SiliconTemperature::new(tnom);
        let actual = SiliconTemperature::new(temp);
        let vt = actual.vt;
        let ratio = temp / tnom;
        let ratio4 = ratio * ratio.sqrt();
        let kp = process.kp / ratio4;
        let (phi, vbi, vto) = process
            .surface
            .at_temperature(&nominal, &actual, model.pol, None);
        let BulkJunctions {
            drain,
            source,
            factors,
        } = BulkLaw::Mos2.junctions(model, geometry, &nominal, &actual);
        let m = geometry.m;
        let length = self.length(geometry);
        let width = geometry.w;
        let beta = kp * width * m / length;
        let unscaled_oxide = process.cox * length * width;
        let operating = Operating {
            vt,
            beta,
            vbi,
            phi,
            vto,
            gamma: process.surface.gamma,
            oxide: unscaled_oxide * m,
            drain,
            source,
            overlap: [
                model.overlap[0] * m * width,
                model.overlap[1] * m * width,
                model.overlap[2] * m * length,
            ],
            params: Params {
                length,
                width,
                beta,
                cox: process.cox,
                unscaled_oxide,
                mobility: process.u0,
                xd: process.xd,
                doped: self.surface.nsub.is_some(),
                bulk_potential: drain.potential,
            },
        };
        let p = &operating.params;
        let finite = [
            operating.vt,
            operating.beta,
            operating.vto,
            p.beta,
            p.unscaled_oxide,
            p.xd,
            operating.vbi,
            operating.gamma,
            operating.oxide,
            operating.drain.saturation,
            operating.source.saturation,
            operating.drain.vcrit,
            operating.source.vcrit,
            operating.drain.bottom,
            operating.drain.sidewall,
            operating.source.bottom,
            operating.source.sidewall,
            operating.overlap[0],
            operating.overlap[1],
            operating.overlap[2],
        ]
        .iter()
        .all(|v| v.is_finite());
        if !(finite
            && phi.is_finite()
            && phi > 0.
            && drain.potential.is_finite()
            && drain.potential > 0.)
            || p.beta <= 0.
            || operating.drain.saturation <= 0.
            || operating.source.saturation <= 0.
            || factors.iter().any(|f| !f.is_finite() || *f < 0.)
        {
            return Err(SpiceError::circuit(format!(
                "{name}: MOS2 parameters are out of range at {temp:.2} K \
                 (nonfinite value, or nonpositive PHI/PB/KP/IS after temperature scaling)"
            )));
        }
        Ok(operating)
    }

    /// Common channel values and the historical C load Jacobian.
    fn drain_current(
        &self,
        op: &Operating<Params>,
        vgx: Real,
        vdsm: Real,
        vbx: Real,
    ) -> DrainCurrent {
        let result = match channel::evaluate(
            self,
            op,
            &vgx,
            &vdsm,
            &vbx,
            true,
            |_, value, boundary, direction| Ok(value.partial_cmp(&boundary) == Some(direction)),
        ) {
            Ok(result) => result,
            Err(never) => match never {},
        };
        let [gm, gds, gmbs] = result.reference;
        DrainCurrent {
            cdrain: result.current,
            gm,
            gds,
            gmbs,
            von: result.von,
            vdsat: result.vdsat,
        }
    }

    const PHYSICAL_RATES: bool = true;
    fn has_meyer_storage(&self) -> bool {
        true
    }
    fn channel_germ(
        &self,
        op: &Operating<Params>,
        vgx: &crate::devices::mos::taylor::Law,
        vdsm: &crate::devices::mos::taylor::Law,
        vbx: &crate::devices::mos::taylor::Law,
        context: &mut crate::devices::physical_dae::TaylorContext<'_>,
    ) -> SpiceResult<crate::devices::mos::taylor::ChannelGerm> {
        let result = channel::evaluate(
            self,
            op,
            vgx,
            vdsm,
            vbx,
            false,
            |slot, law, boundary, direction| {
                context.guard_compare(40 + slot, &law.value, boundary, direction)
            },
        )?;
        Ok(crate::devices::mos::taylor::ChannelGerm {
            current: result.current,
            von: result.von,
            vdsat: result.vdsat.value.value(),
            meyer_vdsat: result.vdsat,
        })
    }

    /// `mos2noi.c`: the NLEV 3 `beta` is `tKP m W / (L - 2 LD)` (the load's
    /// `Beta`), the flicker laws use `W`, `L - 2 LD` and the model's `Cox`.
    fn noise_shape(&self, geometry: &Geometry, op: &Operating<Params>) -> Option<NoiseShape> {
        let length = self.length(geometry);
        let cox = op.params.cox;
        Some(NoiseShape {
            beta: op.params.beta,
            width: geometry.w,
            length,
            cox,
            cox_squared: cox * cox,
        })
    }
}

/// Difference of the source and drain body-root cubes and its bias derivative
/// scaled by 2/3 (the factor used by the MOS2 current equations).
///
/// Rationalize the root difference before multiplying by the polynomial.
/// In particular, a zero drain increment must give exactly zero even when
/// the common root and its powers are rounded.
#[cfg(test)]
fn body_integral(phi: Real, vbs: Real, vds: Real, source: Real, drain: Real) -> (Real, Real) {
    match channel::integral(
        phi,
        &vbs,
        &vds,
        &source,
        &drain,
        0,
        &mut |_, value, boundary, direction| Ok(value.partial_cmp(&boundary) == Some(direction)),
    ) {
        Ok(result) => result,
        Err(never) => match never {},
    }
}

/// `sqrt(radicand)`, with a radicand that is negative only by rounding
/// (within `1e-12` of the magnitude `scale` of its terms) taken as zero.
///
/// With `GAMMA = 0` the quartic is biquadratic, Ferrari's resolvent root is
/// `y3 = 2 sqrt(d1)` and `y3^2 / 4 - d1` is exactly zero: its computed sign is
/// decided by rounding (in C also by the compiler's floating-point
/// contraction), and a negative one makes C's `vdsat` NaN at some biases.
/// The port treats such a radicand as zero; a genuinely negative one stays a
/// NaN, which the shell reports as a nonfinite channel.
fn rounded_sqrt(radicand: Real, scale: Real) -> Real {
    if radicand < 0.0 && -radicand <= 1e-12 * scale {
        0.0
    } else {
        radicand.sqrt()
    }
}

/// The inputs of `mos2load.c`'s velocity-saturation quartic.
struct BaumInputs<T = Real> {
    v1: T,
    v2: T,
    xv: T,
    gammad: T,
    sarg3: T,
}

impl<T: Value> BaumInputs<T> {
    fn coefficients(&self) -> [T; 4] {
        let Self {
            v1,
            v2,
            xv,
            gammad,
            sarg3,
        } = self;
        [
            gammad.divided_by(0.75),
            v1.plus(xv).scaled(-2.),
            gammad.scaled(-2.).times(xv),
            gammad.scaled(4. / 3.).product_add(
                &sarg3.scaled(-1.),
                &v2.product_add(&v2.scaled(-1.), &v1.scaled(2.).times(&v2.plus(xv))),
            ),
        ]
    }

    fn root(
        &self,
        reference_load: bool,
        mut guard: impl FnMut(usize, &T, Real, std::cmp::Ordering) -> Result<bool, T::Error>,
    ) -> Result<Option<T>, T::Error> {
        use std::cmp::Ordering::Greater;
        let coefficients = self.coefficients();
        let points = coefficients.each_ref().map(Value::point);
        if !reference_load {
            // The order of real roots cannot change without a repeated root
            // or a crossing through zero. Trace these algebraic boundaries,
            // not the rounding-dependent Ferrari solver branches.
            let [a, b, c, d] = &coefficients;
            guard(17, d, 0., Greater)?;
            guard(18, &quartic_discriminant(a, b, c, d), 0., Greater)?;
            // Remove structurally fixed zero factors before deciding
            // whether a root can enter the positive half-line. A changing
            // multiple zero is not a simple analytic germ: the implicit
            // kernel must diagnose it instead of selecting another root.
            let active = coefficients
                .iter()
                .rposition(|term| !term.is_zero())
                .map_or(&coefficients[..0], |last| &coefficients[..=last]);
            if active.last().is_some_and(|term| term.point() == 0.) {
                let zero_root = T::simple_root(0., active)?;
                if guard(19, &zero_root, 0., Greater)? {
                    return Ok(Some(zero_root));
                }
            }
        }
        let root = baum_scalar_root(points)
            .map(|seed| T::simple_root(refine_baum_root(seed, points), &coefficients))
            .transpose()?;
        if !reference_load {
            // Root presence is also a discrete region, including the source
            // model's explicit Grove–Frohman selection when no root exists.
            let present = self.v1.constant(if root.is_some() { 1. } else { -1. });
            guard(20, &present, 0., Greater)?;
        }
        Ok(root)
    }
}

/// Quartic discriminant, up to a positive scale. The standard invariants
/// I and J give 27*discriminant = 4*I³-J². Normalize the polynomial's
/// argument to avoid multiplying unnecessarily large coefficients.
fn quartic_discriminant<T: Value>(a: &T, b: &T, c: &T, d: &T) -> T {
    let scale = a
        .point()
        .abs()
        .max(b.point().abs().sqrt())
        .max(c.point().abs().cbrt())
        .max(d.point().abs().sqrt().sqrt())
        .max(1.);
    let a = a.divided_by(scale);
    let b = b.divided_by(scale).divided_by(scale);
    let c = c.divided_by(scale).divided_by(scale).divided_by(scale);
    let d = d
        .divided_by(scale)
        .divided_by(scale)
        .divided_by(scale)
        .divided_by(scale);
    let b2 = b.times(&b);
    let a2 = a.times(&a);
    let c2 = c.times(&c);
    let invariant_i = b2.plus(&a.times(&c).scaled(-3.)).plus(&d.scaled(12.));
    let invariant_j = b
        .times(&d)
        .scaled(72.)
        .plus(&a.times(&b).times(&c).scaled(9.))
        .plus(&c2.scaled(-27.))
        .plus(&a2.times(&d).scaled(-27.))
        .plus(&b2.times(&b).scaled(-2.));
    invariant_i
        .times(&invariant_i)
        .times(&invariant_i)
        .scaled(4.)
        .minus(&invariant_j.times(&invariant_j))
}

/// `mos2load.c`'s Baum velocity-saturation root: Ferrari's resolvent cubic
/// (Cardano or the trigonometric form), the four candidate roots of
/// `x^4 + a1 x^3 + b1 x^2 + c1 x + d1`, and the smallest positive one whose
/// residual is at most `1e-6`, or `None` (C keeps the Grove-Frohman `vdsat`).
#[cfg(test)]
fn baum_root(inputs: &BaumInputs) -> Option<Real> {
    match inputs.root(true, |_, _, _, _| Ok(false)) {
        Ok(root) => root,
        Err(never) => match never {},
    }
}

#[expect(
    clippy::many_single_char_names,
    reason = "conventional symbolic variables match the published device equations"
)]
fn baum_scalar_root([a1, b1, c1, d1]: [Real; 4]) -> Option<Real> {
    if a1 == 0. && c1 == 0. {
        // Biquadratic: solve directly for x². This avoids the exactly-zero
        // Ferrari radicand and the loss of the small root by subtraction.
        let scale = b1.abs().max(d1.abs().sqrt());
        if scale == 0. {
            return None;
        }
        let half = b1 / scale / 2.;
        let constant = d1 / scale / scale;
        let norm = rounded_sqrt(
            half.mul_add(half, -constant),
            half.mul_add(half, constant.abs()),
        );
        if !norm.is_finite() {
            return None;
        }
        let q = -half - norm.copysign(half);
        if q == 0. {
            return None;
        }
        return [q, constant / q]
            .into_iter()
            .filter(|z| *z > 0.)
            .min_by(Real::total_cmp)
            .map(|z| z.sqrt() * scale.sqrt());
    }
    let a = -b1;
    let b = 4.0f64.mul_add(-d1, a1 * c1);
    let c = f64::mul_add(c1, -c1, -d1 * 4.0f64.mul_add(-b1, a1 * a1));
    let r = -a * a / 3.0 + b;
    let s = 2.0 * a * a * a / 27.0 - a * b / 3.0 + c;
    let r3 = r * r * r;
    let s2 = s * s;
    let p = s2 / 4.0 + r3 / 27.0;
    let p0 = p.abs();
    let p2 = p0.sqrt();
    let y3 = if p < 0.0 {
        let ro = (s2 / 4.0 + p0).sqrt();
        let ro = ro.cbrt();
        let fi = (-2.0 * p2 / s).atan();
        f64::mul_add(2.0 * ro, (fi / 3.0).cos(), -(a / 3.0))
    } else {
        let p3 = -s / 2.0 + p2;
        let p3 = p3.abs().cbrt();
        let p4 = -s / 2.0 - p2;
        let p4 = p4.abs().cbrt();
        p3 + p4 - a / 3.0
    };
    let a3 = rounded_sqrt(a1 * a1 / 4.0 - b1 + y3, a1 * a1 / 4.0 + b1.abs() + y3.abs());
    let b3 = rounded_sqrt(y3 * y3 / 4.0 - d1, y3 * y3 / 4.0 + d1.abs());
    let mut x4 = [0.0; 8];
    let mut iknt = 0;
    for i in 0..4 {
        let a4 = SIG1[i].mul_add(a3, a1 / 2.0);
        let b4 = SIG2[i].mul_add(b3, y3 / 2.0);
        let delta4 = a4 * a4 / 4.0 - b4;
        if delta4 < 0.0 {
            continue;
        }
        let tmp = delta4.sqrt();
        x4[iknt] = -a4 / 2.0 + tmp;
        x4[iknt + 1] = -a4 / 2.0 - tmp;
        iknt += 2;
    }
    let mut valid: Option<Real> = None;
    for &x in &x4[..iknt] {
        if x <= 0.0 {
            continue;
        }
        let poly = (x + a1).mul_add(x, b1).mul_add(x, c1).mul_add(x, d1);
        if poly.abs() > 1.0e-6 {
            continue;
        }
        // C: the first accepted root, then any smaller one (`x4 > xvalid`
        // skips, so a NaN root replaces the current choice as in C).
        valid = match valid {
            Some(current) if x > current => Some(current),
            _ => Some(x),
        };
    }
    valid
}

/// Refine the selected positive root without changing its branch. The
/// closed form supplies the seed; the defining polynomial supplies the
/// correction. Stop at the best representable residual, not an absolute
/// voltage or polynomial tolerance. Near a multiple root, the implicit
/// evaluator will separately require a numerically resolved slope.
fn refine_baum_root(mut root: Real, coefficients: [Real; 4]) -> Real {
    let evaluate = |x: Real| {
        let mut value: Real = 1.;
        let mut slope: Real = 0.;
        for coefficient in coefficients {
            slope = slope.mul_add(x, value);
            value = value.mul_add(x, coefficient);
        }
        (value, slope)
    };
    let (mut value, mut slope) = evaluate(root);
    // The closed-form seed is already within the reference acceptance
    // bound. Require decreasing residual magnitude and retain the local
    // slope direction; a multiple or unresolved root is handled by the
    // implicit continuation certificate.
    for _ in 0..Real::MANTISSA_DIGITS {
        let next = root - value / slope;
        if !next.is_finite() || next <= 0. || next.to_bits() == root.to_bits() {
            break;
        }
        let (next_value, next_slope) = evaluate(next);
        if !next_value.is_finite()
            || !next_slope.is_finite()
            || next_value.abs() >= value.abs()
            || next_slope.is_sign_positive() != slope.is_sign_positive()
        {
            break;
        }
        (root, value, slope) = (next, next_value, next_slope);
    }
    root
}

static MODEL_SCHEMA: ScalarSchema<'static> = ScalarSchema::new(MODEL);

#[cfg(test)]
mod tests {
    use super::*;

    /// A level-2 card without the schema.
    fn level(nfs: Real, vmax: Real, nsub: bool, lambda: Real) -> Level2 {
        Level2 {
            surface: SurfaceCard {
                vto: Some(0.7),
                gamma: Some(0.5),
                phi: Some(0.7),
                nsub: nsub.then_some(2e16),
                tpg: None,
                nss: None,
            },
            common: Common {
                pol: 1.,
                rd: None,
                rs: None,
                rsh: None,
                cbd: None,
                cbs: None,
                is: 1e-14,
                js: 0.,
                pb: 0.8,
                overlap: [0.; 3],
                cj: None,
                mj: 0.5,
                cjsw: None,
                mjsw: 0.33,
                fc: 0.5,
                ld: 0.1e-6,
                tnom: None,
                kf: 0.,
                af: 1.,
                nlev: 2,
                gdsnoi: 1.,
            },
            kp: Some(50e-6),
            lambda,
            tox: 25e-9,
            u0: Some(500.),
            delta: 0.5,
            uexp: 0.15,
            ucrit: 2e4,
            vmax,
            xj: 0.3e-6,
            neff: 2.,
            nfs,
        }
    }

    #[test]
    fn depletion_width_retains_reference_density_product_order() {
        let mut model = level(0., 0., true, 0.);
        for nsub in [1.234_567_89e14, 1.345_678_9e16, 9.87345e17] {
            model.surface.nsub = Some(nsub);
            let expected = ((EPSILON_SI + EPSILON_SI) / (CHARGE * nsub * 1e6)).sqrt();
            assert_eq!(
                model.process(300.).unwrap().xd.to_bits(),
                expected.to_bits()
            );
        }
    }

    fn geometry() -> Geometry {
        Geometry {
            m: 1.,
            l: 2e-6,
            w: 10e-6,
            ad: 0.,
            as_: 0.,
            pd: 0.,
            ps: 0.,
            nrd: 1.,
            nrs: 1.,
            temp: None,
            dtemp: 0.,
        }
    }

    fn op(level: &Level2) -> Operating<Params> {
        level
            .operating("m1", &geometry(), &ModelContext::default())
            .unwrap()
    }

    #[test]
    fn regions_follow_mos2load() {
        let level = level(0., 0., true, 0.);
        let op = op(&level);
        // Cutoff (no NFS): no current; `von` is the threshold.
        let cut = level.drain_current(&op, 0.1, 1., -0.5);
        assert_eq!([cut.cdrain, cut.gm, cut.gds, cut.gmbs], [0.; 4]);
        assert!(cut.von > 0.1);
        // vds = 0: no current but C's channel conductance.
        let zero = level.drain_current(&op, 2., 0., 0.);
        assert_eq!(zero.cdrain, 0.);
        assert!(zero.gds > 0.);
        // Linear and saturated currents grow with vds; saturation flattens.
        let linear = level.drain_current(&op, 2., 0.1, 0.);
        let saturated = level.drain_current(&op, 2., 3., 0.);
        assert!(linear.cdrain > 0. && saturated.cdrain > linear.cdrain);
        assert!(0.1 < linear.vdsat && linear.vdsat < 3.);
        assert!(saturated.gds < linear.gds);
        // Body bias raises the threshold and lowers the current.
        let biased = level.drain_current(&op, 2., 3., -2.);
        assert!(biased.von > saturated.von && biased.cdrain < saturated.cdrain);
        // Weak inversion with NFS: an exponential tail below von that joins
        // the strong-inversion current at von.
        let weak = super::tests::level(1e11, 0., true, 0.);
        let op_weak = super::tests::op(&weak);
        let below = weak.drain_current(&op_weak, 0.6, 1., 0.);
        let further = weak.drain_current(&op_weak, 0.5, 1., 0.);
        assert!(below.von > 0.6);
        assert!(further.cdrain > 0. && further.cdrain < below.cdrain);
        let von = below.von;
        let (left, right) = (
            weak.drain_current(&op_weak, von - 1e-9, 1., 0.),
            weak.drain_current(&op_weak, von + 1e-9, 1., 0.),
        );
        assert!((left.cdrain - right.cdrain).abs() <= 1e-6 * right.cdrain);
        // Velocity saturation (Baum's quartic) lowers vdsat and the current.
        let fast = super::tests::level(0., 5e4, true, 0.);
        let op_fast = super::tests::op(&fast);
        let limited = fast.drain_current(&op_fast, 2., 3., 0.);
        assert!(limited.vdsat < saturated.vdsat && limited.cdrain < saturated.cdrain);
        // A given LAMBDA replaces the XD-derived channel-length modulation.
        let mut clm = super::tests::level(0., 0., true, 0.05);
        clm.xj = 0.;
        let op_clm = super::tests::op(&clm);
        let (low, high) = (
            clm.drain_current(&op_clm, 2., 3., 0.),
            clm.drain_current(&op_clm, 2., 4., 0.),
        );
        let low_modulation = 0.05 * 3.;
        let high_modulation = 0.05 * 4.;
        let expected = (1. - low_modulation) / (1. - high_modulation);
        assert!((high.cdrain / low.cdrain - expected).abs() < 1e-12);
    }

    #[test]
    fn baum_root_solves_the_velocity_saturation_quartic() {
        let inputs = BaumInputs {
            v1: 2.5,
            v2: 0.7,
            xv: 1.2,
            gammad: 0.4,
            sarg3: 0.7f64.powf(1.5),
        };
        let (a1, b1) = (0.4 / 0.75, -2.0 * (2.5 + 1.2));
        let c1 = -2.0 * 0.4 * 1.2;
        let constant_term = 2.0 * 2.5 * (0.7 + 1.2);
        let depletion_term = 4.0 / 3.0 * 0.4 * 0.7f64.powf(1.5);
        let d1 = constant_term - 0.49 - depletion_term;
        let x = baum_root(&inputs).unwrap();
        assert!(x > 0.);
        let poly = |x: Real| {
            let cubic = a1 * x.powi(3);
            let quadratic = b1 * x * x;
            let linear = c1 * x;
            x.powi(4) + cubic + quadratic + linear + d1
        };
        assert!(poly(x).abs() < 1e-9);
        // It is the smallest positive root: no sign change below it.
        let mut previous = poly(1e-9);
        let mut t = 1e-9;
        let limit = x * (1. - 1e-6);
        // Preserve the original successive binary64 increments. The guard
        // proves this finite sampling walk reached its intended limit.
        for _ in 0..=1000 {
            if t >= limit {
                break;
            }
            let value = poly(t);
            assert!(value.signum() == previous.signum(), "{t}");
            previous = value;
            t += x / 1000.;
        }
        assert!(t >= limit, "quartic sampling did not reach {limit}: {t}");
    }

    /// Independent closed-form biquadratic saturation, including all
    /// local partial coefficients; the selected Baum root is not the oracle.
    #[test]
    fn physical_baum_channel_matches_independent_biquadratic_to_order_64() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        type D = Differential<3>;
        let mut model = card(0., 5e4, false, 0.04, 0., 0., 0.);
        model.surface.gamma = Some(0.);
        let operating = op(&model);
        let gate = D::variable(0, Jet::affine(64, 2., 0.13))?;
        let drain = D::variable(1, Jet::affine(64, 3., -0.09))?;
        let bulk = D::variable(2, Jet::affine(64, -0.5, 0.07))?;
        let result = channel::evaluate(
            &model,
            &operating,
            &gate,
            &drain,
            &bulk,
            false,
            |_, law, boundary, direction| Ok(law.value.compare(boundary) == Some(direction)),
        )?;
        // With GAMMA=DELTA=UEXP=0, y=VDSAT solves
        // y²-2(u+xv)y+2*u*xv=0; the smaller root is independent of bulk.
        let u = gate.offset(-operating.vbi);
        let xv = model.vmax * operating.params.length / (operating.params.mobility * 1e-4);
        let norm = u.clone().multiply(&u).offset(xv * xv).sqrt()?;
        let sat = u
            .clone()
            .scale(2. * xv)
            .divide(&u.clone().offset(xv).add(&norm))?;
        let current = u
            .add(&sat.clone().scale(-0.5))
            .multiply(&sat)
            .scale(operating.params.beta)
            .divide(&drain.scale(-model.lambda).offset(1.))?;
        for (actual, expected) in [(&result.current, &current), (&result.vdsat, &sat)] {
            for (actual, expected) in std::iter::once((Some(&actual.value), Some(&expected.value)))
                .chain(
                    actual
                        .gradient
                        .iter()
                        .zip(&expected.gradient)
                        .map(|(a, b)| (a.as_ref(), b.as_ref())),
                )
            {
                for degree in 0..=64 {
                    let a = actual.map_or(0., |jet| jet.coefficients()[degree]);
                    let b = expected.map_or(0., |jet| jet.coefficients()[degree]);
                    let relative = 1e-11 * b.abs();
                    assert!(
                        (a - b).abs() <= relative + 2e-15,
                        "degree {degree}: {a:e} != {b:e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn physical_zero_drain_germ_retains_channel_shortening_limit() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        type D = Differential<3>;
        for model in [
            card(0., 0., false, 0.04, 0., 0., 0.),
            card(0., 0., true, 0., 0.3e-6, 0.5, 0.15),
            card(0., 5e4, true, 0., 0.3e-6, 0.5, 0.15),
        ] {
            let operating = op(&model);
            let gate = D::variable(0, Jet::constant(8, 2.))?;
            let drain = D::variable(1, Jet::affine(8, 0., 0.02))?;
            let bulk = D::variable(2, Jet::constant(8, -0.3))?;
            let result = channel::evaluate(
                &model,
                &operating,
                &gate,
                &drain,
                &bulk,
                false,
                |_, law, boundary, direction| Ok(law.value.compare(boundary) == Some(direction)),
            )?;
            assert_eq!(result.current.point(), 0.);
            let actual = result.current.gradient[1].as_ref().unwrap().value();
            // Compare the removable VDS=0 limit to the independent scalar
            // value at small, positive drain voltages outside C's deadband.
            let h = 1e-6;
            let scalar = |vds| model.drain_current(&operating, 2., vds, -0.3).cdrain / vds;
            let near = 2. * scalar(h);
            let expected = near - scalar(2. * h);
            let relative = 1e-8 * expected.abs();
            assert!(
                (actual - expected).abs() <= relative + 1e-15,
                "{model:?}: {actual:e} != {expected:e}"
            );
            let expected_linear = 0.02 * actual;
            assert!((result.current.value.coefficients()[1] - expected_linear).abs() < 1e-15);
        }
        Ok(())
    }

    #[test]
    fn physical_channel_partials_match_scalar_values_across_model_regions() -> SpiceResult<()> {
        use crate::maths::taylor::{Jet, differential::Differential};
        type D = Differential<3>;
        let mut biquadratic = card(1e11, 5e4, false, 0.04, 0., 0., 0.);
        biquadratic.surface.gamma = Some(0.);
        for model in [
            card(0., 0., false, 0.04, 0., 0., 0.),
            card(2e11, 0., true, 0., 0.3e-6, 0.5, 0.15),
            card(2e11, 5e4, true, 0., 0.3e-6, 0.5, 0.15),
            card(0., 5e4, true, 0.04, 0.3e-6, 0.5, 0.15),
            biquadratic,
        ] {
            let operating = op(&model);
            let scalar = |[g, d, b]: [f64; 3]| model.drain_current(&operating, g, d, b);
            for g in [0.15, 0.51, 0.83, 1.43, 2.7, 4.2] {
                for d in [0.013, 0.18, 0.61, 1.9, 4.7] {
                    for b in [-1.4, -0.23, 0.09, 0.35] {
                        let biases = [g, d, b];
                        let gate = D::variable(0, Jet::constant(0, g))?;
                        let drain = D::variable(1, Jet::constant(0, d))?;
                        let body = D::variable(2, Jet::constant(0, b))?;
                        let point = channel::evaluate(
                            &model,
                            &operating,
                            &gate,
                            &drain,
                            &body,
                            false,
                            |_, law, boundary, direction| {
                                Ok(law.value.compare(boundary) == Some(direction))
                            },
                        )
                        .unwrap_or_else(|error| panic!("{model:?}, {biases:?}: {error}"));
                        let base = scalar(biases);
                        let current_roundoff = 1e-12 * base.cdrain.abs();
                        let saturation_roundoff = 1e-12 * base.vdsat.abs();
                        assert!(
                            (point.current.point() - base.cdrain).abs() <= current_roundoff + 1e-18,
                            "{model:?}, {biases:?}: current"
                        );
                        assert!(
                            (point.vdsat.point() - base.vdsat).abs() <= saturation_roundoff + 1e-14,
                            "{model:?}, {biases:?}: vdsat"
                        );
                        for k in 0..3 {
                            // Richardson's centered stencil reduces both
                            // truncation and the relative amplification of
                            // rounded scalar root/voltage cancellation.
                            let h = 2e-4;
                            let sample = |delta| {
                                let mut shifted = biases;
                                shifted[k] += delta;
                                scalar(shifted)
                            };
                            let [ll, lo, hi, hh] = [-2. * h, -h, h, 2. * h].map(sample);
                            for (law, values, name) in [
                                (
                                    &point.current,
                                    [ll.cdrain, lo.cdrain, hi.cdrain, hh.cdrain],
                                    "current",
                                ),
                                (
                                    &point.vdsat,
                                    [ll.vdsat, lo.vdsat, hi.vdsat, hh.vdsat],
                                    "vdsat",
                                ),
                                (&point.von, [ll.von, lo.von, hi.von, hh.von], "von"),
                            ] {
                                let actual = law.gradient[k].as_ref().map_or(0., Jet::value);
                                let [ll, lo, hi, hh] = values;
                                let expected = 8_f64.mul_add(hi - lo, ll - hh) / (12. * h);
                                let floor = if name == "current" { 1e-14 } else { 1e-9 };
                                let relative = 2e-6 * expected.abs();
                                assert!(
                                    (actual - expected).abs() <= relative + floor,
                                    "{model:?}, {biases:?}, {name} partial {k}: {actual:e} != {expected:e}"
                                );
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The largest finite-difference mismatch of (gm, gds, gmbs), relative
    /// to `|gm| + |gds| + |gmbs|`, over a bias grid; `skip` excludes points.
    fn worst_mismatch(
        level: &Level2,
        skip: impl Fn(Real, Real, Real, &DrainCurrent) -> bool,
    ) -> Real {
        let op = op(level);
        let current = |vgs, vds, vbs| level.drain_current(&op, vgs, vds, vbs).cdrain;
        let mut worst: Real = 0.;
        for vgs in [0.45, 0.7, 1.0, 1.5, 2.5, 4.] {
            for vds in [0.01, 0.05, 0.4, 1.5, 4.] {
                for vbs in [-2., -0.3, 0.2] {
                    let point = level.drain_current(&op, vgs, vds, vbs);
                    if point.cdrain == 0. || skip(vgs, vds, vbs, &point) {
                        continue;
                    }
                    let h = 1e-6;
                    let fd = |f: &dyn Fn(Real) -> Real| (f(h) - f(-h)) / (2. * h);
                    let numerical = [
                        fd(&|d| current(vgs + d, vds, vbs)),
                        fd(&|d| current(vgs, vds + d, vbs)),
                        fd(&|d| current(vgs, vds, vbs + d)),
                    ];
                    let scale = point.gm.abs() + point.gds.abs() + point.gmbs.abs() + 1e-25;
                    for (analytic, numerical) in
                        [point.gm, point.gds, point.gmbs].into_iter().zip(numerical)
                    {
                        worst = worst.max((analytic - numerical).abs() / scale);
                    }
                }
            }
        }
        worst
    }

    /// A card with the given NFS, VMAX, NSUB, LAMBDA, XJ, DELTA and UEXP.
    fn card(
        nfs: Real,
        vmax: Real,
        nsub: bool,
        lambda: Real,
        xj: Real,
        delta: Real,
        uexp: Real,
    ) -> Level2 {
        let mut l = level(nfs, vmax, nsub, lambda);
        (l.xj, l.delta, l.uexp) = (xj, delta, uexp);
        l
    }

    /// C's derivatives are the exact derivatives of C's current wherever its
    /// expressions are exact (zero and reverse body bias, conducting
    /// points): linear and Grove-Frohman saturated strong inversion with the
    /// narrow-width DELTA, UCRIT/UEXP mobility, LAMBDA or the XD-derived
    /// channel-length modulation, XJ without NSUB, Baum's velocity-saturated
    /// `vdsat` (the derivative of the quartic root through `dfund*`), and
    /// strong inversion of an NFS device without mobility degradation.
    #[test]
    fn derivatives_match_finite_differences_where_c_is_exact() {
        for (l, linear_only, strong_only) in [
            (card(0., 0., false, 0.03, 0.3e-6, 0.5, 0.15), false, false),
            (card(0., 0., true, 0., 0., 0.5, 0.), false, false),
            (card(0., 0., true, 0., 0., 0., 0.15), false, false),
            (card(0., 5e4, false, 0., 0.3e-6, 0., 0.), false, false),
            (card(0., 5e4, true, 0.03, 0., 0., 0.), false, false),
            (card(0., 5e4, false, 0., 0., 0.5, 0.15), true, false),
            (card(1e11, 0., true, 0.03, 0., 0.5, 0.), false, true),
            (card(1e11, 5e4, false, 0., 0., 0.5, 0.), true, true),
        ] {
            let worst = worst_mismatch(&l, |vgs, vds, vbs, point| {
                vbs > 0. || (linear_only && vds > point.vdsat) || (strong_only && vgs <= point.von)
            });
            assert!(worst <= 1e-6, "{l:?}: {worst:e}");
        }
    }

    /// Where `mos2load.c`'s own derivatives are approximate, the port keeps
    /// them (AC and pole-zero parity use C's `gm`/`gds`/`gmbs`; the Newton
    /// solution does not depend on them): the XJ short-channel factor with
    /// NSUB (`dgdvds`/`dgddb2` drop terms), velocity saturation with DELTA
    /// or UEXP beyond `vdsat`, the XD-derived channel-length modulation with
    /// VMAX in the linear region (C differentiates `xls` although the
    /// clamped `vds - vdsat` is constant there), and weak inversion (NFS),
    /// whose `dxndvb` has the opposite sign of the derivative of `xn` and
    /// which ignores the dependence of `vdsat` on `vds` beyond it. The
    /// mismatch stays bounded on the reverse-bias grid.
    #[test]
    fn c_approximate_derivatives_stay_bounded() {
        for l in [
            card(0., 0., true, 0., 0.3e-6, 0., 0.),
            card(0., 5e4, false, 0., 0., 0.5, 0.15),
            card(0., 5e4, true, 0., 0., 0., 0.),
            card(1e11, 0., false, 0., 0., 0., 0.),
            card(1e11, 0., true, 0.03, 0., 0.5, 0.),
            card(1e11, 5e4, true, 0., 0.3e-6, 0.5, 0.15),
        ] {
            let worst = worst_mismatch(&l, |_, _, vbs, _| vbs > 0.);
            assert!((1e-6..0.5).contains(&worst), "{l:?}: {worst:e}");
        }
    }

    /// Below the threshold without NFS (`vbin < vgs <= von`) C runs the
    /// saturation formulas at `vdsat = 0`: no current, but a negative `gm`
    /// from the unclamped `dsdvgs`, which the port keeps.
    #[test]
    fn body_integral_retains_tiny_drain_increment_and_exact_zero() {
        let phi: Real = 0.7;
        let root = |bias: Real| {
            if bias <= 0. {
                (phi - bias).sqrt()
            } else {
                phi.sqrt() / (1. + 0.5 * bias / phi)
            }
        };
        for vbs in [-0.3, 0., 0.2] {
            let source = root(vbs);
            assert_eq!(body_integral(phi, vbs, 0., source, source), (0., 0.));
            let (tiny, bias) = body_integral(phi, vbs, 1e-20, source, source);
            assert!(tiny > 0. && bias < 0.);
            for vds in [0.01, 0.2, 0.4] {
                let drain = root(vbs - vds);
                let (actual, derivative) = body_integral(phi, vbs, vds, source, drain);
                assert!((actual - (drain.powi(3) - source.powi(3))).abs() < 2e-15);
                let h = 1e-6;
                let integral = |v: Real| root(v - vds).powi(3) - root(v).powi(3);
                let numerical = (integral(vbs + h) - integral(vbs - h)) / (3. * h);
                assert!((derivative - numerical).abs() < 2e-6);
            }
        }
    }

    #[test]
    fn subthreshold_without_nfs_keeps_cs_negative_transconductance() {
        let l = level(0., 0., false, 0.);
        let op = op(&l);
        let point = l.drain_current(&op, 0.45, 1., -2.);
        assert_eq!(point.cdrain, 0.);
        assert_eq!(point.vdsat, 0.);
        assert!(point.gm < 0. && point.von > 0.45);
    }

    /// With GAMMA = 0 and VMAX the quartic is biquadratic and one radicand
    /// of the root search is zero up to rounding: the saturation voltage
    /// stays finite over the whole bias grid (C turns some of these points
    /// into NaN, depending on its rounding), and still solves the quartic.
    #[test]
    fn biquadratic_velocity_saturation_stays_finite() {
        let mut l = card(1e11, 5e4, false, 0., 0., 0.4, 0.);
        l.surface.gamma = None;
        let op = op(&l);
        for i in 0..50 {
            for j in 1..50 {
                for vbs in [-1., -0.2, 0., 0.3] {
                    let (vgs, vds) = (Real::from(i) * 0.1, Real::from(j) * 0.1);
                    let point = l.drain_current(&op, vgs, vds, vbs);
                    assert!(
                        [point.cdrain, point.gm, point.gds, point.gmbs, point.vdsat]
                            .iter()
                            .all(|v| v.is_finite()),
                        "{vgs} {vds} {vbs}: {point:?}"
                    );
                }
            }
        }
        assert_eq!(rounded_sqrt(-1e-15, 5.), 0.);
        assert!(rounded_sqrt(-1e-3, 5.).is_nan());
        assert_eq!(rounded_sqrt(4., 5.), 2.);
    }
}
