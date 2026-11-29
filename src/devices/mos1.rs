//! Shichman-Hodges MOS level 1 (`mos1`) on the shared [`crate::devices::mos`]
//! shell.
//!
//! C references, read as behaviour only:
//!
//! - `mos1/mos1set.c` (`MOS1setup`): model/instance defaults and the internal
//!   drain/source nodes created for series resistance;
//! - `mos1/mos1temp.c` (`MOS1temp`): oxide capacitance, process extraction
//!   (TOX/UO/NSUB/TPG/NSS), temperature scaling of KP/PHI/VBI/IS/JS/PB and the
//!   junction capacitances, area/perimeter junction geometry and RD/RS/RSH;
//! - `mos1/mos1load.c` (`MOS1load`): the square-law channel with drain/source
//!   reversal and body effect (forward body bias included), ported operation
//!   by operation; the rest of the load (junctions, Meyer charge, limiting,
//!   stamps) is the shell's;
//! - `mos1/mos1noi.c` (`.noise`, through the shell) and `mos1dset.c`/
//!   `mos1dist.c` (the `disto` submodule).
//!
//! See [`crate::devices::mos`] for the load's deliberate divergences and the
//! `off`/`IC` start behaviour. C's SPICE3-compatibility flicker form is not
//! selectable (no compatibility mode is ported). DC `.sens` is implemented
//! by `sens` and the shared MOS record lifecycle: process-derived values and
//! the given flags left by restoration follow `mos1set.c`/`mos1temp.c`.

mod channel;
mod disto;
mod sens;

use crate::devices::mos::bulk::{BulkJunctions, BulkLaw};
use crate::devices::mos::surface::{Surface, SurfaceCard, SurfaceLaw};
use crate::devices::mos::{
    Common, DrainCurrent, EPSILON_0, Geometry, MosLevel, Mosfet, NoiseShape, Operating, aliased, p,
    required,
};
use crate::devices::noise::NoiseFamily;
use crate::devices::nonlinear::thermal::SiliconTemperature;
use crate::devices::schema::{
    ScalarDomain as D, ScalarParameter as P, ScalarSchema, ScalarUnit as U,
};
use crate::devices::setup::CDeviceType;
use crate::devices::{ModelContext, ResolvedModel};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// The level-1 MOSFET: the shared shell around [`Level1`].
pub(super) type Mos1 = Mosfet<Level1>;

/// Model setters. Parameters whose *presence* changes C's derivations
/// (`MOS1...Given`) have no schema default.
const MODEL: &[P] = &[
    p("vto", U::Volt, D::Finite, None),
    p("vt0", U::Volt, D::Finite, None),
    p("kp", U::AmperePerVoltSquared, D::Positive, None),
    p("gamma", U::SquareRootVolt, D::NonNegative, None),
    p("phi", U::Volt, D::Positive, None),
    p("lambda", U::InverseVolt, D::NonNegative, Some(0.)),
    p("rd", U::Ohm, D::NonNegative, None),
    p("rs", U::Ohm, D::NonNegative, None),
    p("rsh", U::Ohm, D::NonNegative, None),
    p("cbd", U::Farad, D::NonNegative, None),
    p("cbs", U::Farad, D::NonNegative, None),
    p("is", U::Ampere, D::Positive, Some(1e-14)),
    p("js", U::AmperePerSquareMetre, D::NonNegative, Some(0.)),
    p("pb", U::Volt, D::Positive, Some(0.8)),
    p("cgso", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("cgdo", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("cgbo", U::FaradPerMetre, D::NonNegative, Some(0.)),
    p("cj", U::FaradPerSquareMetre, D::NonNegative, None),
    p("mj", U::Dimensionless, D::NonNegative, Some(0.5)),
    p("cjsw", U::FaradPerMetre, D::NonNegative, None),
    p("mjsw", U::Dimensionless, D::NonNegative, Some(0.5)),
    p("fc", U::Dimensionless, D::NonNegative, Some(0.5)),
    p("tox", U::Metre, D::NonNegative, None),
    p("ld", U::Metre, D::NonNegative, Some(0.)),
    p("u0", U::SquareCentimetrePerVoltSecond, D::Positive, None),
    p("uo", U::SquareCentimetrePerVoltSecond, D::Positive, None),
    p("nsub", U::PerCubicCentimetre, D::Positive, None),
    p("tpg", U::Dimensionless, D::Finite, None),
    p("nss", U::PerSquareCentimetre, D::Finite, None),
    p("tnom", U::Celsius, D::Temperature, None),
    // mos1noi.c; mos1set.c defaults KF = 0, AF = 1, NLEV = 2, GDSNOI = 1.
    p("kf", U::Dimensionless, D::Finite, Some(0.)),
    p("af", U::Dimensionless, D::Finite, Some(1.)),
    p("nlev", U::Dimensionless, D::Finite, Some(2.)),
    p("gdsnoi", U::Dimensionless, D::Finite, Some(1.)),
];

/// Validated level-1 model card. `None` records C's "not given".
#[derive(Debug, Clone, Copy)]
pub(super) struct Level1 {
    pub(super) common: Common,
    surface: SurfaceCard,
    kp: Option<Real>,
    lambda: Real,
    tox: Option<Real>,
    u0: Option<Real>,
}

/// The level-1 channel parameters of one load.
#[derive(Debug, Clone, Copy)]
pub(super) struct Params {
    pub(super) lambda: Real,
}

/// Process-derived model values (`mos1temp.c`, model loop).
#[derive(Debug, Clone, Copy)]
struct Process {
    surface: Surface,
    /// Oxide capacitance per area, zero when TOX is absent or zero.
    cox: Real,
    kp: Real,
}

impl Level1 {
    /// C `EffectiveLength = l - 2 * latDiff`.
    fn length(&self, geometry: &Geometry) -> Real {
        2.0f64.mul_add(-self.common.ld, geometry.l)
    }

    fn process(&self, tnom: Real) -> SpiceResult<Process> {
        let Some(tox) = self.tox.filter(|tox| *tox != 0.) else {
            return Ok(Process {
                cox: 0.,
                kp: self.kp.unwrap_or(2e-5),
                surface: self.surface.defaults(),
            });
        };
        let cox = 3.9 * EPSILON_0 / tox;
        Ok(Process {
            cox,
            kp: self
                .kp
                .unwrap_or_else(|| self.u0.unwrap_or(600.) * cox * 1e-4),
            surface: self.surface.derive(
                SurfaceLaw::Classic,
                "MOS1",
                tnom,
                self.common.pol,
                cox,
            )?,
        })
    }
}

impl MosLevel for Level1 {
    type Params = Params;
    const BACKEND: crate::devices::ModelBackend = crate::devices::ModelBackend::Mos1;
    const LABEL: &'static str = "MOS1";
    const DEVICE_TYPE: CDeviceType = CDeviceType::Mos1;
    const NOISE_FAMILY: Option<NoiseFamily> = Some(NoiseFamily::Mos1);
    /// `mos1set.c`: `CKTmkVolt(..., "drain")` / `"source"`.
    const PRIME_SUFFIXES: [&'static str; 2] = ["drain", "source"];

    fn model_schema() -> &'static ScalarSchema<'static> {
        &MODEL_SCHEMA
    }

    fn from_card<'a>(
        resolved: &'a ResolvedModel<'_>,
    ) -> SpiceResult<(Self, Vec<&'a crate::netlist::ast::ParameterAssignment>)> {
        let (m, defaults) = Self::model_and_defaults(resolved)?;
        let get = |name: &str| m.get(name).map(|v| v.value);
        let tpg = get("tpg");
        Ok((
            Self {
                common: Common::from_values(&m, resolved.family(), tpg, "MOS1", "mos1noi.c")?,
                surface: SurfaceCard::from_values(&m),
                kp: get("kp"),
                lambda: required(&m, "lambda", "MOS1")?,
                tox: get("tox"),
                u0: aliased(&m, ["u0", "uo"]),
            },
            defaults,
        ))
    }

    fn common(&self) -> &Common {
        &self.common
    }

    fn sensitivity<'a>(
        device: &'a Mos1,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + 'a>> {
        Ok(Box::new(crate::devices::mos::sens::MosSensitivity {
            device,
            context: *context,
        }))
    }

    fn check_geometry(&self, name: &str, geometry: &Geometry) -> SpiceResult<()> {
        let length = self.length(geometry);
        if length <= 0. || !length.is_finite() {
            return Err(SpiceError::circuit(format!(
                "{name}: MOS1 effective channel length L - 2*LD must be positive"
            )));
        }
        Ok(())
    }

    /// `mos1temp.c` and the start of `mos1load.c`, in C's arithmetic.
    fn operating(
        &self,
        name: &str,
        geometry: &Geometry,
        context: &ModelContext,
    ) -> SpiceResult<Operating<Params>> {
        let model = &self.common;
        let tnom = model.tnom.unwrap_or(context.nominal_temperature)
            + crate::devices::mos::CELSIUS_TO_KELVIN;
        // C: MOS1temp = CKTtemp + MOS1dtemp, with CKTtemp in kelvin.
        let temp = geometry.kelvin(context);
        if !(tnom.is_finite() && tnom > 0. && temp.is_finite() && temp > 0.) {
            return Err(SpiceError::circuit(format!(
                "{name}: invalid MOS1 temperature"
            )));
        }
        let process = self.process(tnom)?;
        let nominal = SiliconTemperature::new(tnom);
        let actual = SiliconTemperature::new(temp);
        let vt = actual.vt;
        let ratio = temp / tnom;
        let kp = process.kp / (ratio * ratio.sqrt());
        let (phi, vbi, vto) = process
            .surface
            .at_temperature(&nominal, &actual, model.pol, None);
        let BulkJunctions {
            drain,
            source,
            factors,
        } = BulkLaw::Mos1.junctions(model, geometry, &nominal, &actual);
        let m = geometry.m;
        let length = self.length(geometry);
        let operating = Operating {
            vt,
            beta: kp * m * geometry.w / length,
            vbi,
            phi,
            vto,
            gamma: process.surface.gamma,
            oxide: process.cox * length * m * geometry.w,
            drain,
            source,
            overlap: [
                model.overlap[0] * m * geometry.w,
                model.overlap[1] * m * geometry.w,
                model.overlap[2] * m * length,
            ],
            params: Params {
                lambda: self.lambda,
            },
        };
        operating.check(name, "MOS1", temp, &[], &factors)?;
        Ok(operating)
    }

    /// `mos1load.c`'s Shichman-Hodges block, in C's operation order.
    fn drain_current(
        &self,
        op: &Operating<Params>,
        vgx: Real,
        vdsm: Real,
        vbx: Real,
    ) -> DrainCurrent {
        let channel = match channel::evaluate(
            op,
            self.common.pol,
            &vgx,
            &vdsm,
            &vbx,
            |_, v, boundary, direction| Ok(v.partial_cmp(&boundary) == Some(direction)),
        ) {
            Ok(value) => value,
            Err(never) => match never {},
        };
        let lambda = op.params.lambda;
        let arg = if matches!(channel.region, channel::Region::Off) || channel.sarg <= 0. {
            0.
        } else {
            op.gamma / (channel.sarg + channel.sarg)
        };
        let (gm, gds) = match channel.region {
            channel::Region::Off => (0., 0.),
            channel::Region::Saturated => (
                channel.betap * channel.vgst,
                lambda * op.beta * channel.vgst * channel.vgst * 0.5,
            ),
            channel::Region::Linear => (
                channel.betap * vdsm,
                channel
                    .betap
                    .mul_add(channel.vgst - vdsm, lambda * op.beta * channel.intrinsic),
            ),
        };
        DrainCurrent {
            cdrain: channel.current,
            gm,
            gds,
            gmbs: gm * arg,
            von: channel.von,
            vdsat: channel.vdsat,
        }
    }

    const PHYSICAL_RATES: bool = true;

    fn gate_rate_present(&self, branch: usize) -> bool {
        self.tox.is_some_and(|tox| tox > 0.) || self.common.overlap[branch] > 0.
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
            op,
            self.common.pol,
            vgx,
            vdsm,
            vbx,
            |slot, v, boundary, direction| {
                context.guard_compare(10 + slot, &v.value, boundary, direction)
            },
        )?;
        Ok(crate::devices::mos::taylor::ChannelGerm {
            current: result.current,
            von: result.von,
            vdsat: result.vdsat.value.value(),
            meyer_vdsat: result.vdsat,
        })
    }

    /// `mos1noi.c`: `beta = tKP m W / (L - 2 LD)` (the load's `Beta`), the
    /// drawn width, the effective length, and `Cox` for `TOX = 1e-7 m` when
    /// the model has no oxide capacitance (`sqrt(coxSquared)` in the NLEV
    /// laws).
    fn noise_shape(&self, geometry: &Geometry, op: &Operating<Params>) -> Option<NoiseShape> {
        let cox = self
            .tox
            .filter(|tox| *tox != 0.)
            .map_or(3.9 * 8.854_214_871e-12 / 1e-7, |tox| 3.9 * EPSILON_0 / tox);
        let cox_squared = cox * cox;
        Some(NoiseShape {
            beta: op.beta,
            width: geometry.w,
            length: self.length(geometry),
            cox: cox_squared.sqrt(),
            cox_squared,
        })
    }

    /// `mos1dset.c`/`mos1dist.c` (the `disto` submodule).
    fn distortion(
        device: &Mos1,
        context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> SpiceResult<crate::devices::distortion::DeviceDistortion> {
        device.distortion_terms(context)
    }
}

static MODEL_SCHEMA: ScalarSchema<'static> = ScalarSchema::new(MODEL);
