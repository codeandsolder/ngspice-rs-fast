//! Shared setup-only geometry of the native junction diode. Sensitivity
//! replay retains the resulting overlap and knee currents during perturbation.
use super::{DiodeGeometry, ScalarValues, given, value};
use crate::primitives::{Real, SpiceResult};

pub(super) const OVERLAP_DIMENSIONS: [&str; 4] = ["wm", "lm", "wp", "lp"];
// C's vacuum permittivity definition uses the exact speed of light and
// 4*pi*1e-7 permeability, multiplied by the SiO2 relative permittivity.
const EPS_SIO2: Real = 3.9 / (4. * std::f64::consts::PI * 1e-7 * 299_792_458. * 299_792_458.);

pub(super) fn model_value(model: &ScalarValues, key: &str) -> SpiceResult<Real> {
    match key {
        // Explicit oxide thickness is in Angstrom; C's absent default
        // is 1e4 in the stored coordinate, without setter conversion.
        "xom" | "xoi" => Ok(given(model, key).map_or(1e4, |raw| raw * 1e-10)),
        _ => value(model, key),
    }
}

pub(super) struct GeometrySetup {
    pub(super) geometry: DiodeGeometry,
    pub(super) overlap: Real,
}

pub(super) fn prepare(
    level: u8,
    scale: Real,
    model: impl Fn(&str) -> SpiceResult<Real>,
    instance: impl Fn(&str) -> SpiceResult<Option<Real>>,
) -> SpiceResult<GeometrySetup> {
    let (width, length) = (instance("w")?, instance("l")?);
    let defaults = if width.is_some() || length.is_some() {
        [1., 0.]
    } else {
        [model("area")?, model("pj")?]
    };
    let mut geometry =
        DiodeGeometry::setup(instance("area")?, instance("pj")?, instance("m")?, defaults);
    let mut overlap = 0.;
    if level == 3 {
        if let (Some(w), Some(l)) = (width, length) {
            let offset = model("xw")?;
            let (w, l) = (w + offset, l + offset);
            // DIOsetup derives single-instance geometry. The pinned C
            // reference applies the multiplier only to physical quantities
            // downstream, not to the area or perimeter themselves.
            let area = w * l * scale * scale;
            geometry.area = if area > 0. { area } else { 1. };
            #[expect(
                clippy::suboptimal_flops,
                reason = "preserve native diosetup rounding order"
            )]
            {
                geometry.perimeter = (2. * w + 2. * l) * scale;
            }
        }
        let dimension =
            |name| -> SpiceResult<Real> { instance(name)?.map_or_else(|| model(name), Ok) };
        for (width, length, oxide, offset) in [("wm", "lm", "xom", "xm"), ("wp", "lp", "xoi", "xp")]
        {
            let offset = model(offset)?;
            #[expect(
                clippy::suboptimal_flops,
                reason = "native overlap setup uses separately rounded products and additions"
            )]
            {
                overlap += EPS_SIO2 / model(oxide)?
                    * geometry.multiplier
                    * (dimension(width)? * scale + offset)
                    * (dimension(length)? * scale + offset);
            }
        }
    }
    Ok(GeometrySetup { geometry, overlap })
}
