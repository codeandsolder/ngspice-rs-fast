//! Uniform distributed RC line (`U` instances, `urc` models).
//!
//! C has no URC equations: `urc/urcsetup.c::URCsetup` replaces every instance,
//! at setup time, with a ladder of ordinary resistors and capacitors (or
//! diodes when the model gives `ISPERL`), and the URC device itself has no
//! `DEVload`, `DEVacLoad` or `DEVpzLoad`. The port does the same, as a
//! *factory expansion*: [`expand`] turns one `U` instance into existing
//! [`Resistor`], [`Capacitor`] and [`crate::devices::nonlinear::Diode`]
//! devices, which [`crate::devices::Circuit::add_instances`] commits together
//! with a load-free [`UrcLine`] standing for the instance itself (C keeps the
//! URC instance next to its generated elements). OP, DC, AC, transient and
//! noise therefore see exactly the elements C simulates, through devices that
//! are already verified, and nothing URC-specific needs a stamping or state
//! hook. `.pz` is refused (C aborts it, see [`UrcLine`]) and `.sens` is
//! `NotYetPorted` (C lists zero sensitivities to the URC's own parameters).
//!
//! # Names
//!
//! `URCsetup` names everything with `IFnewUid`/`CKTmkVolt`, which join the
//! instance name and a suffix with `#`. For instance `u1` the port creates, in
//! C's order, section by section (`i = 1..=lumps`):
//!
//! - internal node `u1#hi<i>`, then `u1#lo<i>` (no `lo` in the last section,
//!   whose `lo` side is its `hi` node);
//! - resistors `u1#rlo<i>` (`lo` side) and `u1#rhi<i>` (`hi` side);
//! - capacitors `u1#clo<i>` and, except in the last section, `u1#chi<i>` to the
//!   reference terminal, or diodes `u1#dlo<i>`/`u1#dhi<i>` (anode on the line,
//!   cathode on the reference) sharing the generated model `u1#diodemod`.
//!
//! The internal nodes are ordinary circuit nodes, not device-internal ones: C's
//! default save set (`outitf.c`) keeps them, so rawfiles and plots carry
//! `v(u1#hi1)`, `v(u1#lo1)`, … exactly as ngspice writes them, and the
//! generated elements are observable as `@u1#rlo1[...]` like any resistor.
//! The instance `u1` itself answers `urcask.c`'s `@u1[l]` and `@u1[n]` (the
//! computed section count); its node-number asks are explicit gaps.
//!
//! # Section values (`urcsetup.c`)
//!
//! With `p = K`, `r0 = L*RPERL`, `c0 = L*CPERL`, `i0 = L*ISPERL`:
//!
//! - `lumps = n` when given, else `max(3, trunc(ln(wnorm*((p-1)/p)^2)/ln p))`
//!   with `wnorm = FMAX*r0*c0*2*pi`, and 3 whenever `wnorm < 35`;
//! - `r1 = r0*(p-1)/(2*p^lumps - 2)`,
//!   `c1 = c0*(p-1)/(p^(lumps-1)*(p+1) - 2)`, `i1` likewise from `i0`, and
//!   `rd = L*lumps*RSPERL` (the diode model's `RS`);
//! - section `i` uses `r = prop*r1`, `c = prop*c1` and diode `area = prop`,
//!   with `prop = p^(i-1)` accumulated by repeated multiplication as C does.
//!
//! Section normalization uses positive sums of the emitted geometric
//! weights, avoiding cancellation at K near one. Automatic section-count
//! selection and section ordering follow C.
//!
//! # Deliberate divergences
//!
//! C accepts degenerate inputs that it then simulates as something else, or
//! not at all. The port refuses them with explicit errors instead:
//!
//! - a missing or nonpositive `l` (C keeps length 0: zero capacitors and
//!   resistors clamped to `RESMIN`);
//! - `n < 1` (C then builds no sections, leaving the terminals unconnected);
//! - `K == 1` (C divides 0 by 0) or `K <= 0`;
//! - a nonpositive `RPERL`, a nonpositive `ISPERL` (the diode needs `IS > 0`)
//!   and, without `ISPERL`, a zero `CPERL` (zero-valued capacitors);
//! - section counts above [`MAX_LUMPS`] (a resource bound; C has none) and
//!   any section value that is not finite and positive;
//! - a `level` setter or any setter outside `URCmPTable` (C warns and ignores).
//!
//! `RSPERL` without `ISPERL` is accepted and has no effect, exactly as in C
//! (it only parameterises the generated diode model).

// C-compatible numerical expressions are kept in their reference order:
// Clippy's fused multiply-add suggestions change IEEE-754 rounding.

use std::collections::BTreeSet;

use super::elaboration::{ElaborationSize, reserve, resource_error};
use crate::devices::linear::LinearContext;
use crate::devices::models::{ModelContext, ModelFamily, ModelResolver, PreparationKey};
use crate::devices::rlc::{Capacitor, Resistor};
use crate::devices::schema::{ScalarDomain, ScalarParameter, ScalarSchema, ScalarUnit};
use crate::devices::traits::{Device, StampContext};
use crate::maths::Vector;
use crate::netlist::ast::{DeviceInstance, ModelCard, ParameterAssignment, ParameterKind};
use crate::primitives::{NodeAppend, NodeTable, Real, SourceLoc, SpiceError, SpiceResult};

/// The most sections one instance may expand into. C has no limit; the bound
/// keeps a mistyped `n=` or an extreme `FMAX` from building an unbounded
/// ladder.
pub const MAX_LUMPS: u16 = 10_000;

/// `urc.c` `URCmPTable` with `urcsetup.c`'s defaults. `ISPERL` has no default:
/// whether it is given selects the diode ladder.
static MODEL: ScalarSchema<'static> = ScalarSchema::new(&[
    scalar(
        "k",
        ScalarUnit::Dimensionless,
        ScalarDomain::Positive,
        Some(1.5),
    ),
    scalar("fmax", ScalarUnit::Hertz, ScalarDomain::Finite, Some(1e9)),
    scalar(
        "rperl",
        ScalarUnit::OhmPerMetre,
        ScalarDomain::Positive,
        Some(1000.),
    ),
    scalar(
        "cperl",
        ScalarUnit::FaradPerMetre,
        ScalarDomain::NonNegative,
        Some(1e-12),
    ),
    scalar(
        "isperl",
        ScalarUnit::AmperePerMetre,
        ScalarDomain::Positive,
        None,
    ),
    scalar(
        "rsperl",
        ScalarUnit::OhmPerMetre,
        ScalarDomain::NonNegative,
        Some(0.),
    ),
]);

/// `urc.c` `URCpTable` setters: `l` (`IF_REAL`) and `n` (`IF_INTEGER`, range
/// checked after rounding).
static INSTANCE: ScalarSchema<'static> = ScalarSchema::new(&[
    scalar("l", ScalarUnit::Metre, ScalarDomain::Positive, None),
    scalar("n", ScalarUnit::Dimensionless, ScalarDomain::Finite, None),
]);

const fn scalar(
    name: &'static str,
    unit: ScalarUnit,
    domain: ScalarDomain,
    default: Option<Real>,
) -> ScalarParameter {
    ScalarParameter {
        name,
        unit,
        domain,
        default,
    }
}

/// Distributed physical parameters used to construct one URC ladder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UrcMaterial {
    /// Geometric section ratio.
    pub ratio: Real,
    /// Maximum frequency used for automatic section count.
    pub fmax: Real,
    /// Resistance per metre.
    pub rperl: Real,
    /// Capacitance per metre.
    pub cperl: Real,
    /// Saturation current per metre, if the diode ladder is selected.
    pub isperl: Option<Real>,
    /// Diode series resistance per metre.
    pub rsperl: Real,
}

/// The validated, expanded geometry of one URC instance (`urcsetup.c`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UrcSections {
    /// Line length `l` in metres.
    pub length: Real,
    /// Number of lumped sections.
    pub lumps: u16,
    /// Geometric ratio `K` between neighbouring sections.
    pub ratio: Real,
    /// First-section resistance `r1` in ohms.
    pub resistance: Real,
    /// First-section capacitance `c1` in farads (the diode `CJO` on the
    /// diode ladder).
    pub capacitance: Real,
    /// Diode ladder: first-section saturation current `i1` in amperes and
    /// the series resistance `rd` in ohms. `None` for the capacitor ladder.
    pub diode: Option<(Real, Real)>,
}

impl UrcSections {
    /// Applies `urcsetup.c` to validated model and instance values.
    ///
    /// `lumps` is the rounded `n=` setter, if any. `isperl` selects the diode
    /// ladder.
    ///
    /// # Errors
    /// The degenerate inputs listed in the module documentation.
    pub fn new(length: Real, lumps: Option<i64>, material: UrcMaterial) -> SpiceResult<Self> {
        let UrcMaterial {
            ratio: p,
            fmax,
            rperl,
            cperl,
            isperl,
            rsperl,
        } = material;
        let invalid = |message: String| SpiceError::circuit(format!("URC: {message}"));
        let ratio_delta = p - 1.;
        if !(p.is_finite() && p > 0.) || ratio_delta == 0. {
            return Err(invalid(format!(
                "K must be positive and different from 1, got {p} (urcsetup.c divides by K-1)"
            )));
        }
        let r0 = length * rperl;
        let c0 = length * cperl;
        let i0 = isperl.map(|isperl| length * isperl);
        let lumps = if let Some(given) = lumps {
            if given < 1 {
                return Err(invalid(format!(
                    "n={given} builds no sections (C leaves the terminals unconnected)"
                )));
            }
            u16::try_from(given)
                .ok()
                .filter(|&n| n <= MAX_LUMPS)
                .ok_or_else(|| {
                    invalid(format!(
                        "n={given} sections exceed the port's bound of {MAX_LUMPS}"
                    ))
                })?
        } else {
            let wnorm = fmax * r0 * c0 * 2.0 * std::f64::consts::PI;
            if wnorm < 35. {
                3
            } else {
                let ratio = ratio_delta / p;
                let count = 3.0_f64.max((wnorm * (ratio * ratio)).log(p));
                // C truncates toward zero after computing the real section
                // count. Reject counts above the bound before truncating.
                if !count.is_finite() || count > Real::from(MAX_LUMPS) {
                    return Err(invalid(format!(
                        "FMAX={fmax} needs {count} sections, more than {MAX_LUMPS}"
                    )));
                }
                crate::primitives::truncating_signed_integer::<u16>(count)
                    .ok_or_else(|| invalid(format!("invalid section count {count}")))?
            }
        };
        let n = Real::from(lumps);
        // Scale by the largest emitted weight, then sum the positive
        // weights. C/IS has one central section; R has two.
        let largest = if p > 1. {
            (1..lumps).fold(1., |prop, _| prop * p)
        } else {
            1.
        };
        if !largest.is_finite() {
            return Err(invalid("nonfinite section propagation factor".into()));
        }
        let mut prop = 1.;
        let mut sum = 0.;
        let mut correction = 0.;
        for _ in 1..lumps {
            let weight = prop / largest;
            let corrected = weight - correction;
            let next = sum + corrected;
            correction = (next - sum) - corrected;
            sum = next;
            prop *= p;
        }
        let center = prop / largest;
        let rden = 2. * (sum + center);
        // Scaling the bounded nonnegative sum by two is exact in binary64.
        // Fusing that multiplication cannot change the rounded denominator.
        let cden = 2.0_f64.mul_add(sum, center);
        let r1 = (r0 / largest) / rden;
        let c1 = (c0 / largest) / cden;
        let diode = i0.map(|i0| ((i0 / largest) / cden, length * n * rsperl));
        let sections = Self {
            length,
            lumps,
            ratio: p,
            resistance: r1,
            capacitance: c1,
            diode,
        };
        sections.validate()?;
        Ok(sections)
    }

    fn validate(&self) -> SpiceResult<()> {
        let invalid = |message: String| SpiceError::circuit(format!("URC: {message}"));
        // Every section value must be usable, not only the first.
        let mut prop: Real = 1.;
        for section in 1..=self.lumps {
            let r = prop * self.resistance;
            let c = prop * self.capacitance;
            if !(r.is_finite() && r > 0.) {
                return Err(invalid(format!(
                    "section {section} resistance {r} is not finite and positive"
                )));
            }
            match self.diode {
                None if !(c.is_finite() && c > 0.) => {
                    return Err(invalid(format!(
                        "section {section} capacitance {c} is not finite and positive \
                         (CPERL must be positive without ISPERL)"
                    )));
                }
                Some((i1, rd)) => {
                    let is = prop * i1;
                    let nonnegative = |x: Real| x.is_finite() && x >= 0.;
                    let positive = |x: Real| x.is_finite() && x > 0.;
                    if !(nonnegative(c) && positive(is) && positive(prop) && nonnegative(rd)) {
                        return Err(invalid(format!(
                            "section {section} diode values (cjo={c}, is={is}, area={prop}, \
                             rs={rd}) are not usable"
                        )));
                    }
                }
                None => {}
            }
            prop *= self.ratio;
        }
        Ok(())
    }
}

/// Immutable declaration data with model defaults in C's application order.
struct ModelInputs {
    values: crate::devices::schema::ScalarValues,
    defaults: Vec<ParameterAssignment>,
}

impl ModelInputs {
    fn read(card: &ModelCard) -> SpiceResult<Self> {
        let mut setters = Vec::with_capacity(card.parameters.len());
        for parameter in &card.parameters {
            if parameter.kind == ParameterKind::Flag && parameter.name == "urc" {
                continue; // URC_MOD_URC: a no-op type flag (urcmpar.c).
            }
            if parameter.name.eq_ignore_ascii_case("level") {
                return Err(SpiceError::Unsupported {
                    feature: "level on a urc model (URCmPTable has no level; C ignores it)".into(),
                    location: Some(parameter.location.clone()),
                });
            }
            setters.push(parameter);
        }
        // `inpgmod.c::create_model`: `l`/`n` on the `.model` card are instance
        // defaults there, applied before the instance card's own setters.
        let (setters, model_defaults) =
            crate::devices::schema::split_model_setters(setters, &MODEL, &INSTANCE);
        let m = MODEL.validate(setters, &card.location)?;
        Ok(Self {
            values: m,
            defaults: model_defaults.into_iter().cloned().collect(),
        })
    }
}

/// Validated section arithmetic and provenance, without allocating ladder
/// nodes, devices or state. Every device in this plan has an exact size.
pub(super) struct UrcPlan {
    sections: UrcSections,
    model_location: SourceLoc,
}

impl UrcPlan {
    pub(super) fn prepare(
        instance: &DeviceInstance,
        models: &ModelResolver<'_>,
        context: &ModelContext,
    ) -> SpiceResult<Self> {
        context.validate(&instance.location)?;
        if instance.nodes.len() != 3 {
            return Err(SpiceError::circuit(format!(
                "URC {} needs three terminals",
                instance.name
            )));
        }
        let Some(model) = models.resolve(instance)? else {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!("URC {} requires a model", instance.name),
            ));
        };
        if model.family() != ModelFamily::Urc {
            return Err(SpiceError::parse(
                instance.location.clone(),
                format!("URC {} needs a urc model", instance.name),
            ));
        }
        let card = model.card();
        let inputs = model.prepare(PreparationKey::Inputs, || ModelInputs::read(card))?;
        let m = &inputs.values;
        let i = INSTANCE.validate(
            inputs.defaults.iter().chain(&instance.parameters),
            &instance.location,
        )?;
        let value = |name: &str| m.get(name).map(|v| v.value);
        let Some(length) = i.get("l").map(|v| v.value) else {
            return Err(SpiceError::Unsupported {
                feature: format!(
                    "URC {} without l= (C uses length 0: zero-valued elements)",
                    instance.name
                ),
                location: Some(instance.location.clone()),
            });
        };
        let lumps = match i.get("n") {
            None => None,
            Some(n) => Some(integer(n.value, n.location.as_ref(), &instance.location)?),
        };
        let required = |name: &str| {
            value(name).ok_or_else(|| {
                SpiceError::parse(card.location.clone(), format!("missing default for {name}"))
            })
        };
        let sections = UrcSections::new(
            length,
            lumps,
            UrcMaterial {
                ratio: required("k")?,
                fmax: required("fmax")?,
                rperl: required("rperl")?,
                cperl: required("cperl")?,
                isperl: value("isperl"),
                rsperl: required("rsperl")?,
            },
        )
        .map_err(|error| match error {
            SpiceError::Circuit { message } => SpiceError::parse(
                instance.location.clone(),
                format!("{}: {message}", instance.name),
            ),
            other => other,
        })?;
        Ok(Self {
            sections,
            model_location: card.location.clone(),
        })
    }

    pub(super) fn size(&self, location: &SourceLoc) -> SpiceResult<ElaborationSize> {
        let multiply = |a: usize, b: usize| {
            a.checked_mul(b)
                .ok_or_else(|| resource_error(Some(location), "URC expansion size overflows"))
        };
        let lumps = usize::from(self.sections.lumps);
        // The final section shares its high/low node and has one shunt.
        // Marker + 2L resistors + (2L - 1) shunts = 4L records.
        let shunts = multiply(2, lumps)?
            .checked_sub(1)
            .ok_or_else(|| resource_error(Some(location), "URC has no sections"))?;
        let (primes, states) = match self.sections.diode {
            Some((_, rd)) => (
                if rd > 0. { shunts } else { 0 },
                super::nonlinear::DIODE_STATE_COUNT,
            ),
            None => (0, super::rlc::REACTIVE_STATE_COUNT),
        };
        let nodes = shunts
            .checked_add(primes)
            .ok_or_else(|| resource_error(Some(location), "URC node count overflows"))?;
        Ok(ElaborationSize::new(
            multiply(4, lumps)?,
            nodes,
            multiply(shunts, states)?,
        ))
    }

    pub(super) fn bind(
        self,
        instance: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        context: &ModelContext,
        deck_nodes: &BTreeSet<String>,
    ) -> SpiceResult<Vec<Box<dyn Device>>> {
        let size = self.size(&instance.location)?;
        build(
            instance,
            &self.sections,
            &self.model_location,
            nodes,
            context,
            deck_nodes,
            size.devices,
        )
    }
}

/// `INPgetValue(IF_INTEGER)`: `(int) floor(0.5 + value)`, range checked.
fn integer(value: Real, at: Option<&SourceLoc>, owner: &SourceLoc) -> SpiceResult<i64> {
    crate::primitives::c_integer(value).ok_or_else(|| SpiceError::Unsupported {
        feature: format!("URC n={value} is outside the C integer range"),
        location: Some(at.unwrap_or(owner).clone()),
    })
}

fn build(
    instance: &DeviceInstance,
    sections: &UrcSections,
    model_location: &SourceLoc,
    nodes: &mut NodeAppend<'_>,
    context: &ModelContext,
    deck_nodes: &BTreeSet<String>,
    device_count: usize,
) -> SpiceResult<Vec<Box<dyn Device>>> {
    let name = &instance.name;
    // The diode ladder's generated model (`<name>#diodemod`: cjo, rs, is set
    // in that order by URCsetup); every diode references it.
    let diode_model = sections
        .diode
        .map(|(i1, rd)| {
            crate::devices::nonlinear::UrcDiodeModel::new(
                format!("{name}#diodemod"),
                sections.capacitance,
                rd,
                i1,
                model_location,
            )
        })
        .transpose()?;
    nodes.transaction(|nodes| {
        // The terminals exist before setup in C (INP2U binds them at parse time).
        let [mut left_end, mut right_end, reference] = nodes.intern_array(&instance.nodes)?;
        let fresh = |staged: &mut NodeAppend<'_>, suffix: String| {
            let node = format!("{name}#{suffix}");
            // C's CKTmkVolt fails (E_EXISTS) on a name the deck already uses,
            // whichever card comes first.
            if staged.get(&node).is_some()
                || deck_nodes.contains(&NodeTable::canonical_name(&node, staged.auto_gnd()))
            {
                return Err(SpiceError::circuit(format!(
                    "URC internal-node name collision: {node}"
                )));
            }
            staged.intern(&node)
        };
        let mut devices: Vec<Box<dyn Device>> = Vec::new();
        reserve(&mut devices, device_count, Some(&instance.location))?;
        // C keeps the URC instance itself (created by INP2U, before setup) next
        // to the elements URCsetup generates.
        devices.push(Box::new(UrcLine {
            name: name.clone(),
            length: sections.length,
            lumps: sections.lumps,
        }));
        let mut prop: Real = 1.;

        for section in 1..=sections.lumps {
            let high_node = fresh(nodes, format!("hi{section}"))?;
            let low_node = if section == sections.lumps {
                high_node
            } else {
                fresh(nodes, format!("lo{section}"))?
            };
            let r = prop * sections.resistance;
            let c = prop * sections.capacitance;
            let terminals = [left_end, low_node];
            devices.push(Box::new(Resistor::new(
                format!("{name}#rlo{section}"),
                terminals,
                r,
            )?));
            let terminals = [high_node, right_end];
            devices.push(Box::new(Resistor::new(
                format!("{name}#rhi{section}"),
                terminals,
                r,
            )?));
            let shunts = [
                Some(("lo", low_node)),
                (section != sections.lumps).then_some(("hi", high_node)),
            ];
            for (side, node) in shunts.into_iter().flatten() {
                let terminals = [node, reference];
                if let Some(model) = &diode_model {
                    devices.push(model.bind_section(
                        &format!("{name}#d{side}{section}"),
                        prop,
                        &instance.location,
                        nodes,
                        terminals,
                        context,
                    )?);
                } else {
                    devices.push(Box::new(Capacitor::new(
                        format!("{name}#c{side}{section}"),
                        terminals,
                        c,
                        None,
                    )?));
                }
            }
            prop *= sections.ratio;
            left_end = low_node;
            right_end = high_node;
        }
        Ok(devices)
    })
}

/// An expanded URC line instance with no direct matrix contribution.
///
/// The URC instance itself, as C keeps it after `URCsetup`: a device with
/// no terminals and no load (`urcinit.c`: `DEVload`, `DEVacLoad`,
/// `DEVpzLoad`, `DEVnoise` and `DEVdisto` are all `NULL`). It answers
/// `urcask.c`'s `l` and `n` asks and makes the analyses that would treat the
/// line differently from its generated elements fail explicitly.
#[derive(Debug, Clone)]
pub struct UrcLine {
    name: String,
    length: Real,
    lumps: u16,
}

impl UrcLine {
    /// The line length `l` in metres.
    #[must_use = "the returned physical length determines the distributed resistance and capacitance scaling"]
    pub const fn length(&self) -> Real {
        self.length
    }

    /// The number of sections the line was expanded into.
    #[must_use = "the returned count identifies the number of sections in the expanded circuit"]
    pub const fn lumps(&self) -> u16 {
        self.lumps
    }
}

impl Device for UrcLine {
    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        'u'
    }

    fn terminals(&self) -> &[crate::primitives::NodeId] {
        &[]
    }

    /// No load: the generated elements carry the line.
    fn stamp(&self, _context: &mut StampContext<'_>) -> SpiceResult<()> {
        Ok(())
    }

    /// As [`Device::stamp`].
    fn assemble_linear(&self, _context: &mut LinearContext<'_>) -> SpiceResult<()> {
        Ok(())
    }

    /// C cannot run `.pz` with a URC line: `DEVpzSetup` is `URCsetup`, which
    /// tries to create the generated elements a second time and aborts the
    /// analysis ("device already exists"). The port refuses explicitly
    /// instead of producing poles C never computes.
    fn assemble_pole_zero(
        &self,
        _context: &mut LinearContext<'_>,
        _bias: &Vector,
    ) -> SpiceResult<()> {
        Err(SpiceError::Unsupported {
            feature: format!(
                "pole-zero analysis with URC line {} (C aborts: urcinit.c DEVpzSetup re-runs \
                 URCsetup, 'device already exists')",
                self.name
            ),
            location: None,
        })
    }

    /// Noiseless: `DEVnoise = NULL` (`urcinit.c`); the generated resistors
    /// and diodes carry the line's noise.
    fn noise(
        &self,
        _context: &crate::devices::noise::NoiseContext<'_>,
        _sources: &mut Vec<crate::devices::noise::NoiseSource>,
    ) -> SpiceResult<crate::devices::noise::DeviceNoise<'_>> {
        Ok(crate::devices::noise::DeviceNoise::Noiseless)
    }

    /// Linear in `.disto`: `DEVdisto = NULL`; the generated elements enter
    /// through their own routines.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    /// `urcask.c`: `l` and the (possibly computed) `n`. The node-number asks
    /// (`pos_node`, `neg_node`, `gnd`) are not observable.
    fn observation_parameter(
        &self,
        keyword: &str,
        _context: &ModelContext,
    ) -> SpiceResult<Option<Real>> {
        Ok(match keyword {
            "l" => Some(self.length),
            "n" => Some(Real::from(self.lumps)),
            _ => None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sections(length: Real, lumps: Option<i64>, isperl: Option<Real>) -> UrcSections {
        UrcSections::new(
            length,
            lumps,
            UrcMaterial {
                ratio: 1.5,
                fmax: 1e9,
                rperl: 1000.,
                cperl: 1e-12,
                isperl,
                rsperl: 10.,
            },
        )
        .unwrap()
    }

    #[test]
    fn short_lines_get_three_sections() {
        // wnorm = 1e9 * 50 * 5e-14 * 2 pi << 35.
        let s = sections(50e-6, None, None);
        assert_eq!(s.lumps, 3);
        // r1 = r0 (p-1) / (2 p^3 - 2), c1 = c0 (p-1) / (p^2 (p+1) - 2).
        let r0 = 50e-6 * 1000.;
        let c0 = 50e-6 * 1e-12;
        assert_eq!(s.resistance, (r0 * 0.5) / ((2. * 1.5f64.powf(3.)) - 2.));
        assert_eq!(s.capacitance, (c0 * 0.5) / (1.5f64.powf(2.) * 2.5 - 2.));
        assert!(s.diode.is_none());
    }

    #[test]
    fn total_resistance_and_capacitance_are_preserved() {
        // Both halves of the ladder sum r1 * (1 + p + ... + p^(n-1)), so the
        // series resistance is r0 exactly in real arithmetic; the shunt total
        // c1 * (2 (1 + ... + p^(n-2)) + p^(n-1)) is c0.
        for lumps in [1, 2, 3, 7] {
            let s = sections(1e-3, Some(lumps), Some(1e-15));
            let p = s.ratio;
            let mut prop = 1.;
            let (mut r, mut c) = (0., 0.);
            for section in 1..=s.lumps {
                r += 2. * prop * s.resistance;
                c += prop * s.capacitance * if section == s.lumps { 1. } else { 2. };
                prop *= p;
            }
            assert!((r - 1.).abs() < 1e-12, "{lumps}: {r}");
            assert!((c - 1e-15).abs() < 1e-27, "{lumps}: {c}");
            let (i1, rd) = s.diode.unwrap();
            assert!((i1 / s.capacitance - 1e-15 / 1e-12).abs() < 1e-12);
            assert_eq!(rd, 1e-3 * Real::from(u16::try_from(lumps).unwrap()) * 10.);
        }
    }

    #[test]
    fn near_unity_ratios_conserve_geometric_totals() {
        for ratio in [
            1_f64.next_down(),
            1_f64.next_up(),
            1. + 1e-9,
            1. - 1e-9,
            0.5,
            1.5,
        ] {
            for lumps in [1, 2, 3, 17, 128] {
                let s = UrcSections::new(
                    1.,
                    Some(lumps),
                    UrcMaterial {
                        ratio,
                        fmax: 1e9,
                        rperl: 1.,
                        cperl: 1.,
                        isperl: Some(1.),
                        rsperl: 0.,
                    },
                )
                .unwrap();
                let mut prop = 1.;
                let (mut resistance, mut capacitance, mut saturation) = (0., 0., 0.);
                let (i1, _) = s.diode.unwrap();
                for section in 1..=lumps {
                    let multiplicity = if section == lumps { 1. } else { 2. };
                    resistance += 2. * prop * s.resistance;
                    capacitance += multiplicity * prop * s.capacitance;
                    saturation += multiplicity * prop * i1;
                    prop *= ratio;
                }
                let bound = 2. * Real::from(u32::try_from(lumps).unwrap()) * Real::EPSILON;
                for total in [resistance, capacitance, saturation] {
                    assert!((total - 1.).abs() <= bound, "K={ratio} n={lumps}: {total}");
                }
            }
        }
    }

    #[test]
    fn normalization_does_not_overflow_on_a_finite_large_section_weight() {
        let s = UrcSections::new(
            1.,
            Some(2),
            UrcMaterial {
                ratio: 1e308,
                fmax: 1e9,
                rperl: 1.,
                cperl: 1.,
                isperl: None,
                rsperl: 0.,
            },
        )
        .unwrap();
        assert!((2. * (s.resistance + 1e308 * s.resistance) - 1.).abs() <= 4. * Real::EPSILON);
        assert!((2. * s.capacitance + 1e308 * s.capacitance - 1.).abs() <= 4. * Real::EPSILON);
    }

    #[test]
    fn long_lines_follow_the_fmax_rule() {
        // wnorm = 1e9 * 1e3 * 1e-9 * 2 pi = 6283; ln(6283 / 9) / ln 1.5 = 16.15.
        let s = UrcSections::new(
            1.,
            None,
            UrcMaterial {
                ratio: 1.5,
                fmax: 1e9,
                rperl: 1e3,
                cperl: 1e-9,
                isperl: None,
                rsperl: 0.,
            },
        )
        .unwrap();
        assert_eq!(s.lumps, 16);
    }

    #[test]
    fn degenerate_inputs_are_refused() {
        let base = |k: Real, lumps: Option<i64>, cperl: Real| {
            UrcSections::new(
                1e-3,
                lumps,
                UrcMaterial {
                    ratio: k,
                    fmax: 1e9,
                    rperl: 1e3,
                    cperl,
                    isperl: None,
                    rsperl: 0.,
                },
            )
        };
        assert!(base(1., None, 1e-12).is_err());
        assert!(base(0., None, 1e-12).is_err());
        assert!(base(1.5, Some(0), 1e-12).is_err());
        assert!(base(1.5, Some(-2), 1e-12).is_err());
        assert!(base(1.5, Some(i64::from(MAX_LUMPS) + 1), 1e-12).is_err());
        assert!(base(1.5, Some(i64::MAX), 1e-12).is_err());
        assert!(base(1.5, None, 0.).is_err());
        // A huge ratio overflows p^n: refused, never a zero resistor.
        assert!(base(1e300, Some(5), 1e-12).is_err());
        // K below one is legal in C: sections shrink toward the middle.
        let s = base(0.5, Some(4), 1e-12).unwrap();
        assert!(s.resistance > 0. && s.capacitance > 0.);
    }

    #[test]
    fn exact_section_count_bound_is_preserved() {
        let material = UrcMaterial {
            ratio: 1_f64.next_up(),
            fmax: 1e9,
            rperl: 1.,
            cperl: 1e-12,
            isperl: None,
            rsperl: 0.,
        };
        let sections = UrcSections::new(1., Some(i64::from(MAX_LUMPS)), material).unwrap();
        assert_eq!(sections.lumps, MAX_LUMPS);
        assert!(UrcSections::new(1., Some(i64::from(MAX_LUMPS) + 1), material).is_err());
    }

    #[test]
    fn integer_rounding_follows_inpgval() {
        let at = SourceLoc::new(std::path::PathBuf::from("t.cir"), 1, 1);
        assert_eq!(integer(2.5, None, &at).unwrap(), 3);
        assert_eq!(integer(2.49, None, &at).unwrap(), 2);
        assert_eq!(integer(-0.5, None, &at).unwrap(), 0);
        assert!(integer(1e12, None, &at).is_err());
    }

    #[test]
    fn late_generated_diode_prime_collision_rolls_back_whole_ladder() {
        use crate::netlist::{Parser, source::parse_deck_text};
        use crate::primitives::NodeKind;
        use std::path::Path;

        let netlist = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("urc.cir"),
                "t\nu1 in out 0 m l=1m n=3\n.model m urc isperl=1e-15 rsperl=10\n.end\n",
            ))
            .unwrap();
        let models = ModelResolver::new(&netlist.models).unwrap();
        let mut nodes = NodeTable::new();
        let existing = nodes.intern("u1#dlo3#internal").unwrap();
        nodes.set_kind(existing, NodeKind::Internal);
        let before = nodes.nodes().to_vec();
        let error = nodes
            .transaction(|nodes| {
                UrcPlan::prepare(&netlist.devices[0], &models, &ModelContext::default())?.bind(
                    &netlist.devices[0],
                    nodes,
                    &ModelContext::default(),
                    &BTreeSet::new(),
                )
            })
            .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("diode internal-node name collision"),
            "{error}"
        );
        assert_eq!(nodes.nodes(), before);
        assert_eq!(nodes.get("u1#dlo3#internal"), Some(existing));
    }
}
