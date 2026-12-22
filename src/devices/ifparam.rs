//! Shared input plumbing for the Berkeley short-channel models.
//!
//! BSIM3 and BSIM4 describe their parameters with the same `IFparm` tables and
//! their setters with the same one-destination-per-case form, so the ordered,
//! provenance-preserving projection lives here once. Each device supplies a
//! [`Device`] descriptor: its generated tables, the diagnostic reference, the
//! IC component order and its own model-level real conversion
//! (`*mpar.c` TNOM/doping thresholds).
use std::collections::HashMap;
use std::sync::{Arc, OnceLock};

use crate::devices::schema::{ScalarUnit, ascii_key, finite_literal};
use crate::netlist::ast::{ParameterAssignment, ParameterKind};
use crate::primitives::{Real, SourceLoc, SpiceError, SpiceResult};

/// One device family's generated tables and conversion rules.
///
/// Compared by identity: two `Inputs` are equal when they were built from the
/// same device descriptor and carry the same applied setters.
pub(super) struct Device {
    /// Diagnostic reference for the C setter file, e.g. `bsim3/b3.c`.
    pub(crate) reference: &'static str,
    /// Generated model table, in C order.
    pub(super) model: ParameterTable,
    /// Generated instance table, in C order.
    pub(super) instance: ParameterTable,
    /// `TABLE:keyword` rows C marks `IF_UNINTERESTING`.
    pub(crate) uninteresting: &'static [&'static str],
    /// The IC vector's component keywords, in C's fallthrough order.
    pub(crate) ic_names: [&'static str; 3],
    /// Model-level real setter conversion (`*mpar.c`).
    pub(crate) model_real: fn(&Parameter, Real, &SourceLoc) -> SpiceResult<Real>,
}

impl std::fmt::Debug for Device {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Device")
            .field("reference", &self.reference)
            .finish_non_exhaustive()
    }
}

impl PartialEq for Device {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
    }
}

/// Compiled lookup over a generated table, retaining first descriptor and
/// original alias spelling. Each static device owns its two table indexes.
pub(super) struct ParameterTable {
    definitions: &'static [Parameter],
    names: OnceLock<HashMap<&'static str, &'static Parameter>>,
}

impl ParameterTable {
    pub(super) const fn new(definitions: &'static [Parameter]) -> Self {
        Self {
            definitions,
            names: OnceLock::new(),
        }
    }

    pub(super) fn get(&self, name: &str) -> Option<&'static Parameter> {
        let names = self.names.get_or_init(|| {
            let mut names = HashMap::with_capacity(self.definitions.len());
            for definition in self.definitions {
                names.entry(definition.name).or_insert(definition);
            }
            names
        });
        names.get(ascii_key(name).as_ref()).copied()
    }
}

/// A setup message C prints (to stderr or `b3v33check.log`) instead of
/// returning it. Not a substitute for the eventual load diagnostics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diagnostic {
    /// True for C's `Fatal_Flag` checks, which stop setup.
    pub fatal: bool,
    /// C's message text, without a trailing newline.
    pub message: String,
    /// Upstream file/function.
    pub c_reference: &'static str,
}

impl Diagnostic {
    /// A warning: C reports it and continues.
    #[must_use = "the warning must be retained to report a nonfatal parameter diagnostic"]
    pub fn warning(message: impl Into<String>, c_reference: &'static str) -> Self {
        Self {
            fatal: false,
            message: message.into(),
            c_reference,
        }
    }
    /// A fatal check: C reports it and fails setup.
    #[must_use = "the fatal diagnostic must be propagated to reject invalid parameters"]
    pub fn fatal(message: impl Into<String>, c_reference: &'static str) -> Self {
        Self {
            fatal: true,
            message: message.into(),
            c_reference,
        }
    }
}

/// The input value type declared by the C `IFparm` table, not a guessed unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputType {
    /// `IF_REAL`, finite in the Rust projection.
    Real,
    /// `IF_INTEGER`, `floor(value + 0.5)` with checked i32 conversion.
    Integer,
    /// `IF_FLAG`, a bare keyword (C supplies integer 1).
    Flag,
    /// `IF_STRING`, preserving the version spelling instead of parsing a number.
    String,
    /// `IF_REALVEC`, the IC vector expanded into its scalar component setters.
    RealVector,
}

/// C's public interface access, including ask-only rows that are not setters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Access {
    /// IP: settable, not askable.
    Input,
    /// OP: askable, not settable.
    Output,
    /// IOP/IOPR: settable and askable.
    ReadWrite,
}

/// One generated `b3.c` table entry, in C declaration order. Destination names
/// are factual identifiers, not copied C source or executable field access.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Parameter {
    /// Public keyword, including redundant aliases.
    pub name: &'static str,
    /// First keyword with this ID; aliases share last-set precedence.
    pub canonical: &'static str,
    /// Numeric `IFparm` identifier from `bsim3def.h`.
    pub id: u16,
    /// C's symbolic identifier, for audits and future setter integration.
    pub c_id: &'static str,
    /// Setter destination; absent for ask-only rows and the aggregate IC vector.
    pub c_field: Option<&'static str>,
    /// C's given-bit destination, absent when the setter writes none.
    pub c_given: Option<&'static str>,
    /// C's input data type.
    pub input_type: InputType,
    /// Read/write capability.
    pub access: Access,
    /// Whether the table macro marks this a redundant alias (IOPR).
    pub redundant: bool,
}

impl Parameter {
    #[expect(
        clippy::too_many_arguments,
        reason = "generated IFparm rows mirror nine independently audited schema fields in declaration order"
    )] // Generated, reviewable IFparm records.
    pub(crate) const fn new(
        name: &'static str,
        canonical: &'static str,
        id: u16,
        c_id: &'static str,
        c_field: Option<&'static str>,
        c_given: Option<&'static str>,
        input_type: InputType,
        access: Access,
        redundant: bool,
    ) -> Self {
        Self {
            name,
            canonical,
            id,
            c_id,
            c_field,
            c_given,
            input_type,
            access,
            redundant,
        }
    }

    /// Reviewed input units for the unambiguous initial subset. `None` means
    /// not audited yet, **not dimensionless**. In particular mobility and
    /// geometry-binning coefficients need the setup phase's unit conventions.
    #[must_use = "the expected input unit determines how the supplied scalar is interpreted"]
    pub fn input_unit(&self) -> Option<ScalarUnit> {
        use ScalarUnit as U;
        match self.canonical {
            "l" | "w" | "pd" | "ps" | "tox" | "toxm" | "xj" | "xt" | "w0" | "nlx" | "lmin"
            | "lmax" | "wmin" | "wmax" | "lint" | "wint" | "xl" | "xw" => Some(U::Metre),
            "ad" | "as" => Some(U::SquareMetre),
            "icvds" | "icvgs" | "icvbs" | "vth0" | "vbx" | "vbm" | "voff" | "vfb" | "vfbcv" => {
                Some(U::Volt)
            }
            "tnom" => Some(U::Celsius),
            "nsub" | "nch" | "ngate" => Some(U::PerCubicCentimetre),
            "cgso" | "cgdo" | "cgbo" | "cjsw" | "cjswg" => Some(U::FaradPerMetre),
            "cj" => Some(U::FaradPerSquareMetre),
            "js" => Some(U::AmperePerSquareMetre),
            "rsh" => Some(U::Ohm),
            "m" | "nrd" | "nrs" | "mulu0" => Some(U::Dimensionless),
            _ if matches!(self.input_type, InputType::Flag | InputType::Integer) => {
                Some(U::Dimensionless)
            }
            _ => None,
        }
    }
}

/// An explicit input after `b3mpar.c`/`b3par.c` setter conversion, not after
/// setup or temperature processing. The AST retains the original spelling.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// Finite scalar; TNOM is stored in Kelvin, as in `BSIM3mParam`.
    Real(Real),
    /// Checked C integer setter value.
    Integer(i32),
    /// Bare `IF_FLAG` input.
    Flag(bool),
    /// Unchanged bare string spelling.
    String(String),
    /// Aggregate IC setter for a family without public scalar IC keywords.
    InitialConditions(Vec<Real>),
}

/// One applied setter and its source, including repeated and alias setters.
#[derive(Debug, Clone, PartialEq)]
pub struct AppliedParameter {
    /// Descriptor of the keyword actually used, not just its canonical alias.
    pub parameter: &'static Parameter,
    /// The value stored by the setter.
    pub value: Value,
    /// Source of the original assignment (or IC component).
    pub location: SourceLoc,
}

/// Ordered explicit inputs. No zero/default values are fabricated for unset
/// fields. Aliases compare by C ID; `applied()` retains every duplicate.
#[derive(Debug, Clone, PartialEq)]
pub struct Inputs {
    device: &'static Device,
    is_model: bool,
    applied: Arc<AppliedSetters>,
}

#[derive(Debug, Clone, PartialEq, Default)]
struct AppliedSetters {
    ordered: Vec<AppliedParameter>,
    last: HashMap<u16, usize>,
}

impl Inputs {
    pub(super) fn new(device: &'static Device, is_model: bool) -> Self {
        Self {
            device,
            is_model,
            applied: Arc::default(),
        }
    }

    const fn table(&self) -> &ParameterTable {
        if self.is_model {
            &self.device.model
        } else {
            &self.device.instance
        }
    }

    /// Every applied setter, in application order; IC is expanded in C's
    /// VBS/VGS/VDS fallthrough order. This does not rewrite the source AST.
    #[must_use = "the ordered assignments are needed to replay parameter application"]
    pub fn applied(&self) -> &[AppliedParameter] {
        &self.applied.ordered
    }
    /// Last setter for a keyword or any alias of its C parameter ID.
    /// `None` means ungiven, not a default or a simulated ask value.
    #[must_use = "the returned assignment distinguishes a supplied parameter from a missing one"]
    pub fn get(&self, name: &str) -> Option<&AppliedParameter> {
        let id = self.table().get(name)?.id;
        let index = *self.applied.last.get(&id)?;
        self.applied.ordered.get(index)
    }

    pub(crate) fn apply(&mut self, p: &ParameterAssignment, scale: Real) -> SpiceResult<()> {
        let descriptor = self
            .table()
            .get(&p.name)
            .ok_or_else(|| unsupported_setter(p, "unknown setter", self.device.reference))?;
        if descriptor.access == Access::Output {
            return Err(unsupported_setter(
                p,
                "ask-only parameter is not a setter",
                self.device.reference,
            ));
        }
        if descriptor.input_type == InputType::RealVector {
            let ParameterKind::InitialConditions(components) = &p.kind else {
                return Err(unsupported_setter(
                    p,
                    "IC requires a numeric vector",
                    self.device.reference,
                ));
            };
            let names = self.device.ic_names;
            if components.is_empty()
                || components.len() > names.len()
                || components.iter().zip(names).any(|(c, name)| c.name != name)
            {
                return Err(SpiceError::parse(
                    p.location.clone(),
                    "IC expects VDS[,VGS[,VBS]] in order",
                ));
            }
            if names.iter().any(|name| self.table().get(name).is_none()) {
                let values = components
                    .iter()
                    .map(|component| {
                        finite_literal(&ParameterAssignment {
                            name: component.name.clone(),
                            value: component.value.text.clone(),
                            kind: ParameterKind::Scalar,
                            location: component.value.location.clone(),
                        })
                    })
                    .collect::<SpiceResult<Vec<_>>>()?;
                self.push(descriptor, Value::InitialConditions(values), &p.location);
                return Ok(());
            }
            for component in components.iter().rev() {
                self.apply(
                    &ParameterAssignment {
                        name: component.name.clone(),
                        value: component.value.text.clone(),
                        kind: ParameterKind::Scalar,
                        location: component.value.location.clone(),
                    },
                    scale,
                )?;
            }
            return Ok(());
        }
        let value = match descriptor.input_type {
            InputType::Real => {
                let mut value = finite_literal(p)?;
                if self.is_model {
                    value = (self.device.model_real)(descriptor, value, &p.location)?;
                } else {
                    // b3par.c multiplies left-to-right, not by scale^2:
                    // a small area can remain finite even when scale^2 overflows.
                    value = crate::devices::sweep::GeometryScale::mos(descriptor.canonical)
                        .resolve(value, scale)
                        .map_err(|error| {
                            SpiceError::parse(p.location.clone(), error.to_string())
                        })?;
                }
                if !value.is_finite() {
                    return Err(SpiceError::parse(
                        p.location.clone(),
                        "setter conversion overflow",
                    ));
                }
                Value::Real(value)
            }
            InputType::Integer => {
                let value = crate::primitives::c_integer(finite_literal(p)?)
                    .and_then(|value| i32::try_from(value).ok())
                    .ok_or_else(|| {
                        SpiceError::parse(p.location.clone(), "integer setter overflows i32")
                    })?;
                Value::Integer(value)
            }
            InputType::Flag if p.kind == ParameterKind::Flag && p.value.is_empty() => {
                Value::Flag(true)
            }
            InputType::String => Value::String(version_text(p)?.to_owned()),
            _ => {
                return Err(unsupported_setter(
                    p,
                    "setter has the wrong input shape",
                    self.device.reference,
                ));
            }
        };
        self.push(descriptor, value, &p.location);
        Ok(())
    }

    fn push(&mut self, parameter: &'static Parameter, value: Value, location: &SourceLoc) {
        let applied = Arc::make_mut(&mut self.applied);
        applied.last.insert(parameter.id, applied.ordered.len());
        applied.ordered.push(AppliedParameter {
            parameter,
            value,
            location: location.clone(),
        });
    }

    /// Final VDS/VGS/VBS values, retaining omitted components and native
    /// prefix overwrite semantics for repeated IC vectors.
    #[must_use = "the returned initial conditions determine the instance startup state"]
    pub fn initial_conditions(&self) -> [Option<Real>; 3] {
        let mut result = [None; 3];
        for applied in self.applied() {
            match &applied.value {
                Value::InitialConditions(values) => {
                    for (dst, value) in result.iter_mut().zip(values) {
                        *dst = Some(*value);
                    }
                }
                Value::Real(value) => {
                    if let Some(index) = self
                        .device
                        .ic_names
                        .iter()
                        .position(|name| *name == applied.parameter.canonical)
                    {
                        result[index] = Some(*value);
                    }
                }
                _ => {}
            }
        }
        result
    }
}

fn unsupported_setter(p: &ParameterAssignment, what: &str, reference: &str) -> SpiceError {
    SpiceError::Unsupported {
        feature: format!("{what}: '{}' ({reference})", p.name),
        location: Some(p.location.clone()),
    }
}

pub(super) fn version_text(p: &ParameterAssignment) -> SpiceResult<&str> {
    if !matches!(p.kind, ParameterKind::Scalar | ParameterKind::Textual)
        || p.value.is_empty()
        || !p
            .value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"._+-".contains(&b))
    {
        return Err(SpiceError::Unsupported {
            feature: format!(
                "BSIM version must be one bare literal token, not an expression or quoted \
                 string: '{}'",
                p.name
            ),
            location: Some(p.location.clone()),
        });
    }
    if p.kind == ParameterKind::Scalar {
        finite_literal(p)?;
    }
    Ok(&p.value)
}

#[cfg(test)]
mod indexed_tests {

    #[test]
    fn generated_indexes_match_first_linear_keyword_and_alias() {
        for device in [
            &crate::devices::bsim3::DEVICE,
            &crate::devices::bsim3::DEVICE_V32,
            &crate::devices::bsim3::DEVICE_V0,
            &crate::devices::bsim4::DEVICE,
        ] {
            for table in [&device.model, &device.instance] {
                for parameter in table.definitions {
                    let expected = table
                        .definitions
                        .iter()
                        .find(|p| p.name.eq_ignore_ascii_case(parameter.name))
                        .unwrap();
                    assert!(std::ptr::eq(table.get(parameter.name).unwrap(), expected));
                    assert!(std::ptr::eq(
                        table.get(&parameter.name.to_ascii_uppercase()).unwrap(),
                        expected
                    ));
                }
                assert!(table.get("not-a-parameter").is_none());
            }
        }
    }
}
