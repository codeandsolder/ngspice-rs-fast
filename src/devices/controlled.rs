//! Linear controlled sources: E (VCVS), F (CCCS), G (VCCS) and H (CCVS).
//!
//! C references: `src/spicelib/devices/vcvs/` (`vcvsset.c`, `vcvsload.c`,
//! `vcvspar.c`), `cccs/`, `vccs/`, `ccvs/`, and the controlling-branch lookup
//! `src/spicelib/analysis/cktfbran.c` (`CKTfndBranch`).
//!
//! # Equations and signs
//!
//! Output current is positive from the first terminal (`n+`) through the
//! source to the second (`n-`), as for independent sources. Controlling
//! voltages are `v(nc+) - v(nc-)`; controlling currents are the branch
//! current of the named source, positive from its first terminal through it
//! to its second (so a source delivering power has a negative current).
//!
//! | Device | Branch row | Stamps (`A x = b`, ground rows/columns dropped) |
//! | --- | --- | --- |
//! | E `n+ n- nc+ nc- mu` | `k` | `A[n+][k] += 1`, `A[n-][k] -= 1`, `A[k][n+] += 1`, `A[k][n-] -= 1`, `A[k][nc+] -= mu`, `A[k][nc-] += mu` |
//! | G `n+ n- nc+ nc- gm` | none | `A[n+][nc+] += gm`, `A[n+][nc-] -= gm`, `A[n-][nc+] -= gm`, `A[n-][nc-] += gm` |
//! | F `n+ n- vc beta` | none | `A[n+][kc] += beta`, `A[n-][kc] -= beta` |
//! | H `n+ n- vc r` | `k` | E's output stamps, then `A[k][kc] -= r` |
//!
//! so E enforces `v(n+) - v(n-) = mu (v(nc+) - v(nc-))`, H enforces
//! `v(n+) - v(n-) = r i(vc)`, G draws `gm (v(nc+) - v(nc-))` out of `n+` into
//! `n-` through itself, and F does the same with `beta i(vc)`. All four are
//! state-independent: the same real stamps serve OP, DC sweeps, AC (no
//! frequency dependence, `*acld` equals `*load`), companion transients and the
//! immutable `E x' + A x = b(t)` assembly. They add nothing to `E` or `b`.
//!
//! # Setter semantics
//!
//! Parameters are applied in stored order: `gain` sets the coefficient and, for
//! G/F, multiplies it by `m` only if `m` was given earlier (`VCCSparam`,
//! `CCCSparam`); `m` alone never rescales an earlier gain. E/H whose output
//! terminals coincide are rejected like `VCVSsetup`/`CCVSsetup` ("shorted").

use crate::maths::SparseMatrix;
use crate::netlist::ast::{DeviceInstance, ParameterKind};
use crate::primitives::{NodeAppend, NodeId, NodeTable, Real, SourceLoc, SpiceError, SpiceResult};

use crate::devices::linear::LinearContext;
use crate::devices::traits::{ControlReference, Device, MnaUnknowns, StampContext};

/// Which controlled source.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ControlledKind {
    /// E: voltage-controlled voltage source, gain in V/V.
    Vcvs,
    /// G: voltage-controlled current source, transconductance in S.
    Vccs,
    /// F: current-controlled current source, gain in A/A.
    Cccs,
    /// H: current-controlled voltage source, transresistance in ohms.
    Ccvs,
}

impl ControlledKind {
    /// The designator letter.
    #[must_use = "the returned letter identifies the controlled-source family"]
    pub const fn designator(self) -> char {
        match self {
            Self::Vcvs => 'e',
            Self::Vccs => 'g',
            Self::Cccs => 'f',
            Self::Ccvs => 'h',
        }
    }

    /// The kind for a designator letter.
    #[must_use = "the result selects a supported controlled-source family"]
    pub const fn from_designator(designator: char) -> Option<Self> {
        match designator {
            'e' => Some(Self::Vcvs),
            'g' => Some(Self::Vccs),
            'f' => Some(Self::Cccs),
            'h' => Some(Self::Ccvs),
            _ => None,
        }
    }

    /// True for the voltage-controlled E/G, which have controlling nodes.
    #[must_use = "the result determines whether controlling nodes must be bound"]
    pub const fn voltage_controlled(self) -> bool {
        matches!(self, Self::Vcvs | Self::Vccs)
    }

    /// True for E/H, which add a branch-current unknown.
    #[must_use = "the result determines whether an extra current coordinate is required"]
    pub const fn has_branch(self) -> bool {
        matches!(self, Self::Vcvs | Self::Ccvs)
    }

    const fn c_name(self) -> &'static str {
        match self {
            Self::Vcvs => "VCVS",
            Self::Vccs => "VCCS",
            Self::Cccs => "CCCS",
            Self::Ccvs => "CCVS",
        }
    }
}

/// Fixed topology: the controlling reference or node pair cannot disagree
/// with the device kind, and linear sources need no heap terminal array.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Topology<N> {
    Vcvs([N; 4]),
    Vccs([N; 4]),
    Cccs([N; 2], ControlReference),
    Ccvs([N; 2], ControlReference),
}

impl<N> Topology<N> {
    const fn kind(&self) -> ControlledKind {
        match self {
            Self::Vcvs(_) => ControlledKind::Vcvs,
            Self::Vccs(_) => ControlledKind::Vccs,
            Self::Cccs(..) => ControlledKind::Cccs,
            Self::Ccvs(..) => ControlledKind::Ccvs,
        }
    }

    const fn terminals(&self) -> &[N] {
        match self {
            Self::Vcvs(nodes) | Self::Vccs(nodes) => nodes,
            Self::Cccs(nodes, _) | Self::Ccvs(nodes, _) => nodes,
        }
    }

    const fn control(&self) -> Option<&ControlReference> {
        match self {
            Self::Vcvs(_) | Self::Vccs(_) => None,
            Self::Cccs(_, control) | Self::Ccvs(_, control) => Some(control),
        }
    }
}

/// A linear controlled source. See the [module documentation](self).
#[derive(Debug, Clone, PartialEq)]
pub struct ControlledSource {
    name: String,
    topology: Topology<NodeId>,
    gain: Real,
    /// The G/F instance `m`, if given (`VCCSmGiven`/`CCCSmGiven`): a gain set
    /// later through `@g1[gain]` is multiplied by it.
    multiplier: Option<Real>,
}

impl ControlledSource {
    /// A voltage-controlled source (E or G).
    ///
    /// # Errors
    /// A non-finite gain, a current-controlled `kind`, or an E whose output
    /// terminals coincide.
    pub fn voltage_controlled(
        name: impl Into<String>,
        kind: ControlledKind,
        output: [NodeId; 2],
        control: [NodeId; 2],
        gain: Real,
    ) -> SpiceResult<Self> {
        let nodes = [output[0], output[1], control[0], control[1]];
        let topology = match kind {
            ControlledKind::Vcvs => Topology::Vcvs(nodes),
            ControlledKind::Vccs => Topology::Vccs(nodes),
            _ => {
                return Err(SpiceError::circuit(format!(
                    "{kind:?} is not voltage controlled"
                )));
            }
        };
        Self::checked(name.into(), topology, gain)
    }

    /// A current-controlled source (F or H) sensing `control`'s branch current.
    ///
    /// # Errors
    /// A non-finite gain, a voltage-controlled `kind`, or an H whose output
    /// terminals coincide.
    pub fn current_controlled(
        name: impl Into<String>,
        kind: ControlledKind,
        output: [NodeId; 2],
        control: ControlReference,
        gain: Real,
    ) -> SpiceResult<Self> {
        let topology = match kind {
            ControlledKind::Cccs => Topology::Cccs(output, control),
            ControlledKind::Ccvs => Topology::Ccvs(output, control),
            _ => {
                return Err(SpiceError::circuit(format!(
                    "{kind:?} is not current controlled"
                )));
            }
        };
        Self::checked(name.into(), topology, gain)
    }

    fn checked(name: String, topology: Topology<NodeId>, gain: Real) -> SpiceResult<Self> {
        let terminals = topology.terminals();
        validate_source(
            &name,
            topology.kind(),
            gain,
            terminals[0] == terminals[1],
            None,
        )?;
        Ok(Self {
            name,
            topology,
            gain,
            multiplier: None,
        })
    }

    /// A copy stamping the coefficient `coefficient` (C's stored
    /// `VCVScoeff`, ...), for a `.sens` load.
    ///
    /// # Errors
    /// A nonfinite coefficient.
    pub(crate) fn with_coefficient(&self, coefficient: Real) -> SpiceResult<Self> {
        if !coefficient.is_finite() {
            return Err(SpiceError::circuit(format!(
                "{}: nonfinite perturbed gain {coefficient}",
                self.name
            )));
        }
        Ok(Self {
            gain: coefficient,
            ..self.clone()
        })
    }

    /// Which controlled source this is.
    #[must_use = "the returned kind selects the physical controlled-source stamp"]
    pub const fn kind(&self) -> ControlledKind {
        self.topology.kind()
    }

    /// The effective gain after `m` scaling.
    #[must_use = "the returned effective gain includes instance multiplicity"]
    pub const fn gain(&self) -> Real {
        self.gain
    }

    /// The sensed source of an F/H, `None` for E/G.
    #[must_use = "the result identifies the sensed branch for current-controlled sources"]
    pub const fn control(&self) -> Option<&ControlReference> {
        self.topology.control()
    }

    fn bound_control(&self, controls: &[usize]) -> SpiceResult<usize> {
        controls.first().copied().ok_or_else(|| {
            SpiceError::circuit(format!(
                "{}: controlling source branch is not bound",
                self.name
            ))
        })
    }

    /// Stamps the static operator into `matrix` (shared by every analysis).
    fn stamp_into(
        &self,
        matrix: &mut SparseMatrix,
        unknowns: &MnaUnknowns,
        branch: Option<usize>,
        controls: &[usize],
    ) -> SpiceResult<()> {
        let row = |node: NodeId| unknowns.node_row(node);
        let terminals = self.topology.terminals();
        let (p, n) = (row(terminals[0]), row(terminals[1]));
        let missing_branch = || SpiceError::circuit(format!("{}: missing branch row", self.name));
        let mut add = |r: Option<usize>, c: Option<usize>, value: Real| match (r, c) {
            (Some(r), Some(c)) => matrix.add(r, c, value),
            _ => Ok(()),
        };
        match &self.topology {
            Topology::Vccs([_, _, cp, cn]) => {
                let (cp, cn) = (row(*cp), row(*cn));
                add(p, cp, self.gain)?;
                add(p, cn, -self.gain)?;
                add(n, cp, -self.gain)?;
                add(n, cn, self.gain)?;
            }
            Topology::Cccs(..) => {
                let kc = Some(self.bound_control(controls)?);
                add(p, kc, self.gain)?;
                add(n, kc, -self.gain)?;
            }
            Topology::Vcvs(_) | Topology::Ccvs(..) => {
                let k = Some(branch.ok_or_else(missing_branch)?);
                add(p, k, 1.)?;
                add(n, k, -1.)?;
                add(k, p, 1.)?;
                add(k, n, -1.)?;
                if let Topology::Vcvs([_, _, cp, cn]) = &self.topology {
                    let (cp, cn) = (row(*cp), row(*cn));
                    add(k, cp, -self.gain)?;
                    add(k, cn, self.gain)?;
                } else {
                    add(k, Some(self.bound_control(controls)?), -self.gain)?;
                }
            }
        }
        Ok(())
    }
}

impl Device for ControlledSource {
    fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
        crate::devices::models::PreparationDependencies::NONE
    }

    /// `vccsset.c`, `cccsset.c`, `vcvsset.c`, `ccvsset.c`.
    fn setup_matrix(
        &self,
        setup: &mut crate::devices::setup::MatrixSetup<'_>,
    ) -> SpiceResult<bool> {
        match &self.topology {
            Topology::Vccs([p, n, cp, cn]) => {
                setup.nodes(*p, *cp);
                setup.nodes(*p, *cn);
                setup.nodes(*n, *cp);
                setup.nodes(*n, *cn);
            }
            Topology::Cccs([p, n], _) => {
                let control = Some(self.bound_control(setup.controls)?);
                setup.element(setup.node(*p), control);
                setup.element(setup.node(*n), control);
            }
            Topology::Vcvs([p, n, cp, cn]) => {
                let branch = Some(setup.branch(0)?);
                // VCVS setup allocates (branch,p) before (branch,n),
                // unlike CCVS and VSRC. The order controls C's pivots.
                setup.element(setup.node(*p), branch);
                setup.element(setup.node(*n), branch);
                setup.element(branch, setup.node(*p));
                setup.element(branch, setup.node(*n));
                setup.element(branch, setup.node(*cp));
                setup.element(branch, setup.node(*cn));
            }
            Topology::Ccvs([p, n], _) => {
                let control = self.bound_control(setup.controls)?;
                let branch = setup.branch(0)?;
                setup.voltage_branch(*p, *n, branch);
                setup.element(Some(branch), Some(control));
            }
        }
        Ok(true)
    }
    /// Linear in `.disto`: C gives this device no distortion routine
    /// (`DEVdisto = NULL`, `vcvs`/`vccs`/`cccs`/`ccvs` `*init.c`), so it enters only through its
    /// small-signal matrix.
    fn distortion(
        &self,
        _context: &crate::devices::distortion::DistortionContext<'_>,
    ) -> crate::primitives::SpiceResult<crate::devices::distortion::DeviceDistortion> {
        Ok(crate::devices::distortion::DeviceDistortion::Linear)
    }

    /// Noiseless: C gives this device no noise routine (`DEVnoise = NULL`,
    /// `src/spicelib/devices/{vcvs,vccs,cccs,ccvs}/*init.c`).
    fn noise(
        &self,
        _context: &crate::devices::noise::NoiseContext<'_>,
        _sources: &mut Vec<crate::devices::noise::NoiseSource>,
    ) -> crate::primitives::SpiceResult<crate::devices::noise::DeviceNoise<'_>> {
        Ok(crate::devices::noise::DeviceNoise::Noiseless)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn designator(&self) -> char {
        self.kind().designator()
    }

    fn terminals(&self) -> &[NodeId] {
        self.topology.terminals()
    }

    fn branch_currents(&self) -> usize {
        usize::from(self.kind().has_branch())
    }

    fn controlling_sources(&self) -> &[ControlReference] {
        self.control().map_or(&[], std::slice::from_ref)
    }

    /// E/H currents can control other F/H sources (`VCVSfindBr`, `CCVSfindBr`).
    fn findable_branch(&self) -> Option<usize> {
        self.kind().has_branch().then_some(0)
    }

    /// The same real stamps in every analysis mode (`*load.c` equals `*acld.c`).
    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        let branch = (!context.branches.is_empty()).then_some(context.branches.start);
        self.stamp_into(context.matrix, context.unknowns, branch, context.controls)
    }

    fn assemble_linear(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        self.stamp_into(
            &mut context.system.a,
            context.unknowns,
            context.branch,
            context.controls,
        )
    }

    /// Pole-zero load: C `vcvspzld.c`, `vccspzld.c`, `cccspzld.c`, `ccvspzld.c` equals the AC load with `s` for `j omega`.
    fn assemble_pole_zero(
        &self,
        context: &mut crate::devices::linear::LinearContext<'_>,
        bias: &crate::maths::Vector,
    ) -> crate::primitives::SpiceResult<()> {
        self.assemble_small_signal(context, bias)
    }

    /// `.sens`: C's coefficient and `m` records
    /// ([`crate::devices::sensitivity`]).
    fn sensitivity(
        &self,
        _context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        Ok(Box::new(
            crate::devices::sensitivity::ControlledSensitivity::new(
                self,
                self.gain,
                self.multiplier,
            ),
        ))
    }

    /// `gain` of E/F/G/H (`vcvs.c`, `cccs.c`, `vccs.c`, `ccvs.c`).
    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        match keyword.to_ascii_lowercase().as_str() {
            "gain" => Some("gain"),
            "m" if matches!(self.kind(), ControlledKind::Vccs | ControlledKind::Cccs) => Some("m"),
            _ => None,
        }
    }

    /// `VCVSparam`/`CCVSparam` store the swept gain as is; `VCCSparam` and
    /// `CCCSparam` multiply it by the instance `m` when one was given anywhere
    /// on the card (`VCCSmGiven`), which is what `dctrcurv.c` sees.
    fn with_instance_parameter(
        &self,
        parameter: &str,
        value: Real,
        _context: &crate::devices::models::ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        if parameter == "m" && matches!(self.kind(), ControlledKind::Vccs | ControlledKind::Cccs) {
            crate::devices::sweep::check_swept(&self.name, parameter, value, true, "finite")?;
            // VCCSparam/CCCSparam: M stores a multiplier; only GAIN applies it.
            return Ok(Box::new(Self {
                multiplier: Some(value),
                ..self.clone()
            }));
        }
        if parameter != "gain" {
            return Err(SpiceError::circuit(format!(
                "{}: controlled-source parameter {parameter} cannot be swept",
                self.name
            )));
        }
        let gain = value * self.multiplier.unwrap_or(1.);
        if !gain.is_finite() {
            return Err(SpiceError::circuit(format!(
                "{}: swept gain {value} is not finite",
                self.name
            )));
        }
        Ok(Box::new(Self {
            gain,
            ..self.clone()
        }))
    }
}

/// Normalized, validated coefficients and unbound topology. Node allocation
/// is a separate step; the ordered setters cannot inspect or mutate nodes.
struct ControlledInput<'a> {
    topology: Topology<&'a str>,
    gain: Real,
    multiplier: Option<Real>,
}

fn validate_source(
    name: &str,
    kind: ControlledKind,
    gain: Real,
    output_short: bool,
    location: Option<SourceLoc>,
) -> SpiceResult<()> {
    if !gain.is_finite() {
        return Err(SpiceError::circuit(format!("{name}: non-finite gain")));
    }
    if kind.has_branch() && output_short {
        return Err(SpiceError::Unsupported {
            feature: format!("instance {name} is a shorted {}", kind.c_name()),
            location,
        });
    }
    Ok(())
}

fn parse_controlled_input(instance: &DeviceInstance) -> SpiceResult<ControlledInput<'_>> {
    let Some(kind) = ControlledKind::from_designator(instance.designator) else {
        return Err(SpiceError::circuit(format!(
            "{} is not a controlled source",
            instance.name
        )));
    };
    validate_linear_form(instance, kind)?;
    let multiplier_allowed = matches!(kind, ControlledKind::Vccs | ControlledKind::Cccs);
    let mut gain: Option<Real> = None;
    let mut multiplier: Option<Real> = None;
    let mut control: Option<ControlReference> = None;
    for parameter in &instance.parameters {
        match (&parameter.kind, parameter.name.as_str()) {
            (ParameterKind::Instance, "control") if !kind.voltage_controlled() => {
                if control.is_some() {
                    return Err(SpiceError::Unsupported {
                        feature: format!("{}: more than one controlling source", instance.name),
                        location: Some(parameter.location.clone()),
                    });
                }
                control = Some(ControlReference {
                    name: parameter.value.to_ascii_lowercase(),
                    location: Some(parameter.location.clone()),
                });
            }
            (ParameterKind::Scalar, "gain") => {
                let value = super::factory::scalar_number(parameter)?;
                // VCCSparam/CCCSparam: an already-given m scales the new gain.
                gain = Some(value * multiplier.unwrap_or(1.));
            }
            (ParameterKind::Scalar, "m") if multiplier_allowed => {
                multiplier = Some(super::factory::scalar_number(parameter)?);
            }
            (ParameterKind::Expression(_) | ParameterKind::Textual, _) => {
                return Err(SpiceError::Unsupported {
                    feature: format!(
                        "non-literal {} parameter {}={} (expressions must be literalized first)",
                        instance.name, parameter.name, parameter.value
                    ),
                    location: Some(parameter.location.clone()),
                });
            }
            _ => {
                return Err(SpiceError::Unsupported {
                    feature: format!("{} parameter {}", instance.name, parameter.name),
                    location: Some(parameter.location.clone()),
                });
            }
        }
    }
    let Some(gain) = gain else {
        return Err(SpiceError::Unsupported {
            feature: format!("{} has no gain", instance.name),
            location: Some(instance.location.clone()),
        });
    };
    let control = || {
        control.ok_or_else(|| SpiceError::Unsupported {
            feature: format!("{} has no controlling source", instance.name),
            location: Some(instance.location.clone()),
        })
    };
    let output = [instance.nodes[0].as_str(), instance.nodes[1].as_str()];
    let topology = match kind {
        ControlledKind::Vcvs | ControlledKind::Vccs => {
            let terminals = [
                output[0],
                output[1],
                instance.nodes[2].as_str(),
                instance.nodes[3].as_str(),
            ];
            if kind == ControlledKind::Vcvs {
                Topology::Vcvs(terminals)
            } else {
                Topology::Vccs(terminals)
            }
        }
        ControlledKind::Cccs => Topology::Cccs(output, control()?),
        ControlledKind::Ccvs => Topology::Ccvs(output, control()?),
    };
    Ok(ControlledInput {
        topology,
        gain,
        multiplier,
    })
}

impl Topology<&str> {
    fn bind(self, nodes: &mut NodeAppend<'_>) -> SpiceResult<Topology<NodeId>> {
        fn intern<const N: usize>(
            nodes: &mut NodeAppend<'_>,
            names: [&str; N],
        ) -> SpiceResult<[NodeId; N]> {
            let mut result = [NodeId::GROUND; N];
            for (slot, name) in result.iter_mut().zip(names) {
                *slot = nodes.intern(name)?;
            }
            Ok(result)
        }
        Ok(match self {
            Self::Vcvs(names) => Topology::Vcvs(intern(nodes, names)?),
            Self::Vccs(names) => Topology::Vccs(intern(nodes, names)?),
            Self::Cccs(names, control) => Topology::Cccs(intern(nodes, names)?, control),
            Self::Ccvs(names, control) => Topology::Ccvs(intern(nodes, names)?, control),
        })
    }
}

/// Builds an E/F/G/H from its parsed (and literalized) AST instance, binding
/// terminals in an append-only transaction only after semantic validation.
pub(crate) fn instantiate(
    instance: &DeviceInstance,
    nodes: &mut NodeAppend<'_>,
) -> SpiceResult<Box<dyn Device>> {
    let input = parse_controlled_input(instance)?;
    let terminals = input.topology.terminals();
    let kind = input.topology.kind();
    let shorted = kind.has_branch()
        && NodeTable::canonical_name(terminals[0], nodes.auto_gnd())
            == NodeTable::canonical_name(terminals[1], nodes.auto_gnd());
    validate_source(
        &instance.name,
        kind,
        input.gain,
        shorted,
        Some(instance.location.clone()),
    )?;
    nodes.transaction(|nodes| {
        Ok(Box::new(ControlledSource {
            name: instance.name.clone(),
            topology: input.topology.bind(nodes)?,
            gain: input.gain,
            multiplier: input.multiplier,
        }) as Box<dyn Device>)
    })
}

fn validate_linear_form(instance: &DeviceInstance, kind: ControlledKind) -> SpiceResult<()> {
    if let Some(form) = instance
        .parameters
        .iter()
        .find(|p| matches!(p.name.as_str(), "poly" | "value" | "table"))
    {
        // The front end rewrites these into B sources/XSPICE instances
        // (crate::netlist::behavioural::lower_nonlinear_sources, run by
        // Circuit::from_netlist), as inpcom.c does before INP2E..INP2H.
        return Err(SpiceError::Unsupported {
            feature: format!(
                "{}: the {} form must be lowered with \
                 crate::netlist::behavioural::lower_nonlinear_sources before instantiation",
                instance.name,
                form.name.to_ascii_uppercase()
            ),
            location: Some(instance.location.clone()),
        });
    }
    let expected = if kind.voltage_controlled() { 4 } else { 2 };
    if instance.model.is_some() || instance.nodes.len() != expected {
        return Err(SpiceError::Unsupported {
            feature: format!(
                "{} needs {expected} nodes and no model in its linear form",
                instance.name
            ),
            location: Some(instance.location.clone()),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::netlist::{Parser, source::parse_deck_text};
    use std::path::Path;

    #[test]
    fn failed_source_binding_rolls_back_only_new_nodes() {
        let mut nodes = NodeTable::new();
        let present = nodes.intern("present").unwrap();
        let deck = Parser::new().parse_deck(&parse_deck_text(
            Path::new("control.cir"),
            "title\ne1 fresh fresh newcontrol present 2\nf1 fresh 0 vs 3\ng1 fresh 0 newcontrol present 2\n.end\n"
        )).unwrap();
        let before = nodes.nodes().to_vec();
        assert!(
            nodes
                .transaction(|nodes| instantiate(&deck.devices[0], nodes))
                .is_err()
        );
        assert_eq!(nodes.nodes(), before);
        let mut malformed = deck.devices[1].clone();
        malformed.parameters.retain(|p| p.name != "control");
        assert!(
            nodes
                .transaction(|nodes| instantiate(&malformed, nodes))
                .is_err()
        );
        assert_eq!(nodes.nodes(), before);
        let device = nodes
            .transaction(|nodes| instantiate(&deck.devices[2], nodes))
            .unwrap();
        assert_eq!(
            device.terminals(),
            &[NodeId::new(2), NodeId::GROUND, NodeId::new(3), present]
        );
        assert_eq!(nodes.get("fresh"), Some(NodeId::new(2)));
        assert_eq!(nodes.get("newcontrol"), Some(NodeId::new(3)));
    }
}
