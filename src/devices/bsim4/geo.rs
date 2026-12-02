//! BSIM4 layout-dependent junction geometry and source/drain diffusion
//! resistance, a port of `bsim4/b4geo.c`.
//!
//! C prints its warnings to stdout; the port appends the same text to a
//! caller-supplied list instead, which the setup stages turn into diagnostics.

/// Geometry inputs common to the area/perimeter and resistance laws. The
/// width is drawn width during topology setup and effective junction width
/// during the temperature pass; the caller explicitly selects it.
#[derive(Clone, Copy)]
pub(super) struct DiffusionLayout {
    pub(super) fingers: f64,
    pub(super) geometry: i32,
    pub(super) min_sd: i32,
    pub(super) width: f64,
    pub(super) gate_distance: f64,
    pub(super) isolation_distance: f64,
    pub(super) merged_distance: f64,
}

#[derive(Clone, Copy)]
pub(super) enum DiffusionTerminal {
    Drain,
    Source,
}

#[derive(Clone, Copy)]
struct FingerCounts {
    internal: f64,
    end: f64,
}

impl FingerCounts {
    const fn new(internal: f64, end: f64) -> Self {
        Self { internal, end }
    }
}

/// `BSIM4NumFingerDiff`: the numbers of interior and end diffusions for
/// `(drain, source)`. Only the parity selector truncates the finger count.
fn num_finger_diff(nf: f64, min_sd: i32) -> (FingerCounts, FingerCounts) {
    // Retain saturation outside C's defined conversion range and treat NaN
    // as even, as the earlier Rust integer conversion did.
    let nf_int = nf.trunc().clamp(f64::from(i32::MIN), f64::from(i32::MAX));
    if matches!((nf_int % 2.0).abs(), 1.0) {
        let count = FingerCounts::new(2.0 * f64::max((nf - 1.0) / 2.0, 0.0), 1.0);
        (count, count)
    } else {
        let minimized = FingerCounts::new(2.0 * f64::max(nf / 2.0 - 1.0, 0.0), 2.0);
        let maximized = FingerCounts::new(nf, 0.0);
        if min_sd == 1 {
            (minimized, maximized)
        } else {
            (maximized, minimized)
        }
    }
}

/// Ordinary GEO=0..8 end-contact types. Merged contacts in GEO=5/7 have
/// a separate count-dependent resistance, even though their area law is
/// the same as other merged contacts.
#[derive(Clone, Copy)]
enum EndContact {
    Isolated,
    Shared,
    Merged,
    MergedByCount,
}

impl EndContact {
    const fn layout(geometry: i32) -> Option<(Self, Self)> {
        use EndContact::{Isolated, Merged, MergedByCount, Shared};
        Some(match geometry {
            0 => (Isolated, Isolated),
            1 => (Isolated, Shared),
            2 => (Shared, Isolated),
            3 => (Shared, Shared),
            4 => (Isolated, Merged),
            5 => (Shared, MergedByCount),
            6 => (Merged, Isolated),
            7 => (MergedByCount, Shared),
            8 => (Merged, Merged),
            _ => return None,
        })
    }

    fn area_perimeter(self, counts: FingerCounts, shared: f64, isolated: f64, merged: f64) -> f64 {
        match self {
            Self::Shared => (counts.end + counts.internal) * shared,
            Self::Isolated => counts.internal.mul_add(shared, counts.end * isolated),
            Self::Merged | Self::MergedByCount => {
                counts.internal.mul_add(shared, counts.end * merged)
            }
        }
    }
}

#[derive(Clone, Copy)]
struct ContactValues {
    shared: f64,
    isolated: f64,
    merged: f64,
}

impl ContactValues {
    fn total(self, contact: EndContact, counts: FingerCounts) -> f64 {
        contact.area_perimeter(counts, self.shared, self.isolated, self.merged)
    }

    fn even_fingers(self, nf: f64, isolated_end: bool) -> f64 {
        if isolated_end {
            (nf - 1.0).mul_add(self.shared, self.isolated)
        } else {
            nf * self.shared
        }
    }
}

impl DiffusionLayout {
    /// `BSIM4PAeffGeo`: `(Ps, Pd, As, Ad)`. Invalid GEO retains all caller
    /// outputs and appends the reference warning.
    pub(super) fn area_perimeter(
        self,
        initial: (f64, f64, f64, f64),
        warnings: &mut Vec<String>,
    ) -> (f64, f64, f64, f64) {
        let combined = self.gate_distance + self.isolation_distance;
        let perimeter = ContactValues {
            isolated: combined + combined + self.width,
            shared: self.gate_distance + self.gate_distance,
            merged: self.merged_distance + self.merged_distance,
        };
        let area = ContactValues {
            isolated: combined * self.width,
            shared: self.gate_distance * self.width,
            merged: self.merged_distance * self.width,
        };
        if let Some((source, drain)) = EndContact::layout(self.geometry) {
            let (drain_counts, source_counts) = num_finger_diff(self.fingers, self.min_sd);
            (
                perimeter.total(source, source_counts),
                perimeter.total(drain, drain_counts),
                area.total(source, source_counts),
                area.total(drain, drain_counts),
            )
        } else if matches!(self.geometry, 9 | 10) {
            // GEO=9 has the isolated source end, GEO=10 the isolated drain.
            let source_isolated = self.geometry == 9;
            (
                perimeter.even_fingers(self.fingers, source_isolated),
                perimeter.even_fingers(self.fingers, !source_isolated),
                area.even_fingers(self.fingers, source_isolated),
                area.even_fingers(self.fingers, !source_isolated),
            )
        } else {
            warnings.push(format!(
                "Warning: Specified GEO = {} not matched",
                self.geometry
            ));
            initial
        }
    }

    /// `BSIM4RdseffGeo`: total source/drain diffusion resistance.
    pub(super) fn resistance(
        self,
        rgeo: i32,
        sheet_resistance: f64,
        terminal: DiffusionTerminal,
        warnings: &mut Vec<String>,
    ) -> f64 {
        let sheet = SheetResistance {
            layout: self,
            ohms_per_square: sheet_resistance,
            rgeo,
            terminal,
        };
        let (internal, end) = if matches!(self.geometry, 9 | 10) {
            sheet.even_fingers()
        } else {
            let (drain, source) = num_finger_diff(self.fingers, self.min_sd);
            let counts = match terminal {
                DiffusionTerminal::Source => source,
                DiffusionTerminal::Drain => drain,
            };
            let internal = if self.geometry < 9 {
                sheet.longitudinal(counts.internal)
            } else {
                0.0
            };
            let end =
                if let Some((source_contact, drain_contact)) = EndContact::layout(self.geometry) {
                    let contact = match terminal {
                        DiffusionTerminal::Source => source_contact,
                        DiffusionTerminal::Drain => drain_contact,
                    };
                    sheet.end_resistance(contact, counts.end, warnings)
                } else {
                    warnings.push(format!(
                        "Warning: Specified GEO = {} not matched",
                        self.geometry
                    ));
                    0.0
                };
            (internal, end)
        };
        let total = if internal <= 0.0 {
            end
        } else if end <= 0.0 {
            internal
        } else {
            parallel_resistance(internal, end)
        };
        if total == 0.0 {
            warnings.push("Warning: Zero resistance returned from RdseffGeo".into());
        }
        total
    }
}

/// A sheet-resistance law for a selected terminal and RGEO contact mode.
struct SheetResistance {
    layout: DiffusionLayout,
    ohms_per_square: f64,
    rgeo: i32,
    terminal: DiffusionTerminal,
}

impl SheetResistance {
    fn longitudinal(&self, count: f64) -> f64 {
        if count == 0.0 {
            0.0
        } else {
            self.ohms_per_square * self.layout.gate_distance / (self.layout.width * count)
        }
    }

    fn even_fingers(&self) -> (f64, f64) {
        let nf = self.layout.fingers;
        let isolated =
            (self.layout.geometry == 9) == matches!(self.terminal, DiffusionTerminal::Source);
        if isolated {
            let end = 0.5 * self.ohms_per_square * self.layout.gate_distance / self.layout.width;
            let internal = if matches!(nf, 2.0) {
                0.0
            } else {
                self.ohms_per_square * self.layout.gate_distance / (self.layout.width * (nf - 2.0))
            };
            (internal, end)
        } else {
            (
                self.ohms_per_square * self.layout.gate_distance / (self.layout.width * nf),
                0.0,
            )
        }
    }

    fn end_resistance(&self, contact: EndContact, count: f64, warnings: &mut Vec<String>) -> f64 {
        match contact {
            EndContact::Merged => {
                self.ohms_per_square * self.layout.merged_distance / self.layout.width
            }
            EndContact::MergedByCount => {
                self.ohms_per_square * self.layout.merged_distance / (self.layout.width * count)
            }
            EndContact::Isolated | EndContact::Shared => {
                self.contacted_end(contact, count, warnings)
            }
        }
    }

    /// The two C end routines share the RGEO selector and narrow-contact
    /// law, but intentionally differ in their zero-distance behavior.
    fn contacted_end(&self, contact: EndContact, count: f64, warnings: &mut Vec<String>) -> f64 {
        let (narrow, wide): (&[i32], &[i32]) = match self.terminal {
            DiffusionTerminal::Source => (&[1, 2, 5], &[3, 4, 6]),
            DiffusionTerminal::Drain => (&[1, 3, 7], &[2, 4, 8]),
        };
        if narrow.contains(&self.rgeo) {
            self.longitudinal(count)
        } else if wide.contains(&self.rgeo) {
            if matches!(contact, EndContact::Isolated) {
                let distance = self.layout.gate_distance + self.layout.isolation_distance;
                if distance == 0.0 {
                    warnings.push("(DMCG + DMCI) can not be equal to zero".into());
                }
                if count == 0.0 || distance == 0.0 {
                    0.0
                } else {
                    self.ohms_per_square * self.layout.width / (3.0 * count * distance)
                }
            } else {
                if self.layout.gate_distance == 0.0 {
                    warnings.push("DMCG can not be equal to zero".into());
                }
                if count == 0.0 {
                    0.0
                } else {
                    self.ohms_per_square * self.layout.width
                        / (6.0 * count * self.layout.gate_distance)
                }
            }
        } else {
            warnings.push(format!(
                "Warning: Specified RGEO = {} not matched",
                self.rgeo
            ));
            0.0
        }
    }
}

/// Two positive physical resistance legs in parallel. Scale by the
/// smaller leg so the denominator stays in [1, 2]; retain ordinary IEEE
/// propagation for nonpositive/nonfinite inputs of the body network.
pub(super) fn parallel_resistance(first: f64, second: f64) -> f64 {
    if first > 0. && second > 0. && first.is_finite() && second.is_finite() {
        let smaller = first.min(second);
        let larger = first.max(second);
        smaller / (1. + smaller / larger)
    } else {
        first * second / (first + second)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(nf: f64, min_sd: i32) -> (f64, f64, f64, f64) {
        let (drain, source) = num_finger_diff(nf, min_sd);
        (drain.internal, drain.end, source.internal, source.end)
    }

    const fn layout(
        fingers: f64,
        geometry: i32,
        width: f64,
        gate_distance: f64,
    ) -> DiffusionLayout {
        DiffusionLayout {
            fingers,
            geometry,
            min_sd: 0,
            width,
            gate_distance,
            isolation_distance: 0.,
            merged_distance: 0.,
        }
    }

    #[test]
    fn finger_split_follows_c_parity_rules() {
        assert_eq!(counts(3.0, 0), (2.0, 1.0, 2.0, 1.0));
        assert_eq!(counts(4.0, 1), (2.0, 2.0, 4.0, 0.0));
        assert_eq!(counts(4.0, 0), (4.0, 0.0, 2.0, 2.0));
        assert_eq!(counts(1.0, 0), (0.0, 1.0, 0.0, 1.0));
        // The parity truncates nf, but the diffusion equations use the
        // original fractional value.
        assert_eq!(counts(3.5, 0), (2.5, 1.0, 2.5, 1.0));
        assert_eq!(counts(4.5, 0), (4.5, 0.0, 2.5, 2.0));
        assert_eq!(
            counts(f64::from(i32::MAX), 0).1.to_bits(),
            1.0_f64.to_bits()
        );
        assert_eq!(
            counts(f64::from(i32::MAX) + 1.0, 0).1.to_bits(),
            1.0_f64.to_bits()
        );
    }

    #[test]
    fn parallel_diffusion_resistance_is_scaled_without_intermediate_overflow() {
        // Three fingers: one end source and two interior source diffusions.
        // Geo=0, rgeo=1 gives Rend=Rsh and Rint=Rsh/2, so Rtotal=Rsh/3.
        // The original product Rint*Rend loses the result at both extremes.
        for rsh in [1e-200, 1., 1e200, f64::MAX / 2.] {
            let mut warnings = Vec::new();
            let actual =
                layout(3., 0, 1., 1.).resistance(1, rsh, DiffusionTerminal::Source, &mut warnings);
            let expected = rsh / 3.;
            assert!(
                actual.is_finite() && (actual - expected).abs() <= expected * 8e-16,
                "Rsh={rsh}, got={actual}, expected={expected}"
            );
            assert!(warnings.is_empty(), "Rsh={rsh}: {warnings:?}");
        }
        // Invalid nonfinite geometric inputs are still propagated, not
        // interpreted as an ideal open circuit or a finite resistance.
        let mut warnings = Vec::new();
        assert!(
            layout(3., 0, 1., 1.)
                .resistance(1, f64::INFINITY, DiffusionTerminal::Source, &mut warnings)
                .is_nan()
        );
    }

    #[test]
    fn unmatched_geo_keeps_outputs_and_warns() {
        let mut w = Vec::new();
        let out = layout(1., 11, 1e-6, 0.).area_perimeter((1., 2., 3., 4.), &mut w);
        assert_eq!(out, (1., 2., 3., 4.));
        assert_eq!(w, ["Warning: Specified GEO = 11 not matched"]);
    }

    #[test]
    fn single_finger_isolated_resistance() {
        let mut w = Vec::new();
        // geo 0, rgeo 1, one finger: no interior diffusion, end Rsh*DMCG/W.
        let r = layout(1., 0, 2e-6, 1e-7).resistance(1, 10., DiffusionTerminal::Source, &mut w);
        assert_eq!(r.to_bits(), (10.0_f64 * 1e-7 / (2e-6 * 1.0)).to_bits());
        assert!(w.is_empty());
    }
}
