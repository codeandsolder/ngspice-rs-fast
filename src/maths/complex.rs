//! Complex sparse LU for AC through the SPARSE 1.3 port. Scalar conversion
//! happens only at this boundary.
//!
//! C: `SMPcLUfac`/`SMPcReorder`/`SMPcSolve`/`SMPcaSolve` (`spsmp.c`). As in
//! [`crate::maths::linear`], there is no condition estimate or residual check;
//! singular pivots and non-finite solutions are errors.
use std::borrow::Cow;
use std::sync::Arc;

use crate::maths::linear::{
    BatchSolveFailure, ComplexFactors, PivotTolerances, SolveBatchWorkspace, check_status,
    numerical, order_fresh, square,
};
use crate::maths::sparse13::{IndependentFactorTileWorkspace, Sparse, Status};
use crate::maths::{ElementId, FactorStorage, FactorWork, Pattern, SparseMatrix, Triplet};
use crate::primitives::{Complex, SpiceResult};

/// One ordered capacitive stamp group projected from a shared arena.
///
/// C accumulates these terms as scale * (x1 + x2 + ...) / divisor,
/// with each x scaled by omega unless the group is prescaled.
#[derive(Debug, Clone, PartialEq)]
pub struct DynamicGroup<'a> {
    /// Positions in the unfolded dynamic operator E replaced by one term.
    pub range: std::ops::Range<usize>,
    /// Unscaled stamp contributions, in the C device's original order.
    pub terms: &'a [f64],
    /// Multiplier applied to the complete rounded sum.
    pub scale: f64,
    /// Divisor applied after the multiplier.
    pub divisor: f64,
    /// True when the device has already included omega in each term.
    pub prescaled: bool,
}

/// One compact descriptor without per-group term allocations.
#[derive(Debug, Clone, PartialEq)]
struct GroupSpan {
    triplets: std::ops::Range<usize>,
    terms: std::ops::Range<usize>,
    scale: f64,
    divisor: f64,
    prescaled: bool,
}

/// Ordered group descriptors and one reusable contiguous term arena.
///
/// The owner ID is the E operator's logical stamp sequence. Clearing,
/// overwriting or folding the E operator invalidates its groups.
#[derive(Debug, Clone, Default)]
pub struct DynamicGroups {
    groups: Vec<GroupSpan>,
    terms: Vec<f64>,
    owner: u64,
}

impl PartialEq for DynamicGroups {
    fn eq(&self, other: &Self) -> bool {
        self.groups == other.groups && self.terms == other.terms
    }
}

impl DynamicGroups {
    /// Construct an empty group arena without allocation.
    #[must_use = "the new group arena must be retained to record dynamic stamp terms"]
    pub const fn new() -> Self {
        Self {
            groups: Vec::new(),
            terms: Vec::new(),
            owner: 0,
        }
    }

    /// No groups means ordinary ungrouped stamp arithmetic applies.
    #[must_use = "the result selects whether grouped stamp arithmetic is required"]
    pub const fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    /// Number of groups, not individual capacitance terms.
    #[must_use = "the count measures groups rather than individual stamp terms"]
    pub const fn len(&self) -> usize {
        self.groups.len()
    }

    /// Reserved term-arena capacity, retained across assembly resets.
    #[must_use = "the capacity measures reusable term storage across assemblies"]
    pub const fn term_capacity(&self) -> usize {
        self.terms.capacity()
    }

    /// Reserved descriptor capacity, retained across resets.
    #[must_use = "the capacity measures reusable group storage across assemblies"]
    pub const fn group_capacity(&self) -> usize {
        self.groups.capacity()
    }

    /// Drop all previous groups without releasing either allocation.
    pub fn clear(&mut self) {
        self.groups.clear();
        self.terms.clear();
        self.owner = 0;
    }

    /// Append one group from a validated, unfolded, append-only E operator.
    ///
    /// Ranges must be nonempty, ordered, nonoverlapping and on one matrix
    /// coordinate. Dropped zero triplets do not remove source terms from
    /// the arena; terms retain the original C summation sequence.
    ///
    /// # Errors
    /// Invalid range, source ownership, coordinates, coefficients or capacity.
    pub fn push(
        &mut self,
        e: &mut SparseMatrix,
        range: std::ops::Range<usize>,
        terms: &[f64],
        scale: f64,
        divisor: f64,
        prescaled: bool,
    ) -> SpiceResult<()> {
        let stamps = e.triplets();
        if e.overflow().is_some()
            || range.is_empty()
            || range.end > stamps.len()
            || self
                .groups
                .last()
                .is_some_and(|prior| range.start < prior.triplets.end)
            || range.end - range.start > terms.len()
            || !scale.is_finite()
            || !divisor.is_finite()
            || divisor == 0.
            || stamps[range.clone()].iter().any(|stamp| {
                (stamp.row, stamp.col) != (stamps[range.start].row, stamps[range.start].col)
            })
        {
            return Err(crate::primitives::SpiceError::circuit(
                "invalid ordered dynamic stamp group",
            ));
        }
        // Prove the span exactly matches the emitted contributions, including
        // source zeros omitted from E. A foreign/altered coefficient is an
        // error rather than a silent replacement during AC assembly.
        let mut recorded = stamps[range.clone()].iter();
        let matched = terms.iter().all(|term| {
            let value = scale * term / divisor;
            value.is_finite()
                && (value == 0.
                    || recorded
                        .next()
                        .is_some_and(|stamp| stamp.value.to_bits() == value.to_bits()))
        }) && recorded.next().is_none();
        if !matched {
            return Err(crate::primitives::SpiceError::circuit(
                "dynamic source terms do not match E stamp sequence",
            ));
        }
        if self.owner != 0 && e.dynamic_owner() != self.owner {
            return Err(crate::primitives::SpiceError::circuit(
                "dynamic stamp group operator identity changed",
            ));
        }
        self.groups
            .try_reserve(1)
            .map_err(|_| crate::primitives::SpiceError::circuit("dynamic group limit"))?;
        self.terms
            .try_reserve(terms.len())
            .map_err(|_| crate::primitives::SpiceError::circuit("dynamic term arena limit"))?;
        let owner = e.bind_dynamic_owner()?;
        if self.owner != 0 && self.owner != owner {
            return Err(crate::primitives::SpiceError::circuit(
                "dynamic group belongs to a different operator",
            ));
        }
        self.owner = owner;
        let term_start = self.terms.len();
        self.terms.extend_from_slice(terms);
        self.groups.push(GroupSpan {
            triplets: range,
            terms: term_start..self.terms.len(),
            scale,
            divisor,
            prescaled,
        });
        Ok(())
    }

    /// Validate logical ownership before numeric iteration.
    ///
    /// # Errors
    /// A group belongs to a cleared, reassembled or foreign E operator.
    pub fn validate(&self, e: &SparseMatrix) -> SpiceResult<()> {
        if !self.groups.is_empty() && (self.owner == 0 || e.dynamic_owner() != self.owner) {
            return Err(crate::primitives::SpiceError::circuit(
                "stale or foreign dynamic group operator",
            ));
        }
        Ok(())
    }

    /// Replay a validated raw stamp block with its original group boundaries.
    pub(crate) fn append_operator(
        &mut self,
        e: &mut SparseMatrix,
        source_e: &SparseMatrix,
        source: &Self,
    ) -> SpiceResult<()> {
        self.validate(e)?;
        source.validate(source_e)?;
        let stamp_start = e.triplets().len();
        let term_start = self.terms.len();
        self.groups
            .try_reserve(source.groups.len())
            .map_err(|_| crate::primitives::SpiceError::circuit("dynamic group limit"))?;
        self.terms
            .try_reserve(source.terms.len())
            .map_err(|_| crate::primitives::SpiceError::circuit("dynamic term arena limit"))?;
        e.append_raw(source_e)?;
        if !source.is_empty() {
            self.owner = e.bind_dynamic_owner()?;
            self.terms.extend_from_slice(&source.terms);
            self.groups
                .extend(source.groups.iter().map(|group| GroupSpan {
                    triplets: (stamp_start + group.triplets.start)
                        ..(stamp_start + group.triplets.end),
                    terms: (term_start + group.terms.start)..(term_start + group.terms.end),
                    scale: group.scale,
                    divisor: group.divisor,
                    prescaled: group.prescaled,
                }));
        }
        Ok(())
    }

    /// Ordered immutable views into the term arena without allocations.
    pub fn iter(&self) -> impl Iterator<Item = DynamicGroup<'_>> {
        self.groups.iter().map(|group| DynamicGroup {
            range: group.triplets.clone(),
            terms: &self.terms[group.terms.clone()],
            scale: group.scale,
            divisor: group.divisor,
            prescaled: group.prescaled,
        })
    }
}

/// C-preserving imaginary dynamic contributions in original stamp order.
///
/// A validated group consumes one E span and sums arena terms in order.
/// Missing groups are individual triplets; invalid owners are errors.
pub(crate) fn iter_dynamic_terms<'a>(
    operator: &'a SparseMatrix,
    groups: &'a DynamicGroups,
    omega: f64,
) -> SpiceResult<impl Iterator<Item = (usize, usize, f64)> + 'a> {
    groups.validate(operator)?;
    let triplets = operator.triplets();
    let mut groups = groups.iter().peekable();
    let mut index = 0;
    Ok(std::iter::from_fn(move || {
        let stamp = triplets.get(index)?;
        let value = match groups.peek() {
            Some(group) if group.range.start == index => {
                index = group.range.end;
                let contribution = group_value(
                    group.terms,
                    group.scale,
                    group.divisor,
                    group.prescaled,
                    omega,
                );
                groups.next();
                contribution
            }
            _ => {
                index += 1;
                omega * stamp.value
            }
        };
        Some((stamp.row, stamp.col, value))
    }))
}

// Both one-shot assembly and sweep assembly use exactly the same group
// arithmetic: multiply each source term, sum in original order, scale and
// divide only after the sum. In particular, do not start a group at +0.
fn group_value(terms: &[f64], scale: f64, divisor: f64, prescaled: bool, omega: f64) -> f64 {
    let mut terms = terms
        .iter()
        .map(|term| if prescaled { *term } else { omega * term });
    let mut sum = terms.next().unwrap_or(0.);
    for term in terms {
        sum += term;
    }
    scale * sum / divisor
}

fn add_real(value: &mut Complex, contribution: f64) -> SpiceResult<()> {
    value.re += contribution;
    check_coefficient(*value)
}

fn add_imaginary(value: &mut Complex, contribution: f64) -> SpiceResult<()> {
    value.im += contribution;
    check_coefficient(*value)
}

fn check_coefficient(value: Complex) -> SpiceResult<()> {
    if !value.is_finite() {
        return Err(numerical(
            "complex assembly",
            "non-finite coefficient/overflow",
        ));
    }
    Ok(())
}

/// One compiled imaginary contribution; group indices address the retained
/// ordered term arena, not the folded E coefficients.
#[derive(Debug, Clone, Copy)]
enum ImaginaryStamp {
    Scalar(ElementId, f64),
    Group(ElementId, usize),
}

/// Analysis-owned spectral assembly. Only an actual change in source
/// coordinates invalidates the corresponding handles. A circuit pattern
/// retains its real/complex pivot history; additional AC-only positions
/// extend a run-local pattern without mutating the real operator.
///
/// An immutable small-signal load needs no coordinate lookup, A accumulation,
/// allocation, or group ownership validation at subsequent frequencies.
pub(crate) struct SpectralAssembly {
    circuit_pattern: Option<Arc<Pattern>>,
    pattern: Arc<Pattern>,
    a_slots: Vec<Option<ElementId>>,
    e_slots: Vec<Option<ElementId>>,
    values: Vec<Complex>,
    stamps: Vec<ImaginaryStamp>,
    groups: Vec<GroupSpan>,
    terms: Vec<f64>,
    pivot: PivotTolerances,
    names: Option<crate::maths::UnknownNames>,
}

impl SpectralAssembly {
    pub(crate) fn bind(
        pattern: Option<Arc<Pattern>>,
        a: &SparseMatrix,
        e: &SparseMatrix,
        groups: &DynamicGroups,
    ) -> SpiceResult<Self> {
        let active = match &pattern {
            Some(pattern) => Arc::clone(pattern),
            None => Arc::new(Pattern::new(a.rows(), [])?),
        };
        let mut assembly = Self {
            circuit_pattern: pattern.clone(),
            pattern: active,
            a_slots: Vec::new(),
            e_slots: Vec::new(),
            values: Vec::new(),
            stamps: Vec::new(),
            groups: Vec::new(),
            terms: Vec::new(),
            pivot: a.pivot_tolerances(),
            names: a.unknown_names().cloned(),
        };
        assembly.refresh(pattern, a, e, groups)?;
        Ok(assembly)
    }

    /// Refresh the numerical load after a genuine reassembly or rebias.
    /// Existing handles remain valid on the same pattern or its extension.
    pub(crate) fn refresh(
        &mut self,
        pattern: Option<Arc<Pattern>>,
        a: &SparseMatrix,
        e: &SparseMatrix,
        groups: &DynamicGroups,
    ) -> SpiceResult<()> {
        if a.cols() != a.rows()
            || e.rows() != a.rows()
            || e.cols() != a.cols()
            || pattern
                .as_ref()
                .is_some_and(|pattern| pattern.order() != a.rows())
        {
            return Err(numerical("complex assembly", "operator dimensions invalid"));
        }
        groups.validate(e)?;
        let same_circuit = match (&self.circuit_pattern, &pattern) {
            (Some(old), Some(new)) => Arc::ptr_eq(old, new),
            (None, None) => self.pattern.order() == a.rows(),
            _ => false,
        };
        if !same_circuit {
            self.pattern = match &pattern {
                Some(pattern) => Arc::clone(pattern),
                None => Arc::new(Pattern::new(a.rows(), [])?),
            };
            self.circuit_pattern = pattern;
            self.a_slots.clear();
            self.e_slots.clear();
        }
        self.pivot = a.pivot_tolerances();
        self.names = a.unknown_names().cloned();
        let a = a.triplets();
        let e = e.triplets();
        let mut extra = Vec::new();
        bind_slots(&self.pattern, a, &mut self.a_slots, &mut extra);
        bind_slots(&self.pattern, e, &mut self.e_slots, &mut extra);
        if !extra.is_empty() {
            // Without a circuit pattern, standalone matrices were originally
            // created row-major. New elements on a circuit retain its order.
            if self.circuit_pattern.is_none() {
                extra.sort_unstable();
            }
            self.pattern = Arc::new(self.pattern.extended(extra)?);
            let mut missing = Vec::new();
            bind_slots(&self.pattern, a, &mut self.a_slots, &mut missing);
            bind_slots(&self.pattern, e, &mut self.e_slots, &mut missing);
            if !missing.is_empty() {
                return Err(numerical("complex assembly", "incomplete spectral pattern"));
            }
        }
        self.values.resize(self.pattern.len(), Complex::ZERO);
        self.values.fill(Complex::ZERO);
        for (stamp, slot) in a.iter().zip(&self.a_slots) {
            add_real(&mut self.values[bound_slot(*slot)?], stamp.value)?;
        }
        self.stamps.clear();
        self.stamps.reserve(e.len());
        let mut group_index = 0;
        let mut index = 0;
        while let Some(stamp) = e.get(index) {
            let element = self.e_slots[index]
                .ok_or_else(|| numerical("complex assembly", "unbound dynamic stamp"))?;
            if let Some(group) = groups
                .groups
                .get(group_index)
                .filter(|group| group.triplets.start == index)
            {
                self.stamps
                    .push(ImaginaryStamp::Group(element, group_index));
                index = group.triplets.end;
                group_index += 1;
            } else {
                self.stamps
                    .push(ImaginaryStamp::Scalar(element, stamp.value));
                index += 1;
            }
        }
        self.groups.clone_from(&groups.groups);
        self.terms.clone_from(&groups.terms);
        Ok(())
    }

    fn load(&mut self, omega: f64) -> SpiceResult<()> {
        if !omega.is_finite() {
            return Err(numerical("complex assembly", "frequency invalid"));
        }
        for value in &mut self.values {
            value.im = 0.;
        }
        for &stamp in &self.stamps {
            let (element, value) = match stamp {
                ImaginaryStamp::Scalar(element, coefficient) => (element, omega * coefficient),
                ImaginaryStamp::Group(element, index) => {
                    let group = &self.groups[index];
                    let value = group_value(
                        &self.terms[group.terms.clone()],
                        group.scale,
                        group.divisor,
                        group.prescaled,
                        omega,
                    );
                    (element, value)
                }
            };
            add_imaginary(&mut self.values[element.index()], value)?;
        }
        Ok(())
    }

    pub(crate) fn order(&self) -> usize {
        self.pattern.order()
    }

    pub(crate) fn uses_circuit_pattern(&self) -> bool {
        self.circuit_pattern
            .as_ref()
            .is_some_and(|pattern| Arc::ptr_eq(pattern, &self.pattern))
    }

    /// Preserve `NIacIter`'s scalar reorder and zero-pivot retry policy.
    pub(crate) fn factorize(&mut self, omega: f64) -> SpiceResult<ComplexLu> {
        self.load(omega)?;
        factor_bound(&self.pattern, &self.values, self.pivot, self.names.as_ref())
    }
}

fn bound_slot(slot: Option<ElementId>) -> SpiceResult<usize> {
    slot.map(ElementId::index)
        .ok_or_else(|| numerical("complex assembly", "unbound static stamp"))
}

fn bind_slots(
    pattern: &Pattern,
    stamps: &[Triplet],
    slots: &mut Vec<Option<ElementId>>,
    missing: &mut Vec<(usize, usize)>,
) {
    slots.resize(stamps.len(), None);
    for (stamp, slot) in stamps.iter().zip(slots) {
        let position = (stamp.row, stamp.col);
        if slot.and_then(|id| pattern.position(id)) != Some(position) {
            *slot = pattern.find(stamp.row, stamp.col);
            if slot.is_none() {
                missing.push(position);
            }
        }
    }
}

fn factor_bound(
    pattern: &Arc<Pattern>,
    values: &[Complex],
    pivot: PivotTolerances,
    names: Option<&crate::maths::UnknownNames>,
) -> SpiceResult<ComplexLu> {
    let factors = crate::maths::linear::factor_shared_complex(pattern, values, pivot, names)?;
    Ok(ComplexLu {
        n: pattern.order(),
        order: ComplexOrder::Bound(Arc::clone(pattern)),
        factors,
    })
}

/// An assembled circuit matrix stores only coefficients in element-ID
/// order; standalone matrices retain their sorted coordinate triples.
#[derive(Debug, Clone)]
enum Assembly {
    Bound {
        pattern: Arc<Pattern>,
        values: Vec<Complex>,
    },
    Standalone(Vec<(usize, usize, Complex)>),
}

/// The coordinate order of a factor snapshot, shared without duplicating a
/// circuit pattern's positions. Standalone reuse can still compare against
/// either kind of previous snapshot.
#[derive(Debug, Clone)]
enum ComplexOrder {
    Bound(Arc<Pattern>),
    Standalone(Arc<Vec<(usize, usize)>>),
}

impl ComplexOrder {
    fn matches(&self, entries: &[(usize, usize, Complex)]) -> bool {
        let positions = entries.iter().map(|&(r, c, _)| (r, c));
        match self {
            Self::Bound(pattern) => pattern.positions().eq(positions),
            Self::Standalone(previous) => previous.iter().copied().eq(positions),
        }
    }
}

/// Complex assembled sparse matrix, independent of real stamping storage.
#[derive(Debug, Clone)]
pub struct ComplexMatrix {
    n: usize,
    assembly: Assembly,
    pivot: PivotTolerances,
    /// The circuit unknowns' names (from the real operator), for diagnostics.
    names: Option<crate::maths::UnknownNames>,
}
impl ComplexMatrix {
    /// A trusted sorted, unique assembly pass already produced complex
    /// values. Do not split them back into two real operators and reassemble.
    pub(super) fn from_assembled(n: usize, mut entries: Vec<(usize, usize, Complex)>) -> Self {
        debug_assert!(
            entries
                .iter()
                .all(|&(r, c, v)| r < n && c < n && v.is_finite())
        );
        debug_assert!(
            entries
                .windows(2)
                .all(|w| (w[0].0, w[0].1) < (w[1].0, w[1].1))
        );
        entries.retain(|&(_, _, v)| v != Complex::ZERO);
        for (_, _, v) in &mut entries {
            // Ordinary assembly drops zero real or imaginary stamps.
            if v.re == 0. {
                v.re = 0.;
            }
            if v.im == 0. {
                v.im = 0.;
            }
        }
        Self {
            n,
            assembly: Assembly::Standalone(entries),
            pivot: PivotTolerances::DEFAULT,
            names: None,
        }
    }

    /// Bind already assembled complex coefficients in stable element-ID order.
    /// # Errors
    /// Mismatched coefficient count or nonfinite values.
    pub(crate) fn from_bound_values(
        pattern: Arc<Pattern>,
        values: Vec<Complex>,
        pivot: PivotTolerances,
    ) -> SpiceResult<Self> {
        if values.len() != pattern.len() || values.iter().any(|v| !v.is_finite()) {
            return Err(numerical(
                "complex assembly",
                "invalid bound complex values",
            ));
        }
        Ok(Self {
            n: pattern.order(),
            assembly: Assembly::Bound { pattern, values },
            pivot,
            names: None,
        })
    }

    /// Borrow bound original coefficients in their stable creation order.
    pub(crate) fn bound_coefficients(&self) -> Option<(&Arc<Pattern>, &[Complex])> {
        match &self.assembly {
            Assembly::Bound { pattern, values } => Some((pattern, values)),
            Assembly::Standalone(_) => None,
        }
    }

    /// Assembles `A + j omega E`, preserving cancellations and checking
    /// overflow. The pivot tolerances are `a`'s.
    /// # Errors
    /// Invalid dimensions, frequency or coefficients.
    pub fn from_operators(a: &SparseMatrix, e: &SparseMatrix, omega: f64) -> SpiceResult<Self> {
        Self::from_operators_grouped(a, e, &DynamicGroups::default(), omega)
    }

    /// [`Self::from_operators`] with `groups` of `e`'s stamp-order
    /// contributions (see [`dynamic_terms`]) each added as one sum.
    /// # Errors
    /// As [`Self::from_operators`].
    pub fn from_operators_grouped(
        a: &SparseMatrix,
        e: &SparseMatrix,
        groups: &DynamicGroups,
        omega: f64,
    ) -> SpiceResult<Self> {
        square(a.rows(), a.cols())?;
        if e.rows() != a.rows() || e.cols() != a.cols() || !omega.is_finite() || omega < 0. {
            return Err(numerical(
                "complex assembly",
                "operator dimensions/frequency invalid",
            ));
        }
        let real = a
            .triplets()
            .iter()
            .map(|t| (t.row, t.col, Complex::real(t.value)));
        let imaginary = iter_dynamic_terms(e, groups, omega)?
            .map(|(row, col, v)| (row, col, Complex::imaginary(v)));
        let mut assembled =
            Vec::with_capacity(a.triplets().len().saturating_add(e.triplets().len()));
        for entry in real.chain(imaginary) {
            if !entry.2.is_finite() {
                return Err(numerical(
                    "complex assembly",
                    "non-finite coefficient/overflow",
                ));
            }
            assembled.push(entry);
        }
        // Equal coordinates must retain the original stamp order, including
        // intermediate cancellations and the zero-initialized complex sum.
        assembled.sort_by_key(|&(row, col, _)| (row, col));
        let mut len = 0;
        for read in 0..assembled.len() {
            let (row, col, value) = assembled[read];
            if len > 0 {
                let last = &mut assembled[len - 1];
                if (last.0, last.1) == (row, col) {
                    last.2 = last.2 + value;
                    if !last.2.is_finite() {
                        return Err(numerical("complex assembly", "duplicate sum overflow"));
                    }
                    continue;
                }
            }
            assembled[len] = (row, col, Complex::ZERO + value);
            len += 1;
        }
        assembled.truncate(len);
        assembled.retain(|&(_, _, v)| v != Complex::ZERO);
        Ok(Self {
            n: a.rows(),
            assembly: Assembly::Standalone(assembled),
            pivot: a.pivot_tolerances(),
            names: a.unknown_names().cloned(),
        })
    }

    /// `CKTacLoad` into a circuit pattern: every element of `pattern` (zeros
    /// included, as ngspice allocates them at setup) holds the sum of `a`'s
    /// contributions as its real part and of `omega` times `e`'s as its
    /// imaginary part, each summed in stamp order (`omega` may be negative, as
    /// `CKTomega` is for `.disto`'s `f1 - f2`). `None` when a stamp lies
    /// outside the pattern.
    ///
    /// Factoring it ([`Self::factorize`]) shares the circuit's SPARSE frame
    /// and pivot order with its real solves, as `NIacIter` does.
    /// # Errors
    /// Invalid dimensions, frequency or coefficients.
    pub fn from_operators_on(
        pattern: &Arc<crate::maths::Pattern>,
        a: &SparseMatrix,
        e: &SparseMatrix,
        omega: f64,
    ) -> SpiceResult<Option<Self>> {
        Self::from_operators_grouped_on(pattern, a, e, &DynamicGroups::default(), omega)
    }

    /// [`Self::from_operators_on`] with `groups` of `e`'s stamp-order
    /// contributions (see [`dynamic_terms`]) each added as one sum.
    /// # Errors
    /// As [`Self::from_operators_on`].
    pub fn from_operators_grouped_on(
        pattern: &Arc<crate::maths::Pattern>,
        a: &SparseMatrix,
        e: &SparseMatrix,
        groups: &DynamicGroups,
        omega: f64,
    ) -> SpiceResult<Option<Self>> {
        let n = pattern.order();
        if a.rows() != n || a.cols() != n || e.rows() != n || e.cols() != n {
            return Err(numerical("complex assembly", "operator dimensions invalid"));
        }
        // `CKTomega` may be negative: `.disto` loads at `f1 - f2`.
        if !omega.is_finite() {
            return Err(numerical("complex assembly", "frequency invalid"));
        }
        let mut values = vec![Complex::ZERO; pattern.len()];
        // The bound real operator already has one accumulated value for
        // each element. Skip the row-major view and coordinate lookups if
        // it is bound to this exact pattern. Zero (including -0) was
        // omitted by the old triplet view, so keep the zero initialization.
        if let Some((source, real)) = a
            .bound_values()
            .filter(|(source, _)| Arc::ptr_eq(source, pattern))
        {
            debug_assert_eq!(source.len(), values.len());
            for (value, &re) in values.iter_mut().zip(real) {
                if !re.is_finite() {
                    return Err(numerical(
                        "complex assembly",
                        "non-finite coefficient/overflow",
                    ));
                }
                if re != 0.0 {
                    value.re = re;
                }
            }
        } else {
            for t in a.triplets() {
                let Some(id) = pattern.find(t.row, t.col) else {
                    return Ok(None);
                };
                add_real(&mut values[id.index()], t.value)?;
            }
        }
        if groups.is_empty()
            && let Some((_, dynamic)) = e
                .bound_values()
                .filter(|(source, _)| Arc::ptr_eq(source, pattern))
        {
            // An already accumulated E has only one coefficient per
            // element. Preserve the previous zero-initialized addition,
            // including the sign of an underflowed imaginary term.
            for (value, &coefficient) in values.iter_mut().zip(dynamic) {
                if coefficient != 0.0 {
                    add_imaginary(value, omega * coefficient)?;
                }
            }
        } else {
            for (row, col, v) in iter_dynamic_terms(e, groups, omega)? {
                let Some(id) = pattern.find(row, col) else {
                    return Ok(None);
                };
                add_imaginary(&mut values[id.index()], v)?;
            }
        }
        Ok(Some(Self {
            n,
            assembly: Assembly::Bound {
                pattern: Arc::clone(pattern),
                values,
            },
            pivot: a.pivot_tolerances(),
            names: a.unknown_names().cloned(),
        }))
    }

    /// Orders and factors a brand-new SPARSE matrix whose elements are
    /// created in `entries` order (for a bound matrix, the circuit's element
    /// order), with `SMPcReorder` alone: no `spMNA_Preorder` and no pivot
    /// order inherited from a real factorization. This is the matrix
    /// `sens_sens()` (`cktsens.c`) factors at each frequency, after
    /// `CKTunsetup`/`CKTsetup` rebuilt the circuit matrix and `NIacIter`
    /// reordered it.
    /// # Errors
    /// Structurally or numerically singular matrix.
    pub fn factorize_new_matrix(&self) -> SpiceResult<ComplexLu> {
        let mut sparse = self.fresh_frame()?;
        crate::maths::linear::require_translated(
            "complex sparse LU",
            &sparse,
            self.names.as_ref(),
        )?;
        let status = sparse.order_and_factor(self.pivot.relative, self.pivot.absolute);
        check_status("complex sparse LU", status, &sparse, self.names.as_ref())?;
        Ok(ComplexLu {
            n: self.n,
            order: self.order_key(),
            factors: ComplexFactors {
                work: sparse.last_attempt(),
                sparse: Arc::new(sparse),
            },
        })
    }

    /// Orders and factors (`SMPpreOrder` + `SMPcReorder`).
    /// # Errors
    /// Structurally or numerically singular matrix.
    pub fn factorize(&self) -> SpiceResult<ComplexLu> {
        if let Assembly::Bound { pattern, values } = &self.assembly {
            return factor_bound(pattern, values, self.pivot, self.names.as_ref());
        }
        let mut sparse = self.fresh_frame()?;
        order_fresh(
            "complex sparse LU",
            &mut sparse,
            self.pivot,
            self.names.as_ref(),
        )?;
        Ok(ComplexLu {
            n: self.n,
            order: self.order_key(),
            factors: ComplexFactors {
                work: sparse.last_attempt(),
                sparse: Arc::new(sparse),
            },
        })
    }

    fn fresh_frame(&self) -> SpiceResult<Sparse<Complex>> {
        match &self.assembly {
            Assembly::Bound { pattern, values } => Sparse::from_pattern(pattern, values),
            Assembly::Standalone(entries) => {
                Sparse::from_originals(self.n, entries.iter().map(|&(r, c, v)| (r + 1, c + 1, v)))
            }
        }
    }

    fn order_key(&self) -> ComplexOrder {
        match &self.assembly {
            Assembly::Bound { pattern, .. } => ComplexOrder::Bound(Arc::clone(pattern)),
            Assembly::Standalone(entries) => ComplexOrder::Standalone(Arc::new(
                entries.iter().map(|&(r, c, _)| (r, c)).collect(),
            )),
        }
    }

    /// The numeric original-element stream in this matrix's creation order.
    /// Bound circuit matrices borrow their values; standalone matrices
    /// materialize only their folded numeric entries when needed.
    fn original_values(&self) -> Cow<'_, [Complex]> {
        match &self.assembly {
            Assembly::Bound { values, .. } => Cow::Borrowed(values),
            Assembly::Standalone(entries) => {
                Cow::Owned(entries.iter().map(|&(_, _, value)| value).collect())
            }
        }
    }

    fn shares_order_with(&self, previous: &ComplexLu) -> bool {
        previous.n == self.n
            && match (&self.assembly, &previous.order) {
                (Assembly::Bound { pattern, .. }, ComplexOrder::Bound(old)) => {
                    Arc::ptr_eq(pattern, old)
                }
                (Assembly::Standalone(entries), order) => order.matches(entries),
                _ => false,
            }
    }

    /// Factor an independent complex operator with another point's symbolic
    /// topology, without mutating the circuit's cached pivot order.
    ///
    /// Numeric factors and per-point pivot status remain owned independently.
    /// A zero pivot retries with a fresh threshold order for this point only.
    /// Callers must not use this for a warm-started, frequency-dependent bias.
    ///
    /// # Errors
    /// Invalid or singular numeric factorization.
    pub fn factorize_independent(&self, previous: Option<&ComplexLu>) -> SpiceResult<ComplexLu> {
        let Some(previous) = previous else {
            return self.factorize_new_matrix();
        };
        if !self.shares_order_with(previous) {
            return self.factorize_new_matrix();
        }
        let mut sparse = match &self.assembly {
            Assembly::Bound { values, .. } => {
                previous.factors.sparse.fork_loaded(values.iter().copied())
            }
            Assembly::Standalone(entries) => previous
                .factors
                .sparse
                .fork_loaded(entries.iter().map(|&(_, _, value)| value)),
        };
        let mut status = sparse.factor_with_workspace(&mut Vec::new());
        let mut work = sparse.last_attempt();
        if status == Status::ZeroDiag {
            work.zero_pivot_retries += 1;
            match &self.assembly {
                Assembly::Bound { values, .. } => {
                    sparse.reload_originals_iter(values.iter().copied());
                }
                Assembly::Standalone(entries) => {
                    sparse.reload_originals_iter(entries.iter().map(|&(_, _, value)| value));
                }
            }
            status = sparse.order_and_factor(self.pivot.relative, self.pivot.absolute);
            work += sparse.last_attempt();
        }
        check_status("complex sparse LU", status, &sparse, self.names.as_ref())?;
        Ok(ComplexLu {
            n: self.n,
            order: self.order_key(),
            factors: ComplexFactors {
                work,
                sparse: Arc::new(sparse),
            },
        })
    }

    /// Refactors with the pivot order of `previous` when the pattern is
    /// identical (`SMPcLUfac`, `spFactor`), reordering after a zero pivot
    /// (`SMPcReorder`) as `NIacIter` does; otherwise orders afresh.
    /// # Errors
    /// Structurally or numerically singular matrix.
    pub fn factorize_reusing(&self, previous: &ComplexLu) -> SpiceResult<ComplexLu> {
        let Assembly::Standalone(entries) = &self.assembly else {
            // The circuit pattern carries the pivot order itself.
            return self.factorize();
        };
        if previous.n != self.n || !previous.order.matches(entries) {
            return self.factorize();
        }
        let mut sparse = previous
            .factors
            .sparse
            .fork_loaded(entries.iter().map(|&(_, _, v)| v));
        let load = |sparse: &mut Sparse<Complex>| {
            sparse.reload_originals_iter(entries.iter().map(|&(_, _, v)| v));
        };
        let mut status = sparse.factor_with_workspace(&mut Vec::new());
        let mut work = sparse.last_attempt();
        if status == Status::ZeroDiag {
            work.zero_pivot_retries += 1;
            load(&mut sparse);
            status = sparse.order_and_factor(self.pivot.relative, self.pivot.absolute);
            work += sparse.last_attempt();
        }
        check_status("complex sparse LU", status, &sparse, self.names.as_ref())?;
        Ok(ComplexLu {
            n: self.n,
            order: previous.order.clone(),
            factors: ComplexFactors {
                work,
                sparse: Arc::new(sparse),
            },
        })
    }
}

/// Independent small-signal points share an immutable sparse elimination plan,
/// never their numeric pivots or the circuit's mutable ordering cache.
///
/// A tile contains at most four points and is allowed to fail per lane.
#[derive(Debug, Default)]
pub struct IndependentComplexBatch {
    previous: Option<ComplexLu>,
    workspace: IndependentFactorTileWorkspace,
}

impl IndependentComplexBatch {
    /// Solve independent numerical matrices and right-hand sides without
    /// constructing scalar factor snapshots for every successful SIMD lane.
    /// Results retain one status per input matrix, including after failures.
    /// All matrices must have a corresponding external-order RHS.
    ///
    /// # Errors
    /// A missing RHS or failure to allocate the bounded result list.
    pub fn solve(
        &mut self,
        matrices: &[ComplexMatrix],
        rhs: &[&[Complex]],
        transposed: bool,
    ) -> SpiceResult<Vec<SpiceResult<Vec<Complex>>>> {
        if matrices.len() != rhs.len() {
            return Err(numerical(
                "independent complex solve",
                "matrix/RHS point count mismatch",
            ));
        }
        let mut results = Vec::new();
        results.try_reserve(matrices.len()).map_err(|error| {
            numerical(
                "independent complex solve",
                format!("result allocation: {error}"),
            )
        })?;
        let offset = if self.previous.is_none() && !matrices.is_empty() {
            results.push(self.solve_one(&matrices[0], rhs[0], transposed));
            1
        } else {
            0
        };
        for (tile, source_tile) in matrices[offset..].chunks(4).zip(rhs[offset..].chunks(4)) {
            if let Some(previous) = self.previous.as_ref().filter(|previous| {
                tile.len() >= 2 && tile.iter().all(|matrix| matrix.shares_order_with(previous))
            }) {
                let inputs: Vec<_> = tile.iter().map(ComplexMatrix::original_values).collect();
                let originals: Vec<&[Complex]> = inputs.iter().map(Cow::as_ref).collect();
                if let Some((statuses, solutions)) = Sparse::factor_and_solve_independent_tile(
                    &previous.factors.sparse,
                    &originals,
                    source_tile,
                    &mut self.workspace,
                    transposed,
                ) {
                    for ((matrix, rhs), (status, solution)) in tile
                        .iter()
                        .zip(source_tile.iter().copied())
                        .zip(statuses.into_iter().zip(solutions))
                    {
                        if status == Status::Okay
                            && let Some(solution) = solution
                        {
                            results.push(Ok(solution));
                            continue;
                        }
                        // A failed lane is retried independently with the
                        // exact scalar pivot/reordering and error policy.
                        results.push(self.solve_one(matrix, rhs, transposed));
                    }
                    continue;
                }
            }
            for (matrix, rhs) in tile.iter().zip(source_tile.iter().copied()) {
                results.push(self.solve_one(matrix, rhs, transposed));
            }
        }
        Ok(results)
    }

    fn solve_one(
        &mut self,
        matrix: &ComplexMatrix,
        rhs: &[Complex],
        transposed: bool,
    ) -> SpiceResult<Vec<Complex>> {
        let factors = matrix.factorize_independent(self.previous.as_ref())?;
        let result = if transposed {
            factors.solve_transposed(rhs)
        } else {
            factors.solve(rhs)
        };
        self.previous = Some(factors);
        result
    }

    /// Factor independent matrices in input order, reporting every lane's
    /// status even when another point fails. Zero pivots retry their own lane
    /// with a scalar pivot search; tails use actual lanes, not dummy operators.
    pub fn factorize(&mut self, matrices: &[ComplexMatrix]) -> Vec<SpiceResult<ComplexLu>> {
        let mut results = Vec::with_capacity(matrices.len());
        if matrices.is_empty() {
            return results;
        }
        let mut offset = 0;
        if self.previous.is_none() {
            let first = matrices[0].factorize_independent(None);
            match first {
                Ok(factor) => {
                    self.previous = Some(factor.clone());
                    results.push(Ok(factor));
                    offset = 1;
                }
                Err(error) => {
                    results.push(Err(error));
                    offset = 1;
                }
            }
        }
        if let Some(previous) = self.previous.as_ref().filter(|previous| {
            matrices.len() - offset >= 2
                && matrices[offset..]
                    .iter()
                    .all(|matrix| matrix.shares_order_with(previous))
        }) {
            let mut frames: Vec<_> = matrices[offset..]
                .iter()
                .map(|matrix| match &matrix.assembly {
                    Assembly::Bound { values, .. } => {
                        previous.factors.sparse.fork_loaded(values.iter().copied())
                    }
                    Assembly::Standalone(entries) => previous
                        .factors
                        .sparse
                        .fork_loaded(entries.iter().map(|&(_, _, value)| value)),
                })
                .collect();
            if let Some(statuses) =
                Sparse::factor_independent_tile(&mut frames, &mut self.workspace)
            {
                for ((matrix, mut sparse), mut status) in
                    matrices[offset..].iter().zip(frames).zip(statuses)
                {
                    let mut work = sparse.last_attempt();
                    if status == Status::ZeroDiag {
                        work.zero_pivot_retries += 1;
                        status =
                            sparse.order_and_factor(matrix.pivot.relative, matrix.pivot.absolute);
                        work += sparse.last_attempt();
                    }
                    if let Err(error) =
                        check_status("complex sparse LU", status, &sparse, matrix.names.as_ref())
                    {
                        results.push(Err(error));
                        continue;
                    }
                    let factor = ComplexLu {
                        n: matrix.n,
                        order: matrix.order_key(),
                        factors: ComplexFactors {
                            sparse: Arc::new(sparse),
                            work,
                        },
                    };
                    self.previous = Some(factor.clone());
                    results.push(Ok(factor));
                }
                return results;
            }
        }
        for matrix in &matrices[offset..] {
            match matrix.factorize_independent(self.previous.as_ref()) {
                Ok(factor) => {
                    self.previous = Some(factor.clone());
                    results.push(Ok(factor));
                }
                Err(error) => {
                    results.push(Err(error));
                }
            }
        }
        results
    }
}

/// Owned complex factors; subsequent real operator mutations cannot stale them.
#[derive(Debug, Clone)]
pub struct ComplexLu {
    n: usize,
    order: ComplexOrder,
    factors: ComplexFactors,
}
impl ComplexLu {
    /// Actual structural and numeric storage in this immutable factor snapshot.
    #[must_use = "the returned storage counts quantify this factor snapshot's memory footprint"]
    pub fn factor_storage(&self) -> FactorStorage {
        self.factors.sparse.storage()
    }

    /// Actual work of the operation producing this snapshot.
    #[must_use = "the returned counters describe the work that produced this factor snapshot"]
    pub const fn factor_work(&self) -> FactorWork {
        self.factors.work
    }

    /// Solves `A x = b` (`SMPcSolve`).
    /// # Errors
    /// Wrong RHS size, non-finite RHS or solution.
    pub fn solve(&self, rhs: &[Complex]) -> SpiceResult<Vec<Complex>> {
        self.solve_with(rhs, false)
    }

    /// Solves the transposed (not conjugated) system `A^T x = b` with the same
    /// factors. This is the adjoint solve of `.noise` (C `SMPcaSolve` in
    /// `NInzIter`).
    /// # Errors
    /// Wrong RHS size, non-finite RHS or solution.
    pub fn solve_transposed(&self, rhs: &[Complex]) -> SpiceResult<Vec<Complex>> {
        self.solve_with(rhs, true)
    }

    fn solve_with(&self, rhs: &[Complex], transposed: bool) -> SpiceResult<Vec<Complex>> {
        if let ComplexOrder::Bound(pattern) = &self.order {
            pattern.with_complex_workspace(|workspace| self.solve_in(rhs, transposed, workspace))
        } else {
            self.solve_in(rhs, transposed, &mut Vec::new())
        }
    }

    /// Solves using caller-owned scratch, for repeated RHS or concurrent
    /// independent solves. The scratch contents are unspecified afterward.
    /// # Errors
    /// Wrong RHS size, non-finite RHS or solution.
    pub fn solve_with_workspace(
        &self,
        rhs: &[Complex],
        workspace: &mut Vec<Complex>,
    ) -> SpiceResult<Vec<Complex>> {
        self.solve_in(rhs, false, workspace)
    }

    /// Transposed counterpart of [`Self::solve_with_workspace`].
    /// # Errors
    /// Wrong RHS size, non-finite RHS or solution.
    pub fn solve_transposed_with_workspace(
        &self,
        rhs: &[Complex],
        workspace: &mut Vec<Complex>,
    ) -> SpiceResult<Vec<Complex>> {
        self.solve_in(rhs, true, workspace)
    }

    fn solve_in(
        &self,
        rhs: &[Complex],
        transposed: bool,
        workspace: &mut Vec<Complex>,
    ) -> SpiceResult<Vec<Complex>> {
        let mut out = Vec::new();
        self.solve_into(rhs, workspace, &mut out, transposed)?;
        Ok(out)
    }

    /// Solve into caller-owned buffers, retaining both internal scratch and
    /// external-order result capacity between port excitations. The result
    /// and scratch contents are unspecified on error.
    pub(crate) fn solve_into(
        &self,
        rhs: &[Complex],
        workspace: &mut Vec<Complex>,
        out: &mut Vec<Complex>,
        transposed: bool,
    ) -> SpiceResult<()> {
        if rhs.len() != self.n || rhs.iter().any(|v| !v.is_finite()) {
            return Err(numerical("complex solve", "invalid RHS"));
        }
        self.factors
            .sparse
            .factors()?
            .solve_into(rhs, workspace, out, transposed)?;
        if out.iter().any(|v| !v.is_finite()) {
            return Err(numerical(
                "complex solve",
                "non-finite solution/singular system",
            ));
        }
        Ok(())
    }

    /// Solve consecutive RHS-major vectors using one factor traversal per tile.
    ///
    /// Output preserves RHS order and external matrix ordering. Transposition
    /// does not conjugate the factors. Scratch and output capacities are reusable.
    ///
    /// # Errors
    /// Invalid RHS length, non-finite input or solution, or insufficient storage.
    pub fn solve_batch_into(
        &self,
        rhs: &[Complex],
        workspace: &mut SolveBatchWorkspace<Complex>,
        out: &mut Vec<Complex>,
        transposed: bool,
    ) -> Result<(), BatchSolveFailure> {
        self.factors
            .sparse
            .factors()?
            .solve_batch_into(rhs, workspace, out, transposed)
    }

    /// Binary-scaled determinant: `(mantissa, base-2 exponent)` with
    /// `1 <= max(|re|, |im|) < 2` normalization.
    /// # Errors
    /// Non-finite/invalid inverse factors or an out-of-range exponent.
    pub fn determinant(&self) -> SpiceResult<(Complex, i64)> {
        self.factors.sparse.factors()?.determinant()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_physical_backward_error(
        coefficients: &[(usize, usize, f64, f64)],
        omega: f64,
        transpose: bool,
        actual: &[Complex],
        rhs: &[Complex; 3],
    ) {
        // Independent physical backward-error check against A+jωE
        // rather than trusting agreement between two LU algorithms.
        let mut product = [Complex::ZERO; 3];
        let mut row_norm = [0.; 3];
        for &(r, c, conductance, capacitance) in coefficients {
            let (row, col) = if transpose { (c, r) } else { (r, c) };
            let value = Complex::new(conductance, omega * capacitance);
            product[row] = product[row] + value * actual[col];
            row_norm[row] += value.magnitude();
        }
        let solution_norm = actual
            .iter()
            .map(|value| value.magnitude())
            .fold(0., f64::max);
        for (row, value) in product.iter().enumerate() {
            let error = (*value - rhs[row]).magnitude();
            let operator_scale = row_norm[row] * solution_norm;
            let scale = operator_scale + rhs[row].magnitude();
            assert!(
                error <= 1e-12 * scale,
                "backward residual at ω={omega} transpose={transpose} row={row}: {error:e} / {scale:e}",
            );
        }
    }

    #[test]
    fn independent_frequency_tiles_match_scalar_solve_and_transpose() {
        let positions = (0..3).flat_map(|r| (0..3).map(move |c| (r, c)));
        let pattern = Arc::new(Pattern::new(3, positions).unwrap());
        let mut a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let coefficients = [
            (0, 0, 5., 0.125),
            (0, 1, -0.5, -0.05),
            (1, 0, 0.75, 0.025),
            (1, 1, 7., 0.3),
            (1, 2, -0.25, 0.2),
            (2, 1, -0.125, 0.08),
            (2, 2, 9., 0.4),
        ];
        for &(r, c, conductance, capacitance) in &coefficients {
            a.add(r, c, conductance).unwrap();
            e.add(r, c, capacitance).unwrap();
        }
        let frequencies = [0., 0.01, 0.1, 1., 3., 10., 20.];
        let matrices: Vec<_> = frequencies
            .map(|omega| {
                ComplexMatrix::from_operators_on(&pattern, &a, &e, omega)
                    .unwrap()
                    .unwrap()
            })
            .into();
        let rhs = [
            Complex::new(1., 2.),
            Complex::new(-2., 3.),
            Complex::new(4., -1.),
        ];
        let mut batch = IndependentComplexBatch::default();
        let mut refactored = 0;
        for tile in matrices.chunks(4) {
            let factors = batch.factorize(tile);
            assert_eq!(factors.len(), tile.len());
            for (matrix, factor) in tile.iter().zip(factors) {
                let factor = factor.unwrap();
                refactored += factor.factor_work().fixed_refactors;
                let scalar = matrix.factorize_new_matrix().unwrap();
                for transpose in [false, true] {
                    let actual = if transpose {
                        factor.solve_transposed(&rhs).unwrap()
                    } else {
                        factor.solve(&rhs).unwrap()
                    };
                    let expected = if transpose {
                        scalar.solve_transposed(&rhs).unwrap()
                    } else {
                        scalar.solve(&rhs).unwrap()
                    };
                    for (actual, expected) in actual.into_iter().zip(expected) {
                        let scale = expected.re.abs().max(expected.im.abs()).max(1.);
                        assert!((actual.re - expected.re).abs() <= 1e-12 * scale);
                        assert!((actual.im - expected.im).abs() <= 1e-12 * scale);
                    }
                }
            }
        }
        // The no-snapshot path keeps factors packed through the solve,
        // including transposes and the final partial tile.
        let rhs_lanes = vec![rhs.as_slice(); matrices.len()];
        for transpose in [false, true] {
            let mut solve_batch = IndependentComplexBatch::default();
            let packed_solutions = solve_batch.solve(&matrices, &rhs_lanes, transpose).unwrap();
            assert_eq!(packed_solutions.len(), matrices.len());
            for (index, (matrix, solution)) in matrices.iter().zip(packed_solutions).enumerate() {
                let scalar = matrix.factorize_new_matrix().unwrap();
                let expected = if transpose {
                    scalar.solve_transposed(&rhs).unwrap()
                } else {
                    scalar.solve(&rhs).unwrap()
                };
                let actual = solution.unwrap();
                for (a, b) in actual.iter().zip(expected) {
                    let scale = b.re.abs().max(b.im.abs()).max(1.);
                    assert!((a.re - b.re).abs() <= 1e-12 * scale);
                    assert!((a.im - b.im).abs() <= 1e-12 * scale);
                }
                check_physical_backward_error(
                    &coefficients,
                    frequencies[index],
                    transpose,
                    &actual,
                    &rhs,
                );
            }
        }
        assert!(
            refactored >= 5,
            "the independent SIMD refactor path was not used"
        );
    }

    #[test]
    fn independent_batch_recovers_one_lanes_zero_pivot_without_poisoning_peers() {
        let pattern = Arc::new(Pattern::new(2, [(0, 0), (0, 1), (1, 0), (1, 1)]).unwrap());
        let e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut matrices = Vec::new();
        for diagonal in [3., 0., 4., 5., 6.] {
            let mut a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
            a.add(0, 0, diagonal).unwrap();
            a.add(0, 1, 1.).unwrap();
            a.add(1, 0, 1.).unwrap();
            a.add(1, 1, 2.).unwrap();
            matrices.push(
                ComplexMatrix::from_operators_on(&pattern, &a, &e, 0.)
                    .unwrap()
                    .unwrap(),
            );
        }
        let rhs = [Complex::new(1., -2.), Complex::new(0.5, 3.)];
        let mut batch = IndependentComplexBatch::default();
        let factors = batch.factorize(&matrices);
        assert_eq!(factors.len(), matrices.len());
        for (matrix, candidate) in matrices.iter().zip(factors) {
            let candidate = candidate.unwrap();
            let scalar = matrix.factorize_new_matrix().unwrap();
            for transpose in [false, true] {
                let reference = if transpose {
                    scalar.solve_transposed(&rhs).unwrap()
                } else {
                    scalar.solve(&rhs).unwrap()
                };
                let actual = if transpose {
                    candidate.solve_transposed(&rhs).unwrap()
                } else {
                    candidate.solve(&rhs).unwrap()
                };
                for (a, b) in actual.iter().zip(reference.iter()) {
                    assert!((*a - *b).magnitude() <= 1e-12);
                }
            }
        }
    }

    #[test]
    fn independent_batch_keeps_range_extreme_lanes_isolated() {
        let pattern = Arc::new(Pattern::new(2, [(0, 0), (1, 1)]).unwrap());
        let e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let scales = [
            (2., 4.),
            (f64::MAX, 1.),
            (1., f64::MAX),
            (f64::MIN_POSITIVE, 1.),
            (1e-300, 1e300),
            (1e300, 1e-300),
            (8., 1e-200),
        ];
        let matrices: Vec<_> = scales
            .iter()
            .map(|&(first, second)| {
                let mut a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
                a.add(0, 0, first).unwrap();
                a.add(1, 1, second).unwrap();
                ComplexMatrix::from_operators_on(&pattern, &a, &e, 0.)
                    .unwrap()
                    .unwrap()
            })
            .collect();
        let sources: Vec<_> = scales
            .iter()
            .map(|&(first, second)| [Complex::real(first), Complex::real(second)])
            .collect();
        let rhs: Vec<_> = sources.iter().map(<[Complex; 2]>::as_slice).collect();
        for transposed in [false, true] {
            let mut batch = IndependentComplexBatch::default();
            let actual = batch.solve(&matrices, &rhs, transposed).unwrap();
            assert_eq!(actual.len(), matrices.len());
            for (index, (matrix, candidate)) in matrices.iter().zip(actual).enumerate() {
                let reference = matrix.factorize_new_matrix().and_then(|factor| {
                    if transposed {
                        factor.solve_transposed(rhs[index])
                    } else {
                        factor.solve(rhs[index])
                    }
                });
                match (reference, candidate) {
                    (Ok(reference), Ok(candidate)) => {
                        for (a, b) in candidate.iter().zip(reference) {
                            let scale = b.re.abs().max(b.im.abs()).max(1.);
                            assert!((a.re - b.re).abs() <= 1e-12 * scale);
                            assert!((a.im - b.im).abs() <= 1e-12 * scale);
                        }
                    }
                    (Err(_), Err(_)) => {}
                    (reference, candidate) => panic!(
                        "lane {index}, transposed={transposed}: scalar {reference:?}, batch {candidate:?}"
                    ),
                }
            }
        }
    }

    #[test]
    fn independent_tile_isolates_a_singular_frequency_lane() {
        let pattern = Arc::new(Pattern::new(2, [(0, 0), (1, 1)]).unwrap());
        let mut a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        a.add(0, 0, 2.).unwrap();
        e.add(1, 1, 1.).unwrap();
        let matrices: Vec<_> = [1., 2., 0., 4.]
            .map(|omega| {
                ComplexMatrix::from_operators_on(&pattern, &a, &e, omega)
                    .unwrap()
                    .unwrap()
            })
            .into();
        let mut batch = IndependentComplexBatch::default();
        let factors = batch.factorize(&matrices);
        assert_eq!(factors.len(), 4);
        assert!(factors[0].is_ok());
        assert!(factors[1].is_ok());
        assert!(factors[2].is_err());
        assert!(factors[3].is_ok());
        let rhs = [Complex::real(2.), Complex::real(1.)];
        let reference = matrices[1].factorize_new_matrix().unwrap();
        let actual = factors[1].as_ref().unwrap().solve(&rhs).unwrap();
        assert_eq!(actual, reference.solve(&rhs).unwrap());
        let rhs_lanes = [rhs.as_slice(); 4];
        let solved = IndependentComplexBatch::default()
            .solve(&matrices, &rhs_lanes, false)
            .unwrap();
        assert_eq!(solved.len(), 4);
        assert!(solved[0].is_ok());
        assert!(solved[1].is_ok());
        assert!(solved[2].is_err());
        assert!(solved[3].is_ok());
        let solved_from_failure = IndependentComplexBatch::default()
            .solve(&matrices[2..], &rhs_lanes[..2], false)
            .unwrap();
        assert_eq!(solved_from_failure.len(), 2);
        assert!(solved_from_failure[0].is_err());
        assert!(solved_from_failure[1].is_ok());
        // A fresh batch can also recover when its very first point is
        // singular: every subsequent independent point gets a status.
        let from_singular = IndependentComplexBatch::default().factorize(&matrices[2..]);
        assert_eq!(from_singular.len(), 2);
        assert!(from_singular[0].is_err());
        assert!(from_singular[1].is_ok());
    }

    #[test]
    fn spectral_load_matches_ordered_assembly_and_reuses_storage() {
        let n = 3;
        let pattern =
            Arc::new(Pattern::new(n, [(2, 1), (0, 0), (1, 1), (2, 2), (0, 1), (1, 0)]).unwrap());
        let mut a = SparseMatrix::new(n, n);
        let mut e = SparseMatrix::new(n, n);
        let mut groups = DynamicGroups::new();
        for (r, c, v) in [
            (0, 0, 4.),
            (1, 1, 5.),
            (2, 2, 6.),
            (0, 1, -1.),
            (1, 0, 2.),
            (2, 1, 0.125),
        ] {
            a.add(r, c, v).unwrap();
        }
        for term in [1e16, -1e16, 0.125] {
            e.add(0, 1, 3. * term / 2.).unwrap();
        }
        groups
            .push(&mut e, 0..3, &[1e16, 0., -1e16, 0.125], 3., 2., false)
            .unwrap();
        e.add(1, 1, f64::MIN_POSITIVE).unwrap();
        e.add(2, 1, -0.5).unwrap();
        e.add(2, 2, -0.25).unwrap();
        groups.push(&mut e, 5..6, &[-0.25], 1., 1., true).unwrap();
        let mut plan = SpectralAssembly::bind(Some(Arc::clone(&pattern)), &a, &e, &groups).unwrap();
        let pointer = plan.values.as_ptr();
        let rhs = [
            Complex::new(1., -2.),
            Complex::real(3.),
            Complex::imaginary(4.),
        ];
        let bits = |v: Complex| (v.re.to_bits(), v.im.to_bits());
        for omega in [0., -0., f64::MIN_POSITIVE, -0.25, 0.25, 7.] {
            plan.load(omega).unwrap();
            let reference =
                ComplexMatrix::from_operators_grouped_on(&pattern, &a, &e, &groups, omega)
                    .unwrap()
                    .unwrap();
            let (_, expected) = reference.bound_coefficients().unwrap();
            assert!(
                plan.values
                    .iter()
                    .copied()
                    .map(bits)
                    .eq(expected.iter().copied().map(bits))
            );
            let solution = plan.factorize(omega).unwrap().solve(&rhs).unwrap();
            let reference = reference.factorize().unwrap().solve(&rhs).unwrap();
            assert!(
                solution
                    .iter()
                    .copied()
                    .map(bits)
                    .eq(reference.iter().copied().map(bits))
            );
            assert_eq!(plan.values.as_ptr(), pointer);
        }
        assert!(plan.load(f64::NAN).is_err());
        assert!(plan.load(f64::MAX).is_err());
        plan.load(1.).unwrap();
        let mut foreign = SparseMatrix::new(n, n);
        foreign.add(0, 0, 1.).unwrap();
        assert!(plan.refresh(Some(pattern), &a, &foreign, &groups).is_err());
    }

    #[test]
    fn spectral_pattern_extends_once_and_refreshes_changing_coordinates() {
        let pattern = Arc::new(Pattern::new(3, [(0, 0), (1, 1), (2, 2)]).unwrap());
        let mut a = SparseMatrix::new(3, 3);
        let mut e = SparseMatrix::new(3, 3);
        let groups = DynamicGroups::new();
        for row in 0..3 {
            a.add(row, row, 4.).unwrap();
        }
        let mut plan = SpectralAssembly::bind(Some(Arc::clone(&pattern)), &a, &e, &groups).unwrap();
        assert!(plan.uses_circuit_pattern());
        let rhs = [Complex::real(1.), Complex::new(2., 3.), Complex::real(-4.)];
        let mut previous = None;
        for (row, col) in [(0, 1), (0, 1), (1, 2), (0, 1)] {
            e.clear();
            e.add(row, col, 0.25).unwrap();
            plan.refresh(Some(Arc::clone(&pattern)), &a, &e, &groups)
                .unwrap();
            assert!(!plan.uses_circuit_pattern());
            if let Some((old, contains)) = previous.take()
                && contains == (row, col)
            {
                assert!(Arc::ptr_eq(&old, &plan.pattern));
            }
            previous = Some((Arc::clone(&plan.pattern), (row, col)));
            let omega = 2.;
            let reference = ComplexMatrix::from_operators(&a, &e, omega)
                .unwrap()
                .factorize()
                .unwrap();
            let actual = plan.factorize(omega).unwrap();
            for (solution, expected) in [
                (actual.solve(&rhs).unwrap(), reference.solve(&rhs).unwrap()),
                (
                    actual.solve_transposed(&rhs).unwrap(),
                    reference.solve_transposed(&rhs).unwrap(),
                ),
            ] {
                for (got, want) in solution.into_iter().zip(expected) {
                    assert!((got - want).magnitude() < 1e-14);
                }
            }
        }
        assert_eq!(pattern.len(), 3);
        assert_eq!(plan.pattern.len(), 5);
        // Missing and newly introduced coordinates never leave stale values.
        e.clear();
        plan.refresh(Some(pattern), &a, &e, &groups).unwrap();
        let actual = plan.factorize(2.).unwrap().solve(&rhs).unwrap();
        assert_eq!(actual, rhs.map(|v| v / Complex::real(4.)));
    }

    #[test]
    fn standalone_assembly_preserves_grouped_stamp_order_and_zero_bits() {
        let mut a = SparseMatrix::new(3, 3);
        let mut e = SparseMatrix::new(3, 3);
        let mut seed = 7_u64;
        // Explicit first group, then mixed standalone coordinates.
        for term in [1., -2., 0.25] {
            e.add(0, 0, 3. * term / 2.).unwrap();
        }
        // Mixed coordinates and magnitudes plus exact cancellations.
        for i in 0..300 {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let row = ((seed >> 32) % 3) as usize;
            let col = ((seed >> 40) % 3) as usize;
            let v = [1e16, 1., -1e16, 0.125, -0.125][i % 5];
            a.add(row, col, v).unwrap();
            e.add(col, row, v * 0.5).unwrap();
        }
        let mut groups = DynamicGroups::new();
        groups
            .push(&mut e, 0..3, &[1., -2., 0.25], 3., 2., false)
            .unwrap();
        let omega = 0.25;
        let mut expected = std::collections::BTreeMap::new();
        let real = a
            .triplets()
            .iter()
            .map(|t| (t.row, t.col, Complex::real(t.value)));
        let imag = iter_dynamic_terms(&e, &groups, omega)
            .unwrap()
            .map(|(r, c, v)| (r, c, Complex::imaginary(v)));
        for (r, c, v) in real.chain(imag) {
            let entry = expected.entry((r, c)).or_insert(Complex::ZERO);
            *entry = *entry + v;
        }
        let matrix = ComplexMatrix::from_operators_grouped(&a, &e, &groups, omega).unwrap();
        let Assembly::Standalone(entries) = matrix.assembly else {
            panic!("standalone matrix");
        };
        let actual = entries
            .iter()
            .map(|&(r, c, v)| ((r, c), v.re.to_bits(), v.im.to_bits()));
        let expected = expected
            .into_iter()
            .filter(|(_, v)| *v != Complex::ZERO)
            .map(|(rc, v)| (rc, v.re.to_bits(), v.im.to_bits()));
        assert!(actual.eq(expected));

        // Intermediate overflow is an error even if later terms cancel it.
        let mut overflow = SparseMatrix::new(1, 1);
        for v in [f64::MAX, f64::MAX, -f64::MAX] {
            overflow.add(0, 0, v).unwrap();
        }
        assert!(ComplexMatrix::from_operators(&overflow, &SparseMatrix::new(1, 1), 1.).is_err());
    }

    #[test]
    fn complex_workspace_is_reused_across_snapshots_and_contended_solves() {
        let pattern = Arc::new(Pattern::new(2, [(1, 0), (0, 1), (0, 0), (1, 1)]).unwrap());
        let mut a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        for (r, c, v) in [(0, 0, 3.), (0, 1, 1.), (1, 0, 2.), (1, 1, 4.)] {
            a.add(r, c, v).unwrap();
            e.add(r, c, v * 0.125).unwrap();
        }
        let factor = |omega| {
            ComplexMatrix::from_operators_on(&pattern, &a, &e, omega)
                .unwrap()
                .unwrap()
                .factorize()
                .unwrap()
        };
        let rhs = [Complex::new(1., 2.), Complex::new(-3., 4.)];
        let first = factor(1.);
        let expected = first.solve(&rhs).unwrap();
        let addr = pattern.with_complex_workspace(|w| w.as_ptr());
        let second = factor(2.);
        assert_ne!(second.solve(&rhs).unwrap(), expected);
        assert_eq!(pattern.with_complex_workspace(|w| w.as_ptr()), addr);
        let transposed = first.solve_transposed(&rhs).unwrap();
        let mut workspace = Vec::new();
        assert_eq!(
            first.solve_with_workspace(&rhs, &mut workspace).unwrap(),
            expected
        );
        let addr2 = workspace.as_ptr();
        assert_eq!(
            first
                .solve_transposed_with_workspace(&rhs, &mut workspace)
                .unwrap(),
            transposed
        );
        assert_eq!(workspace.as_ptr(), addr2);
        // Held slot forces the local fallback, including when the caller
        // holds an older immutable factor snapshot.
        pattern.with_complex_workspace(|_| {
            assert_eq!(first.solve(&rhs).unwrap(), expected);
            assert_eq!(first.solve_transposed(&rhs).unwrap(), transposed);
        });
        assert_eq!(pattern.with_complex_workspace(|w| w.as_ptr()), addr);
        assert!(
            first
                .solve_with_workspace(&rhs[..1], &mut workspace)
                .is_err()
        );
    }

    #[test]
    fn bound_dynamic_coefficients_match_triplet_path_bit_for_bit() {
        let pattern = Arc::new(Pattern::new(2, [(1, 1), (0, 0), (0, 1), (1, 0)]).unwrap());
        let a = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut e = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        e.set(1, 1, 0.5).unwrap();
        e.set(0, 0, 1e-300).unwrap();
        e.set(0, 1, -0.).unwrap();
        e.set(1, 0, -1e-200).unwrap();
        let mut plain = SparseMatrix::new(2, 2);
        for t in e.triplets() {
            plain.add(t.row, t.col, t.value).unwrap();
        }
        let bits = |e: &SparseMatrix, omega| {
            let matrix = ComplexMatrix::from_operators_on(&pattern, &a, e, omega)
                .unwrap()
                .unwrap();
            let Assembly::Bound { values, .. } = matrix.assembly else {
                panic!("expected bound matrix");
            };
            values
                .iter()
                .map(|v| (v.re.to_bits(), v.im.to_bits()))
                .collect::<Vec<_>>()
        };
        for omega in [-2., 0., 1e-30, 1e200] {
            assert_eq!(bits(&e, omega), bits(&plain, omega));
        }
    }

    #[test]
    fn bound_and_standalone_assembly_follow_stamp_order() {
        let pattern = Arc::new(Pattern::new(2, [(1, 1), (0, 1), (0, 0), (1, 0)]).unwrap());
        let mut bound = SparseMatrix::bound(Arc::clone(&pattern)).unwrap();
        let mut triplets = SparseMatrix::new(2, 2);
        for (r, c, v) in [(0, 0, 3.), (1, 1, 4.), (0, 1, -0.), (1, 0, 2.), (0, 0, 1.)] {
            bound.add(r, c, v).unwrap();
            triplets.add(r, c, v).unwrap();
        }
        let mut e = SparseMatrix::new(2, 2);
        for v in [1e16, -1e16, 1.] {
            e.add(0, 1, 3. * v / 2.).unwrap();
        }
        e.add(1, 1, 0.5).unwrap();
        let mut groups = DynamicGroups::new();
        groups
            .push(&mut e, 0..3, &[1e16, -1e16, 1.], 3., 2., true)
            .unwrap();
        groups.push(&mut e, 3..4, &[0.5], 1., 1., false).unwrap();
        let values = |a: &SparseMatrix| {
            let matrix = ComplexMatrix::from_operators_grouped_on(&pattern, a, &e, &groups, -2.)
                .unwrap()
                .unwrap();
            let Assembly::Bound { values, .. } = matrix.assembly else {
                panic!("expected bound values")
            };
            values
        };
        assert_eq!(values(&bound), values(&triplets));
        assert_eq!(
            values(&bound),
            [
                Complex::new(4., -1.),
                Complex::imaginary(1.5),
                Complex::real(4.),
                Complex::real(2.)
            ]
        );
        let mut overflow = SparseMatrix::new(2, 2);
        overflow.add(0, 0, f64::MAX).unwrap();
        overflow.add(0, 0, f64::MAX).unwrap();
        assert!(ComplexMatrix::from_operators_on(&pattern, &overflow, &e, 1.).is_err());
    }
}
