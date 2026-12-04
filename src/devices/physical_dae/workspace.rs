//! Disposable physical evaluation storage shared by a prepared analysis.
//! Live returned points remain independent; dropping a point returns its
//! capacity to the originating run when the idle slot is vacant.

use super::{PhysicalDaeTaylor, PreparedPhysical};
use crate::maths::{SparseMatrix, Vector, taylor::CoefficientWorkspace};
use crate::primitives::SpiceResult;
use std::{
    cell::RefCell,
    rc::Rc,
    sync::{Arc, Mutex, PoisonError, Weak},
};

pub(super) type PointPool = Mutex<Option<PhysicalDaeTaylor>>;

#[derive(Default)]
pub(in crate::devices) struct PhysicalTaylorWorkspace {
    pub(super) coefficients: CoefficientWorkspace,
    pub(super) prepared: RefCell<Option<Rc<PreparedPhysical>>>,
    pub(super) linear: RefCell<LinearScratch>,
    pub(super) derivative: crate::analysis::DerivativeArrayWorkspace,
    points: Arc<PointPool>,
}

impl PhysicalTaylorWorkspace {
    pub(super) fn checkout(&self) -> PhysicalDaeTaylor {
        let mut point = self
            .points
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .take()
            .unwrap_or_default();
        point.owner = Some(Arc::downgrade(&self.points));
        point
    }
}

pub(super) fn return_point(point: &mut PhysicalDaeTaylor, owner: &Weak<PointPool>) {
    if let Some(pool) = owner.upgrade() {
        let mut idle = pool.lock().unwrap_or_else(PoisonError::into_inner);
        if idle.is_none() {
            point.clear_trial();
            *idle = Some(std::mem::take(point));
        }
    }
}

/// Keep unused Taylor degrees in the same workspace when the adaptive
/// derivative order decreases. A later increase needs no new allocation.
fn degrees<T>(active: &mut Vec<T>, spare: &mut Vec<T>, count: usize, mut new: impl FnMut() -> T) {
    if active.len() > count {
        spare.extend(active.drain(count..).rev());
    }
    while active.len() < count {
        active.push(spare.pop().unwrap_or_else(&mut new));
    }
}

#[derive(Default)]
pub(super) struct VectorDegrees(Vec<Vector>);

impl VectorDegrees {
    pub(super) fn reset(
        &mut self,
        active: &mut Vec<Vector>,
        count: usize,
        width: usize,
    ) -> SpiceResult<()> {
        degrees(active, &mut self.0, count, Vector::default);
        for vector in active {
            vector.reset_size(width)?;
        }
        Ok(())
    }
}

#[derive(Default)]
pub(super) struct MatrixDegrees(Vec<SparseMatrix>);

impl MatrixDegrees {
    pub(super) fn reset(&mut self, active: &mut Vec<SparseMatrix>, count: usize, width: usize) {
        degrees(active, &mut self.0, count, || {
            SparseMatrix::new(width, width)
        });
        for matrix in active {
            matrix.reset_assembly(width, width);
        }
    }
}

#[derive(Default)]
pub(super) struct LinearScratch {
    pub(super) forcing: Vec<Vector>,
    pub(super) reversed: Vec<Vector>,
    pub(super) forcing_spare: VectorDegrees,
    pub(super) reversed_spare: VectorDegrees,
}

#[derive(Default)]
pub(super) struct PointDegrees {
    pub(super) residual: VectorDegrees,
    pub(super) charge: VectorDegrees,
    pub(super) conductance: MatrixDegrees,
    pub(super) capacitance: MatrixDegrees,
}
