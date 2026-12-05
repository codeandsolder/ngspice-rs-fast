//! Order-sized coefficient storage for physical Taylor evaluation.
//!
//! The physical evaluator owns a bounded pool. A lexical evaluation scope
//! selects that pool for constructors used deep in constitutive kernels.
//! Buffers retain their owner even if a guard escapes the evaluation.

use super::CoefficientWorkspace;
use crate::primitives::Real;
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    sync::{Arc, Mutex, PoisonError},
};

const INLINE_LEN: usize = 4;
// Account for the payload and the free-list entry, not merely the order.
// Retention is bounded independently of the size of the live expression.
const RETAINED_BYTES: usize = 64 * 1024 * 1024;

#[derive(Default)]
struct Pool {
    free: Vec<Vec<Real>>,
    retained: usize,
}

impl Pool {
    const fn bytes(buffer: &Vec<Real>) -> usize {
        buffer.capacity() * size_of::<Real>() + size_of::<Vec<Real>>()
    }

    fn take(&mut self) -> Vec<Real> {
        self.free.pop().map_or_else(Vec::new, |buffer| {
            self.retained -= Self::bytes(&buffer);
            buffer
        })
    }

    fn put(&mut self, mut buffer: Vec<Real>) {
        let bytes = Self::bytes(&buffer);
        if bytes <= RETAINED_BYTES - self.retained {
            buffer.clear();
            self.retained += bytes;
            self.free.push(buffer);
        }
    }
}

/// There is exactly one free list per owner, either checked out by a scope
/// or parked here. A buffer escaping to another thread can return to a
/// parked list, but must not contend with an evaluation that owns the list.
pub(super) struct PoolSlot(Option<Pool>);

impl Default for PoolSlot {
    fn default() -> Self {
        Self(Some(Pool::default()))
    }
}

pub(super) type Owner = Arc<Mutex<PoolSlot>>;

struct Frame {
    owner: Owner,
    pool: Option<Pool>,
}

thread_local! {
    static ACTIVE: RefCell<Vec<Frame>> = const { RefCell::new(Vec::new()) };
}

struct Scope;

impl Drop for Scope {
    fn drop(&mut self) {
        let frame = ACTIVE.with_borrow_mut(Vec::pop);
        if let Some(Frame {
            owner,
            pool: Some(pool),
        }) = frame
        {
            owner.lock().unwrap_or_else(PoisonError::into_inner).0 = Some(pool);
        }
    }
}

impl CoefficientWorkspace {
    pub(crate) fn evaluate<T>(&self, f: impl FnOnce() -> T) -> T {
        let pool = self
            .owner
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .0
            .take();
        ACTIVE.with_borrow_mut(|active| {
            active.push(Frame {
                owner: self.owner.clone(),
                pool,
            });
        });
        let _scope = Scope;
        f()
    }
}

/// Nested evaluation scopes for the same owner use the original free list.
/// An ordinary single scope needs only one pointer comparison.
fn active_pool<'a>(frames: &'a mut [Frame], owner: &Owner) -> Option<&'a mut Pool> {
    frames.iter_mut().rev().find_map(|frame| {
        if Arc::ptr_eq(&frame.owner, owner) {
            frame.pool.as_mut()
        } else {
            None
        }
    })
}

pub(super) struct Wide {
    values: Vec<Real>,
    owner: Option<Owner>,
}

impl Wide {
    fn empty() -> Self {
        ACTIVE.with_borrow_mut(|active| {
            let owner = active.last().map(|frame| frame.owner.clone());
            let values = owner
                .as_ref()
                .and_then(|owner| active_pool(active, owner))
                .map_or_else(Vec::new, Pool::take);
            Self { values, owner }
        })
    }

    fn zeroed(len: usize) -> Self {
        let mut wide = Self::empty();
        wide.values.resize(len, 0.);
        wide
    }

    fn from_slice(values: &[Real]) -> Self {
        let mut wide = Self::empty();
        wide.values.extend_from_slice(values);
        wide
    }
}

impl Drop for Wide {
    fn drop(&mut self) {
        if let Some(owner) = &self.owner {
            let returned = ACTIVE
                .try_with(|active| {
                    let mut active = active.borrow_mut();
                    if let Some(pool) = active_pool(&mut active, owner) {
                        pool.put(std::mem::take(&mut self.values));
                        true
                    } else {
                        false
                    }
                })
                .unwrap_or(false);
            if !returned
                && let Some(pool) = owner
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .0
                    .as_mut()
            {
                pool.put(std::mem::take(&mut self.values));
            }
        }
    }
}

pub(super) enum Coefficients {
    Inline {
        values: [Real; INLINE_LEN],
        len: usize,
    },
    Wide(Wide),
}

impl Coefficients {
    // Storage has no physical-order policy. In particular, factoring a
    // common zero can require one more scratch coefficient than the public
    // retained order. The caller and recurrence validate their own shape.
    pub(super) fn zeroed(len: usize) -> Self {
        if len <= INLINE_LEN {
            Self::Inline {
                values: [0.; INLINE_LEN],
                len,
            }
        } else {
            Self::Wide(Wide::zeroed(len))
        }
    }

    pub(super) const fn len(&self) -> usize {
        match self {
            Self::Inline { len, .. } => *len,
            Self::Wide(wide) => wide.values.len(),
        }
    }

    pub(super) fn resize(&mut self, len: usize) {
        if self.len() == len {
            return;
        }
        match self {
            Self::Inline { values, len: old } if len <= INLINE_LEN => {
                if len > *old {
                    values[*old..len].fill(0.);
                }
                *old = len;
            }
            Self::Wide(wide) if len > INLINE_LEN => wide.values.resize(len, 0.),
            _ => {
                let mut next = Self::zeroed(len);
                let common = len.min(self.len());
                next[..common].copy_from_slice(&self[..common]);
                *self = next;
            }
        }
    }

    pub(super) fn into_vec(mut self) -> Vec<Real> {
        match &mut self {
            Self::Wide(wide) if wide.owner.is_none() => std::mem::take(&mut wide.values),
            _ => self.to_vec(),
        }
    }
}

impl Clone for Coefficients {
    fn clone(&self) -> Self {
        match self {
            Self::Inline { values, len } => Self::Inline {
                values: *values,
                len: *len,
            },
            Self::Wide(wide) => Self::Wide(Wide::from_slice(&wide.values)),
        }
    }
}

impl std::fmt::Debug for Coefficients {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.deref().fmt(formatter)
    }
}

impl Deref for Coefficients {
    type Target = [Real];

    fn deref(&self) -> &[Real] {
        match self {
            Self::Inline { values, len } => &values[..*len],
            Self::Wide(wide) => &wide.values,
        }
    }
}

impl DerefMut for Coefficients {
    fn deref_mut(&mut self) -> &mut [Real] {
        match self {
            Self::Inline { values, len } => &mut values[..*len],
            Self::Wide(wide) => &mut wide.values,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::maths::taylor::MAX_ORDER;

    #[test]
    fn inline_and_wide_resize_preserve_only_the_requested_prefix() {
        let mut coefficients = Coefficients::zeroed(3);
        coefficients.copy_from_slice(&[-0., 2., 3.]);
        coefficients.resize(17);
        assert_eq!(coefficients[0].to_bits(), (-0_f64).to_bits());
        assert_eq!(&coefficients[1..3], &[2., 3.]);
        assert!(coefficients[3..].iter().all(|&x| x == 0.));
        coefficients.resize(2);
        coefficients.resize(4);
        assert_eq!(&coefficients[1..], &[2., 0., 0.]);
        coefficients.resize(MAX_ORDER + 1);
        assert!(coefficients[2..].iter().all(|&x| x == 0.));
    }

    #[test]
    fn scratch_storage_is_independent_of_the_retained_physical_order() {
        let workspace = CoefficientWorkspace::default();
        workspace.evaluate(|| {
            let scratch_len = MAX_ORDER + 2;
            let mut coefficients = Coefficients::zeroed(scratch_len);
            coefficients[scratch_len - 1] = -0.;
            let copy = coefficients.clone();
            assert_eq!(copy.len(), scratch_len);
            assert_eq!(copy[scratch_len - 1].to_bits(), (-0_f64).to_bits());
            coefficients.resize(MAX_ORDER + 1);
            coefficients.resize(scratch_len);
            assert_eq!(coefficients[scratch_len - 1].to_bits(), 0_f64.to_bits());
        });
    }

    #[test]
    fn nested_scopes_share_the_owner_without_leaking_into_other_evaluations() {
        let workspace = CoefficientWorkspace::default();
        let other = CoefficientWorkspace::default();
        workspace.evaluate(|| {
            let buffer = Coefficients::zeroed(33);
            let pointer = buffer.as_ptr();
            drop(buffer);
            other.evaluate(|| {
                workspace.evaluate(|| {
                    let inner = Coefficients::zeroed(33);
                    assert_eq!(inner.as_ptr(), pointer);
                });
                let distinct = Coefficients::zeroed(33);
                assert_ne!(distinct.as_ptr(), pointer);
            });
            assert_eq!(Coefficients::zeroed(33).as_ptr(), pointer);
        });
    }

    #[test]
    fn escaped_buffer_can_be_recycled_after_transfer_to_another_thread() {
        let workspace = CoefficientWorkspace::default();
        let mut escaped = workspace.evaluate(|| Coefficients::zeroed(65));
        escaped.fill(42.);
        let pointer = escaped.as_ptr();
        std::thread::spawn(move || drop(escaped)).join().unwrap();
        workspace.evaluate(|| {
            let buffer = Coefficients::zeroed(65);
            assert_eq!(buffer.as_ptr(), pointer);
            assert!(buffer.iter().all(|&x| x == 0.));
        });
    }

    #[test]
    fn scope_recycles_and_clears_escaped_wide_buffers() {
        let workspace = CoefficientWorkspace::default();
        let other = CoefficientWorkspace::default();
        let mut escaped = workspace.evaluate(|| Coefficients::zeroed(65));
        escaped.fill(42.);
        let pointer = escaped.as_ptr();
        drop(escaped);
        other.evaluate(|| {
            let buffer = workspace.evaluate(|| Coefficients::zeroed(65));
            assert_eq!(buffer.as_ptr(), pointer);
            assert!(buffer.iter().all(|&x| x == 0.));
            drop(buffer);
            let independent = Coefficients::zeroed(65);
            assert_ne!(independent.as_ptr(), pointer);
        });
    }
}
