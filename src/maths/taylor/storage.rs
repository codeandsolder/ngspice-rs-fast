//! Order-sized coefficient storage for physical Taylor evaluation.
//!
//! The physical evaluator owns a bounded pool. A lexical evaluation scope
//! selects that pool for constructors used deep in constitutive kernels.
//! Buffers retain their owner even if a guard escapes the evaluation.

use super::MAX_ORDER;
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
    fn bytes(buffer: &Vec<Real>) -> usize {
        buffer.capacity() * size_of::<Real>() + size_of::<Vec<Real>>()
    }

    fn take(&mut self, len: usize) -> Vec<Real> {
        let mut buffer = self.free.pop().map_or_else(Vec::new, |buffer| {
            self.retained -= Self::bytes(&buffer);
            buffer
        });
        buffer.resize(len, 0.);
        buffer.fill(0.);
        buffer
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

type Owner = Arc<Mutex<Pool>>;

thread_local! {
    static ACTIVE: RefCell<Option<Owner>> = const { RefCell::new(None) };
}

/// Scratch retention belongs to an evaluator, not a process-wide cache.
#[derive(Default)]
pub(crate) struct CoefficientWorkspace {
    owner: Owner,
}

struct Scope(Option<Owner>);

impl Drop for Scope {
    fn drop(&mut self) {
        ACTIVE.with(|active| {
            active.replace(self.0.take());
        });
    }
}

impl CoefficientWorkspace {
    pub(crate) fn evaluate<T>(&self, f: impl FnOnce() -> T) -> T {
        let _scope = Scope(ACTIVE.with(|active| active.replace(Some(self.owner.clone()))));
        f()
    }
}

pub(super) struct Wide {
    values: Vec<Real>,
    owner: Option<Owner>,
}

impl Wide {
    fn zeroed(len: usize) -> Self {
        let owner = ACTIVE.with(|active| active.borrow().clone());
        let values = owner.as_ref().map_or_else(
            || vec![0.; len],
            |pool| {
                pool.lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .take(len)
            },
        );
        Self { values, owner }
    }
}

impl Drop for Wide {
    fn drop(&mut self) {
        if let Some(owner) = &self.owner {
            owner
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .put(std::mem::take(&mut self.values));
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
    pub(super) fn zeroed(len: usize) -> Self {
        debug_assert!(len <= MAX_ORDER + 1);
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
        let mut result = Self::zeroed(self.len());
        result.copy_from_slice(self);
        result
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
