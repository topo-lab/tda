//! Fallible growth of working buffers.
use crate::Error;

#[inline(always)]
pub(crate) fn push<T>(v: &mut Vec<T>, value: T) -> Result<(), Error> {
    fallible_vec::push(v, value).map_err(|_| failure::<T>(v.len().saturating_add(v.len().max(16))))
}

#[cold]
#[inline(never)]
pub(crate) fn failure<T>(n: usize) -> Error {
    Error::Allocation(crate::AllocationFailure {
        phase: "working-buffer",
        requested_bytes: n.saturating_mul(core::mem::size_of::<T>()),
    })
}

pub(crate) fn collect<T>(iter: impl Iterator<Item = T>, upper: usize) -> Result<Vec<T>, Error> {
    let mut v = capacity(upper)?;
    // Every caller supplies a known upper bound on these internal iterators.
    debug_assert!(iter.size_hint().1.is_none_or(|n| n <= upper));
    v.extend(iter);
    Ok(v)
}

pub(crate) fn copy<T: Copy>(values: &[T]) -> Result<Vec<T>, Error> {
    let mut v = capacity(values.len())?;
    v.extend_from_slice(values);
    Ok(v)
}

#[inline]
pub(crate) fn capacity<T>(n: usize) -> Result<Vec<T>, Error> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|_| failure::<T>(n))?;
    Ok(v)
}
pub(crate) fn filled<T: Clone>(n: usize, value: T) -> Result<Vec<T>, Error> {
    let mut v = capacity(n)?;
    v.resize(n, value);
    Ok(v)
}

#[inline]
pub(crate) fn extend<T: Copy>(values: &mut Vec<T>, tail: &[T]) -> Result<(), Error> {
    values
        .try_reserve_exact(tail.len())
        .map_err(|_| failure::<T>(values.len().saturating_add(tail.len())))?;
    values.extend_from_slice(tail);
    Ok(())
}

#[inline(always)]
pub(crate) fn push_named<T>(
    values: &mut Vec<T>,
    value: T,
    phase: &'static str,
) -> Result<(), Error> {
    push(values, value).map_err(|e| named(e, phase))
}
pub(crate) fn named(error: Error, phase: &'static str) -> Error {
    match error {
        Error::Allocation(mut a) => {
            a.phase = phase;
            Error::Allocation(a)
        }
        other => other,
    }
}
