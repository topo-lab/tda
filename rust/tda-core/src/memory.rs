//! Fallible growth of working buffers.
use crate::Error;

#[inline(always)]
pub(crate) fn push<T>(v: &mut Vec<T>, value: T) -> Result<(), Error> {
    if v.len() == v.capacity() {
        let additional = v.len().max(16);
        v.try_reserve_exact(additional)
            .map_err(|_| failure::<T>(v.len().saturating_add(additional)))?;
    }
    v.push(value);
    Ok(())
}

#[cold]
#[inline(never)]
pub(crate) fn failure<T>(n: usize) -> Error {
    Error::TooLarge(format!("allocation failed (capacity in bytes): phase=working-buffer; requestedBytes={}; elements={n}; elementBytes={}; use fewer cells or points, a smaller threshold or dimension, or the native build for WebAssembly's memory limit", n.saturating_mul(core::mem::size_of::<T>()), core::mem::size_of::<T>()))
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
