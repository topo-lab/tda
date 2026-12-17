//! Growth of a buffer whose final length is not known in advance, checked
//! on wasm32.
//!
//! A `Vec` that grows by `push` or `extend_from_slice` doubles its capacity.
//! On wasm32 a buffer of more than 2,147,483,647 bytes has no `Layout`, so
//! the doubling of a buffer past 1 GiB panics with "capacity overflow"
//! before the allocator is asked, and the panic is a trap with no record
//! of what was refused. These helpers check the expansion first through
//! [`memory_phase`], which records the request and traps on purpose: the
//! module reports it as `TOO_LARGE`, as it does when the allocator returns
//! null. Native builds compile to the plain call; the expansion policy is the
//! standard library's on both.

use std::collections::BinaryHeap;

/// `v.push(x)`.
#[inline(always)]
pub(crate) fn push<T>(v: &mut Vec<T>, x: T) {
    #[cfg(target_arch = "wasm32")]
    if v.len() == v.capacity() {
        memory_phase::check_reserve(v, 1, false);
    }
    v.push(x);
}

/// `v.extend_from_slice(items)`.
#[inline(always)]
pub(crate) fn extend<T: Clone>(v: &mut Vec<T>, items: &[T]) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::check_reserve(v, items.len() as u64, false);
    v.extend_from_slice(items);
}

/// `v.resize(len, value)`.
#[inline(always)]
pub(crate) fn resize<T: Clone>(v: &mut Vec<T>, len: usize, value: T) {
    #[cfg(target_arch = "wasm32")]
    if len > v.len() {
        memory_phase::check_reserve(v, (len - v.len()) as u64, false);
    }
    v.resize(len, value);
}

/// `heap.push(x)`.
#[inline(always)]
pub(crate) fn heap_push<T: Ord>(heap: &mut BinaryHeap<T>, x: T) {
    #[cfg(target_arch = "wasm32")]
    if heap.len() == heap.capacity() {
        // The heap's Vec grows to twice its capacity, or by one.
        memory_phase::checked_count::<T>((heap.capacity() as u64 * 2).max(heap.len() as u64 + 1));
    }
    heap.push(x);
}

/// `heap.extend(items)` for an iterator of known length.
#[inline(always)]
pub(crate) fn heap_extend<T: Ord>(
    heap: &mut BinaryHeap<T>,
    items: impl ExactSizeIterator<Item = T>,
) {
    #[cfg(target_arch = "wasm32")]
    {
        let required = heap.len() as u64 + items.len() as u64;
        if required > heap.capacity() as u64 {
            memory_phase::checked_count::<T>(required.max(heap.capacity() as u64 * 2));
        }
    }
    heap.extend(items);
}
