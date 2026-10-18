//! A single-check, fallible push for the workspace's large working buffers.
#![warn(missing_docs)]

/// A refused vector reservation. Carries no allocated diagnostic.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReserveFailure;

/// Push one value, reserving fallibly when the vector is full.
/// A reservation failure leaves the vector unchanged and drops `value`.
#[inline(always)]
pub fn push<T>(values: &mut Vec<T>, value: T) -> Result<(), ReserveFailure> {
    let len = values.len();
    if len == values.capacity() {
        values
            .try_reserve_exact(len.max(16))
            .map_err(|_| ReserveFailure)?;
    }
    // SAFETY: either the vector already had a spare element, or the successful
    // reservation above provided one. This also rules out len == usize::MAX
    // for zero-sized T, because reserving another element would have failed.
    // The pointer is aligned and the element at len is uninitialised spare
    // capacity. Writing moves value without running user code or panicking.
    // Set the length only after the write, so normal destruction drops each
    // initialised element exactly once. No reference to the new slot escapes.
    unsafe {
        values.as_mut_ptr().add(len).write(value);
        values.set_len(len + 1);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::push;
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::sync::atomic::{AtomicUsize, Ordering};
    static LIMIT: ThreadLimit = ThreadLimit;

    struct ThreadLimit;
    thread_local! { static LOCAL_LIMIT: std::cell::Cell<usize> = const { std::cell::Cell::new(usize::MAX) }; }
    impl ThreadLimit {
        fn load(&self, _: Ordering) -> usize {
            LOCAL_LIMIT
                .try_with(|limit| limit.get())
                .unwrap_or(usize::MAX)
        }
        fn store(&self, value: usize, _: Ordering) {
            LOCAL_LIMIT.with(|limit| limit.set(value));
        }
    }

    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    struct Allocator;
    unsafe impl GlobalAlloc for Allocator {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            if layout.size() >= LIMIT.load(Ordering::Relaxed) {
                std::ptr::null_mut()
            } else {
                System.alloc(layout)
            }
        }
        unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
            System.dealloc(p, layout)
        }
        unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
            if size >= LIMIT.load(Ordering::Relaxed) {
                std::ptr::null_mut()
            } else {
                System.realloc(p, layout, size)
            }
        }
    }
    #[global_allocator]
    static ALLOCATOR: Allocator = Allocator;
    struct CountDrop<'a>(&'a AtomicUsize);
    impl Drop for CountDrop<'_> {
        fn drop(&mut self) {
            self.0.fetch_add(1, Ordering::Relaxed);
        }
    }

    #[test]
    fn rejected_growth_preserves_the_vector_and_drops_the_argument() {
        let _guard = LOCK.lock().unwrap();
        let dropped = AtomicUsize::new(0);
        let mut values = Vec::with_capacity(1);
        values.push(CountDrop(&dropped));
        LIMIT.store(1, Ordering::Relaxed);
        let result = push(&mut values, CountDrop(&dropped));
        LIMIT.store(usize::MAX, Ordering::Relaxed);
        assert!(result.is_err());
        assert_eq!(values.len(), 1);
        assert_eq!(dropped.load(Ordering::Relaxed), 1);
        push(&mut values, CountDrop(&dropped)).unwrap();
        drop(values);
        assert_eq!(dropped.load(Ordering::Relaxed), 3);
    }
    #[test]
    fn order_and_drops_survive_repeated_growth_and_zero_sized_values() {
        let _guard = LOCK.lock().unwrap();
        let mut values = Vec::new();
        for i in 0..4096 {
            push(&mut values, i).unwrap();
        }
        assert!(values.iter().copied().eq(0..4096));
        let mut empty = Vec::new();
        for _ in 0..4096 {
            push(&mut empty, ()).unwrap();
        }
        assert_eq!(empty.len(), 4096);
    }
}
