#![cfg(not(target_arch = "wasm32"))]
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::Ordering;
struct Budget;
static TEST_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
static REJECT_AT: ThreadLimit = ThreadLimit;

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

unsafe impl GlobalAlloc for Budget {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout.size() >= REJECT_AT.load(Ordering::Relaxed) {
            std::ptr::null_mut()
        } else {
            System.alloc(layout)
        }
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        System.dealloc(p, layout)
    }
    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        if size >= REJECT_AT.load(Ordering::Relaxed) {
            std::ptr::null_mut()
        } else {
            System.realloc(p, layout, size)
        }
    }
}
#[global_allocator]
static ALLOC: Budget = Budget;


#[test]
fn native_binding_preparation_returns_a_capacity_error_without_allocating_its_message() {
    let _guard = TEST_LOCK.lock().unwrap();
    REJECT_AT.store(1,Ordering::Relaxed);
    let result = tda_wasm::api::cubical_persistence(&[1,1], &[0.0], 2);
    REJECT_AT.store(usize::MAX,Ordering::Relaxed);
    let failure = result.expect_err("a refused allocation must return an error");
    assert!(failure.allocation.is_some());
    assert!(failure.to_string().contains("bytes"));
    assert!(tda_wasm::api::cubical_persistence(&[1,1], &[0.0], 2).is_ok());
}
