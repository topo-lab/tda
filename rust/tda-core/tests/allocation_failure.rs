use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};
struct Budget;
static TEST_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
static REJECT_AT: AtomicUsize = AtomicUsize::new(usize::MAX);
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
fn allocation_failure_is_recoverable() {
    let _guard = TEST_LOCK.lock().unwrap();
    let values = vec![0.0; 512 * 512];
    REJECT_AT.store(1024 * 1024, Ordering::Relaxed);
    let result = tda_core::cubical::cubical_2d(&values, 512, 512, Default::default());
    REJECT_AT.store(usize::MAX, Ordering::Relaxed);
    let message = result.expect_err("allocation must return Err").to_string();
    assert!(message.contains("bytes"), "{message}");
    assert!(tda_core::cubical::cubical_2d(&[0.0], 1, 1, Default::default()).is_ok());
}

#[test]
fn triangulation_preparation_allocation_is_recoverable() {
    let _guard = TEST_LOCK.lock().unwrap();
    let coords = vec![0.0; 4 * 65536];
    REJECT_AT.store(1024 * 1024, Ordering::Relaxed);
    let result = tda_core::triangulation::regular_triangulation_3d(&coords, Default::default());
    REJECT_AT.store(usize::MAX, Ordering::Relaxed);
    assert!(result.is_err());
    assert!(
        tda_core::triangulation::regular_triangulation_3d(&[0.0; 4], Default::default()).is_ok()
    );
}

#[test]
fn creating_the_capacity_error_needs_no_heap_allocation() {
    let _guard = TEST_LOCK.lock().unwrap();
    let values = vec![0.0; 32*32];
    REJECT_AT.store(1, Ordering::Relaxed);
    let result = tda_core::cubical::cubical_2d(&values,32,32,Default::default());
    REJECT_AT.store(usize::MAX, Ordering::Relaxed);
    assert!(result.is_err());
}
