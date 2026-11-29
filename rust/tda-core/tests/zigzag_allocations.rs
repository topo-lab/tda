//! The flat-record parser should allocate its columns once, not grow each
//! column repeatedly as operation lists get longer. Counts, not wall time.
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
struct Counting;
static ACTIVE: AtomicBool = AtomicBool::new(false);
static ALLOCS: AtomicUsize = AtomicUsize::new(0);
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if ACTIVE.load(Relaxed) {
            ALLOCS.fetch_add(1, Relaxed);
        }
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        if ACTIVE.load(Relaxed) {
            ALLOCS.fetch_add(1, Relaxed);
        }
        unsafe { System.realloc(ptr, layout, size) }
    }
}
#[global_allocator]
static ALLOCATOR: Counting = Counting;
#[test]
fn flat_columns_allocate_once() {
    let records: Vec<f64> = (0..2235).flat_map(|i| [0., i as f64, 0., 0., 0.]).collect();
    ACTIVE.store(true, Relaxed);
    let ops = topolab_tda::zigzag::ZigzagOps::from_records(&records).unwrap();
    ACTIVE.store(false, Relaxed);
    let count = ALLOCS.load(Relaxed);
    assert_eq!(ops.len(), 2235);
    assert!(
        count <= 6,
        "parser allocation/reallocation calls: {count}, expected <= 6"
    );
}
