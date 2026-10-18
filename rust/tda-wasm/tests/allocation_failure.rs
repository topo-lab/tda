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

thread_local! {
    static ALLOCATION_STEP: std::cell::Cell<(usize,usize)> = const { std::cell::Cell::new((0,0)) };
}
fn reject_allocation(size: usize) -> bool {
    let nth = ALLOCATION_STEP
        .try_with(|s| {
            let (count, fail) = s.get();
            if fail == 0 {
                return false;
            }
            s.set((count + 1, fail));
            count + 1 == fail
        })
        .unwrap_or(false);
    nth || size >= REJECT_AT.load(Ordering::Relaxed)
}

unsafe impl GlobalAlloc for Budget {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if reject_allocation(layout.size()) {
            std::ptr::null_mut()
        } else {
            System.alloc(layout)
        }
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        System.dealloc(p, layout)
    }
    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        if reject_allocation(size) {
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
    REJECT_AT.store(1, Ordering::Relaxed);
    let result = tda_wasm::api::cubical_complex(&[1, 1], &[0.0]);
    REJECT_AT.store(usize::MAX, Ordering::Relaxed);
    let failure = result.expect_err("a refused allocation must return an error");
    assert!(failure.allocation.is_some());
    assert!(failure.to_string().contains("bytes"));
    assert!(tda_wasm::api::cubical_complex(&[1, 1], &[0.0]).is_ok());
}

#[test]
fn rips_binding_returns_an_error_at_each_allocation_including_result_packing() {
    let _guard = TEST_LOCK.lock().unwrap();
    let points: Vec<f64> = (0..45).map(|i| ((i * 17) % 47) as f64 / 47.0).collect();
    let solve = || tda_wasm::api::rips_persistence(&points, 3, 1, f64::INFINITY, 2);
    ALLOCATION_STEP.with(|s| s.set((0, usize::MAX)));
    let baseline = solve();
    let count = ALLOCATION_STEP.with(|s| {
        let (n, _) = s.get();
        s.set((0, 0));
        n
    });
    assert!(baseline.is_ok());
    for fail in 1..=count {
        eprintln!("binding: refusing allocation {fail}/{count}");
        ALLOCATION_STEP.with(|s| s.set((0, fail)));
        let result = solve();
        ALLOCATION_STEP.with(|s| s.set((0, 0)));
        assert!(result.err().unwrap().allocation.is_some());
        assert!(solve().is_ok());
    }
}
