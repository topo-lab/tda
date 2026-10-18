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
    let values = vec![0.0; 32 * 32];
    REJECT_AT.store(1, Ordering::Relaxed);
    let result = tda_core::cubical::cubical_2d(&values, 32, 32, Default::default());
    REJECT_AT.store(usize::MAX, Ordering::Relaxed);
    assert!(result.is_err());
}

#[test]
fn cubical_3d_returns_an_error_at_every_allocation_site() {
    let _guard = TEST_LOCK.lock().unwrap();
    let values: Vec<f64> = (0..125).map(|i| ((i * 17) % 125) as f64).collect();
    ALLOCATION_STEP.with(|s| s.set((0, usize::MAX)));
    let baseline = tda_core::cubical::cubical_3d(&values, 5, 5, 5, 3);
    let count = ALLOCATION_STEP.with(|s| {
        let (n, _) = s.get();
        s.set((0, 0));
        n
    });
    assert!(baseline.is_ok());
    for fail in 1..=count {
        eprintln!("refusing allocation {fail}/{count}");
        ALLOCATION_STEP.with(|s| s.set((0, fail)));
        let result = tda_core::cubical::cubical_3d(&values, 5, 5, 5, 3);
        ALLOCATION_STEP.with(|s| s.set((0, 0)));
        assert!(
            matches!(result, Err(tda_core::Error::Allocation(_))),
            "allocation {fail} must return typed Err"
        );
        assert!(tda_core::cubical::cubical_3d(&[0.0], 1, 1, 1, 3).is_ok());
    }
}

#[test]
fn rips_returns_an_error_at_every_allocation_site() {
    let _guard = TEST_LOCK.lock().unwrap();
    let points: Vec<f64> = (0..45).map(|i| ((i * 17) % 47) as f64 / 47.0).collect();
    for collapse in [
        tda_core::rips::Collapse::Never,
        tda_core::rips::Collapse::Always,
    ] {
        for modulus in [2, 3] {
            let opts = tda_core::rips::RipsOptions {
                collapse,
                modulus,
                max_dim: 2,
                ..Default::default()
            };
            let solve = || tda_core::rips::rips_from_points(&points, 3, &opts);
            ALLOCATION_STEP.with(|s| s.set((0, usize::MAX)));
            let baseline = solve();
            let count = ALLOCATION_STEP.with(|s| {
                let (n, _) = s.get();
                s.set((0, 0));
                n
            });
            assert!(baseline.is_ok());
            for fail in 1..=count {
                eprintln!("{collapse:?}/{modulus}: refusing allocation {fail}/{count}");
                ALLOCATION_STEP.with(|s| s.set((0, fail)));
                let result = solve();
                ALLOCATION_STEP.with(|s| s.set((0, 0)));
                assert!(
                    matches!(result, Err(tda_core::Error::Allocation(_))),
                    "allocation {fail} must return typed Err"
                );
                assert!(solve().is_ok());
            }
        }
    }
}

#[test]
fn alpha_faces_return_an_error_at_each_allocation_site() {
    use tda_core::alpha::{
        faces::{faces_from_cells, Cells},
        Filtration,
    };
    let _guard = TEST_LOCK.lock().unwrap();
    let make = || Cells {
        rank: 3,
        best: 0,
        cells: vec![3, 1, 0, 2],
        hidden: vec![false; 5],
    };
    let mut tri = make();
    let mut f = Filtration::default();
    ALLOCATION_STEP.with(|s| s.set((0, usize::MAX)));
    let baseline = faces_from_cells(5, &mut tri, &mut f);
    let count = ALLOCATION_STEP.with(|s| {
        let (n, _) = s.get();
        s.set((0, 0));
        n
    });
    assert!(baseline.is_ok());
    for fail in 1..=count {
        let mut tri = make();
        let mut f = Filtration::default();
        ALLOCATION_STEP.with(|s| s.set((0, fail)));
        let result = faces_from_cells(5, &mut tri, &mut f);
        ALLOCATION_STEP.with(|s| s.set((0, 0)));
        assert!(matches!(result, Err(tda_core::Error::Allocation(_))));
        assert!(tda_core::cubical::cubical_2d(&[0.0], 1, 1, Default::default()).is_ok());
    }
}
