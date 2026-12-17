//! P19 of tests/persistence.rs: no allocation per cell (or per column) in
//! the reduction loops of `topolab_tda::persistence`. The reducers keep their
//! work arrays and the column store of one dimension in vectors that grow by
//! doubling, so the number of allocations of a reduction grows like the
//! logarithm of the complex's size; an allocation per cell or per stored
//! column grows like the size itself. A counting allocator (this test binary
//! only, counting the allocations of the calling thread) measures each
//! reduction on two complexes of each kind, one 8 to 64 times larger than
//! the other.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use topolab_tda::complex::{cubical_cells, Complex};
use topolab_tda::persistence::{
    persistence_diagram, persistence_diagram_auto, persistence_diagram_cohomology, CubicalView,
    Diagram, FilteredCells, FlatComplex,
};
use topolab_tda::Error;

thread_local! {
    static ALLOCATIONS: Cell<u64> = const { Cell::new(0) };
}

fn count() {
    // try_with: the thread's slot may be gone while it exits.
    let _ = ALLOCATIONS.try_with(|n| n.set(n.get() + 1));
}

struct Counting;

// SAFETY: every call is forwarded to the system allocator unchanged; the
// counter is a const-initialized thread local without a destructor, which
// does not allocate.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        count();
        // SAFETY: forwarded with the caller's layout.
        unsafe { System.alloc(layout) }
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        count();
        // SAFETY: forwarded with the caller's layout.
        unsafe { System.alloc_zeroed(layout) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: `ptr` came from this allocator, which is the system's.
        unsafe { System.dealloc(ptr, layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        count();
        // SAFETY: `ptr` came from this allocator, which is the system's.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static GLOBAL: Counting = Counting;

/// Allocations (and reallocations) made by `f` on this thread.
fn allocations<R>(f: impl FnOnce() -> R) -> (u64, R) {
    let before = ALLOCATIONS.with(Cell::get);
    let r = f();
    (ALLOCATIONS.with(Cell::get) - before, r)
}

type Reducer = fn(&dyn FilteredCells, i32) -> Result<Diagram, Error>;

fn reducers() -> [(&'static str, Reducer); 3] {
    [
        ("homology", |cx, f| persistence_diagram(cx, f)),
        ("cohomology", |cx, f| persistence_diagram_cohomology(cx, f)),
        ("auto", |cx, f| persistence_diagram_auto(cx, f)),
    ]
}

/// The allocations of every reduction over Z/2 and Z/3 (and 2^31 - 1, past
/// the inverse table) on `cx`.
fn measure(cx: &dyn FilteredCells) -> Vec<(String, u64)> {
    let mut out = Vec::new();
    for (name, reduce) in reducers() {
        for p in [2, 3, i32::MAX] {
            let (n, r) = allocations(|| reduce(cx, p));
            r.unwrap();
            out.push((format!("{name} Z/{p}"), n));
        }
    }
    out
}

fn rips(points: usize) -> Complex {
    // A fixed scramble of a lattice: distinct, reproducible distances.
    let coords: Vec<f64> = (0..points * 3)
        .map(|i| ((i as u64 * 2_654_435_761) % 1_000_003) as f64 / 1_000_003.0)
        .collect();
    Complex::flag_from_points(&coords, 3, f64::INFINITY, 2).unwrap()
}

fn check(small: &[(String, u64)], large: &[(String, u64)], cells: (u32, u32)) {
    for ((name, a), (_, b)) in small.iter().zip(large) {
        // Logarithmic expansion: a few doublings more per growing array.
        assert!(
            *b <= a + 160 && *b <= 800,
            "{name}: {a} allocations on {} cells, {b} on {}",
            cells.0,
            cells.1
        );
    }
}

#[test]
fn allocations_do_not_grow_with_the_complex() {
    let (mut small, mut large) = (rips(24), rips(96));
    let small_view = FlatComplex::from_complex(&mut small).unwrap();
    let large_view = FlatComplex::from_complex(&mut large).unwrap();
    let sizes = (small_view.num_cells(), large_view.num_cells());
    assert!(sizes.1 > 60 * sizes.0, "{sizes:?}");
    check(&measure(&small_view), &measure(&large_view), sizes);

    let grid = |e: usize| {
        let pixels = e.pow(4);
        let data: Vec<f64> = (0..pixels).map(|i| ((i * 7919) % 13) as f64).collect();
        cubical_cells(&[e, e, e, e], &data).unwrap()
    };
    let (small, large) = (grid(3), grid(6));
    let small_view = CubicalView::new(&[3, 3, 3, 3], &small).unwrap();
    let large_view = CubicalView::new(&[6, 6, 6, 6], &large).unwrap();
    let sizes = (small_view.num_cells(), large_view.num_cells());
    assert!(sizes.1 > 8 * sizes.0, "{sizes:?}");
    check(&measure(&small_view), &measure(&large_view), sizes);
}
