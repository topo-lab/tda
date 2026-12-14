//! Check the decisions to stream ellipsoid fits and omit the dense rank
//! table in sparse function-Rips presentations.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use topolab_tda::ellipsoid::{geometry, Error as FitError};
use topolab_tda::two_parameter::{
    function_rips_presentation_matrix as matrix_presentation,
    function_rips_presentation_points as cloud_presentation,
};
use topolab_tda::Error;

#[test]
fn drawing_propagates_the_same_errors_across_both_streaming_cutoffs() {
    for (n, k) in [(1023, 32), (1024, 32), (1024, 33)] {
        let mut points = vec![0.; 2 * n];
        // At this ratio the squared minor axis rounds to zero, so
        // even the first unit frame cannot yield a positive definite shape.
        assert!(matches!(geometry(&points,2,k,f64::MAX),
            Err(FitError::Failed(m)) if m.contains("positive definite")));
        points[2 * n - 1] = f64::NAN;
        assert!(matches!(geometry(&points,2,k,1.),
            Err(FitError::Invalid(m)) if m.contains("coordinates must be finite")));
        points[2 * n - 1] = 0.;
        let drawing = geometry(&points, 2, k, 1.).unwrap();
        assert_eq!(drawing.len(), 8 * n);
        assert!(drawing
            .chunks_exact(8)
            .all(|fit| fit[..2] == [0., 0.] && fit[6..] == [1., 1.]));
    }
}

const N: usize = 513;

thread_local! {
    static REFUSE_RANK: Cell<bool> = const { Cell::new(false) };
}

struct RankLimit;

// SAFETY: this binary refuses one layout on the current thread when
// requested. The const Cell has no destructor and needs no allocation.
// All other requests use the system allocator with the original layout.
unsafe impl GlobalAlloc for RankLimit {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout == Layout::new::<[u32; N * N]>()
            && REFUSE_RANK
                .try_with(|armed| armed.replace(false))
                .unwrap_or(false)
        {
            return std::ptr::null_mut();
        }
        // SAFETY: the caller supplied a valid allocation layout.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: all successful allocations came from System.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: RankLimit = RankLimit;

#[test]
fn sparse_points_need_no_rank_table_and_dense_failure_is_recoverable() {
    let points: Vec<_> = (0..N).map(|i| i as f64).collect();
    let heights = [0.; N];
    let matrix: Vec<_> = (0..N * N).map(|i| (i / N).abs_diff(i % N) as f64).collect();
    let dense = || matrix_presentation(&matrix, N, &heights, 1., 0);

    REFUSE_RANK.with(|armed| armed.set(true));
    let sparse = cloud_presentation(&points, 1, &heights, 1., 0);
    let still_armed = REFUSE_RANK.with(Cell::get);
    let limited = dense();
    let consumed = REFUSE_RANK.with(|armed| !armed.replace(false));

    assert!(still_armed && consumed);
    assert!(
        matches!(limited, Err(Error::TooLarge(m)) if m.contains("out of memory allocating 263169 elements"))
    );
    // A retry without the limit recovers exactly the sparse presentation.
    assert_eq!(sparse.unwrap(), dense().unwrap());
}
