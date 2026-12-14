//! Real try_reserve failures on small complexes. This allocator is local to
//! this integration test executable. Refuse one specific layout on the calling
//! thread, then forward even the allocation of the diagnostic to System.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use topolab_tda::{complex::Complex, wing, Error};

thread_local! {
    static REQUEST: Cell<(usize,usize,usize)> = const { Cell::new((0,0,0)) };
}

#[global_allocator]
static ALLOCATOR: Refuse = Refuse;
struct Refuse;

// SAFETY: a null result is permitted for an allocation failure. All non-null
// blocks come from System, with the caller's layout. No allocation, panic or
// destructor in the thread-local check. Deallocation is never intercepted.
unsafe impl GlobalAlloc for Refuse {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let deny = REQUEST
            .try_with(|request| {
                let (size, align, n) = request.get();
                if n > 0 && (layout.size(), layout.align()) == (size, align) {
                    request.set((size, align, n - 1));
                    return n == 1;
                }
                false
            })
            .unwrap_or(false);
        if deny {
            std::ptr::null_mut()
        } else {
            // SAFETY: unchanged layout.
            unsafe { System.alloc(layout) }
        }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // SAFETY: forward resizes, including shrink_to_fit, unchanged.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: all successful allocations used System.
        unsafe { System.dealloc(ptr, layout) }
    }
}

fn denied<T>(
    bytes: usize,
    align: usize,
    nth: usize,
    f: impl FnOnce() -> Result<T, Error>,
) -> String {
    REQUEST.set((bytes, align, nth));
    let result = f();
    let (_, _, left) = REQUEST.replace((0, 0, 0));
    assert_eq!(left, 0);
    match result {
        Err(Error::TooLarge(message)) => message,
        Err(e) => panic!("unexpected refusal: {e}"),
        Ok(_) => panic!("allocation failure was lost"),
    }
}

#[test]
fn a_star_counts_cliques_before_allocating_blocks() {
    // Vertex 0 has 41 lower neighbours in reverse numbering. The bound
    // exceeds 2^25, but there are no triangles. One vertex is isolated.
    let edges: Vec<_> = (1..=41).map(|i| (0, i, 1.)).collect();
    let star = || Complex::flag_from_edges(43, &edges, 12);
    assert_eq!(star().unwrap().len(), 84);
    for (bytes, align, nth, len) in [
        (41 * 16, 8, 1, 41), // reversed edges
        (42 * 8, 8, 1, 42),  // value table
        (44 * 4, 4, 1, 44),  // adjacency starts
        (41 * 8, 4, 1, 41),  // neighbour and rank
        // The first 43-word allocation copies the row cursors.
        (43 * 4, 4, 2, 43),
        (43 * 4, 4, 3, 43), // vertex block, ranks
        (41 * 8, 4, 2, 82),
        (41 * 4, 4, 1, 41), // edge block, ranks
    ] {
        assert_eq!(
            denied(bytes, align, nth, star),
            format!("out of memory allocating {len} elements")
        );
    }
    assert_eq!(star().unwrap().len(), 84);
}

#[test]
fn the_three_edge_sources_propagate_graph_allocation_failures() {
    let x = [0.; 7];
    // 21 edges plus the vertex rank. Neither the coordinate list nor
    // the dense matrix stores a graph table of this size.
    for dense in [false, true] {
        let graph = || {
            if dense {
                Complex::flag_from_matrix(&[0.; 49], 7, 1., 1)
            } else {
                Complex::flag_from_points(&x, 1, 1., 1)
            }
        };
        assert_eq!(graph().unwrap().len(), 28);
        assert_eq!(
            denied(22 * 8, 8, 1, graph),
            "out of memory allocating 22 elements"
        );
        // First edge requires space for 1024 vertex ids and 1024 ranks.
        for nth in [1, 2] {
            assert_eq!(
                denied(4096, 4, nth, graph),
                "out of memory allocating 0 elements"
            );
        }
    }
    let fits = wing::estimate_normal_fits(&[-1., 0., 1., 0.], 2).unwrap();
    let pairs = || wing::edge_births(&fits, 1., 1., f64::INFINITY);
    assert_eq!(pairs().unwrap().len(), 1);
    assert!(denied(64, 8, 1, pairs)
        .contains("pair births of 2 points do not fit in memory (0 kept so far)"));
}

#[test]
fn explicit_ordering_can_retry_both_small_sort_and_radix_sort() {
    for n in [53usize, 397] {
        let vertices: Vec<i32> = (0..n as i32).collect();
        let offsets: Vec<u32> = (0..=n as u32).collect();
        let values: Vec<_> = (0..n).map(|i| ((i * 17) % n) as f64).collect();
        let sorted: Vec<_> = (0..n).map(|i| i as f64).collect();
        // Position and order arrays, value keys, sort permutation or
        // histogram scratch, destinations, dimensions and offsets.
        let mut requests = vec![(n, 1, 1), (4 * (n + 1), 4, 1)];
        let short = n <= 384;
        for i in 1..=3 + usize::from(short && usize::BITS == 32) {
            requests.push((4 * n, 4, i));
        }
        for i in 1..=3 + usize::from(short && usize::BITS == 64) {
            requests.push((8 * n, 8, i));
        }
        for (bytes, align, nth) in requests {
            let mut c = Complex::from_flat(&vertices, &offsets, &values).unwrap();
            let reason = denied(bytes, align, nth, || c.prepare(false, false));
            assert_eq!(
                reason,
                format!("out of memory allocating {} elements", bytes / align)
            );
            c.prepare(false, false).unwrap();
            assert_eq!(c.values(), sorted);
        }
    }
}

#[test]
fn a_missing_canonical_buffer_can_be_rebuilt_without_a_partial_result() {
    let edges: Vec<_> = (1..=17).map(|i| (0, i, 1.)).collect();
    let star = || Complex::flag_from_edges(19, &edges, 1);
    for (words, nth) in [(3, 1), (34, 1), (53, 1), (53, 2)] {
        let mut c = star().unwrap();
        assert_eq!(
            denied(words * 4, 4, nth, || c.prepare(true, true)),
            format!("out of memory allocating {words} elements")
        );
        c.prepare(true, true).unwrap();
        assert_eq!(c.counts(), [19, 17]);
        assert_eq!(
            &c.offsets()[19..],
            (19..=53).step_by(2).collect::<Vec<u32>>()
        );
        assert_eq!(
            &c.vertices()[19..],
            (1..=17).flat_map(|i| [0, i]).collect::<Vec<i32>>()
        );
    }
    // Sparse first/tails index and dense position lookup.
    assert!(denied(20 * 4, 4, 3, star).contains("20 elements"));
    assert!(denied(17 * 8, 8, 1, star).contains("17 elements"));
    let complete = || Complex::flag_from_points(&[0.; 7], 1, 1., 1);
    assert!(denied(21 * 4, 4, 1, complete).contains("21 elements"));
}

#[test]
fn function_rips_tables_have_fallible_reservations() {
    use topolab_tda::two_parameter::{
        function_rips_presentation_matrix, function_rips_presentation_points,
    };
    const N: usize = 11;
    let x = [0.; N];
    let m = [0.; N * N];
    for d in [1, 2] {
        let points = || function_rips_presentation_points(&x, 1, &x, 1., d);
        let matrix = || function_rips_presentation_matrix(&m, N, &x, 1., d);
        for (bytes, align, nth, len) in [(N * N * 4, 4, 1, N * N), (N * 8, 8, 2, N)] {
            let msg = format!("out of memory allocating {len} elements");
            assert_eq!(denied(bytes, align, nth, points), msg);
            assert_eq!(denied(bytes, align, nth, matrix), msg);
        }
        if d == 1 {
            assert_eq!(
                denied(55 * 4, 4, 1, points),
                "out of memory allocating 55 elements"
            );
        }
        assert_eq!(matrix().unwrap().num_generators(), 0);
    }
}

#[test]
fn cubical_closure_sort_and_cell_buffers() {
    use topolab_tda::complex::cubical_cells;
    // A 4 by 5 image has 20 pixels, 9 neighbours and 9 * 11 cells.
    let grid = || cubical_cells(&[4, 5], &[0.; 20]);
    assert_eq!(grid().unwrap().cells.len(), 99);
    for (size, align, nth, len) in [
        (72, 8, 1, 9),
        (9, 1, 1, 9),
        (160, 8, 1, 20),
        (80, 4, 1, 20),
        (16, 8, 2, 2),
        (396, 4, 1, 99),
        (99, 1, 1, 99),
        (792, 8, 1, 99),
    ] {
        assert_eq!(
            denied(size, align, nth, grid),
            format!("out of memory allocating {len} elements")
        );
    }
}

#[test]
fn box_extent_allocation_fails_before_writing_coordinates() {
    use topolab_tda::boxes;
    for keep in [false, true] {
        let count = 32 + if keep { boxes::EXTRA_CAPACITY } else { 0 };
        REQUEST.set((count * 8, 8, 1));
        let b = boxes::box_filtration(&[0., 0., 1., 0.], 2, 0.5, 0.5, 3, 1, keep);
        let (_, _, left) = REQUEST.replace((0, 0, 0));
        assert_eq!(left, 0);
        assert!(
            matches!(b,Err(boxes::Error::TooLarge(m)) if m.contains("2 points at 4 steps do not fit"))
        );
    }
}

#[test]
fn explicit_star_staging_and_permutation() {
    // Edges in increasing id order force a reorder in ordinal space.
    let n = 53;
    let mut vertices: Vec<i32> = (0..=n as i32).collect();
    vertices.extend((1..=n as i32).flat_map(|i| [0, i]));
    let mut offsets: Vec<_> = (0..=n as u32 + 1).collect();
    offsets.extend((1..=n as u32).map(|i| n as u32 + 1 + 2 * i));
    let values = vec![0.; 2 * n + 1];
    let build = || Complex::from_flat(&vertices, &offsets, &values);
    assert_eq!(build().unwrap().len(), 107);
    for nth in 1..=4 + usize::from(usize::BITS == 64) {
        assert_eq!(
            denied(8 * n, 8, nth, build),
            "out of memory allocating 53 elements"
        );
    }
    for nth in 1..=2 {
        assert_eq!(
            denied(8 * n, 4, nth, build),
            "out of memory allocating 106 elements"
        );
    }
    // Skip the infallible permutation allocation itself.
    for nth in [1, 3, 4] {
        assert_eq!(
            denied(4 * n, 4, nth, build),
            "out of memory allocating 53 elements"
        );
    }
}
