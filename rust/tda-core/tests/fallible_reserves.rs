#[path = "support/allocation.rs"]
mod allocation;
use allocation::REQUEST;
use topolab_tda::{complex::Complex, wing, Error};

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
        // Position and order arrays, value keys, keys with their places or
        // radix scratch, destinations, dimensions and offsets.
        let mut requests = vec![(n, 1, 1), (4 * (n + 1), 4, 1)];
        requests.extend((1..=3).map(|i| (4 * n, 4, i)));
        requests.extend((1..=2).map(|i| (8 * n, 8, i)));
        requests.push(if n <= 384 {
            (16 * n, 16, 1)
        } else {
            (8 * n, 8, 3)
        });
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
    for (size, nth) in [(8, 1), (8, 2), (8, 3), (16, 1)] {
        assert_eq!(
            denied(size * n, size, nth, build),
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

#[test]
fn reducers_refuse_each_table_then_recover_the_same_triangle() {
    use topolab_tda::persistence::{
        persistence_diagram, persistence_diagram_cohomology, FlatComplex,
    };
    // Nine vertices, three edges at 1, one face at 2. The six isolated
    // vertices also distinguish the number of cells from the number
    // of facet incidences (six vertex and three edge incidences).
    let triangle = FlatComplex::simplicial(
        &[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2],
        &[0., 0., 0., 0., 0., 0., 0., 0., 0., 1., 1., 1., 2.],
        &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 4, 6, 9],
        &[0, 1, 0, 2, 1, 2, 9, 10, 11],
    )
    .unwrap();
    let word = std::mem::size_of::<usize>();
    for p in [2, 5] {
        let primal = || persistence_diagram(&triangle, p);
        let dual = || persistence_diagram_cohomology(&triangle, p);
        let refusal = "out of memory allocating 13 elements";
        assert_eq!(denied(13, 1, 1, primal), refusal);
        assert_eq!(denied(13 * 4, 4, 1, primal), refusal);
        assert_eq!(
            denied(13 * word, word, 1 + usize::from(word == 4), primal),
            refusal
        );
        for (n, size, occurrence) in [
            (14, 4, 1),
            (9, 4, 1),
            (13, 4, 1),
            (13, 1, 1),
            (13, 4, 2),
            (13, word, 1 + 2 * usize::from(word == 4)),
        ] {
            assert_eq!(
                denied(n * size, size, occurrence, dual),
                format!("out of memory allocating {n} elements")
            );
        }
        if p != 2 {
            assert_eq!(denied(9, 1, 1, dual), "out of memory allocating 9 elements");
        }
        for diagram in [primal().unwrap(), dual().unwrap()] {
            assert_eq!(diagram.len(), 10);
            assert_eq!(diagram.dimension(0).len(), 9);
            assert_eq!(
                diagram
                    .dimension(0)
                    .iter()
                    .filter(|v| v.death == 1.)
                    .count(),
                2
            );
            assert_eq!(
                diagram
                    .dimension(0)
                    .iter()
                    .filter(|v| v.death == f64::INFINITY)
                    .count(),
                7
            );
            assert_eq!(diagram.birth_death(1), [1., 2.]);
        }
    }
}

#[test]
fn one_call_paths_propagate_preparation_and_reducer_refusals() {
    use topolab_tda::persistence::{complex_persistence, persistent_pairs};
    let ids: Vec<i32> = (0..13).collect();
    let offsets: Vec<_> = (0..=13).collect();
    let f = [0.; 13];
    // The two ids span 101 consecutive integers. Only conversion of
    // the closed list into a Complex needs this dense ordinal table.
    let sparse_ids = || persistent_pairs(&[42, 142], &[0, 1, 2], &[1., 2.], 3);
    assert_eq!(
        denied(101 * 4, 4, 1, sparse_ids),
        "out of memory allocating 101 elements"
    );
    assert_eq!(sparse_ids().unwrap().diagram.len(), 2);
    let ordinary = || complex_persistence(&ids, &offsets, &f, 2);
    let with_ids = || persistent_pairs(&ids, &offsets, &f, 3);
    for nth in [1, 2] {
        assert_eq!(
            denied(13, 1, nth, ordinary),
            "out of memory allocating 13 elements"
        );
        assert_eq!(
            denied(13, 1, nth, with_ids),
            "out of memory allocating 13 elements"
        );
    }
    assert_eq!(ordinary().unwrap().len(), 13);
    assert_eq!(with_ids().unwrap().diagram.len(), 13);
}

#[test]
fn vineyards_propagate_cubical_and_simplicial_buffer_failures() {
    use topolab_tda::vineyard::{cubical_vineyard, rips_vineyard, simplicial_vineyard};
    let image = || cubical_vineyard(&[4, 5], &[&[0.; 20], &[1.; 20]], 0., 5, None);
    // Frame zero, frame one and the final inverse rank table all
    // have 9 * 11 u32 entries, each reserved by a fallible operation.
    for nth in 1..=3 {
        assert_eq!(
            denied(99 * 4, 4, nth, image),
            "out of memory allocating 99 elements"
        );
    }
    let result = image().unwrap();
    assert_eq!(result.dims, [0]);
    assert_eq!(result.times, [0., 1.]);
    assert_eq!(result.births, [0., 1.]);
    assert_eq!(result.deaths, [f64::INFINITY; 2]);
    let ids: Vec<_> = (0..13).collect();
    let offsets: Vec<_> = (0..=13).collect();
    let discrete = || simplicial_vineyard(&ids, &offsets, &[&[0.; 13]], 0., 2, None);
    let pts: Vec<_> = (0..13).map(f64::from).collect();
    let clouds = || rips_vineyard(&[&pts], 1, 0., 0, 0., 2, None);
    assert_eq!(
        denied(13, 1, 1, discrete),
        "out of memory allocating 13 elements"
    );
    assert_eq!(
        denied(13, 1, 1, clouds),
        "out of memory allocating 13 elements"
    );
    let result = discrete().unwrap();
    assert_eq!(result.dims, [0; 13]);
    assert_eq!(clouds().unwrap().vines, result);
}

#[test]
fn a_pixel_sort_can_fail_before_and_after_the_order_is_known() {
    use topolab_tda::complex::cubical_cells;
    let values: Vec<_> = (0..53).rev().map(f64::from).collect();
    let bitmap = || cubical_cells(&[53], &values);
    // The keys with their places, then the pixels in order (their numbers
    // had the first allocation of this size).
    for (bytes, align, nth) in [(53 * 16, 16, 1), (53 * 4, 4, 2)] {
        assert_eq!(
            denied(bytes, align, nth, bitmap),
            "out of memory allocating 53 elements"
        );
    }
    let got = bitmap().unwrap();
    assert_eq!(got.cells.len(), 107);
    assert_eq!(got.values[..3], [0.; 3]);
    assert_eq!(got.values[105..], [52.; 2]);
}

#[test]
fn index_and_facet_reservations_are_fallible() {
    use topolab_tda::persistence::CubicalView;
    let cells = topolab_tda::complex::cubical_cells(&[19], &[0.; 19]).unwrap();
    assert_eq!(
        denied(39 * 4, 4, 1, || CubicalView::new(&[19], &cells)),
        "out of memory allocating 39 elements"
    );
    // Ten vertices span 101 ids and the complete graph has 45 edges.
    // Leave out two edges, so the dense lookup size differs from the block.
    let mut ids: Vec<i32> = (0..9).chain([100]).collect();
    let mut offsets: Vec<u32> = (0..=10).collect();
    for i in 1..10 {
        for j in 0..i {
            if i == 9 && j < 2 {
                continue;
            }
            ids.extend([ids[i], ids[j]]);
            offsets.push(ids.len() as u32);
        }
    }
    let explicit = || Complex::from_flat(&ids, &offsets, &[0.; 53]);
    for (n, nth) in [(101, 1), (45, 1), (86, 3)] {
        assert_eq!(
            denied(n * 4, 4, nth, explicit),
            format!("out of memory allocating {n} elements")
        );
    }
    let mut c = explicit().unwrap();
    c.prepare(true, true).unwrap();
    assert_eq!(c.counts(), [10, 43]);
    assert_eq!(c.facets()[10..].len(), 86);
}

#[test]
fn bifiltrations_propagate_canonical_order_failures() {
    use topolab_tda::two_parameter::{
        degree_rips, degree_rips_presentation_matrix, degree_rips_presentation_points,
        function_rips_points, Bifiltration,
    };
    let edges: Vec<_> = (1..=17).map(|i| (0, i, 1.)).collect();
    let mut c = Complex::flag_from_edges(19, &edges, 1).unwrap();
    assert_eq!(
        denied(36 * 4, 4, 1, || degree_rips(&mut c)),
        "out of memory allocating 36 elements"
    );
    assert_eq!(
        denied(36 * 4, 4, 1, || Bifiltration::from_complex(
            &mut c, &[0.; 36]
        )),
        "out of memory allocating 36 elements"
    );
    Bifiltration::from_complex(&mut c, &[0.; 36]).unwrap();
    // K7 has 7 + 21 = 28 cells. The order is its first 28-word allocation.
    let p = [0.; 7];
    let msg = "out of memory allocating 28 elements";
    assert_eq!(
        denied(28 * 4, 4, 1, || function_rips_points(&p, 1, &p, 0., 1)),
        msg
    );
    assert_eq!(
        denied(28 * 4, 4, 1, || degree_rips_presentation_points(
            &p, 1, 0., 0
        )),
        msg
    );
    assert_eq!(
        denied(28 * 4, 4, 1, || degree_rips_presentation_matrix(
            &[0.; 49], 7, 0., 0
        )),
        msg
    );
    let result = degree_rips_presentation_points(&p, 1, 0., 0).unwrap();
    assert_eq!(result.generator_grades(), [[-6., 0.]]);
    assert_eq!(result.num_relations(), 0);
}

#[test]
fn zigzag_reducer_and_cubical_view_failures_reach_the_caller() {
    use topolab_tda::{
        cubical::cubical_nd,
        zigzag::{zigzag_bars, ZigzagOps},
    };
    let records: Vec<_> = (0..11)
        .flat_map(|i| [0., f64::from(i), 0., 0., 0.])
        .collect();
    let ops = ZigzagOps::from_records(&records).unwrap();
    // Eleven original vertices and eleven cones plus the apex.
    assert_eq!(
        denied(23, 1, 1, || zigzag_bars(&ops)),
        "out of memory allocating 23 elements"
    );
    let bars = zigzag_bars(&ops).unwrap();
    assert_eq!(bars.len(), 11);
    assert!(bars.iter().all(|b| b.dimension == 0 && b.death.is_none()));
    let image = || cubical_nd(&[19], &[0.; 19], 3);
    for (bytes, align, nth, len) in [(39 * 4, 4, 1, 39), (39 * 4, 4, 2, 39), (39, 1, 2, 39)] {
        assert_eq!(
            denied(bytes, align, nth, image),
            format!("out of memory allocating {len} elements")
        );
    }
    let d = image().unwrap();
    assert_eq!(d.len(), 1);
    assert_eq!(d.birth_death(0), [0., f64::INFINITY]);
}

#[test]
fn box_and_ellipsoid_builders_keep_complex_allocation_errors() {
    use topolab_tda::{boxes, ellipsoid};
    let points: Vec<_> = (0..13).flat_map(|i| [10. * f64::from(i), 0.]).collect();
    let boxes = || boxes::box_filtration(&points, 2, 1., 1., 1, 0, false).map_err(Error::from);
    let fit = |cech: bool| {
        let c = if cech {
            ellipsoid::cech::complex(&points, 2, 3, 1., 0, 1.)
        } else {
            ellipsoid::rips_complex(&points, 2, 3, 1., 0, 1.)
        };
        c.map_err(|e| match e {
            ellipsoid::Error::TooLarge(m) => Error::TooLarge(m),
            other => panic!("unexpected ellipsoid failure {other}"),
        })
    };
    assert_eq!(boxes().unwrap().complex.len(), 13);
    assert_eq!(
        denied(4, 4, 1, boxes),
        "input too large: out of memory allocating 1 elements"
    );
    assert_eq!(
        denied(56, 4, 1, boxes),
        "input too large: out of memory allocating 14 elements"
    );
    assert_eq!(boxes().unwrap().complex.len(), 13);
    for cech in [false, true] {
        assert_eq!(fit(cech).unwrap().len(), 13);
        // Čech uses one buffer during enumeration, then the unsigned vertices,
        // the signed conversion and the sorted ids before allocating the dense ordinal table.
        let (bytes, nth, n) = if cech { (52, 5, 13) } else { (56, 1, 14) };
        assert_eq!(
            denied(bytes, 4, nth, || fit(cech)),
            format!("input too large: out of memory allocating {n} elements")
        );
        assert_eq!(fit(cech).unwrap().len(), 13);
    }
}

#[cfg(target_pointer_width = "64")]
#[test]
fn alpha_reduction_refuses_the_compact_pivot_table() {
    use topolab_tda::alpha::alpha_boundary_flat;
    use topolab_tda::persistence::FilteredCells;
    // Seven points on a line, with six edges. The first u32 table holds
    // elder rule slots, the second holds the compact pivot references.
    let points: Vec<_> = (0..7).flat_map(|x| [f64::from(x), 0., 0., 0.]).collect();
    let build = || alpha_boundary_flat(&points, 0., None).unwrap().0;
    let view = build();
    assert_eq!(view.num_cells(), 13);
    assert_eq!(
        denied(13 * 4, 4, 2, || view.into_diagram(2)),
        "out of memory allocating 13 elements"
    );
    assert_eq!(build().into_diagram(2).unwrap().dimension(0).len(), 7);
}
