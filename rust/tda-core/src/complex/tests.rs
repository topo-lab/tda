//! Brute-force checks of the complex builders, written before them (see the
//! failure list in test/flat_api.test.mjs; these are the isolated parts):
//!
//! * flag complexes against an enumeration of all vertex subsets (set of
//!   simplices and every value bit), points and matrices, caps 0..5, ties,
//!   duplicates, absent (`+inf`) edges;
//! * the documented order and the facets (positions, facet `j` omitting
//!   vertex `j` of the increasing list) checked directly on every output;
//! * explicit complexes: any listing order gives the same arrays; every
//!   refusal (missing face, inversion, repeated simplex or vertex, empty
//!   simplex, NaN, malformed offsets) with its message;
//! * cubical cells against a direct computation (minimum over the pixels
//!   containing each cell, sorted by value, dimension, position).

use super::*;
use crate::rips::graph::euclidean;

// Exact linear-search oracle, including absent edges and both index budgets.
// Dense indexing must replace the binary-search arrays, not duplicate them.
#[test]
fn dense_edge_index_budget_and_exact_lookup() {
    for nv in [0usize, 1, 2, 3, 10, 32, 362, 363, 1024] {
        for divisor in [1, 3, 4, 7] {
            let mut block = Block::new(2);
            for hi in 1..nv {
                for lo in 0..hi {
                    if (hi * 13 + lo) % divisor == 0 {
                        block.verts.extend([hi as u32, lo as u32]);
                    }
                }
            }
            block.index_first(nv).unwrap();
            let entries = nv * nv.saturating_sub(1) / 2;
            let dense = entries > 0 && entries <= 1 << 16 && block.len() >= entries.div_ceil(4);
            if dense {
                assert!(
                    block.first.is_empty(),
                    "dense edges must avoid binary-search arrays"
                );
                assert!(block.tails.is_empty());
            } else {
                assert_eq!(block.first.len(), nv + 1);
            }
            // Scan rows once to build a reference independent of triangular indexing.
            let expected: std::collections::BTreeMap<(u32, u32), u32> = block
                .verts
                .chunks_exact(2)
                .enumerate()
                .map(|(i, row)| ((row[0], row[1]), i as u32))
                .collect();
            for hi in 1..nv {
                for lo in 0..hi {
                    assert_eq!(
                        block.find(&[hi as u32, lo as u32]),
                        expected.get(&(hi as u32, lo as u32)).copied()
                    );
                }
            }
        }
    }
}

#[test]
fn dense_edge_missing_facet_matches_linear_reference() {
    for nv in [3usize, 12, 32] {
        let mut edges = Block::new(2);
        for hi in 1..nv {
            for lo in 0..hi {
                if (hi + lo) % 5 != 0 {
                    edges.verts.extend([hi as u32, lo as u32]);
                }
            }
        }
        edges.index_first(nv).unwrap();
        let mut triangles = Block::new(3);
        let mut expected = Vec::new();
        let mut missing = None;
        for hi in 2..nv {
            for mid in 1..hi {
                for lo in 0..mid {
                    let row = [hi as u32, mid as u32, lo as u32];
                    let i = triangles.len();
                    triangles.verts.extend(row);
                    for j in 0..3 {
                        let face: Vec<u32> = row
                            .iter()
                            .enumerate()
                            .filter(|&(k, _)| k != j)
                            .map(|(_, &v)| v)
                            .collect();
                        match edges.verts.chunks_exact(2).position(|r| r == face) {
                            Some(k) => expected.push(k as u32),
                            None => {
                                expected.push(NONE);
                                missing = Some((i, j));
                            }
                        }
                    }
                }
            }
        }
        match (find_facets(&edges, &triangles), missing) {
            (Ok(actual), None) => assert_eq!(actual, expected),
            (Err(FacetError::Missing(i, j)), Some(pair)) => assert_eq!((i, j), pair),
            _ => panic!("facet result differs from linear reference"),
        }
    }
}

// Stable payload order at both small-sort cutovers, ties, extreme keys,
// already-sorted input, and reverse order. Written before the optimization.
#[test]
fn small_fallible_sort_preserves_stable_payloads() {
    for n in [0, 1, 2, 47, 48, 49, 127, 255, 256, 383, 384, 385, 1024] {
        for reverse in [false, true] {
            let mut keys: Vec<u64> = (0..n)
                .map(|i| {
                    if i % 7 == 0 {
                        u64::MAX
                    } else {
                        ((i * 37) % 23) as u64
                    }
                })
                .collect();
            if reverse {
                keys.reverse();
            }
            let mut expected: Vec<(u64, usize)> = keys
                .iter()
                .copied()
                .enumerate()
                .map(|(i, k)| (k, i))
                .collect();
            expected.sort_by_key(|&(k, _)| k);
            let mut payload: Vec<usize> = (0..n).collect();
            radix_sort_fallible(&mut keys, &mut payload).unwrap();
            assert_eq!(keys.into_iter().zip(payload).collect::<Vec<_>>(), expected);
        }
    }
}

fn lcg(state: &mut u64) -> u64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    *state >> 11
}

fn uniform(state: &mut u64) -> f64 {
    lcg(state) as f64 / (1u64 << 53) as f64
}

/// (sorted vertex ids, value bits) of every simplex, sorted.
fn as_set(c: &Complex) -> Vec<(Vec<i32>, u64)> {
    let mut out = Vec::new();
    let (off, v, f) = (c.offsets(), c.vertices(), c.values());
    for k in 0..c.len() {
        let mut ids = v[off[k] as usize..off[k + 1] as usize].to_vec();
        ids.sort_unstable();
        out.push((ids, f[k].to_bits()));
    }
    out.sort();
    out
}

/// The documented order and the facets, checked directly.
fn check_order_and_facets(c: &mut Complex) {
    c.prepare(true, true).unwrap();
    let (off, v, f, dims, fac) = (c.offsets(), c.vertices(), c.values(), c.dims(), c.facets());
    let n = c.len();
    assert_eq!(off.len(), n + 1);
    for k in 0..n {
        let s = &v[off[k] as usize..off[k + 1] as usize];
        assert_eq!(s.len(), dims[k] as usize + 1);
        assert!(
            s.windows(2).all(|w| w[0] < w[1]),
            "vertices of {k} not increasing: {s:?}"
        );
        if k > 0 {
            let p = &v[off[k - 1] as usize..off[k] as usize];
            let ord = f[k - 1]
                .partial_cmp(&f[k])
                .unwrap()
                .then(p.len().cmp(&s.len()))
                .then(p.cmp(s));
            assert_eq!(
                ord,
                core::cmp::Ordering::Less,
                "simplices {} and {k} out of order",
                k - 1
            );
        }
        if s.len() >= 2 {
            for j in 0..s.len() {
                let pos = fac[off[k] as usize + j] as usize;
                assert!(pos < k, "facet {j} of {k} at {pos}, not before it");
                // Facet j omits the j-th vertex of the increasing list.
                let face: Vec<i32> = s
                    .iter()
                    .enumerate()
                    .filter(|&(t, _)| t != j)
                    .map(|(_, &x)| x)
                    .collect();
                assert_eq!(
                    &v[off[pos] as usize..off[pos + 1] as usize],
                    &face[..],
                    "facet {j} of {k}"
                );
                assert!(f[pos] <= f[k]);
            }
        }
    }
}

/// Brute force: every subset of at most `max_dim + 1` vertices whose edges
/// all exist (`dist(a, b)` is `Some`), valued at its largest edge.
fn brute_flag(
    n: usize,
    max_dim: usize,
    dist: impl Fn(usize, usize) -> Option<f64>,
) -> Vec<(Vec<i32>, u64)> {
    let mut out = Vec::new();
    for mask in 1u32..(1u32 << n) {
        let vs: Vec<usize> = (0..n).filter(|&i| mask & (1 << i) != 0).collect();
        if vs.len() > max_dim + 1 {
            continue;
        }
        let mut value = 0.0f64;
        let mut ok = true;
        let mut first = true;
        for a in 0..vs.len() {
            for b in a + 1..vs.len() {
                match dist(vs[a], vs[b]) {
                    Some(d) => {
                        if first || d > value {
                            value = d;
                        }
                        first = false;
                    }
                    None => ok = false,
                }
            }
        }
        if ok {
            out.push((vs.iter().map(|&x| x as i32).collect(), value.to_bits()));
        }
    }
    out.sort();
    out
}

#[test]
fn flag_from_points_matches_brute_force() {
    let mut s = 1u64;
    for trial in 0..60 {
        let n = 1 + (lcg(&mut s) % 11) as usize;
        let dim = 1 + (lcg(&mut s) % 3) as usize;
        let mut pts: Vec<f64> = (0..n * dim).map(|_| uniform(&mut s)).collect();
        if trial % 5 == 0 && n > 2 {
            // duplicates and integer ties
            for x in pts.iter_mut() {
                *x = (*x * 3.0).floor();
            }
        }
        let threshold = match trial % 4 {
            0 => f64::INFINITY,
            1 => 0.5,
            2 => 1.0,
            _ => 0.0,
        };
        for max_dim in 0..5 {
            let dist = |a: usize, b: usize| {
                let (a, b) = (a.min(b), a.max(b));
                let d = euclidean(&pts[a * dim..(a + 1) * dim], &pts[b * dim..(b + 1) * dim]);
                (d <= threshold).then_some(d)
            };
            let mut c = Complex::flag_from_points(&pts, dim, threshold, max_dim).unwrap();
            check_order_and_facets(&mut c);
            assert_eq!(
                as_set(&c),
                brute_flag(n, max_dim, dist),
                "trial {trial} cap {max_dim}"
            );
        }
    }
}

#[test]
fn flag_from_points_uses_the_grid_path_the_same_way() {
    // n >= 64 in 2D with a finite threshold goes through grid_pairs.
    let mut s = 9u64;
    let n = 90;
    let pts: Vec<f64> = (0..2 * n).map(|_| uniform(&mut s)).collect();
    let mut c = Complex::flag_from_points(&pts, 2, 0.15, 3).unwrap();
    check_order_and_facets(&mut c);
    // Same complex from the full distance matrix (every pair computed).
    let mut m = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..i {
            let d = euclidean(&pts[2 * j..2 * j + 2], &pts[2 * i..2 * i + 2]);
            m[i * n + j] = d;
            m[j * n + i] = d;
        }
    }
    let mut cm = Complex::flag_from_matrix(&m, n, 0.15, 3).unwrap();
    cm.prepare(true, false).unwrap();
    assert_eq!(as_set(&c), as_set(&cm));
    assert_eq!(c.vertices(), cm.vertices());
    assert_eq!(c.offsets(), cm.offsets());
}

#[test]
fn flag_from_matrix_reads_the_lower_triangle() {
    let mut s = 5u64;
    for trial in 0..40 {
        let n = 1 + (lcg(&mut s) % 10) as usize;
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    m[i * n + j] = match lcg(&mut s) % 7 {
                        0 => f64::INFINITY,
                        1 => 0.0,
                        2 => 1.0,
                        _ => uniform(&mut s),
                    };
                }
            }
        }
        let threshold = if trial % 2 == 0 { f64::INFINITY } else { 0.6 };
        for max_dim in [0, 1, 2, 4] {
            let dist = |a: usize, b: usize| {
                let (lo, hi) = (a.min(b), a.max(b));
                let d = m[hi * n + lo];
                (d <= threshold).then_some(d)
            };
            let mut c = Complex::flag_from_matrix(&m, n, threshold, max_dim).unwrap();
            check_order_and_facets(&mut c);
            assert_eq!(as_set(&c), brute_flag(n, max_dim, dist), "trial {trial}");
        }
    }
}

#[test]
fn flag_refusals() {
    assert!(Complex::flag_from_points(&[], 2, 1.0, 2).is_err());
    assert!(Complex::flag_from_points(&[0.0, f64::NAN], 2, 1.0, 2).is_err());
    assert!(Complex::flag_from_points(&[0.0, 1.0, 2.0], 2, 1.0, 2).is_err());
    assert!(Complex::flag_from_points(&[0.0, 1.0], 0, 1.0, 2).is_err());
    assert!(Complex::flag_from_points(&[0.0, 1.0], 2, f64::NAN, 2).is_err());
    assert!(Complex::flag_from_points(&[0.0, 1.0], 2, -1.0, 2).is_err());
    let e = Complex::flag_from_matrix(&[0.0, -1.0, -1.0, 0.0], 2, 1.0, 2).unwrap_err();
    assert!(e.to_string().contains("non-negative"), "{e}");
    assert!(Complex::flag_from_matrix(&[0.0, f64::NAN, f64::NAN, 0.0], 2, 1.0, 2).is_err());
    assert!(Complex::flag_from_matrix(&[0.0, 1.0, 1.0], 2, 1.0, 2).is_err());
    // An upper-triangle entry is never read.
    let c = Complex::flag_from_matrix(&[0.0, -1.0, 2.0, 0.0], 2, f64::INFINITY, 2).unwrap();
    assert_eq!(c.len(), 3);
    // Too large: the complete 8-skeleton of 64 points (5.4e9 simplices) is
    // refused by the counting pass, not built.
    let pts: Vec<f64> = (0..64).map(|i| i as f64 / 64.0).collect();
    let e = Complex::flag_from_points(&pts, 1, f64::INFINITY, 7).unwrap_err();
    assert!(matches!(e, Error::TooLarge(_)), "{e}");
    // One point is a complex.
    let mut c = Complex::flag_from_points(&[0.5, 0.25], 2, 1.0, 3).unwrap();
    check_order_and_facets(&mut c);
    assert_eq!(c.vertices(), &[0]);
}

#[test]
fn flag_from_edges_keeps_the_smallest_repeated_value() {
    let mut c =
        Complex::flag_from_edges(3, &[(0, 1, 2.0), (1, 0, 1.0), (1, 2, 1.5), (2, 0, 0.5)], 2)
            .unwrap();
    check_order_and_facets(&mut c);
    let set = as_set(&c);
    assert!(set.contains(&(vec![0, 1], 1.0f64.to_bits())));
    assert!(set.contains(&(vec![0, 1, 2], 1.5f64.to_bits())));
    assert!(Complex::flag_from_edges(3, &[(0, 0, 1.0)], 2).is_err());
    assert!(Complex::flag_from_edges(3, &[(0, 3, 1.0)], 2).is_err());
    assert!(Complex::flag_from_edges(3, &[(0, 1, -1.0)], 2).is_err());
}

/// Flat CSR arrays of a complex, simplices and vertex lists in a scrambled order.
fn scrambled(c: &Complex, seed: u64) -> (Vec<i32>, Vec<u32>, Vec<f64>) {
    let mut s = seed;
    let n = c.len();
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let j = (lcg(&mut s) % (i as u64 + 1)) as usize;
        order.swap(i, j);
    }
    let (off, v, f) = (c.offsets(), c.vertices(), c.values());
    let mut verts = Vec::new();
    let mut offsets = vec![0u32];
    let mut values = Vec::new();
    for &k in &order {
        let mut ids = v[off[k] as usize..off[k + 1] as usize].to_vec();
        for i in (1..ids.len()).rev() {
            let j = (lcg(&mut s) % (i as u64 + 1)) as usize;
            ids.swap(i, j);
        }
        verts.extend_from_slice(&ids);
        offsets.push(verts.len() as u32);
        values.push(f[k]);
    }
    (verts, offsets, values)
}

#[test]
fn explicit_complexes_are_put_in_the_same_order_whatever_the_listing() {
    let mut s = 3u64;
    for trial in 0..30 {
        let n = 2 + (lcg(&mut s) % 14) as usize;
        let dim = 1 + (lcg(&mut s) % 3) as usize;
        let mut pts: Vec<f64> = (0..n * dim).map(|_| uniform(&mut s)).collect();
        if trial % 3 == 0 {
            for x in pts.iter_mut() {
                *x = (*x * 4.0).floor();
            }
        }
        let mut c = Complex::flag_from_points(&pts, dim, 0.9, 3).unwrap();
        c.prepare(true, true).unwrap();
        for seed in [1u64, 2, 3] {
            let (v, o, f) = scrambled(&c, seed + 10 * trial);
            let mut e = Complex::from_flat(&v, &o, &f).unwrap();
            check_order_and_facets(&mut e);
            assert_eq!(e.vertices(), c.vertices(), "trial {trial}");
            assert_eq!(e.offsets(), c.offsets());
            assert_eq!(e.facets(), c.facets());
            assert_eq!(
                e.values().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                c.values().iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            );
        }
    }
}

#[test]
fn ties_are_lexicographic_on_increasing_vertex_lists_not_colex() {
    // Edges {1, 2} and {0, 3} at one value: colex (the blocks' order) puts
    // {1, 2} first (its largest vertex is smaller); the documented order puts
    // [0, 3] first. Then [0, 1, 2] before [1, 2, 3] at one value, and a
    // flag complex with every edge at one length.
    let v = [0, 1, 2, 3, 2, 1, 3, 0];
    let o = [0u32, 1, 2, 3, 4, 6, 8];
    let f = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0];
    let mut c = Complex::from_flat(&v, &o, &f).unwrap();
    check_order_and_facets(&mut c);
    assert_eq!(c.vertices(), &[0, 1, 2, 3, 0, 3, 1, 2]);
    let mut square =
        Complex::flag_from_points(&[0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, 2).unwrap();
    check_order_and_facets(&mut square);
    assert_eq!(square.vertices(), &[0, 1, 2, 3, 0, 1, 0, 2, 1, 3, 2, 3]);
    let edges = [
        (1, 0, 1.0),
        (2, 0, 1.0),
        (2, 1, 1.0),
        (3, 0, 1.0),
        (3, 1, 1.0),
        (3, 2, 1.0),
    ];
    let mut tetra = Complex::flag_from_edges(4, &edges, 2).unwrap();
    check_order_and_facets(&mut tetra);
    let last: Vec<i32> = tetra.vertices()[tetra.vertices().len() - 12..].to_vec();
    assert_eq!(last, [0, 1, 2, 0, 1, 3, 0, 2, 3, 1, 2, 3]);
}

#[test]
fn ties_of_wide_simplices_are_sorted_without_packed_keys() {
    // The full simplex on 17 vertices, every value 0: every dimension is one
    // run of ties, and from 13 vertices a simplex does not pack into 64 bits
    // (5 bits a vertex), so those runs take the comparison sort.
    let mut v = Vec::new();
    let mut o = vec![0u32];
    for mask in 1u32..(1 << 17) {
        v.extend((0..17).rev().filter(|&i| mask & (1 << i) != 0));
        o.push(v.len() as u32);
    }
    let f = vec![0.0; o.len() - 1];
    let mut c = Complex::from_flat(&v, &o, &f).unwrap();
    check_order_and_facets(&mut c);
    // Among the 15-simplices, [0, 1, ..., 15] comes first.
    let first15 = c.dims().iter().position(|&d| d == 15).unwrap();
    let at = c.offsets()[first15] as usize;
    assert_eq!(
        &c.vertices()[at..at + 16],
        &(0..16).collect::<Vec<i32>>()[..]
    );
}

#[test]
fn explicit_ids_may_be_negative_sparse_or_huge() {
    let ids = [i32::MIN, -7, 0, 5, 1_000_000, i32::MAX];
    // The full 3-skeleton on these six vertices, values by size.
    let mut v = Vec::new();
    let mut o = vec![0u32];
    let mut f = Vec::new();
    for mask in 1u32..64 {
        let s: Vec<i32> = (0..6)
            .filter(|&i| mask & (1 << i) != 0)
            .map(|i| ids[i])
            .collect();
        if s.len() > 4 {
            continue;
        }
        f.push(s.len() as f64);
        v.extend_from_slice(&s);
        o.push(v.len() as u32);
    }
    let mut c = Complex::from_flat(&v, &o, &f).unwrap();
    check_order_and_facets(&mut c);
    assert_eq!(
        &c.vertices()[..6],
        &[i32::MIN, -7, 0, 5, 1_000_000, i32::MAX]
    );
}

fn refuse(v: &[i32], o: &[u32], f: &[f64], needle: &str) {
    match Complex::from_flat(v, o, f) {
        Ok(_) => panic!("accepted, expected a refusal containing {needle:?}"),
        Err(e) => assert!(e.to_string().contains(needle), "{e} (expected {needle:?})"),
    }
}

#[test]
fn explicit_refusals_name_the_problem() {
    // a triangle without its edges
    refuse(
        &[0, 1, 2, 0, 1, 2],
        &[0, 1, 2, 3, 6],
        &[0.0, 0.0, 0.0, 1.0],
        "not closed",
    );
    refuse(
        &[0, 1, 2, 0, 1, 2],
        &[0, 1, 2, 3, 6],
        &[0.0, 0.0, 0.0, 1.0],
        "[0, 1, 2]",
    );
    // two triangles without their edges: the first in lexicographic order,
    // and its first face in that order, are named, whatever the listing
    refuse(
        &[5, 3, 4, 0, 1, 2, 3, 4, 5, 2, 0, 1],
        &[0, 1, 2, 3, 4, 5, 6, 9, 12],
        &[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
        "simplex 7 [0, 1, 2] has the face [0, 1]",
    );
    // an edge whose vertex is missing
    refuse(&[0, 0, 1], &[0, 1, 3], &[0.0, 1.0], "the vertex 1");
    // a vertex above its edge
    refuse(
        &[0, 1, 1, 0],
        &[0, 1, 2, 4],
        &[0.0, 2.0, 1.0],
        "not monotone",
    );
    refuse(
        &[0, 1, 1, 0],
        &[0, 1, 2, 4],
        &[0.0, 2.0, 1.0],
        "value 1, below the value 2",
    );
    // two edges below a vertex: the first edge in lexicographic order, and
    // its first face in that order, are named
    refuse(
        &[0, 1, 2, 2, 1, 1, 0],
        &[0, 1, 2, 3, 5, 7],
        &[3.0, 3.0, 0.0, 1.0, 1.0],
        "simplex 4 [0, 1] has the value 1, below the value 3 of its face [0] (simplex 0)",
    );
    // repeated simplex, in any vertex order
    refuse(
        &[0, 1, 0, 1, 1, 0],
        &[0, 1, 2, 4, 6],
        &[0.0, 0.0, 1.0, 1.0],
        "same simplex",
    );
    refuse(&[3, 3], &[0, 1, 2], &[0.0, 0.0], "same simplex");
    // repeated vertex
    refuse(&[0, 1, 0, 0, 1], &[0, 1, 2, 5], &[0.0, 0.0, 1.0], "twice");
    // empty simplex, NaN, malformed offsets
    refuse(&[0], &[0, 0, 1], &[0.0, 0.0], "empty");
    refuse(&[0, 1], &[0, 1, 2], &[0.0, f64::NAN], "NaN");
    refuse(&[0, 1], &[0, 1], &[0.0, 0.0], "offsets");
    refuse(&[0, 1], &[1, 1, 2], &[0.0, 0.0], "offsets");
    refuse(&[0, 1], &[0, 1, 1], &[0.0, 0.0], "offsets");
    refuse(
        &[0, 1, 2],
        &[0, 2, 1, 3],
        &[0.0, 0.0, 0.0],
        "non-decreasing",
    );
    // +inf, -inf and -0 are values like any other
    let c = Complex::from_flat(
        &[0, 1, 1, 0],
        &[0, 1, 2, 4],
        &[f64::NEG_INFINITY, -0.0, f64::INFINITY],
    )
    .unwrap();
    assert_eq!(c.len(), 3);
    // -0 and +0 are equal: a vertex at +0 under an edge at -0 is monotone
    let mut c = Complex::from_flat(&[0, 1, 1, 0], &[0, 1, 2, 4], &[0.0, 0.0, -0.0]).unwrap();
    check_order_and_facets(&mut c);
}

// ---------------------------------------------------------------------------
// Builder complexes (Monotonicity::Keep) and the lowered copy for persistence.
// Failure list, written before the code:
//   K1 Keep refuses a non-monotone complex, or changes a value of one
//   K2 Keep stops refusing what Require refuses for other reasons (missing
//      face, repeated simplex or vertex, empty simplex, NaN, bad offsets)
//   K3 Keep orders differently from Require on a monotone complex
//   L1 lowered() copies a complex that is already monotone (explicit or flag)
//   L2 a face not lowered to the smallest of its cofaces, or not
//      transitively (a vertex under an edge under a triangle)
//   L3 -0 under +0 (equal values) taken for an inversion
//   L4 the lowered copy not in the documented order or without facets
//   L5 the original complex changed by lowering
// ---------------------------------------------------------------------------

fn keep(v: &[i32], o: &[u32], f: &[f64]) -> Result<Complex, Error> {
    Complex::from_flat_with(v, o, f, Monotonicity::Keep)
}

#[test]
fn keep_accepts_inversions_and_keeps_the_values() {
    // K1: vertex 1 at 2.0 above its edge at 1.0; a triangle below an edge.
    let v = [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2];
    let o = [0u32, 1, 2, 3, 5, 7, 9, 12];
    let f = [0.0, 2.0, 0.0, 1.0, 3.0, 1.0, 2.5];
    assert!(Complex::from_flat(&v, &o, &f).is_err());
    let mut c = keep(&v, &o, &f).unwrap();
    c.prepare(true, false).unwrap();
    let mut want: Vec<(Vec<i32>, u64)> = (0..f.len())
        .map(|k| {
            let mut ids = v[o[k] as usize..o[k + 1] as usize].to_vec();
            ids.sort_unstable();
            (ids, f[k].to_bits())
        })
        .collect();
    want.sort();
    assert_eq!(as_set(&c), want);
    // ordered by value (then dimension, then lexicographic, checked above)
    assert!(c.values().windows(2).all(|w| w[0] <= w[1]));
}

#[test]
fn keep_refuses_what_is_not_a_complex() {
    // K2
    for (v, o, f, needle) in [
        (
            vec![0, 1, 2, 0, 1, 2],
            vec![0u32, 1, 2, 3, 6],
            vec![0.0, 0.0, 0.0, 1.0],
            "not closed",
        ),
        (
            vec![0, 1, 0, 1, 1, 0],
            vec![0, 1, 2, 4, 6],
            vec![0.0, 0.0, 1.0, 1.0],
            "same simplex",
        ),
        (
            vec![0, 1, 0, 0, 1],
            vec![0, 1, 2, 5],
            vec![0.0, 0.0, 1.0],
            "twice",
        ),
        (vec![0], vec![0, 0, 1], vec![0.0, 0.0], "empty"),
        (vec![0, 1], vec![0, 1, 2], vec![0.0, f64::NAN], "NaN"),
        (vec![0, 1], vec![0, 1], vec![0.0, 0.0], "offsets"),
    ] {
        match keep(&v, &o, &f) {
            Ok(_) => panic!("Keep accepted {v:?} (expected {needle:?})"),
            Err(e) => assert!(e.to_string().contains(needle), "{e} (expected {needle:?})"),
        }
    }
}

#[test]
fn keep_orders_a_monotone_complex_as_require_does() {
    // K3
    let mut s = 11u64;
    for trial in 0..10 {
        let pts: Vec<f64> = (0..24).map(|_| uniform(&mut s)).collect();
        let mut c = Complex::flag_from_points(&pts, 2, 0.6, 3).unwrap();
        c.prepare(true, true).unwrap();
        let (v, o, f) = scrambled(&c, 7 + trial);
        let mut a = Complex::from_flat(&v, &o, &f).unwrap();
        let mut b = keep(&v, &o, &f).unwrap();
        a.prepare(true, true).unwrap();
        b.prepare(true, true).unwrap();
        assert_eq!(a.vertices(), b.vertices());
        assert_eq!(a.facets(), b.facets());
        assert_eq!(a.values(), b.values());
        // L1: nothing to lower
        assert!(b.lowered().unwrap().is_none());
        let mut flag = c.clone();
        assert!(flag.lowered().unwrap().is_none());
    }
}

#[test]
fn lowered_takes_the_smallest_coface_transitively() {
    // L2: triangle {0,1,2} at 1; edge {0,1} at 3 (above the triangle), its
    // vertex 0 at 4 (above the edge); edge {1,2} at 0.5; vertex 3 alone at 9.
    let v = [0, 1, 2, 3, 0, 1, 1, 2, 0, 2, 0, 1, 2];
    let o = [0u32, 1, 2, 3, 4, 6, 8, 10, 13];
    let f = [4.0, 0.0, 0.0, 9.0, 3.0, 0.5, 1.0, 1.0];
    let mut c = keep(&v, &o, &f).unwrap();
    c.prepare(true, false).unwrap();
    let before = as_set(&c);
    let mut low = c.lowered().unwrap().expect("inversions to lower");
    check_order_and_facets(&mut low); // L4
    let set = as_set(&low);
    let value_of = |ids: &[i32]| {
        set.iter()
            .find(|(s, _)| s.as_slice() == ids)
            .map(|(_, b)| f64::from_bits(*b))
            .unwrap()
    };
    assert_eq!(value_of(&[0, 1, 2]), 1.0);
    assert_eq!(value_of(&[0, 1]), 1.0);
    assert_eq!(value_of(&[0, 2]), 1.0);
    assert_eq!(value_of(&[0]), 1.0); // its own 4.0, under {0,1} lowered to 1.0 and {0,2} at 1.0
    assert_eq!(value_of(&[1, 2]), 0.5);
    assert_eq!(value_of(&[1]), 0.0);
    assert_eq!(value_of(&[3]), 9.0);
    // L5: the original is untouched
    c.prepare(true, false).unwrap();
    assert_eq!(as_set(&c), before);
}

#[test]
fn signed_zero_is_not_an_inversion() {
    // L3: vertices at +0 under an edge at -0
    let mut c = keep(&[0, 1, 0, 1], &[0, 1, 2, 4], &[0.0, 0.0, -0.0]).unwrap();
    assert!(c.lowered().unwrap().is_none());
}

/// Direct cubical cells: the minimum over the pixels containing each cell,
/// first such pixel in index order, sorted by (value, dimension, position).
fn brute_cells(shape: &[usize], values: &[f64]) -> CubicalCells {
    let d = shape.len();
    let ext: Vec<usize> = shape.iter().map(|&s| 2 * s + 1).collect();
    let total: usize = ext.iter().product();
    let mut cells: Vec<(f64, u8, u32)> = Vec::new();
    for cell in 0..total {
        let mut c = vec![0usize; d];
        let mut rest = cell;
        for a in 0..d {
            c[a] = rest % ext[a];
            rest /= ext[a];
        }
        let dim = c.iter().filter(|&&x| x % 2 == 1).count();
        // pixels containing the cell: per axis, (c-1)/2 if odd, c/2-1 and c/2 if even
        let mut best: Option<(f64, usize)> = None;
        let mut choice = vec![0usize; d];
        loop {
            let mut ok = true;
            let mut p = 0usize;
            let mut stride = 1usize;
            for a in 0..d {
                let px: isize = if c[a] % 2 == 1 {
                    if choice[a] == 1 {
                        ok = false;
                    }
                    ((c[a] - 1) / 2) as isize
                } else {
                    c[a] as isize / 2 - 1 + choice[a] as isize
                };
                if px < 0 || px >= shape[a] as isize {
                    ok = false;
                }
                p += px.max(0) as usize * stride;
                stride *= shape[a];
            }
            if ok {
                let v = values[p];
                // smallest value in the IEEE total order (-0 below +0)
                match best {
                    None => best = Some((v, p)),
                    Some((bv, _)) => {
                        if v.total_cmp(&bv).is_lt() {
                            best = Some((v, p));
                        }
                    }
                }
            }
            let mut a = 0;
            while a < d {
                choice[a] += 1;
                if choice[a] < 2 {
                    break;
                }
                choice[a] = 0;
                a += 1;
            }
            if a == d {
                break;
            }
        }
        cells.push((best.unwrap().0, dim as u8, cell as u32));
    }
    cells.sort_by(|x, y| {
        x.0.partial_cmp(&y.0)
            .unwrap()
            .then(x.1.cmp(&y.1))
            .then(x.2.cmp(&y.2))
    });
    CubicalCells {
        cells: cells.iter().map(|x| x.2).collect(),
        dims: cells.iter().map(|x| x.1).collect(),
        values: cells.iter().map(|x| x.0).collect(),
    }
}

#[test]
fn cubical_cells_match_the_direct_computation() {
    let mut s = 11u64;
    let shapes: &[&[usize]] = &[
        &[1],
        &[5],
        &[1, 1],
        &[3, 4],
        &[6, 2],
        &[1, 7],
        &[2, 3, 4],
        &[3, 1, 2],
        &[2, 2, 2, 2],
        &[2, 1, 3, 1, 2],
    ];
    for (t, shape) in shapes.iter().enumerate() {
        for levels in [0u64, 2, 3] {
            let n: usize = shape.iter().product();
            let values: Vec<f64> = (0..n)
                .map(|_| {
                    if levels == 0 {
                        uniform(&mut s) - 0.5
                    } else {
                        (lcg(&mut s) % levels) as f64
                    }
                })
                .collect();
            let got = cubical_cells(shape, &values).unwrap();
            let want = brute_cells(shape, &values);
            assert_eq!(got.cells, want.cells, "shape {t} levels {levels}");
            assert_eq!(got.dims, want.dims);
            assert_eq!(
                got.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                want.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            );
        }
    }
    // Both signs of zero: a cell is at -0 when one of its smallest cofaces
    // is (the minimum in the IEEE total order), every bit as the brute
    // force; the order still takes -0 and +0 as one value.
    for shape in [&[4usize, 3][..], &[3, 2, 2], &[5], &[2, 2, 2, 2]] {
        let n: usize = shape.iter().product();
        for pattern in [[0.0, -0.0, 1.0], [-0.0, 0.0, 1.0], [0.0, -0.0, -0.0]] {
            let values: Vec<f64> = (0..n).map(|i| pattern[(i * 7) % 3]).collect();
            let got = cubical_cells(shape, &values).unwrap();
            let want = brute_cells(shape, &values);
            assert_eq!(got.cells, want.cells, "shape {shape:?} {pattern:?}");
            assert_eq!(got.dims, want.dims);
            assert_eq!(
                got.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                want.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                "shape {shape:?} {pattern:?}"
            );
        }
        // A vertex shared by a -0 pixel and a +0 pixel is at -0.
        let values: Vec<f64> = (0..n).map(|i| if i == 0 { 0.0 } else { -0.0 }).collect();
        let got = cubical_cells(shape, &values).unwrap();
        assert!(got.values.iter().any(|v| *v == 0.0 && v.is_sign_negative()));
    }
    assert!(cubical_cells(&[], &[]).is_err());
    assert!(cubical_cells(&[0, 2], &[]).is_err());
    assert!(cubical_cells(&[2, 2], &[1.0, 2.0, 3.0]).is_err());
    assert!(cubical_cells(&[2], &[1.0, f64::NAN]).is_err());
}
