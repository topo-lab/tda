//! Property tests of the kd-tree, farthest-point sampling and the witness
//! complex, ported on 2026-10-16 from the native C++ suite (on the branch
//! `archive/cpp`), where they checked the C++ these Rust modules replaced:
//!
//! * `archive/cpp:test/native/test_kdtree.cpp` (23 tests) against a brute
//!   force written here: exact k nearest and range answers in (squared
//!   distance, index) order on uniform, duplicate-heavy, lattice, collinear,
//!   coplanar and identical clouds, the pinned tie-break sequences, the
//!   far-side equality adversary, refusals of non-finite input,
//!   insertion-order invariance, repeatability and buffer reuse;
//! * `archive/cpp:test/native/test_sampling.cpp` (8 tests): farthest-point
//!   sampling is the greedy permutation with ties to the smallest index
//!   (grids, repeated and identical points, dimensions 1 to 5, starts other
//!   than 0, clamping) and the nearest-landmark table is sorted and complete;
//! * `archive/cpp:test/native/test_witness.cpp` (11 property tests; its
//!   twelfth, the CGAL-backed build's 20 complexes, is
//!   `geometry_witness_cpp.rs`): monotone filtration and closure under faces
//!   on those 20 inputs, the dimension cap, vertex ids, determinism,
//!   relaxation 0 and growth, the landmark clamp, refusals and the
//!   one-landmark complex.
//!
//! Where the Rust API differs from the C++ one the test says so: the tree
//! takes any dimension >= 1 (the C++ took 2 and 3 and refused 1 and 4), the
//! query buffers are plain vectors (the C++ had scratch structs), landmark
//! ids are `u32` (no negative id to refuse), and there is no entry point
//! taking a ready nearest-landmark table.

// The definition checks mirror the C++ tests' index loops.
#![allow(clippy::needless_range_loop)]

use tda_core::geometry::kdtree::{KdTree, Neighbor};
use tda_core::geometry::sampling::{choose_n_farthest_points, nearest_landmark_table};
use tda_core::geometry::witness::{witness_complex, WitnessComplex};

/// xorshift64 as the C++ tests drew: `next()` uniform-ish in [-1, 1].
struct Rng(u64);

impl Rng {
    fn u64(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn next(&mut self) -> f64 {
        (self.u64() as i64) as f64 / i64::MAX as f64
    }
}

// ---------------------------------------------------------------------------
// kd-tree (archive/cpp:test/native/test_kdtree.cpp)
// ---------------------------------------------------------------------------

fn dist2_flat(pts: &[f64], i: usize, q: &[f64], dim: usize) -> f64 {
    let mut s = 0.0;
    for c in 0..dim {
        let d = pts[i * dim + c] - q[c];
        s += d * d;
    }
    s
}

fn by_dist_then_index(a: &Neighbor, b: &Neighbor) -> std::cmp::Ordering {
    a.dist2
        .partial_cmp(&b.dist2)
        .unwrap()
        .then(a.index.cmp(&b.index))
}

/// Brute force: every point by (dist2, index), the first min(k, n).
fn brute_knn(pts: &[f64], n: usize, dim: usize, q: &[f64], k: usize) -> Vec<Neighbor> {
    let mut all: Vec<Neighbor> = (0..n)
        .map(|i| Neighbor {
            index: i,
            dist2: dist2_flat(pts, i, q, dim),
        })
        .collect();
    all.sort_by(by_dist_then_index);
    all.truncate(k);
    all
}

fn brute_range(pts: &[f64], n: usize, dim: usize, q: &[f64], r: f64) -> Vec<Neighbor> {
    if r < 0.0 {
        return Vec::new();
    }
    let r2 = r * r;
    let mut all: Vec<Neighbor> = (0..n)
        .map(|i| Neighbor {
            index: i,
            dist2: dist2_flat(pts, i, q, dim),
        })
        .filter(|h| h.dist2 <= r2)
        .collect();
    all.sort_by(by_dist_then_index);
    all
}

/// Same indices and the same distance bits.
fn same(a: &[Neighbor], b: &[Neighbor]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.index == y.index && x.dist2.to_bits() == y.dist2.to_bits())
}

fn shuffled_order(n: usize, rng: &mut Rng) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    for i in (2..=n).rev() {
        let j = (rng.u64() % i as u64) as usize;
        order.swap(i - 1, j);
    }
    order
}

#[test]
fn kdtree_empty_tree() {
    let q = [0.0; 3];
    let t = KdTree::new(&[], 0, 3).unwrap();
    assert!(t.is_empty());
    assert!(t.knn(&q, 5).unwrap().is_empty());
    assert!(t.range(&q, 1.0).unwrap().is_empty());
}

#[test]
fn kdtree_single_point() {
    let t = KdTree::new(&[3.0, 4.0], 1, 2).unwrap();
    let q = [0.0, 0.0];
    let nn = t.knn(&q, 1).unwrap();
    assert_eq!(nn.len(), 1);
    assert_eq!(nn[0].index, 0);
    assert_eq!(nn[0].dist2, 25.0);
    assert!(t.range(&q, 4.999).unwrap().is_empty());
    assert_eq!(t.range(&q, 5.0).unwrap().len(), 1);
}

/// The C++ tree refused dimensions other than 2 and 3; the Rust tree takes
/// any dimension >= 1 and refuses 0. Dimensions 1 and 4 are checked against
/// the brute force instead.
#[test]
fn kdtree_dimension_zero_refused_others_exact() {
    assert!(KdTree::new(&[0.0; 4], 2, 0).is_err());
    let mut rng = Rng(88172645463325252);
    for dim in [1usize, 4] {
        let n = 200;
        let pts: Vec<f64> = (0..n * dim).map(|_| rng.next() * 3.0).collect();
        let t = KdTree::new(&pts, n, dim).unwrap();
        for _ in 0..20 {
            let q: Vec<f64> = (0..dim).map(|_| rng.next() * 3.0).collect();
            for k in [1, 5, 33, n] {
                assert!(same(
                    &t.knn(&q, k).unwrap(),
                    &brute_knn(&pts, n, dim, &q, k)
                ));
            }
            for r in [0.1, 1.0, 4.0] {
                assert!(same(
                    &t.range(&q, r).unwrap(),
                    &brute_range(&pts, n, dim, &q, r)
                ));
            }
        }
    }
}

#[test]
fn kdtree_k_zero_and_negative_radius() {
    let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    let t = KdTree::new(&pts, 3, 2).unwrap();
    let q = [0.0, 0.0];
    assert!(t.knn(&q, 0).unwrap().is_empty());
    assert!(t.range(&q, -1.0).unwrap().is_empty());
    assert_eq!(t.range(&q, 0.0).unwrap().len(), 1);
}

#[test]
fn kdtree_k_clamps_to_n() {
    let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    let t = KdTree::new(&pts, 3, 2).unwrap();
    let q = [0.25, 0.25];
    assert!(same(
        &t.knn(&q, 100).unwrap(),
        &brute_knn(&pts, 3, 2, &q, 100)
    ));
    assert_eq!(t.knn(&q, 100).unwrap().len(), 3);
}

#[test]
fn kdtree_nonfinite_inputs_refused() {
    let good = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for off in [0usize, 3, 5] {
            let mut pts = good;
            pts[off] = bad;
            assert!(KdTree::new(&pts, 3, 2).is_err(), "{bad} at {off}");
        }
    }
    let t = KdTree::new(&good, 3, 2).unwrap();
    let q = [0.0, 0.0];
    let q_nan = [0.0, f64::NAN];
    let q_inf = [f64::INFINITY, 0.0];
    assert!(t.knn(&q_nan, 1).is_err());
    assert!(t.knn(&q_inf, 1).is_err());
    assert!(t.range(&q_nan, 1.0).is_err());
    assert!(t.range(&q, f64::NAN).is_err());
    assert!(t.range(&q, f64::INFINITY).is_err());
    assert!(t.range(&q, f64::NEG_INFINITY).is_err());
    let mut buf = Vec::new();
    assert!(t.knn_into(&q_nan, 1, &mut buf).is_err());
    assert!(t.range_into(&q, f64::INFINITY, &mut buf).is_err());
    // The same tree still serves valid queries afterwards.
    assert_eq!(t.knn(&q, 1).unwrap().len(), 1);
    assert_eq!(t.range(&q, 2.0).unwrap().len(), 3);
}

/// Equal coordinates ranked by index: these exact sequences hold for any
/// correct tree and fail if a tie-break changes.
#[test]
fn kdtree_build_tiebreak_determinism_pinned() {
    let pts = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0];
    let t = KdTree::new(&pts, 6, 2).unwrap();
    let q = [0.0, 0.0];
    let nn = t.knn(&q, 6).unwrap();
    let idx: Vec<usize> = nn.iter().map(|h| h.index).collect();
    let d2: Vec<f64> = nn.iter().map(|h| h.dist2).collect();
    assert_eq!(idx, [1, 3, 5, 0, 2, 4]);
    assert_eq!(d2, [0.0, 0.0, 0.0, 1.0, 1.0, 4.0]);
    let r: Vec<usize> = t.range(&q, 1.0).unwrap().iter().map(|h| h.index).collect();
    assert_eq!(r, [1, 3, 5, 0, 2]);
}

/// The far-side pruning must admit equality (`diff * diff <= worst`): a far
/// point at exactly the worst distance can win the tie on its index. The C++
/// adversary (three identical points) is one leaf of the Rust tree (leaves
/// hold up to 16 points), so it is checked as written and with 64 identical
/// points, where the split puts the smaller indices on the far side.
#[test]
fn kdtree_farside_equality_adversary() {
    for n in [3usize, 64] {
        let pts = vec![0.0; 2 * n];
        let t = KdTree::new(&pts, n, 2).unwrap();
        let nn = t.knn(&[1.0, 0.0], 1).unwrap();
        assert_eq!(nn.len(), 1);
        assert_eq!(nn[0].index, 0, "n {n}");
        assert_eq!(nn[0].dist2, 1.0);
    }
}

#[test]
fn kdtree_random_2d_matches_brute_force() {
    let mut rng = Rng(88172645463325252);
    let mut knn_buf = Vec::new();
    let mut range_buf = Vec::new();
    for n in [2usize, 3, 7, 33, 257, 1024] {
        let pts: Vec<f64> = (0..n * 2).map(|_| rng.next() * 10.0).collect();
        let t = KdTree::new(&pts, n, 2).unwrap();
        for _ in 0..20 {
            let q = [rng.next() * 10.0, rng.next() * 10.0];
            for k in [1, 2, 5, n / 2 + 1, n, n + 3] {
                t.knn_into(&q, k, &mut knn_buf).unwrap();
                assert!(same(&knn_buf, &brute_knn(&pts, n, 2, &q, k)));
            }
            for r in [0.1, 1.0, 5.0, 30.0] {
                t.range_into(&q, r, &mut range_buf).unwrap();
                assert!(same(&range_buf, &brute_range(&pts, n, 2, &q, r)));
            }
        }
    }
}

#[test]
fn kdtree_random_3d_matches_brute_force() {
    let mut rng = Rng(88172645463325252);
    for n in [2usize, 5, 64, 500, 2000] {
        let pts: Vec<f64> = (0..n * 3).map(|_| rng.next() * 10.0).collect();
        let t = KdTree::new(&pts, n, 3).unwrap();
        for _ in 0..20 {
            let q = [rng.next() * 10.0, rng.next() * 10.0, rng.next() * 10.0];
            for k in [1, 3, 17, n, n + 1] {
                assert!(same(&t.knn(&q, k).unwrap(), &brute_knn(&pts, n, 3, &q, k)));
            }
            for r in [0.25, 2.0, 12.0, 40.0] {
                assert!(same(
                    &t.range(&q, r).unwrap(),
                    &brute_range(&pts, n, 3, &q, r)
                ));
            }
        }
    }
}

#[test]
fn kdtree_self_query_includes_self_first() {
    let mut rng = Rng(88172645463325252);
    let n = 300;
    let pts: Vec<f64> = (0..n * 3).map(|_| rng.next()).collect();
    let t = KdTree::new(&pts, n, 3).unwrap();
    for i in 0..n {
        let q = &pts[i * 3..i * 3 + 3];
        let nn = t.knn(q, 11).unwrap();
        assert!(same(&nn, &brute_knn(&pts, n, 3, q, 11)));
        assert_eq!(nn[0].index, i);
        assert_eq!(nn[0].dist2, 0.0);
    }
}

#[test]
fn kdtree_duplicates_all_distinct_copies_returned() {
    let pts = [
        1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 9.0, 9.0, 9.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0,
    ];
    let q = [1.0, 1.0, 0.0];
    let t = KdTree::new(&pts, 6, 3).unwrap();
    let nn = t.knn(&q, 5).unwrap();
    assert_eq!(nn.len(), 5);
    for (i, h) in nn.iter().enumerate() {
        assert_eq!(h.dist2, 0.0);
        assert_eq!(h.index, if i < 2 { i } else { i + 1 });
    }
    assert!(same(&t.knn(&q, 6).unwrap(), &brute_knn(&pts, 6, 3, &q, 6)));
    assert_eq!(t.range(&q, 0.0).unwrap().len(), 5);
}

#[test]
fn kdtree_duplicate_heavy_random_vs_brute_force() {
    let mut rng = Rng(88172645463325252);
    for dim in [2usize, 3] {
        let sites: Vec<f64> = (0..8 * dim).map(|_| rng.next() * 5.0).collect();
        let n = 400;
        let mut pts = vec![0.0; n * dim];
        for i in 0..n {
            let site = (rng.u64() % 8) as usize;
            pts[i * dim..(i + 1) * dim].copy_from_slice(&sites[site * dim..(site + 1) * dim]);
        }
        let t = KdTree::new(&pts, n, dim).unwrap();
        for _ in 0..15 {
            let q: Vec<f64> = (0..dim).map(|_| rng.next() * 5.0).collect();
            for k in [1, 10, 60, n] {
                assert!(same(
                    &t.knn(&q, k).unwrap(),
                    &brute_knn(&pts, n, dim, &q, k)
                ));
            }
            assert!(same(
                &t.range(&q, 1.5).unwrap(),
                &brute_range(&pts, n, dim, &q, 1.5)
            ));
            assert!(same(
                &t.range(&q, 0.0).unwrap(),
                &brute_range(&pts, n, dim, &q, 0.0)
            ));
        }
    }
}

#[test]
fn kdtree_all_points_identical() {
    let n = 100;
    let pts = vec![7.5; n * 2];
    let q = [7.5, 7.5];
    let t = KdTree::new(&pts, n, 2).unwrap();
    let nn = t.knn(&q, 10).unwrap();
    assert_eq!(nn.len(), 10);
    for (i, h) in nn.iter().enumerate() {
        assert_eq!(h.index, i);
        assert_eq!(h.dist2, 0.0);
    }
    assert_eq!(t.range(&q, 0.0).unwrap().len(), n);
    assert!(t.range(&q, -1.0).unwrap().is_empty());
}

#[test]
fn kdtree_lattice_2d_vs_brute_force() {
    let side = 20usize;
    let n = side * side;
    let mut pts = vec![0.0; n * 2];
    for i in 0..side {
        for j in 0..side {
            pts[(i * side + j) * 2] = i as f64;
            pts[(i * side + j) * 2 + 1] = j as f64;
        }
    }
    let t = KdTree::new(&pts, n, 2).unwrap();
    let mut rng = Rng(88172645463325252);
    for qi in 0..20 {
        let q = [rng.next() * (side - 1) as f64, (qi % side) as f64];
        for k in [1usize, 4, 9, 25, 61] {
            assert!(same(&t.knn(&q, k).unwrap(), &brute_knn(&pts, n, 2, &q, k)));
        }
        for r in [1.0, 1.5, 2.0, 3.7] {
            assert!(same(
                &t.range(&q, r).unwrap(),
                &brute_range(&pts, n, 2, &q, r)
            ));
        }
    }
}

#[test]
fn kdtree_lattice_3d_vs_brute_force() {
    let side = 8usize;
    let n = side * side * side;
    let mut pts = vec![0.0; n * 3];
    for i in 0..side {
        for j in 0..side {
            for l in 0..side {
                let idx = (i * side + j) * side + l;
                pts[idx * 3] = i as f64;
                pts[idx * 3 + 1] = j as f64;
                pts[idx * 3 + 2] = l as f64;
            }
        }
    }
    let t = KdTree::new(&pts, n, 3).unwrap();
    let mut rng = Rng(88172645463325252);
    for qi in 0..15 {
        let q = [
            rng.next() * (side - 1) as f64,
            rng.next() * (side - 1) as f64,
            (qi % side) as f64,
        ];
        for k in [1usize, 7, 19, 33, 100] {
            assert!(same(&t.knn(&q, k).unwrap(), &brute_knn(&pts, n, 3, &q, k)));
        }
        for r in [1.0, 1.75, 2.0, 2.9] {
            assert!(same(
                &t.range(&q, r).unwrap(),
                &brute_range(&pts, n, 3, &q, r)
            ));
        }
    }
}

#[test]
fn kdtree_collinear_and_coplanar_clouds() {
    let mut rng = Rng(88172645463325252);
    let n = 150;
    let mut line = vec![0.0; n * 3];
    for i in 0..n {
        line[i * 3] = i as f64 * 0.5;
        line[i * 3 + 1] = 2.0;
        line[i * 3 + 2] = -1.0;
    }
    let tl = KdTree::new(&line, n, 3).unwrap();
    for _ in 0..10 {
        let q = [rng.next() * 40.0, 2.0, -1.0];
        assert!(same(
            &tl.knn(&q, 9).unwrap(),
            &brute_knn(&line, n, 3, &q, 9)
        ));
        assert!(same(
            &tl.range(&q, 3.0).unwrap(),
            &brute_range(&line, n, 3, &q, 3.0)
        ));
    }
    let mut plane = vec![0.0; n * 3];
    for i in 0..n {
        plane[i * 3] = rng.next() * 10.0;
        plane[i * 3 + 1] = rng.next() * 10.0;
    }
    let tp = KdTree::new(&plane, n, 3).unwrap();
    for _ in 0..10 {
        let q = [rng.next() * 10.0, rng.next() * 10.0, 0.0];
        assert!(same(
            &tp.knn(&q, 9).unwrap(),
            &brute_knn(&plane, n, 3, &q, 9)
        ));
        assert!(same(
            &tp.range(&q, 2.0).unwrap(),
            &brute_range(&plane, n, 3, &q, 2.0)
        ));
    }
}

fn mapped_back(mut hits: Vec<Neighbor>, order: &[usize]) -> Vec<Neighbor> {
    for h in &mut hits {
        h.index = order[h.index];
    }
    hits.sort_by(by_dist_then_index);
    hits
}

#[test]
fn kdtree_insertion_order_invariance_random() {
    let mut rng = Rng(88172645463325252);
    let n = 500;
    let base: Vec<f64> = (0..n * 3).map(|_| rng.next() * 7.0).collect();
    for _ in 0..5 {
        let order = shuffled_order(n, &mut rng);
        let mut shuffled = vec![0.0; n * 3];
        for i in 0..n {
            shuffled[i * 3..i * 3 + 3].copy_from_slice(&base[order[i] * 3..order[i] * 3 + 3]);
        }
        let ta = KdTree::new(&base, n, 3).unwrap();
        let tb = KdTree::new(&shuffled, n, 3).unwrap();
        for _ in 0..10 {
            let q = [rng.next() * 7.0, rng.next() * 7.0, rng.next() * 7.0];
            assert!(same(
                &ta.knn(&q, 13).unwrap(),
                &mapped_back(tb.knn(&q, 13).unwrap(), &order)
            ));
            assert!(same(
                &ta.range(&q, 2.5).unwrap(),
                &mapped_back(tb.range(&q, 2.5).unwrap(), &order)
            ));
        }
    }
}

#[test]
fn kdtree_insertion_order_invariance_lattice() {
    let side = 12usize;
    let n = side * side;
    let mut base = vec![0.0; n * 2];
    for i in 0..side {
        for j in 0..side {
            base[(i * side + j) * 2] = i as f64;
            base[(i * side + j) * 2 + 1] = j as f64;
        }
    }
    let mut rng = Rng(88172645463325252);
    for _ in 0..4 {
        let order = shuffled_order(n, &mut rng);
        let mut shuffled = vec![0.0; n * 2];
        for i in 0..n {
            shuffled[i * 2] = base[order[i] * 2];
            shuffled[i * 2 + 1] = base[order[i] * 2 + 1];
        }
        let ta = KdTree::new(&base, n, 2).unwrap();
        let tb = KdTree::new(&shuffled, n, 2).unwrap();
        for _ in 0..8 {
            let q = [
                rng.next() * (side - 1) as f64,
                rng.next() * (side - 1) as f64,
            ];
            assert!(same(
                &ta.knn(&q, 21).unwrap(),
                &mapped_back(tb.knn(&q, 21).unwrap(), &order)
            ));
        }
    }
}

#[test]
fn kdtree_repeat_queries_identical() {
    let mut rng = Rng(88172645463325252);
    let n = 200;
    let pts: Vec<f64> = (0..n * 2).map(|_| rng.next()).collect();
    let t1 = KdTree::new(&pts, n, 2).unwrap();
    let t2 = KdTree::new(&pts, n, 2).unwrap();
    let mut kb = Vec::new();
    let mut rb = Vec::new();
    for _ in 0..10 {
        let q = [rng.next(), rng.next()];
        let a = t1.knn(&q, 7).unwrap();
        assert!(same(&a, &t1.knn(&q, 7).unwrap()));
        assert!(same(&a, &t2.knn(&q, 7).unwrap()));
        t1.knn_into(&q, 7, &mut kb).unwrap();
        assert!(same(&a, &kb));
        let b = t1.range(&q, 0.4).unwrap();
        assert!(same(&b, &t1.range(&q, 0.4).unwrap()));
        t1.range_into(&q, 0.4, &mut rb).unwrap();
        assert!(same(&b, &rb));
    }
}

#[test]
fn kdtree_results_sorted_by_dist2_then_index() {
    let mut rng = Rng(88172645463325252);
    let n = 300;
    let pts: Vec<f64> = (0..n * 3).map(|_| (rng.next() * 4.0).floor()).collect();
    let t = KdTree::new(&pts, n, 3).unwrap();
    let ordered = |h: &[Neighbor]| {
        h.windows(2).all(|w| {
            w[0].dist2 < w[1].dist2 || (w[0].dist2 == w[1].dist2 && w[0].index < w[1].index)
        })
    };
    for _ in 0..10 {
        let q = [rng.next() * 4.0, rng.next() * 4.0, rng.next() * 4.0];
        assert!(ordered(&t.knn(&q, 40).unwrap()));
        assert!(ordered(&t.range(&q, 2.0).unwrap()));
    }
}

/// Results are the same whether the buffer was reserved, reused or fresh
/// (the C++ `KnnScratch::reserve` / `RangeScratch::reserve`).
#[test]
fn kdtree_reserved_buffers_preserve_results() {
    let mut rng = Rng(88172645463325252);
    let n = 100;
    let pts: Vec<f64> = (0..n * 2).map(|_| rng.next() * 5.0).collect();
    let t = KdTree::new(&pts, n, 2).unwrap();
    let q = [1.5, -0.5];
    let mut kb = Vec::with_capacity(16);
    let mut rb = Vec::with_capacity(n);
    t.knn_into(&q, 9, &mut kb).unwrap();
    assert!(same(&kb, &brute_knn(&pts, n, 2, &q, 9)));
    t.range_into(&q, 2.0, &mut rb).unwrap();
    assert!(same(&rb, &brute_range(&pts, n, 2, &q, 2.0)));
    t.knn_into(&q, 9, &mut kb).unwrap();
    assert!(same(&kb, &t.knn(&q, 9).unwrap()));
    t.range_into(&q, 2.0, &mut rb).unwrap();
    assert!(same(&rb, &t.range(&q, 2.0).unwrap()));
}

#[test]
fn kdtree_bulk_range_buffer_reuse() {
    let mut rng = Rng(88172645463325252);
    let n = 250;
    let pts: Vec<f64> = (0..n * 3).map(|_| rng.next() * 6.0).collect();
    let t = KdTree::new(&pts, n, 3).unwrap();
    let r = 1.3;
    let mut buf = Vec::new();
    let mut tree_pairs = Vec::new();
    for i in 0..n {
        t.range_into(&pts[i * 3..i * 3 + 3], r, &mut buf).unwrap();
        for h in &buf {
            assert!(h.dist2 <= r * r + 1e-12);
            if h.index > i {
                tree_pairs.push((i, h.index));
            }
        }
    }
    let mut brute_pairs = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            if dist2_flat(&pts, i, &pts[j * 3..j * 3 + 3], 3) <= r * r {
                brute_pairs.push((i, j));
            }
        }
    }
    tree_pairs.sort_unstable();
    assert_eq!(tree_pairs, brute_pairs);
}

// ---------------------------------------------------------------------------
// farthest-point sampling (archive/cpp:test/native/test_sampling.cpp)
// ---------------------------------------------------------------------------

fn d2(p: &[f64], dim: usize, a: usize, b: usize) -> f64 {
    let mut s = 0.0;
    for d in 0..dim {
        let t = p[a * dim + d] - p[b * dim + d];
        s += t * t;
    }
    s
}

#[test]
fn fps_line_picks_extremes_first() {
    let pts: Vec<f64> = (0..=5).flat_map(|i| [f64::from(i), 0.0, 0.0]).collect();
    // 0, then 5 (farthest), then the smaller index of the tie {2, 3}.
    assert_eq!(choose_n_farthest_points(&pts, 3, 3, 0).unwrap(), [0, 5, 2]);
}

#[test]
fn fps_landmark_count_clamped() {
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    assert_eq!(choose_n_farthest_points(&pts, 3, 10, 0).unwrap().len(), 2);
}

#[test]
fn fps_greedy_property_random() {
    let mut rng = Rng(314159265);
    let (n, dim) = (40usize, 3usize);
    let pts: Vec<f64> = (0..n * dim).map(|_| rng.next() * 3.0).collect();
    let lm = choose_n_farthest_points(&pts, dim, 12, 0).unwrap();
    assert_eq!(lm.len(), 12);
    for k in 1..lm.len() {
        let chosen_min = (0..k)
            .map(|j| d2(&pts, dim, lm[k] as usize, lm[j] as usize))
            .fold(1e300, f64::min);
        for p in 0..n {
            if lm[..k].contains(&(p as u32)) {
                continue;
            }
            let p_min = (0..k)
                .map(|j| d2(&pts, dim, p, lm[j] as usize))
                .fold(1e300, f64::min);
            assert!(p_min <= chosen_min + 1e-12);
        }
    }
}

#[test]
fn fps_deterministic() {
    let mut rng = Rng(314159265);
    let pts: Vec<f64> = (0..60).map(|_| rng.next()).collect();
    assert_eq!(
        choose_n_farthest_points(&pts, 3, 8, 0).unwrap(),
        choose_n_farthest_points(&pts, 3, 8, 0).unwrap()
    );
}

#[test]
fn nlt_sorted_and_complete() {
    let mut rng = Rng(314159265);
    let (n, dim) = (25usize, 3usize);
    let pts: Vec<f64> = (0..n * dim).map(|_| rng.next() * 2.0).collect();
    let landmarks = [3u32, 7, 11, 19];
    let table = nearest_landmark_table(&pts, dim, &landmarks).unwrap();
    assert_eq!(table.len(), n);
    for (w, row) in table.iter().enumerate() {
        assert_eq!(row.len(), landmarks.len());
        for k in 0..row.len() {
            assert!((row[k].0 as usize) < landmarks.len());
            let s = d2(&pts, dim, w, landmarks[row[k].0 as usize] as usize);
            assert_eq!(row[k].1.to_bits(), s.to_bits());
            if k > 0 {
                assert!(row[k - 1].1 <= row[k].1);
                // Ties by landmark id.
                if row[k - 1].1 == row[k].1 {
                    assert!(row[k - 1].0 < row[k].0);
                }
            }
        }
    }
}

/// The C++ also refused -1; Rust ids are `u32`, so only the id past the end.
#[test]
fn nlt_invalid_landmark_index_refused() {
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    assert!(nearest_landmark_table(&pts, 3, &[99]).is_err());
    assert!(nearest_landmark_table(&pts, 3, &[u32::MAX]).is_err());
    assert!(nearest_landmark_table(&pts, 3, &[2]).is_err());
}

/// The definition, naively: each landmark after the first is a point not
/// chosen yet whose distance to the chosen set is largest, the smallest such
/// index.
fn is_greedy_permutation(p: &[f64], dim: usize, start: usize, lm: &[u32], want: usize) -> bool {
    let n = p.len() / dim;
    if lm.len() != want || lm.is_empty() || lm[0] as usize != start {
        return false;
    }
    let mut chosen = vec![false; n];
    chosen[start] = true;
    for k in 1..lm.len() {
        let mut best = n;
        let mut best_d = -1.0;
        for i in 0..n {
            if chosen[i] {
                continue;
            }
            let mut m = d2(p, dim, i, start);
            for &l in &lm[1..k] {
                let t = d2(p, dim, i, l as usize);
                if t < m {
                    m = t;
                }
            }
            if best == n || m > best_d {
                best = i;
                best_d = m;
            }
        }
        if lm[k] as usize != best {
            return false;
        }
        chosen[best] = true;
    }
    true
}

#[test]
fn fps_is_the_greedy_permutation_with_smallest_index_ties() {
    let mut clouds: Vec<(Vec<f64>, usize)> = Vec::new();
    for dim in 1..=5usize {
        let mut rng = Rng(314159265);
        clouds.push(((0..40 * dim).map(|_| rng.next()).collect(), dim));
    }
    let mut g = Vec::new();
    for y in 0..6 {
        for x in 0..6 {
            g.extend_from_slice(&[f64::from(x), f64::from(y)]);
        }
    }
    clouds.push((g, 2));
    let mut g3 = Vec::new();
    for z in 0..3 {
        for y in 0..3 {
            for x in 0..3 {
                g3.extend_from_slice(&[f64::from(x), f64::from(y), f64::from(z)]);
            }
        }
    }
    clouds.push((g3, 3));
    let mut rng = Rng(314159265);
    let mut dup = Vec::new();
    for _ in 0..15 {
        let a = rng.next();
        let b = rng.next();
        dup.extend_from_slice(&[a, b, a, b]);
    }
    clouds.push((dup, 2));
    clouds.push((vec![1.5; 30], 3));
    let mut checked = 0;
    for (pts, dim) in &clouds {
        let n = pts.len() / dim;
        for want in [1, 2, 5, n / 2, n, n + 3] {
            for start in [0, n / 3, n - 1] {
                let lm = choose_n_farthest_points(pts, *dim, want, start).unwrap();
                assert!(
                    is_greedy_permutation(pts, *dim, start, &lm, want.min(n)),
                    "dim {dim} n {n} want {want} start {start}"
                );
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 9 * 6 * 3);
}

#[test]
fn fps_zero_landmarks_returns_empty() {
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    assert!(choose_n_farthest_points(&pts, 3, 0, 0).unwrap().is_empty());
}

// ---------------------------------------------------------------------------
// witness complex (archive/cpp:test/native/test_witness.cpp)
// ---------------------------------------------------------------------------

fn simplices(c: &WitnessComplex) -> Vec<(Vec<u32>, f64)> {
    let mut s = Vec::new();
    for (k, (rows, vals)) in c.vertices.iter().zip(&c.values).enumerate() {
        for (row, &v) in rows.chunks_exact(k + 1).zip(vals) {
            let mut row = row.to_vec();
            row.sort_unstable();
            s.push((row, v));
        }
    }
    s
}

/// The 20 inputs of the CGAL-backed build's fixture
/// (`fixtures/geometry_witness/witness_cgal.txt`): points, dimension,
/// landmarks, relaxation, dimension cap.
fn cgal_inputs() -> Vec<(Vec<f64>, usize, i32, f64, i32)> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/geometry_witness/witness_cgal.txt"
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut out = Vec::new();
    let mut lines = text.lines();
    let hex = |s: &str| f64::from_bits(u64::from_str_radix(s, 16).unwrap());
    while let Some(l) = lines.next() {
        if let Some(rest) = l.strip_prefix("case ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let pts: Vec<f64> = lines.next().unwrap().split(' ').skip(2).map(hex).collect();
            out.push((
                pts,
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                hex(f[3]),
                f[4].parse().unwrap(),
            ));
        }
    }
    assert_eq!(out.len(), 20);
    out
}

#[test]
fn witness_filtration_is_monotone_and_closed_under_faces() {
    for (pts, dim, l, a, md) in cgal_inputs() {
        let c = witness_complex(&pts, dim, l, a, md, usize::MAX).unwrap();
        let s = simplices(&c);
        let value: std::collections::HashMap<Vec<u32>, f64> = s.iter().cloned().collect();
        assert_eq!(value.len(), s.len(), "a simplex listed twice");
        for (v, x) in &s {
            if v.len() < 2 {
                continue;
            }
            for skip in 0..v.len() {
                let facet: Vec<u32> = v
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != skip)
                    .map(|(_, &u)| u)
                    .collect();
                let fv = value.get(&facet).expect("closed under faces");
                assert!(*fv <= *x + 1e-12, "facet above its coface");
            }
        }
    }
}

fn three_d_cloud(n: usize) -> Vec<f64> {
    let mut rng = Rng(271828183);
    (0..n).map(|_| rng.next() * 3.0).collect()
}

#[test]
fn witness_respects_max_simplex_dimension() {
    let pts = three_d_cloud(120);
    for d in 0..=4 {
        let c = witness_complex(&pts, 3, 10, 2.0, d, usize::MAX).unwrap();
        assert!(simplices(&c).iter().all(|(v, _)| v.len() <= d as usize + 1));
    }
}

#[test]
fn witness_vertex_ids_are_landmark_positions() {
    let pts = three_d_cloud(90);
    let c = witness_complex(&pts, 3, 7, 1.0, 2, usize::MAX).unwrap();
    assert!(simplices(&c).iter().all(|(v, _)| v.iter().all(|&x| x < 7)));
}

#[test]
fn witness_deterministic() {
    let pts = three_d_cloud(90);
    let a = witness_complex(&pts, 3, 8, 1.5, 3, usize::MAX).unwrap();
    let b = witness_complex(&pts, 3, 8, 1.5, 3, usize::MAX).unwrap();
    assert_eq!(a.vertices, b.vertices);
    let bits = |c: &WitnessComplex| -> Vec<Vec<u64>> {
        c.values
            .iter()
            .map(|v| v.iter().map(|x| x.to_bits()).collect())
            .collect()
    };
    assert_eq!(bits(&a), bits(&b));
}

#[test]
fn witness_alpha_zero_gives_zero_filtration() {
    let pts = three_d_cloud(90);
    let c = witness_complex(&pts, 3, 9, 0.0, 3, usize::MAX).unwrap();
    assert!(!c.is_empty());
    assert!(simplices(&c).iter().all(|(_, x)| *x == 0.0));
}

#[test]
fn witness_growing_alpha_grows_complex() {
    let pts = three_d_cloud(150);
    let mut prev = 0;
    for a2 in [0.0, 0.25, 1.0, 4.0, 16.0] {
        let n = witness_complex(&pts, 3, 10, a2, 3, usize::MAX)
            .unwrap()
            .len();
        assert!(n >= prev);
        prev = n;
    }
}

#[test]
fn witness_landmark_count_clamped_to_points() {
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
    let c = witness_complex(&pts, 3, 50, 4.0, 2, usize::MAX).unwrap();
    assert!(simplices(&c).iter().all(|(v, _)| v.iter().all(|&x| x <= 2)));
}

/// The C++ also refused a negative dimension; the Rust dimension is
/// `usize` (its callers refuse a negative one first), so 0 stands for both.
#[test]
fn witness_validation_rejects_bad_input() {
    let pts = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let w = |p: &[f64], dim: usize, l: i32, a: f64, md: i32| {
        witness_complex(p, dim, l, a, md, usize::MAX).is_err()
    };
    assert!(w(&pts, 0, 2, 1.0, 2));
    assert!(w(&[0.0, 0.0, 0.0, 1.0, 1.0], 3, 2, 1.0, 2));
    assert!(w(&pts, 3, 0, 1.0, 2));
    assert!(w(&pts, 3, 2, -1.0, 2));
    assert!(w(&pts, 3, 2, 1.0, -1));
    assert!(w(&[], 3, 2, 1.0, 2));
}

/// The C++ `weak_witness_complex_from_table` on an empty table gave an empty
/// complex; Rust has no table entry point and builds its rows from at least
/// one point. What remains of the property: a relaxation that allows
/// nothing (NaN) gives an empty complex, and no point is refused.
#[test]
fn witness_nothing_witnessed_gives_an_empty_complex() {
    let pts = three_d_cloud(30);
    assert!(witness_complex(&pts, 3, 4, f64::NAN, 2, usize::MAX)
        .unwrap()
        .is_empty());
    assert!(witness_complex(&[], 3, 4, 1.0, 2, usize::MAX).is_err());
}

#[test]
fn witness_single_landmark_yields_single_vertex() {
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let c = witness_complex(&pts, 3, 1, 4.0, 2, usize::MAX).unwrap();
    let s = simplices(&c);
    assert_eq!(s.len(), 1);
    assert_eq!(s[0].0, [0]);
    assert_eq!(s[0].1, 0.0);
}
