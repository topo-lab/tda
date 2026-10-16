//! Unit tests of the volume-optimal cycles: the hand-made cases of the C++
//! tests (archive/cpp:test/native/test_volume_optimal.cpp), every refusal and
//! its precedence, the orders the module documents, and properties over
//! random tie-heavy triangulations. The port is held to the C++ bit for bit
//! by the API oracles (test/volume_optimal_oracle.test.mjs,
//! test/witness_voc.test.mjs), fixtures recorded from the C++ (its native
//! differential, archive/cpp:benchmarks/rust_voc/differential.cpp, is on
//! archive/cpp).

use super::*;

/// A complex built from (vertices, value) rows.
#[derive(Clone, Debug, Default)]
struct Owned {
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    values: Vec<f64>,
}

impl Owned {
    fn new(rows: &[(&[i32], f64)]) -> Self {
        let mut c = Owned {
            offsets: vec![0],
            ..Default::default()
        };
        for (v, f) in rows {
            c.add(v, *f);
        }
        c
    }
    fn add(&mut self, v: &[i32], f: f64) {
        self.vertices.extend_from_slice(v);
        self.offsets.push(self.vertices.len() as u32);
        self.values.push(f);
    }
    fn view(&self) -> Simplices<'_> {
        Simplices::new(&self.vertices, &self.offsets, &self.values).unwrap()
    }
    fn rows(&self) -> Vec<(Vec<i32>, f64)> {
        (0..self.values.len())
            .map(|i| {
                (
                    self.vertices[self.offsets[i] as usize..self.offsets[i + 1] as usize].to_vec(),
                    self.values[i],
                )
            })
            .collect()
    }
    fn from_rows(rows: &[(Vec<i32>, f64)]) -> Self {
        let mut c = Owned {
            offsets: vec![0],
            ..Default::default()
        };
        for (v, f) in rows {
            c.add(v, *f);
        }
        c
    }
}

/// splitmix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn shuffled(c: &Owned, rng: &mut Rng, reverse: bool) -> Owned {
    let mut rows = c.rows();
    for i in (1..rows.len()).rev() {
        rows.swap(i, rng.below(i as u64 + 1) as usize);
    }
    if reverse {
        for r in &mut rows {
            r.0.reverse();
        }
    }
    Owned::from_rows(&rows)
}

/// k x k squares split on a diagonal, edge values 1 + j/8 and triangle
/// values at least 2 + j/8 (as the C++ test's grid_triangulation).
fn grid(k: i32, rng: &mut Rng) -> Owned {
    use std::collections::BTreeMap;
    let id = |x: i32, y: i32| y * (k + 1) + x;
    let mut value: BTreeMap<Vec<i32>, f64> = BTreeMap::new();
    for v in 0..(k + 1) * (k + 1) {
        value.insert(vec![v], 0.0);
    }
    let mut tris = Vec::new();
    for y in 0..k {
        for x in 0..k {
            tris.push(vec![id(x, y), id(x + 1, y), id(x + 1, y + 1)]);
            tris.push(vec![id(x, y), id(x, y + 1), id(x + 1, y + 1)]);
        }
    }
    for t in &mut tris {
        t.sort_unstable();
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let e = vec![t[i], t[j]];
            value
                .entry(e)
                .or_insert_with(|| 1.0 + rng.below(8) as f64 / 8.0);
        }
    }
    for t in &tris {
        let m = [[t[0], t[1]], [t[0], t[2]], [t[1], t[2]]]
            .iter()
            .map(|e| value[&e.to_vec()])
            .fold(f64::MIN, f64::max);
        value.insert(t.clone(), m.max(2.0 + rng.below(8) as f64 / 8.0));
    }
    let rows: Vec<(Vec<i32>, f64)> = value.into_iter().collect();
    Owned::from_rows(&rows)
}

fn triangle() -> Owned {
    Owned::new(&[
        (&[0], 0.0),
        (&[1], 0.0),
        (&[2], 0.0),
        (&[0, 1], 1.0),
        (&[1, 2], 1.0),
        (&[0, 2], 2.0),
        (&[0, 1, 2], 3.0),
    ])
}

/// One triangle cavity per (birth, death), on fresh vertices.
fn cavities(pairs: &[(f64, f64)]) -> Owned {
    let mut c = Owned {
        offsets: vec![0],
        ..Default::default()
    };
    for (k, &(birth, death)) in pairs.iter().enumerate() {
        let (a, b, d) = (3 * k as i32, 3 * k as i32 + 1, 3 * k as i32 + 2);
        let low = birth.min(-1.0);
        for v in [a, b, d] {
            c.add(&[v], low);
        }
        c.add(&[a, b], low);
        c.add(&[b, d], low);
        c.add(&[a, d], birth);
        c.add(&[a, b, d], death);
    }
    c
}

fn message(r: Result<Cycles, Error>) -> String {
    match r {
        Ok(_) => String::new(),
        Err(Error::InvalidInput(m)) => m,
        Err(e) => panic!("unexpected error {e:?}"),
    }
}

fn rows_of(c: &Cycles, r: usize, width: usize, offsets: &[u32], vertices: &[i32]) -> Vec<Vec<i32>> {
    let _ = c;
    (offsets[r] as usize..offsets[r + 1] as usize)
        .map(|s| vertices[s * width..(s + 1) * width].to_vec())
        .collect()
}

fn volume(c: &Cycles, r: usize) -> Vec<Vec<i32>> {
    rows_of(
        c,
        r,
        c.ambient_dim as usize + 1,
        &c.volume_offsets,
        &c.volume_vertices,
    )
}

fn boundary(c: &Cycles, r: usize) -> Vec<Vec<i32>> {
    rows_of(
        c,
        r,
        c.ambient_dim as usize,
        &c.boundary_offsets,
        &c.boundary_vertices,
    )
}

fn cycle(c: &Cycles, r: usize) -> Vec<i32> {
    c.cycle_vertices[c.cycle_vertex_offsets[r] as usize..c.cycle_vertex_offsets[r + 1] as usize]
        .to_vec()
}

#[test]
fn triangle_cavity_has_one_cycle() {
    let t = triangle();
    let all = volume_optimal_cycles(t.view(), 2, 0.0).unwrap();
    assert_eq!((all.dimension, all.len()), (1, 1));
    assert_eq!((all.birth[0], all.death[0], all.found[0]), (2.0, 3.0, 1));
    assert_eq!(volume(&all, 0), vec![vec![0, 1, 2]]);
    assert_eq!(boundary(&all, 0), vec![vec![0, 1], vec![0, 2], vec![1, 2]]);
    assert_eq!(cycle(&all, 0), vec![0, 1, 2]);
    let one = volume_optimal_cycle(t.view(), 2, 2.0, 3.0, DEFAULT_TIME_TOL).unwrap();
    assert_eq!(one, all);
}

#[test]
fn square_of_two_triangles() {
    let c = Owned::new(&[
        (&[0], 0.0),
        (&[1], 0.0),
        (&[2], 0.0),
        (&[3], 0.0),
        (&[0, 1], 1.0),
        (&[1, 2], 1.0),
        (&[2, 3], 1.0),
        (&[0, 3], 1.0),
        (&[0, 2], 1.5),
        (&[0, 1, 2], 2.0),
        (&[0, 2, 3], 3.0),
    ]);
    let all = volume_optimal_cycles(c.view(), 2, 0.0).unwrap();
    assert_eq!(all.birth, vec![1.0, 1.5]);
    assert_eq!(all.death, vec![3.0, 2.0]);
    // The square, born at 1 and dying at 3: its volume is both triangles,
    // the later one first (depth-first from the dead cell).
    assert_eq!(volume(&all, 0), vec![vec![0, 2, 3], vec![0, 1, 2]]);
    assert_eq!(cycle(&all, 0), vec![0, 1, 2, 3]);
    assert_eq!(boundary(&all, 0).len(), 4);
    assert_eq!(volume(&all, 1), vec![vec![0, 1, 2]]);
    // above the shorter pair's persistence 0.5: only the square
    let long = volume_optimal_cycles(c.view(), 2, 0.5).unwrap();
    assert_eq!(
        (long.birth.clone(), long.death.clone()),
        (vec![1.0], vec![3.0])
    );
    assert_eq!(volume(&long, 0), volume(&all, 0));
}

#[test]
fn degenerate_inputs_give_nothing() {
    let empty = Owned::new(&[]);
    assert!(volume_optimal_cycles(empty.view(), 2, 0.0)
        .unwrap()
        .is_empty());
    let one = volume_optimal_cycle(empty.view(), 2, 0.0, 1.0, DEFAULT_TIME_TOL).unwrap();
    assert_eq!(
        (one.len(), one.found[0], one.birth[0], one.death[0]),
        (1, 0, 0.0, 1.0)
    );
    let vertices = Owned::new(&[(&[0], 0.0), (&[1], 1.0)]);
    assert!(volume_optimal_cycles(vertices.view(), 2, 0.0)
        .unwrap()
        .is_empty());
    // a triangle in R^3 has no 3-cells
    assert!(volume_optimal_cycles(triangle().view(), 3, 0.0)
        .unwrap()
        .is_empty());
    // but an edge in R^1 is a 0-pair: a vertex born at 0 dies at 1
    let edge = Owned::new(&[(&[0], 0.0), (&[1], 0.0), (&[0, 1], 1.0)]);
    let one = volume_optimal_cycles(edge.view(), 1, 0.0).unwrap();
    assert_eq!(
        (one.dimension, one.birth.clone(), one.death.clone()),
        (0, vec![0.0], vec![1.0])
    );
}

#[test]
fn path_in_dimension_zero() {
    // H_0 of a path, ambient dimension 1: each edge merges two components.
    let c = Owned::new(&[
        (&[0], 0.5),
        (&[1], 0.0),
        (&[2], 0.25),
        (&[0, 1], 1.0),
        (&[1, 2], 2.0),
    ]);
    let all = volume_optimal_cycles(c.view(), 1, 0.0).unwrap();
    assert_eq!(all.dimension, 0);
    assert_eq!(all.birth, vec![0.25, 0.5]);
    assert_eq!(all.death, vec![2.0, 1.0]);
    // the boundary of an edge is its two vertices
    assert_eq!(volume(&all, 0), vec![vec![1, 2]]);
    assert_eq!(cycle(&all, 0), vec![1, 2]);
    assert_eq!(cycle(&all, 1), vec![0, 1]);
}

#[test]
fn csr_shape_is_checked_first() {
    let shape =
        "flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length";
    for (v, o, f) in [
        (&[0, 1][..], &[0, 1][..], &[0.0, 0.0][..]),
        (&[0, 1, 2], &[0, 1, 2], &[0.0, 0.0]),
        (&[0, 1], &[1, 2], &[0.0]),
        (&[], &[], &[]),
    ] {
        assert_eq!(
            message(Simplices::new(v, o, f).map(|_| Cycles::default())),
            shape
        );
    }
    assert_eq!(
        message(
            Simplices::new(&[0, 1], &[0, 2, 1, 2], &[0.0, 0.0, 0.0]).map(|_| Cycles::default())
        ),
        "flat simplices: offsets must be non-decreasing"
    );
}

#[test]
fn refusals_keep_the_cpp_messages_and_precedence() {
    let p = "volume_optimal_cycle: ";
    let closed = format!("{p}input must be face-closed with nondecreasing filtration");
    let manifold = format!(
        "{p}(n-1)-face incident to more than two n-simplices; complex is not a manifold triangulation of a domain in R^n"
    );
    let three: Vec<(&[i32], f64)> = vec![
        (&[0], 0.0),
        (&[1], 0.0),
        (&[2], 0.0),
        (&[3], 0.0),
        (&[4], 0.0),
        (&[0, 1], 1.0),
        (&[0, 2], 1.0),
        (&[1, 2], 1.0),
        (&[0, 3], 1.0),
        (&[1, 3], 1.0),
        (&[0, 4], 1.0),
        (&[1, 4], 1.0),
        (&[0, 1, 2], 2.0),
        (&[0, 1, 3], 2.0),
        (&[0, 1, 4], 2.0),
    ];
    let missing_and_three: Vec<(&[i32], f64)> = three
        .iter()
        .copied()
        .filter(|(v, _)| *v != [1, 4])
        .collect();
    let nan = f64::NAN;
    let cases: Vec<(Owned, i32, String)> = vec![
        (Owned::new(&[(&[0, 1, 2], 1.0)]), 2, closed.clone()),
        (
            Owned::new(&[(&[0], 2.0), (&[1], 0.0), (&[0, 1], 1.0)]),
            1,
            closed.clone(),
        ),
        (
            Owned::new(&[(&[0], 0.0), (&[1], 0.0), (&[0, 1], 1.0), (&[0, 0], 1.0)]),
            2,
            format!("{p}simplex has duplicate vertices"),
        ),
        (
            triangle(),
            1,
            format!("{p}simplex dimension exceeds ambient_dim"),
        ),
        (
            Owned::new(&[(&[0], 0.0), (&[1], 0.0), (&[0, 1], 1.0), (&[], 1.0)]),
            2,
            format!("{p}empty simplex is not allowed"),
        ),
        (
            Owned::new(&[(&[0], 0.0), (&[1], nan), (&[0, 1], 1.0)]),
            2,
            format!("{p}filtration values must be finite"),
        ),
        (
            Owned::new(&[(&[0], 0.0), (&[1], 0.0), (&[0, 1], f64::INFINITY)]),
            2,
            format!("{p}filtration values must be finite"),
        ),
        (Owned::new(&three), 2, manifold),
        (
            Owned::new(&[(&[0], 0.0)]),
            0,
            format!("{p}ambient_dim must be >= 1"),
        ),
        (
            Owned::new(&[(&[], nan), (&[0], 0.0)]),
            1,
            format!("{p}empty simplex is not allowed"),
        ),
        (
            Owned::new(&[(&[0], nan), (&[1, 1], 0.0)]),
            1,
            format!("{p}filtration values must be finite"),
        ),
        (
            Owned::new(&[(&[0, 1, 2], 1.0), (&[0, 1], 1.0)]),
            1,
            format!("{p}simplex dimension exceeds ambient_dim"),
        ),
        (Owned::new(&missing_and_three), 2, closed),
    ];
    for (c, ambient, want) in &cases {
        assert_eq!(
            &message(volume_optimal_cycles(c.view(), *ambient, 0.0)),
            want
        );
        // the target is checked before the complex
        assert_eq!(
            &message(volume_optimal_cycle(
                c.view(),
                *ambient,
                0.0,
                1.0,
                DEFAULT_TIME_TOL
            )),
            want
        );
        assert_eq!(
            message(volume_optimal_cycle(
                c.view(),
                *ambient,
                3.0,
                2.0,
                DEFAULT_TIME_TOL
            )),
            format!("{p}death must be >= birth")
        );
    }
    let t = triangle();
    let finite = format!(
        "{p}target birth/death must be finite (infinite-death pairs have no volume-optimal cycle)"
    );
    for (b, d) in [(2.0, f64::INFINITY), (nan, 3.0), (f64::NEG_INFINITY, 3.0)] {
        assert_eq!(
            message(volume_optimal_cycle(t.view(), 2, b, d, DEFAULT_TIME_TOL)),
            finite
        );
    }
}

#[test]
fn a_duplicate_keeps_its_first_copy_and_sign() {
    let base: Vec<(&[i32], f64)> = vec![
        (&[0], 0.0),
        (&[1], 0.0),
        (&[2], 0.0),
        (&[0, 1], 0.0),
        (&[0, 2], 0.0),
    ];
    let mut minus_first = base.clone();
    minus_first.extend([(&[1, 2][..], -0.0), (&[1, 2], 0.0), (&[0, 1, 2], 1.0)]);
    let mut plus_first = base;
    plus_first.extend([(&[2, 1][..], 0.0), (&[1, 2], -0.0), (&[0, 1, 2], 1.0)]);
    let a = volume_optimal_cycles(Owned::new(&minus_first).view(), 2, 0.0).unwrap();
    let b = volume_optimal_cycles(Owned::new(&plus_first).view(), 2, 0.0).unwrap();
    assert_eq!(a.birth[0].to_bits(), (-0.0f64).to_bits());
    assert_eq!(b.birth[0].to_bits(), 0.0f64.to_bits());
    // a duplicate at a later value is ignored
    let mut t = triangle();
    t.add(&[0, 2], 2.5);
    t.add(&[2, 1, 0], 3.0);
    assert_eq!(
        volume_optimal_cycles(t.view(), 2, 0.0).unwrap(),
        volume_optimal_cycles(triangle().view(), 2, 0.0).unwrap()
    );
}

#[test]
fn single_pair_tolerance_and_ties() {
    let c = cavities(&[(0.0, 1.0)]);
    let found = |b: f64, d: f64| {
        volume_optimal_cycle(c.view(), 2, b, d, DEFAULT_TIME_TOL)
            .unwrap()
            .found[0]
    };
    assert_eq!(found(1e-9, 1.0), 1);
    assert_eq!(found(f64::from_bits(1e-9f64.to_bits() + 1), 1.0), 0);
    assert_eq!(found(0.0, 1.0 + 2f64.powi(-30)), 1);
    // 1 + 1e-9 rounds to 1.00000000100000008 (more than 1e-9 away)
    assert_eq!(found(0.0, 1.0 + 1e-9), 0);
    // not found: the target is echoed
    let miss = volume_optimal_cycle(c.view(), 2, 5.0, 6.0, DEFAULT_TIME_TOL).unwrap();
    assert_eq!(
        (
            miss.birth[0],
            miss.death[0],
            miss.found[0],
            miss.volume_offsets.clone()
        ),
        (5.0, 6.0, 0, vec![0, 0])
    );
    // the longest match wins, the first in result order on equal persistence
    let e = 2f64.powi(-31);
    let c = cavities(&[(0.5 + e, 1.5 + e), (0.5, 1.5), (0.5, 1.5 - e)]);
    let one = volume_optimal_cycle(c.view(), 2, 0.5, 1.5, DEFAULT_TIME_TOL).unwrap();
    assert_eq!((one.birth[0], one.death[0]), (0.5, 1.5));
    assert_eq!(volume(&one, 0), vec![vec![3, 4, 5]]);
}

#[test]
fn equal_pairs_keep_merge_tree_order() {
    let pairs: Vec<(f64, f64)> = (0..80)
        .map(|c| (if c % 5 == 4 { 1.5 } else { 2.0 }, 3.0))
        .collect();
    let c = cavities(&pairs);
    let all = volume_optimal_cycles(c.view(), 2, 0.0).unwrap();
    let mut want: Vec<i32> = (0..80).rev().filter(|c| c % 5 == 4).collect();
    want.extend((0..80).rev().filter(|c| c % 5 != 4));
    let got: Vec<i32> = (0..all.len()).map(|r| volume(&all, r)[0][0] / 3).collect();
    assert_eq!(got, want);
    let one = volume_optimal_cycle(c.view(), 2, 2.0, 3.0, DEFAULT_TIME_TOL).unwrap();
    assert_eq!(volume(&one, 0)[0][0] / 3, 78);
}

/// The Z/2 boundary of a set of n-simplices, faces sorted.
fn z2_boundary(cells: &[Vec<i32>]) -> Vec<Vec<i32>> {
    use std::collections::BTreeMap;
    let mut parity: BTreeMap<Vec<i32>, u32> = BTreeMap::new();
    for c in cells {
        for omit in 0..c.len() {
            let f: Vec<i32> = c
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != omit)
                .map(|(_, &x)| x)
                .collect();
            *parity.entry(f).or_default() ^= 1;
        }
    }
    parity
        .into_iter()
        .filter(|&(_, p)| p == 1)
        .map(|(f, _)| f)
        .collect()
}

#[test]
fn properties_on_random_tie_heavy_triangulations() {
    let mut rng = Rng(20261015);
    let mut checked = 0usize;
    for round in 0..300 {
        let k = 2 + (round % 12);
        let c = grid(k, &mut rng);
        let all = volume_optimal_cycles(c.view(), 2, 0.0).unwrap();
        // invariant under simplex order and vertex order
        let s = shuffled(&c, &mut rng, round % 2 == 0);
        assert_eq!(
            volume_optimal_cycles(s.view(), 2, 0.0).unwrap(),
            all,
            "round {round}"
        );
        for r in 0..all.len() {
            assert!(all.death[r] > all.birth[r]);
            assert_eq!(all.found[r], 1);
            // sorted by (birth, death)
            if r > 0 {
                assert!((all.birth[r - 1], all.death[r - 1]) <= (all.birth[r], all.death[r]));
            }
            // the cycle is the boundary of the volume, its vertices those of the boundary
            let b = boundary(&all, r);
            assert_eq!(b, z2_boundary(&volume(&all, r)));
            let mut vs: Vec<i32> = b.concat();
            vs.sort_unstable();
            vs.dedup();
            assert_eq!(cycle(&all, r), vs);
            checked += 1;
        }
        // minPersistence keeps exactly the longer results, in order
        for cut in [0.125, 0.5, 1.0] {
            let long = volume_optimal_cycles(c.view(), 2, cut).unwrap();
            let keep: Vec<usize> = (0..all.len())
                .filter(|&r| all.death[r] - all.birth[r] > cut)
                .collect();
            assert_eq!(long.len(), keep.len());
            for (i, &r) in keep.iter().enumerate() {
                assert_eq!((long.birth[i], long.death[i]), (all.birth[r], all.death[r]));
                assert_eq!(volume(&long, i), volume(&all, r));
                assert_eq!(boundary(&long, i), boundary(&all, r));
                assert_eq!(cycle(&long, i), cycle(&all, r));
            }
        }
        // a single pair is the first result with that pair
        for r in (0..all.len()).step_by(7) {
            let one =
                volume_optimal_cycle(c.view(), 2, all.birth[r], all.death[r], DEFAULT_TIME_TOL)
                    .unwrap();
            let first = (0..all.len())
                .find(|&q| all.birth[q] == all.birth[r] && all.death[q] == all.death[r])
                .unwrap();
            assert_eq!(
                (one.birth[0], one.death[0]),
                (all.birth[first], all.death[first])
            );
            assert_eq!(volume(&one, 0), volume(&all, first));
        }
    }
    assert!(checked > 10_000, "{checked}");
}
