//! Gemini review re-record: diagnostic counts only; full native outputs compared
//! with d288ebf2 after zeroing only exact_sign_fallbacks and clamped_cells.
//! The checks of `archive/cpp:test/native/test_kfold.cpp` that the recorded
//! fixture `fixtures/kfold/cpp_builder.tsv` (`kfold_cpp_builder.rs`) does not
//! carry, moved onto the Rust builder so that they outlive the C++.
//!
//! `fixtures/kfold/cpp_native_extra.tsv` was written on 2026-10-16 by
//! `archive/cpp:test/native/record_kfold_native_extra.cpp` from the C++
//! builder (`archive/cpp:test/native/kfold_cover.hpp`, base commit 9bbbef70,
//! `-ffp-contract=off`) in `cpp_builder.tsv`'s format. It holds ten clouds as
//! IEEE bits (the equatorial tie cloud of
//! `kfold_exact_side_test_fires_inside_a_mosaic`, built with `std::cos` and
//! `std::sin` and therefore never regenerated here; the clouds of
//! `kfold_delaunay1_neighbour_pruning_is_incomplete`,
//! `kfold_weighted_delaunay_accepts_non_positive_weights` and
//! `kfold_k1_matches_the_alpha_complex`; the six clouds of
//! `archive/cpp:benchmarks/rust_kfold/bench.cpp`, which compared the
//! builders' outputs before timing them: uniform 200 and 1000 points at k =
//! 1..4, 3000 points at k = 2, 100 points at k = 8, a jittered FCC packing of
//! 256 points at k = 4, 40 near-spherical points through the exact fallback)
//! and the C++ builder's outcome on 25 builds of them. The tests here:
//!
//! * replay the 25 builds bit for bit (every mosaic label, simplex, value bit
//!   and diagnostic, through the digest of `kfold_cpp_builder.rs`). All 25
//!   were re-recorded deliberately on 2026-10-17 (report 33): the radii have
//!   the power sphere's accuracy contract since, so every value digest
//!   changed (the same simplex counts); the C++'s lines are kept as `#
//!   before` comments, and the same evidence as in `kfold_cpp_builder.rs`
//!   applies. One more re-record the same day (report 34, the triangulation
//!   takes its sites exactly): the 40 near-spherical points at k = 3, whose
//!   complex and values are unchanged (both the perturbed exact
//!   enumeration's) but whose level sweep now finds 43 redundant sites, not
//!   50 (`hidden_level_vertices`), the line before kept as one more
//!   `# before`;
//! * run the properties those C++ tests checked, on the same clouds, against
//!   the Rust builder, the Rust weighted alpha complex, the Rust regular
//!   triangulation and the Rust exact signs: k = 1 is the alpha complex
//!   (with the clamped cells above the bound), the tie cloud's exact zero
//!   reached inside the mosaic (R^2 = 1 on the tie, the level sweep equal to
//!   the brute force at k = 2, 3), the Delaunay-1 neighbour graph missing
//!   most top rhomboids from k = 2 on, the regular triangulation invariant
//!   under a uniform weight shift, and the exact side signs of the ties.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::kfold::{
    kfold_cover_complex_3d, kfold_cover_complex_3d_brute_force, kfold_cover_complex_3d_with_cap,
    KFoldCover,
};
use tda_core::triangulation::exact::{circumcentre_side_sign, dot_diff_sign};
use tda_core::triangulation::{regular_triangulation_3d, Options3};
use tda_core::Error;

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
    fn u64(&mut self, v: u64) {
        for b in v.to_le_bytes() {
            self.0 ^= u64::from(b);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
}

/// `tda_kfold_probe`'s layout (and `pack` of the recorder).
fn packed(c: &KFoldCover) -> Vec<f64> {
    let d = &c.diagnostics;
    let mut out = vec![d.num_mosaic_vertices as f64, d.k as f64];
    out.extend(c.mosaic_vertices.iter().map(|&x| f64::from(x)));
    out.push(c.values.len() as f64);
    out.extend(c.offsets.iter().map(|&x| f64::from(x)));
    out.extend(c.vertices.iter().map(|&x| f64::from(x)));
    out.extend_from_slice(&c.values);
    out.push(d.num_mosaic_vertices as f64);
    out.push(d.num_mosaic_cells as f64);
    out.extend(d.mosaic_cells_by_dim.iter().map(|&x| x as f64));
    for x in [
        d.num_octahedra,
        d.num_top_rhomboids,
        d.clamped_cells,
        d.exact_sign_fallbacks,
        d.interval_anomalies,
        d.hidden_level_vertices,
    ] {
        out.push(x as f64);
    }
    out.push(if d.used_exact_fallback { 1.0 } else { 0.0 });
    out.push(d.duplicate_simplices as f64);
    out.push(d.squared_radius_bound);
    out.push(d.num_points as f64);
    out
}

fn outcome(r: Result<KFoldCover, Error>) -> String {
    match r {
        Ok(c) => {
            let mut f = Fnv::new();
            for x in packed(&c) {
                f.u64(x.to_bits());
            }
            format!("ok\t{}\t{:016x}", c.len(), f.0)
        }
        Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
        Err(Error::InvalidInput(m)) => format!("refuse\tinvalid\t{m}"),
        Err(Error::TooLarge(m)) => format!("refuse\tlength\t{m}"),
    }
}

fn hex(s: &str) -> u64 {
    u64::from_str_radix(s, 16).unwrap_or_else(|e| panic!("{s}: {e}"))
}

struct Build {
    cloud: usize,
    k: i32,
    cutoff: f64,
    cap: i32,
    brute: bool,
    fallback_cap: usize,
    label: String,
    want: String,
}

struct Fixture {
    clouds: HashMap<usize, Vec<f64>>,
    builds: Vec<Build>,
}

fn fixture() -> Fixture {
    let path = format!(
        "{}/tests/fixtures/kfold/cpp_native_extra.tsv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut fx = Fixture {
        clouds: HashMap::new(),
        builds: Vec::new(),
    };
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.splitn(10, '\t').collect();
        match f[0] {
            "cloud" => {
                let n: usize = f[2].parse().unwrap();
                let coords: Vec<f64> = f[3]
                    .split(' ')
                    .filter(|s| !s.is_empty())
                    .map(|s| f64::from_bits(hex(s)))
                    .collect();
                assert_eq!(coords.len(), n, "{line}");
                fx.clouds.insert(f[1].parse().unwrap(), coords);
            }
            "build" => fx.builds.push(Build {
                cloud: f[1].parse().unwrap(),
                k: f[2].parse().unwrap(),
                cutoff: f64::from_bits(hex(f[3])),
                cap: f[4].parse().unwrap(),
                brute: f[5] == "1",
                fallback_cap: f[6].parse().unwrap(),
                label: f[7].to_string(),
                want: f[8..].join("\t"),
            }),
            other => panic!("unexpected record {other}"),
        }
    }
    fx
}

/// The cloud the builds labelled `prefix/...` use.
fn cloud(fx: &Fixture, prefix: &str) -> Vec<f64> {
    let b = fx
        .builds
        .iter()
        .find(|b| b.label.starts_with(prefix))
        .unwrap_or_else(|| panic!("no build {prefix}"));
    fx.clouds[&b.cloud].clone()
}

fn simplices(c: &KFoldCover) -> Vec<(&[i32], f64)> {
    (0..c.len())
        .map(|s| {
            (
                &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize],
                c.values[s],
            )
        })
        .collect()
}

/// A mosaic vertex's k-subset.
fn label(c: &KFoldCover, v: i32) -> Vec<i32> {
    let k = c.diagnostics.k;
    c.mosaic_vertices[v as usize * k..(v as usize + 1) * k].to_vec()
}

/// archive/cpp:test/native/test_kfold.cpp's `labelled`: each simplex as its
/// sorted list of k-subsets, the smallest value when two simplices have one
/// label set.
fn labelled(c: &KFoldCover) -> BTreeMap<Vec<Vec<i32>>, f64> {
    let mut out: BTreeMap<Vec<Vec<i32>>, f64> = BTreeMap::new();
    for (s, v) in simplices(c) {
        let mut key: Vec<Vec<i32>> = s.iter().map(|&x| label(c, x)).collect();
        key.sort();
        out.entry(key).and_modify(|w| *w = w.min(v)).or_insert(v);
    }
    out
}

/// archive/cpp:test/native/test_kfold.cpp's `compare` with an infinite
/// cutoff: (only in a, only in b, worst relative difference).
fn compare(
    a: &BTreeMap<Vec<Vec<i32>>, f64>,
    b: &BTreeMap<Vec<Vec<i32>>, f64>,
) -> (usize, usize, f64) {
    let (mut only_a, mut only_b, mut worst) = (0, 0, 0.0f64);
    for (key, &va) in a {
        if va.is_nan() {
            continue;
        }
        match b.get(key) {
            Some(&vb) if vb <= f64::INFINITY => {
                let scale = va.abs().max(vb.abs()).max(1e-12);
                let rel = (va - vb).abs() / scale;
                if rel > worst {
                    worst = rel;
                }
            }
            _ => only_a += 1,
        }
    }
    for (key, &vb) in b {
        if vb <= f64::INFINITY && !a.get(key).is_some_and(|&va| va <= f64::INFINITY) {
            only_b += 1;
        }
    }
    (only_a, only_b, worst)
}

/// At k = 1, each simplex as its sorted point ids.
fn by_points(c: &KFoldCover) -> BTreeMap<Vec<i32>, f64> {
    assert_eq!(c.diagnostics.k, 1);
    simplices(c)
        .into_iter()
        .map(|(s, v)| {
            let mut key: Vec<i32> = s.iter().map(|&x| label(c, x)[0]).collect();
            key.sort();
            (key, v)
        })
        .collect()
}

/// The Rust weighted alpha complex of `coords` with zero weights, each
/// simplex as its sorted point ids.
fn alpha(coords: &[f64]) -> BTreeMap<Vec<i32>, f64> {
    let xyzw: Vec<f64> = coords
        .chunks_exact(3)
        .flat_map(|p| [p[0], p[1], p[2], 0.0])
        .collect();
    let f = weighted_alpha_filtration(&xyzw).unwrap();
    let mut out = BTreeMap::new();
    for d in 0..4 {
        for (ids, &v) in f.simplices[d].chunks_exact(d + 1).zip(&f.values[d]) {
            let mut key: Vec<i32> = ids.iter().map(|&x| x as i32).collect();
            key.sort();
            out.insert(key, v);
        }
    }
    out
}

#[test]
fn the_rust_builder_returns_what_the_cpp_builder_returned_on_the_extra_inputs() {
    let fx = fixture();
    let mut differ = Vec::new();
    for b in &fx.builds {
        let coords = &fx.clouds[&b.cloud];
        let got = outcome(if b.brute {
            kfold_cover_complex_3d_brute_force(coords, b.k, b.cutoff, b.cap)
        } else {
            kfold_cover_complex_3d_with_cap(coords, b.k, b.cutoff, b.cap, b.fallback_cap)
        });
        if got != b.want {
            differ.push(format!(
                "{} (k = {}): C++ {} / Rust {got}",
                b.label, b.k, b.want
            ));
        }
    }
    assert!(differ.is_empty(), "{differ:#?}");
    let text = std::fs::read_to_string(format!(
        "{}/tests/fixtures/kfold/cpp_native_extra.tsv",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    assert_eq!(
        text.lines()
            .filter(|l| l.starts_with("# before build\t"))
            .count(),
        62 // before Gemini review: 56; report 39: 32; report 36: 26
    );
    assert_eq!(fx.clouds.len(), 10);
    assert_eq!(fx.builds.len(), 25);
    assert!(fx.builds.iter().all(|b| b.want.starts_with("ok\t")));
}

/// archive/cpp:test/native/test_kfold.cpp
/// `kfold_k1_matches_the_alpha_complex`: the order-1 mosaic with R_1 is the
/// alpha filtration; the clamped (+inf) cells are cells the alpha complex
/// values above the bound.
#[test]
fn at_k_1_the_cover_is_the_alpha_complex_above_the_historical_bound() {
    let fx = fixture();
    let pts = cloud(&fx, "alpha/");
    let kf = kfold_cover_complex_3d(&pts, 1, f64::INFINITY, 3).unwrap();
    let kf_map = by_points(&kf);
    let alpha_map = alpha(&pts);
    assert_eq!(kf_map.len(), alpha_map.len());
    let mut worst = 0.0f64;
    for (key, &va) in &alpha_map {
        let vk = *kf_map.get(key).unwrap_or_else(|| panic!("{key:?} missing"));
        if vk.is_finite() {
            let scale = va.abs().max(vk.abs()).max(1e-12);
            worst = worst.max((va - vk).abs() / scale);
        }
    }
    assert!(worst < 1e-9, "worst relative difference {worst}");
    let d = &kf.diagnostics;
    assert_eq!(
        (
            d.interval_anomalies,
            d.duplicate_simplices,
            d.hidden_level_vertices
        ),
        (0, 0, 0)
    );
    let clamped: Vec<f64> = kf_map
        .iter()
        .filter(|(_, v)| !v.is_finite())
        .map(|(key, _)| alpha_map[key])
        .collect();
    assert!(clamped.is_empty(), "finite alpha radii must be retained");
    assert!(kf.values.iter().any(|&v| v > d.squared_radius_bound));
    assert_eq!(clamped.len(), d.clamped_cells);
    assert!(
        clamped.iter().all(|&va| va > d.squared_radius_bound),
        "a clamped cell has an alpha value below the bound {}: {clamped:?}",
        d.squared_radius_bound
    );
}

/// archive/cpp:test/native/test_kfold.cpp
/// `kfold_exact_side_test_fires_inside_a_mosaic`.
#[test]
fn the_tie_cloud_reaches_the_exact_side_test_inside_the_mosaic() {
    let fx = fixture();
    let pts = cloud(&fx, "tie/");
    assert_eq!(pts.len(), 3 * 28);
    let k1 = kfold_cover_complex_3d(&pts, 1, f64::INFINITY, 3).unwrap();
    assert!(k1.diagnostics.exact_sign_fallbacks > 0);
    assert_eq!(k1.diagnostics.interval_anomalies, 0);
    assert_eq!(k1.diagnostics.hidden_level_vertices, 0);
    // The tie: the circumsphere of the equator and of the equator with the
    // pole is the unit sphere, so both carry R^2 = 1.
    let map = by_points(&k1);
    let tet = map[&vec![0, 1, 2, 3]];
    let face = map[&vec![1, 2, 3]];
    assert!((tet - 1.0).abs() < 1e-12, "tet R^2 = {tet}");
    assert!((face - 1.0).abs() < 1e-12, "face R^2 = {face}");
    // Oracle 1: at k = 1 the stream is still the alpha complex.
    let alpha_map = alpha(&pts);
    assert_eq!(alpha_map.len(), map.len());
    let mut worst = 0.0f64;
    for (key, &va) in &alpha_map {
        let vk = *map.get(key).unwrap_or_else(|| panic!("{key:?} missing"));
        if vk.is_finite() {
            let scale = va.abs().max(vk.abs()).max(1e-12);
            worst = worst.max((va - vk).abs() / scale);
        }
    }
    assert!(worst < 1e-9, "worst relative difference {worst}");
    // Oracle 2: the exhaustive enumeration agrees cell for cell at k = 2, 3.
    for k in [2, 3] {
        let a = kfold_cover_complex_3d(&pts, k, f64::INFINITY, 3).unwrap();
        let b = kfold_cover_complex_3d_brute_force(&pts, k, f64::INFINITY, 3).unwrap();
        assert!(a.diagnostics.exact_sign_fallbacks > 0, "k = {k}");
        assert_eq!(a.diagnostics.interval_anomalies, 0, "k = {k}");
        assert_eq!(a.mosaic_vertices, b.mosaic_vertices, "k = {k}");
        let (only_a, only_b, worst) = compare(&labelled(&a), &labelled(&b));
        assert_eq!((only_a, only_b), (0, 0), "k = {k}");
        assert!(worst < 1e-9, "k = {k}: {worst}");
    }
}

/// archive/cpp:test/native/test_kfold.cpp
/// `kfold_delaunay1_neighbour_pruning_is_incomplete`: a regression guard
/// against enumerating candidate 4-rhomboids from the order-1 Delaunay
/// neighbour graph, exact at k = 1 and badly incomplete from k = 2 on
/// (measured on the C++: 100% / 35% / 16% / 9%). The top rhomboids are read
/// off the brute force's 3-cells (A_on = union minus intersection of the
/// cell's k-subsets) and, at k = 4, the Delaunay tetrahedra (A_in empty);
/// their number must be the builder's count.
#[test]
fn the_delaunay_1_neighbour_graph_misses_most_top_rhomboids_from_k_2() {
    let fx = fixture();
    let pts = cloud(&fx, "pruning/");
    let n = pts.len() / 3;
    let xyzw: Vec<f64> = pts
        .chunks_exact(3)
        .flat_map(|p| [p[0], p[1], p[2], 0.0])
        .collect();
    let rt = regular_triangulation_3d(
        &xyzw,
        Options3 {
            require_non_negative_weights: true,
            deterministic_order: false,
        },
    )
    .unwrap();
    let mut neighbours = vec![BTreeSet::new(); n];
    for t in &rt.tets {
        for &a in t {
            for &b in t {
                if a != b {
                    neighbours[a as usize].insert(b as i32);
                }
            }
        }
    }
    let mut coverage = [0.0f64; 5];
    for k in 1..=4i32 {
        let c = kfold_cover_complex_3d_brute_force(&pts, k, f64::INFINITY, 3).unwrap();
        let mut tops: BTreeSet<Vec<i32>> = BTreeSet::new();
        for (s, _) in simplices(&c).into_iter().filter(|(s, _)| s.len() == 4) {
            let labels: Vec<Vec<i32>> = s.iter().map(|&x| label(&c, x)).collect();
            let union: BTreeSet<i32> = labels.iter().flatten().copied().collect();
            let on: Vec<i32> = union
                .into_iter()
                .filter(|p| !labels.iter().all(|l| l.contains(p)))
                .collect();
            assert_eq!(on.len(), 4, "k = {k}: {labels:?}");
            tops.insert(on);
        }
        // At k = 4 the rhomboids with an empty A_in slice to a single
        // vertex (A_on itself): the empty-sphere quadruples, the Delaunay
        // tetrahedra. (At k < 4 there are none.)
        if k == 4 {
            for t in &rt.tets {
                let mut on: Vec<i32> = t.iter().map(|&x| x as i32).collect();
                on.sort();
                tops.insert(on);
            }
        }
        assert!(!tops.is_empty());
        assert_eq!(tops.len(), c.diagnostics.num_top_rhomboids, "k = {k}");
        let reachable = tops
            .iter()
            .filter(|on| {
                (0..4).all(|a| (a + 1..4).all(|b| neighbours[on[a] as usize].contains(&on[b])))
            })
            .count();
        coverage[k as usize] = reachable as f64 / tops.len() as f64;
    }
    assert_eq!(coverage[1], 1.0, "{coverage:?}");
    assert!(coverage[2] < 0.5, "{coverage:?}");
    assert!(coverage[3] < 0.3, "{coverage:?}");
    assert!(coverage[4] < 0.2, "{coverage:?}");
}

/// archive/cpp:test/native/test_kfold.cpp
/// `kfold_weighted_delaunay_accepts_non_positive_weights`: the regular
/// triangulation is invariant under a uniform weight shift, so the
/// non-positive weights of EO'20 Algorithm 1 triangulate as the shifted
/// positive ones; the guarded path still refuses them.
#[test]
fn the_regular_triangulation_is_invariant_under_a_uniform_weight_shift() {
    let fx = fixture();
    let pts = cloud(&fx, "shift/");
    let (mut positive, mut shifted) = (Vec::new(), Vec::new());
    for (i, p) in pts.chunks_exact(3).enumerate() {
        let w = 0.05 * (i % 7) as f64;
        positive.extend_from_slice(&[p[0], p[1], p[2], w]);
        shifted.extend_from_slice(&[p[0], p[1], p[2], w - 1.0]);
    }
    let guarded = Options3 {
        require_non_negative_weights: true,
        deterministic_order: false,
    };
    let real_weights = Options3 {
        require_non_negative_weights: false,
        deterministic_order: true,
    };
    let sorted = |tets: Vec<[u32; 4]>| {
        let mut t: Vec<[u32; 4]> = tets
            .into_iter()
            .map(|mut x| {
                x.sort();
                x
            })
            .collect();
        t.sort();
        t
    };
    let a = regular_triangulation_3d(&positive, guarded).unwrap();
    let b = regular_triangulation_3d(&shifted, real_weights).unwrap();
    assert!(!a.tets.is_empty());
    assert_eq!(sorted(a.tets), sorted(b.tets));
    assert_eq!(
        regular_triangulation_3d(&shifted, guarded),
        Err(Error::InvalidInput(
            "regular_triangulation_3d: weights must be non-negative".into()
        ))
    );
}

/// archive/cpp:test/native/test_kfold.cpp
/// `kfold_exact_sign_fallbacks_agree_and_resolve_ties`, parts 2 and 3 (part
/// 1, the double side test against the exact one, is
/// `kfold::tests::side_tests_agree_with_their_exact_signs_outside_the_guard`).
#[test]
fn the_exact_side_signs_of_the_ties() {
    // The north pole and three points of the unit circle: the circumcentre
    // (the origin) lies on the plane of the three, an exact zero.
    let (a, b, c, d) = (
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    );
    assert_eq!(circumcentre_side_sign(&a, &b, &c, &d), 0);
    // A right angle, an acute one and an obtuse one for |A_on| = 3.
    let (o, x, y, far) = (
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [5.0, 0.0, 0.0],
    );
    assert_eq!(dot_diff_sign(&o, &x, &y), 0);
    assert_eq!(dot_diff_sign(&x, &o, &y), 1);
    assert_eq!(dot_diff_sign(&x, &o, &far), -1);
}

/// Prints the 25 build lines with the Rust's outcome now (for the deliberate
/// re-record of 2026-10-17).
#[test]
#[ignore = "re-record helper: prints the build lines"]
fn print_build_lines() {
    let fx = fixture();
    for b in &fx.builds {
        let coords = &fx.clouds[&b.cloud];
        let got = outcome(if b.brute {
            kfold_cover_complex_3d_brute_force(coords, b.k, b.cutoff, b.cap)
        } else {
            kfold_cover_complex_3d_with_cap(coords, b.k, b.cutoff, b.cap, b.fallback_cap)
        });
        println!(
            "build\t{}\t{}\t{:016x}\t{}\t{}\t{}\t{}\t{got}",
            b.cloud,
            b.k,
            b.cutoff.to_bits(),
            b.cap,
            u8::from(b.brute),
            b.fallback_cap,
            b.label
        );
    }
}
