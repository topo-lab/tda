//! Gemini review re-record: diagnostic counts only; full native outputs compared
//! with d288ebf2 after zeroing only exact_sign_fallbacks and clamped_cells.
//! The Rust k-fold cover builder against what the C++ builder it replaced
//! returned, without the C++.
//!
//! `fixtures/kfold/cpp_builder.tsv` was written by
//! `archive/cpp:test/native/record_kfold_fixture.cpp` from the C++ builder
//! (`archive/cpp:test/native/kfold_cover.hpp`, then the oracle of the native
//! differential `archive/cpp:test/native/test_rust_kfold.cpp`). It holds the
//! inputs (as IEEE bits) and, per build, either the refusal's class and text
//! or the number of simplices and an FNV-1a 64 digest of the whole result in
//! the layout of the native probe (`tda_kfold_probe`,
//! `archive/cpp:rust/tda-core-c/src/kfold.rs`): mosaic labels, offsets,
//! vertex ids, every value's bits (-0 included) and the diagnostics.
//!
//! The inputs are the differential's corpora (general position, scaled and
//! offset clouds, large k, cutoffs and dimension caps, lattices, jittered
//! lattices, near-spheres with the fallback cap at 128 and 10, the brute
//! force, the refusals: k bounds, empty, ragged, flat, slabs around the rank
//! tolerance, rank ties, NaN, infinities, 1e300, coincident pairs), the
//! inputs of `archive/cpp:test/native/test_kfold.cpp` (the rhomboidtiling
//! fixture's clouds, the Explorer's bundled sphere, FCC/HCP at n = 512) and
//! clouds whose exact fallback meets in-sphere signs outside the exactly
//! computed range (finding K1 of report 17). One deliberate difference from
//! the C++ (which two copies a refusal names when a position repeats three or
//! more times) is not in the corpus; `test/kfold.test.mjs` pins it. Fifteen
//! builds differ on purpose since 2026-10-16 (`DELIBERATE`: two exactly
//! degenerate clouds at k = 2 and thirteen far from unit scale); the
//! recording keeps the C++'s outcome.
//!
//! Re-recorded 2026-10-16 from the C++ builder of main `16a43eb0`, after #50
//! added its range check (`exact::check_exact_range`, after the centring) and
//! the scaled orientation: of the 1,381 earlier builds, 759 `k1/` rows and
//! the 10 `diff/non-finite or huge` rows changed (all to the range refusal),
//! the other 612 are unchanged; 17 `range/` builds were added (the cloud of
//! finding K1b, the finest-bit bound, a coordinate near the largest double,
//! near-spheres scaled by 2^±300..900).
//!
//! **Deliberate re-record (2026-10-17, report 33).** The radii of the
//! k-fold cover are the power sphere's, which since then has an accuracy
//! contract (within 2^-44 of the exact squared radius, relatively; before,
//! the Gram elimination of the C++, off by up to 2.9e-10 relatively on these
//! clouds) and takes the input points rather than the centred, rounded ones.
//! [`RERECORDED`] build lines changed only in their value bits (the same
//! simplex counts; the digest hashes every value) and were re-recorded from
//! the Rust, each after the C++'s line kept as a `# before` comment. The
//! evidence: `tests/kfold_exact_reference.rs` (every value of its lattice
//! builds within the contract of the definition's exact radii; its survey,
//! 40 seeds: 162,498 values, all the nearest double) and
//! `tests/filtration_accuracy.rs` (the power sphere itself).
//!
//! **Deliberate re-record (2026-10-17, report 34).** The regular
//! triangulations under the level sweep take their sites exactly (exact
//! lifted heights, no rounded centring). 37 build lines changed (each
//! after the line before kept as one more `# before`), all on degenerate
//! clouds (the tie lattice, the zero-beyond-depth cloud, jittered grids and
//! FCC, lattice subsets, near-spheres), and the refusal text of the
//! deliberate build (49, 2). Measured per part of the outcome (complex,
//! values, diagnostics) against the outcomes of d95f2220: 16 changed only in
//! the diagnostics (`hidden_level_vertices`, `used_exact_fallback`), 12
//! refusals only in their text (the same class: exactly cospherical input),
//! and 9 in the complex: at k = 2 and 3 the jittered FCC cloud 43, and at
//! k = 1 the near-sphere 71 (two fallback caps), are now the perturbed
//! exact enumeration's mosaic (`kfold_cover_complex_3d_brute_force`), which
//! they were not; at k = 1 the lattice subsets 29, 46, 47, 64 and 65 are
//! other triangulations of their degenerate cells (the exact reference
//! `tests/kfold_exact_reference.rs` passes on its lattices; its survey of 40
//! seeds answers 597 builds, all the definition's mosaic with every value
//! the nearest double, where d95f2220 answered 562 and refused 35 more).
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::collections::HashMap;

use tda_core::kfold::{
    kfold_cover_complex_3d_brute_force, kfold_cover_complex_3d_with_cap, KFoldCover,
};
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

/// Builds where the Rust differs from the recorded C++ on purpose, as
/// `(cloud, k, Rust outcome)`; the recording is kept as it is.
///
/// Since 2026-10-16 the level sweep checks, for k >= 2, that each
/// first-generation cell is a rhomboid and that no two neighbouring cells
/// below level k lie on one sphere (exact signs), and lets the exact
/// enumeration decide otherwise (`kfold/sweep.rs`, `not_a_rhomboid`,
/// `cospherical_neighbours`). On these two clouds the C++ (and the Rust before
/// that change) returned complexes with Euler characteristic 3 and 11; the
/// order-2 mosaic subdivides a convex polytope and has Euler characteristic 1
/// (`tests/kfold_exact_reference.rs`). Now the jittered FCC cloud is answered
/// by the exact enumeration (Euler characteristic 1) and the lattice subset,
/// which has five exactly cospherical points at depth 0, is refused.
///
/// Also since 2026-10-16 the builder works on the centred cloud times a power of
/// two that brings its largest magnitude into [1, 2) and scales the values
/// back (`kfold/mod.rs`, `prepare_points`; `tests/kfold_scales.rs`). The C++
/// (and the Rust before) squared unscaled coordinates. On these clouds, far
/// from unit scale, that made a difference:
/// * `diff/scaled` (1e-150 or 1e153) and the near-spheres times 2^400 and
///   2^-300: the same simplices and, but for cloud 12, the same values; only
///   `exact_sign_fallbacks` differs (the C++'s double guard underflowed or
///   overflowed and sent 540 to 10,052 side tests to the exact path; now 0, as
///   at unit scale). Cloud 12 (1e153, k = 3): the C++'s power spheres overflowed
///   and 47 more cells came out `+inf`, though their squared radii, 7.0e306 to
///   9.6e306, lie below the documented bound `4 diam^2` (about 1.6e307); now
///   they are finite, the unit-scale values times the scale squared.
/// * The near-spheres times 2^900 and 2^-900 were refused as rank 1 and rank 0
///   (squares overflowed or underflowed); now they give the 1,235 and 2,859
///   simplices of the same cloud at the other scales.
///
/// Since 2026-10-17 (report 33) the radii are the power sphere's within its
/// accuracy contract, so the Rust outcomes of ten of these entries changed
/// in their value bits (the old ones follow `before:`); the near-spheres at
/// 2^±900 and the two degenerate clouds did not.
/// The build lines re-recorded on 2026-10-17 (the `# before build` lines):
/// 413 for report 33, 37 for report 34.
// Report 36: exact translations and subset lifts. Every changed line
// retains its previous outcome; exact enumeration and rational mosaic
// evidence is recorded in research report 36.
const RERECORDED: usize = 1048;

const DELIBERATE: &[(usize, i32, &str)] = &[
    // before (report 36): ok\t3397\tdb282c925ee2d04f
    // before (report 39): ok\t3397\t8fc121abe1422d47
    (45, 2, "ok\t3397\t66ee603f153c8e43"), // before: 64aa99d343df2b2e
    // Since report 34 the level-2 triangulation finds a redundant site
    // first; before: "the order-1 cell {} + {23,24,35,39} and its neighbour
    // are exactly cospherical: point 34 lies on the sphere through points
    // {23,24,35,39}" (the same refusal class, the same sentence after it).
    (
        49,
        2,
        // before report 36: 1 redundant site, first {23,34}.
        "refuse\tinvalid\tkfold_cover_complex_3d: degenerate input: 3 of 227 order-2 sites are \
         redundant in the lifted weighted Delaunay (first: {2,41}). The input contains exactly \
         cospherical points (an exact zero in-sphere sign), so the order-2 mosaic is not unique; \
         perturb the points (the flagship lattice inputs are jittered for exactly this reason)",
    ),
    // before (report 36): ok\t961\ted65be3b86a4663c
    // before (report 39): ok\t961\t83213c671f6b36af
    (8, 1, "ok\t961\tdc29afe818fe8f07"), // diff/scaled; before: d4a189214aa2a04a
    // before (report 36): ok\t15457\t1fdc867eb2545000
    // before (report 39): ok\t15457\td023d126fced591b
    // before Gemini review: ok\t15457\t9ef5359e6585cf53
    (12, 3, "ok\t15457\t9e564364262cb71f"), // diff/scaled; before: 1782b6a625d03b79
    // before (report 36): ok\t763\tad1ae48b67257733
    // before (report 39): ok\t763\t579006a81374d7a1
    (17, 1, "ok\t763\t0ad90028350c4f89"), // diff/scaled; before: 4a8857682aaab0b0
    // before (report 36): ok\t12063\t5b3ffaa05a614f5f
    // before (report 39): ok\t12063\t0009810ea08ed9ee
    (21, 3, "ok\t12063\tad1ee85cefd0a7aa"), // diff/scaled; before: d60f3724dcfb791c
    // before (report 36): ok\t20705\t75ae339534df6414
    // before (report 39): ok\t20705\t5f4e8dda036f48bd
    (21, 4, "ok\t20705\t3770e8f17c0adbd6"), // diff/scaled; before: d95fd5a38d5e0228
    // before (report 36): ok\t1235\t144310bde6edb891
    (436, 2, "ok\t1233\ta2e7adc97d18d338"), // near-sphere times 2^400; before: 89f0e4ce7ba68d44
    // before (report 36): ok\t2859\t7634c63bd7edf3a2
    (436, 3, "ok\t2927\t318b4ea93cce885c"), // near-sphere times 2^400; before: 4914a2839e118d31
    // before (report 36): ok\t1235\tf3de5673a48d3cd5
    // before Gemini review: ok\t1233\t2d9aa5504ae51e42
    (437, 2, "ok\t1233\t5a1f2d7100e78f17"), // range/near-sphere times 2^900
    // before (report 36): ok\t2859\t4e9c8a1b02f59bf5
    // before Gemini review: ok\t2927\t7a5f05b28491693b
    (437, 3, "ok\t2927\t80ff4f2e9658e595"), // range/near-sphere times 2^900
    // before (report 36): ok\t1235\t3418e0e12d9b2c3d
    (438, 2, "ok\t1233\tbf8fb8dc13d90984"), // near-sphere times 2^-300; before: 1a770eb276840e4c
    // before (report 36): ok\t2859\t32493b87c526f583
    (438, 3, "ok\t2927\tb807bd09cf8aa1a1"), // near-sphere times 2^-300; before: 032892af0b815760
    // before (report 36): ok\t1235\t984bc87113f94ef1
    (439, 2, "ok\t1233\t7f3a3eb1fefe3e4e"), // range/near-sphere times 2^-900
    // before (report 36): ok\t2859\t85eb76b46890b855
    (439, 3, "ok\t2927\teaf930c1dfc5bc07"), // range/near-sphere times 2^-900
];

fn hex(s: &str) -> u64 {
    u64::from_str_radix(s, 16).unwrap_or_else(|e| panic!("{s}: {e}"))
}

#[test]
fn the_rust_builder_returns_what_the_cpp_builder_returned() {
    let path = format!(
        "{}/tests/fixtures/kfold/cpp_builder.tsv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut clouds: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut by_label: Vec<(String, usize, usize)> = Vec::new();
    let mut differ = Vec::new();
    let (mut builds, mut refusals, mut deliberate) = (0usize, 0usize, 0usize);
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.splitn(10, '\t').collect();
        match f[0] {
            "cloud" => {
                let n: usize = f[2].parse().unwrap();
                let coords: Vec<f64> = f
                    .get(3)
                    .map_or("", |s| s)
                    .split(' ')
                    .filter(|s| !s.is_empty())
                    .map(|s| f64::from_bits(hex(s)))
                    .collect();
                assert_eq!(coords.len(), n, "{line}");
                clouds.insert(f[1].parse().unwrap(), coords);
            }
            "build" => {
                let coords = &clouds[&f[1].parse::<usize>().unwrap()];
                let k: i32 = f[2].parse().unwrap();
                let cutoff = f64::from_bits(hex(f[3]));
                let cap: i32 = f[4].parse().unwrap();
                let brute = f[5] == "1";
                let fallback_cap: usize = f[6].parse().unwrap();
                let label = f[7];
                let cloud: usize = f[1].parse().unwrap();
                let recorded = f[8..].join("\t");
                let want = match DELIBERATE.iter().find(|d| d.0 == cloud && d.1 == k) {
                    Some(d) => {
                        assert_ne!(
                            recorded, d.2,
                            "cloud {cloud}, k = {k} is no longer a difference"
                        );
                        deliberate += 1;
                        d.2.to_string()
                    }
                    None => recorded.clone(),
                };
                let got = outcome(if brute {
                    kfold_cover_complex_3d_brute_force(coords, k, cutoff, cap)
                } else {
                    kfold_cover_complex_3d_with_cap(coords, k, cutoff, cap, fallback_cap)
                });
                builds += 1;
                refusals += recorded.starts_with("refuse") as usize;
                let same = got == want;
                match by_label.iter_mut().find(|(l, _, _)| l == label) {
                    Some(e) => {
                        e.1 += 1;
                        e.2 += !same as usize;
                    }
                    None => by_label.push((label.to_string(), 1, !same as usize)),
                }
                if !same {
                    differ.push(format!(
                        "{label} (cloud {}, k = {k}): C++ {want} / Rust {got}",
                        f[1]
                    ));
                }
            }
            other => panic!("unexpected record {other}"),
        }
    }
    let summary: Vec<String> = by_label
        .iter()
        .filter(|(_, _, d)| *d > 0)
        .map(|(l, n, d)| format!("{l}: {d} of {n}"))
        .collect();
    assert!(
        differ.is_empty(),
        "{} of {builds} builds differ ({}); first: {:#?}",
        differ.len(),
        summary.join(", "),
        &differ[..differ.len().min(5)]
    );
    // The corpus is the one recorded (and covers what it says it covers).
    assert_eq!(builds, 1398);
    assert_eq!(refusals, 891); // before: 898
    assert_eq!(deliberate, DELIBERATE.len());
    assert_eq!(
        text.lines()
            .filter(|l| l.starts_with("# before build\t"))
            .count(),
        RERECORDED
    );
}

/// Prints every `build` line with the Rust's outcome now (for the deliberate
/// re-record of 2026-10-17), and the `DELIBERATE` builds as `deliberate`
/// lines.
#[test]
#[ignore = "re-record helper: prints the build lines"]
fn print_build_lines() {
    let path = format!(
        "{}/tests/fixtures/kfold/cpp_builder.tsv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap();
    let mut clouds: HashMap<usize, Vec<f64>> = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.splitn(10, '\t').collect();
        match f[0] {
            "cloud" => {
                let coords: Vec<f64> = f
                    .get(3)
                    .map_or("", |s| s)
                    .split(' ')
                    .filter(|s| !s.is_empty())
                    .map(|s| f64::from_bits(hex(s)))
                    .collect();
                clouds.insert(f[1].parse().unwrap(), coords);
            }
            "build" => {
                let coords = &clouds[&f[1].parse::<usize>().unwrap()];
                let k: i32 = f[2].parse().unwrap();
                let cutoff = f64::from_bits(hex(f[3]));
                let cap: i32 = f[4].parse().unwrap();
                let fallback_cap: usize = f[6].parse().unwrap();
                let got = outcome(if f[5] == "1" {
                    kfold_cover_complex_3d_brute_force(coords, k, cutoff, cap)
                } else {
                    kfold_cover_complex_3d_with_cap(coords, k, cutoff, cap, fallback_cap)
                });
                let cloud: usize = f[1].parse().unwrap();
                let tag = if DELIBERATE.iter().any(|d| d.0 == cloud && d.1 == k) {
                    "deliberate"
                } else {
                    "build"
                };
                println!("{tag}\t{}\t{got}", f[..8].join("\t"));
            }
            _ => {}
        }
    }
}
