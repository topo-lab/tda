//! order-k Delaunay mosaic checks against `fixtures/kfold/recorded_builder.tsv`. The fixture
//! holds inputs as IEEE bits and, per build, either the refusal's class and
//! text or the number of simplices and an FNV-1a 64 digest of the whole
//! result: mosaic labels, offsets, vertex ids, every value's bits (-0 included)
//! and the diagnostics.
//!
//! The inputs are the differential's corpora (general position, scaled and
//! offset clouds, large k, cutoffs and dimension caps, lattices, jittered
//! lattices, near-spheres with the fallback cap at 128 and 10, the brute
//! force, the refusals: k bounds, empty, ragged, flat, slabs around the rank
//! tolerance, rank ties, NaN, infinities, 1e300, coincident pairs), the
//! rhomboidtiling fixture's clouds, the Explorer's bundled sphere, FCC/HCP
//! at n = 512, and clouds whose exact fallback meets in-sphere signs outside
//! the exactly computed range. `DELIBERATE` lists outcomes expected to differ
//! from the recordings. `# before` comments retain earlier outcomes.
//!
//! Radii are checked against `tests/kfold_exact_reference.rs` and
//! `tests/filtration_accuracy.rs` (the power sphere itself).

use std::collections::HashMap;

use topolab_tda::kfold::{
    order_k_delaunay_mosaic_3d_brute_force, order_k_delaunay_mosaic_3d_with_cap,
    OrderKDelaunayMosaic,
};
use topolab_tda::Error;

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
fn packed(c: &OrderKDelaunayMosaic) -> Vec<f64> {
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
        d.cells_with_nonfinite_squared_radius,
        d.exact_sign_fallbacks,
        d.incomplete_rhomboid_intervals,
        d.hidden_level_vertices,
    ] {
        out.push(x as f64);
    }
    out.push(if d.used_exact_fallback { 1.0 } else { 0.0 });
    out.push(d.duplicate_simplices as f64);
    out.push(d.squared_radius_reference);
    out.push(d.num_points as f64);
    out
}

fn outcome(r: Result<OrderKDelaunayMosaic, Error>) -> String {
    match r {
        Ok(c) => {
            let mut f = Fnv::new();
            for x in packed(&c) {
                f.u64(x.to_bits());
            }
            format!("ok\t{}\t{:016x}", c.len(), f.0)
        }
        Err(Error::InvalidInput(m)) => format!("refuse\tinvalid\t{m}"),
        Err(Error::TooLarge(m)) => format!("refuse\tlength\t{m}"),
        Err(e) => unreachable!("an error this test does not know: {e:?}"),
    }
}

/// Builds expected to differ from the recordings, as
/// `(cloud, k, Rust outcome)`.
///
/// For k >= 2, the level sweep checks that each first-generation cell is a
/// rhomboid and that no two neighbouring cells below level k lie on one sphere
/// (exact signs), and lets the exact enumeration decide otherwise
/// (`kfold/sweep.rs`, `not_a_rhomboid`, `cospherical_neighbours`).
/// The order-2 mosaic subdivides a convex polytope and has Euler
/// characteristic 1 (`tests/kfold_exact_reference.rs`). The jittered FCC cloud
/// is answered by the exact enumeration (Euler characteristic 1); the lattice
/// subset with five exactly cospherical points at depth 0 is refused.
///
/// The builder works on the centred cloud times a power of two that brings
/// its largest magnitude into [1, 2) and scales the values back (`kfold/mod.rs`,
/// `prepare_points`; `tests/kfold_scales.rs`). The radii are the power
/// sphere's within its accuracy contract.
const RERECORDED: usize = 1048;

const DELIBERATE: &[(usize, i32, &str)] = &[
    (45, 2, "ok\t3397\t66ee603f153c8e43"), // before: 64aa99d343df2b2e
    // The level-2 triangulation finds a redundant site first.
    (
        49,
        2,
        "refuse\tinvalid\torder_k_delaunay_mosaic_3d: degenerate input: 3 of 227 order-2 sites are \
         redundant in the lifted weighted Delaunay (first: {2,41}). The input contains exactly \
         cospherical points (an exact zero in-sphere sign), so the order-2 mosaic is not unique; \
         perturb the points",
    ),
    (8, 1, "ok\t961\tdc29afe818fe8f07"), // diff/scaled; before: d4a189214aa2a04a
    (12, 3, "ok\t15457\t9e564364262cb71f"), // diff/scaled; before: 1782b6a625d03b79
    (17, 1, "ok\t763\t0ad90028350c4f89"), // diff/scaled; before: 4a8857682aaab0b0
    (21, 3, "ok\t12063\tad1ee85cefd0a7aa"), // diff/scaled; before: d60f3724dcfb791c
    (21, 4, "ok\t20705\t3770e8f17c0adbd6"), // diff/scaled; before: d95fd5a38d5e0228
    (436, 2, "ok\t1233\ta2e7adc97d18d338"), // near-sphere times 2^400; before: 89f0e4ce7ba68d44
    (436, 3, "ok\t2927\t318b4ea93cce885c"), // near-sphere times 2^400; before: 4914a2839e118d31
    (437, 2, "ok\t1233\t5a1f2d7100e78f17"), // range/near-sphere times 2^900
    (437, 3, "ok\t2927\t80ff4f2e9658e595"), // range/near-sphere times 2^900
    (438, 2, "ok\t1233\tbf8fb8dc13d90984"), // near-sphere times 2^-300; before: 1a770eb276840e4c
    (438, 3, "ok\t2927\tb807bd09cf8aa1a1"), // near-sphere times 2^-300; before: 032892af0b815760
    (439, 2, "ok\t1233\t7f3a3eb1fefe3e4e"), // range/near-sphere times 2^-900
    (439, 3, "ok\t2927\teaf930c1dfc5bc07"), // range/near-sphere times 2^-900
];

fn hex(s: &str) -> u64 {
    u64::from_str_radix(s, 16).unwrap_or_else(|e| panic!("{s}: {e}"))
}

#[test]
fn the_rust_builder_returns_what_the_cpp_builder_returned() {
    let path = format!(
        "{}/tests/fixtures/kfold/recorded_builder.tsv",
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
                    order_k_delaunay_mosaic_3d_brute_force(coords, k, cutoff, cap)
                } else {
                    order_k_delaunay_mosaic_3d_with_cap(coords, k, cutoff, cap, fallback_cap)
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

/// Prints every `build` line in the fixture format, and the `DELIBERATE`
/// builds as `deliberate` lines.
#[test]
#[ignore = "re-record helper: prints the build lines"]
fn print_build_lines() {
    let path = format!(
        "{}/tests/fixtures/kfold/recorded_builder.tsv",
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
                    order_k_delaunay_mosaic_3d_brute_force(coords, k, cutoff, cap)
                } else {
                    order_k_delaunay_mosaic_3d_with_cap(coords, k, cutoff, cap, fallback_cap)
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
