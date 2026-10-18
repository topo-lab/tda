//! The Rust weighted alpha builder (`tda_core::alpha`) against what the C++
//! builder it replaced (`archive/cpp:test/native/alpha_complex.hpp`, itself
//! checked against the frozen `archive/cpp:test/native/alpha_reference.hpp`)
//! computed on the inputs of the native tests
//! `archive/cpp:test/native/test_alpha.cpp`,
//! `archive/cpp:test/native/test_alpha_fast.cpp` and the check mode of
//! `archive/cpp:benchmarks/alpha_dcech/bench.cpp`, so that those comparisons
//! outlive the C++. Also those native tests' property checks, ported to the
//! Rust, and the CGAL oracle of `archive/cpp:test/native/test_alpha.cpp`.
//!
//! Fixtures (`fixtures/alpha_native/`):
//! * `cpp_alpha_native.tsv`, written by
//!   `archive/cpp:test/native/record_alpha_family.cpp` (its header says how):
//!   per input its digest, the triangulation stage (rank, surviving point,
//!   hidden flags, the cells as returned and sorted), the whole filtration
//!   (every simplex, facet and value bit) and the order at six cutoffs (or
//!   the refusal); for the inputs with exact duplicates also the filtration
//!   on the native test's shared triangulation; the builder's refusals; the
//!   tetrahedra of one cloud at five scales; the large inputs of the
//!   benchmark (alpha and Delaunay–Čech).
//! * `cgal_alpha.tsv`: `archive/cpp:test/native/alpha_fixture.hpp` (the
//!   CGAL-backed build's simplices and values) as bits; compared as
//!   `archive/cpp:test/native/test_alpha.cpp` compared it, the same simplices
//!   and values within 1e-9 (1 + |value|).
//!
//! Every comparison with the recording is on the bits.
//!
//! **Deliberate re-record (2026-10-17, report 33).** The `filt`, `props`,
//! `shared`, `order`, `sorder` and alpha `bench` lines whose outcome changed
//! with the power sphere's accuracy contract were re-recorded from the Rust
//! ([`DELIBERATE_LINES`] of them), each after the C++'s line kept as a `#
//! before` comment; `spheres_native.rs` re-records the `psphere` lines. The
//! evidence, checked live by [`recorded_inputs_are_within_the_contract`]:
//! every value of every recorded alpha input is within 2^-44 of the exact
//! reference (`tests/exact_reference/`). Seven lines of `coplanar_grid_9x9`
//! (`filt` and six `order`) were re-recorded once more the same day, the
//! line before kept as one more `# before`: the 2D path's zero-area border
//! triangles and their long edges, valued `+inf`, are left out since they
//! are not in the alpha complex (`tests/alpha_coplanar_gudhi.rs`), which
//! renumbers the simplices the orders list.
//!
//! **Delaunay–Čech re-record (2026-10-17, report 35).** Four Delaunay–Čech
//! `bench` lines changed with the smallest-ball accuracy contract
//! ([`DELIBERATE_DCECH_BENCH_LINES`]), each after its old line kept as a
//! `# before` comment. Evidence (a one-off run against `tests/exact_ball/`,
//! report 35): all 1,919,522 values of the four inputs within the contract,
//! at most 32 ulps from the exact radius's nearest double (the C++ values:
//! within it too, at most 4 ulps). Re-recorded once more the same day for
//! the radii's refinement, the line before kept as one more `# before`: at
//! most 1 ulp, 90% of the values the nearest double itself.
//! **Second deliberate re-record (2026-10-17, report 34).** The
//! triangulations take the input exactly (exact lifted heights; exact rank
//! and projections below full rank; CGAL's tie rule on the alpha path). 56
//! lines changed, each after the one it replaces kept as one more
//! `# before`: those of lattices (`bcc_5`, `cubic_6`, `cubic_with_duplicates`,
//! `fcc_7`, `grid_3x3`, `alpha_grid_20`: other ties), of exactly cocircular
//! or coplanar inputs (`square_cocircular`, `coplanar_grid_9x9`: other
//! ties), of three inputs whose cells are the same but listed in another
//! order (`cubic_weighted_6`, `collinear_middle_hidden`, `two_points`; the
//! lower-rank paths now walk the line or plane along an input coordinate),
//! and of three planes with decimal coefficients (`coplanar_weighted_200`,
//! `coplanar_70000`, `alpha_coplanar_20000`), which are not exactly flat
//! and are built in 3D since. The other inputs, the general-position clouds
//! among them, are unchanged in every line, the cells' order included.
//! Evidence, checked live by
//! [`recorded_inputs_are_within_the_contract`]: every recorded input's
//! cells form a regular triangulation of it in exact arithmetic, and its
//! values are within the contract of the exact reference with no value
//! raised by the repair.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

// `!(v > bound)` keeps a NaN as the C++ cutoff did.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod alpha_native_common;
mod exact_reference;

use std::collections::{BTreeMap, BTreeSet};

use alpha_native_common::*;
use tda_core::alpha::delaunay_cech::{delaunay_cech_filtration, validate_cutoff};
use tda_core::alpha::faces::Cells;
use tda_core::alpha::order::filtration_order;
use tda_core::alpha::weighted::{alpha_cells, filtration_from_cells, weighted_alpha_filtration};
use tda_core::alpha::{alpha_bulk, Filtration};
use tda_core::triangulation::{regular_triangulation_3d, Options3};

const FIXTURE: &str = include_str!("fixtures/alpha_native/cpp_alpha_native.tsv");

/// The lines re-recorded on 2026-10-17 by this file (`# before` lines other
/// than `psphere`).
const DELIBERATE_LINES: usize = 122 + DELIBERATE_DCECH_BENCH_LINES;

/// The Delaunay–Čech `bench` lines re-recorded on 2026-10-17 for the
/// smallest-ball accuracy contract (report 35): the filtration digests of
/// `dcech_2d_50000`, `dcech_3d_100`, `dcech_3d_10000` and `dcech_3d_50000`
/// (their orders, counters and the 1D line are unchanged), then once more for
/// the radii's refinement.
const DELIBERATE_DCECH_BENCH_LINES: usize = 4 + 4;
const CGAL: &str = include_str!("fixtures/alpha_native/cgal_alpha.tsv");

fn fixture() -> Vec<Vec<&'static str>> {
    rows(FIXTURE)
}

fn sphere() -> Vec<f64> {
    let rows = fixture();
    let r = rows.iter().find(|r| r[0] == "sphere").expect("sphere line");
    bits_list(r[1])
}

/// The recorder's two cells digests: rank, surviving point, hidden flags,
/// then the cells as returned (raw) or sorted.
fn cells_digests(c: &Cells) -> (u64, u64) {
    let mut raw = Fnv::new();
    let mut sorted = Fnv::new();
    for h in [&mut raw, &mut sorted] {
        h.u64(u64::from(c.rank));
        h.u64(u64::from(c.best));
        h.u64(c.hidden.len() as u64);
        for &x in &c.hidden {
            h.u64(u64::from(x));
        }
    }
    raw.u64(c.cells.len() as u64);
    for &v in &c.cells {
        raw.u64(u64::from(v));
    }
    let m = c.rank as usize + 1;
    let mut cells: Vec<Vec<u32>> = if c.rank > 0 {
        c.cells
            .chunks_exact(m)
            .map(|x| {
                let mut x = x.to_vec();
                x.sort_unstable();
                x
            })
            .collect()
    } else {
        Vec::new()
    };
    cells.sort();
    sorted.u64(cells.len() as u64);
    for cell in &cells {
        for &v in cell {
            sorted.u64(u64::from(v));
        }
    }
    (raw.0, sorted.0)
}

/// archive/cpp:test/native/test_alpha_fast.cpp's shared triangulation of
/// input with exact duplicates: the distinct points triangulated, each group
/// of coincident points represented by its first copy (even groups) or its
/// last (odd ones), the other copies hidden.
fn duplicate_cells(coords: &[f64]) -> Cells {
    let n = coords.len() / 4;
    let mut groups: BTreeMap<[u64; 4], Vec<u32>> = BTreeMap::new();
    let mut order: Vec<[u64; 4]> = Vec::new();
    for i in 0..n {
        let key = [
            coords[4 * i].to_bits(),
            coords[4 * i + 1].to_bits(),
            coords[4 * i + 2].to_bits(),
            coords[4 * i + 3].to_bits(),
        ];
        let g = groups.entry(key).or_default();
        if g.is_empty() {
            order.push(key);
        }
        g.push(i as u32);
    }
    let mut distinct = Vec::new();
    let mut survivor = Vec::new();
    for (k, key) in order.iter().enumerate() {
        let g = &groups[key];
        distinct.extend(key.iter().map(|&b| f64::from_bits(b)));
        survivor.push(if k % 2 == 0 { g[0] } else { g[g.len() - 1] });
    }
    let base = alpha_cells(&distinct).unwrap();
    let mut out = Cells {
        rank: base.rank,
        best: survivor[base.best as usize],
        cells: base.cells.iter().map(|&v| survivor[v as usize]).collect(),
        hidden: vec![true; n],
    };
    for (k, &s) in survivor.iter().enumerate() {
        if base.rank == 0 || !base.hidden[k] {
            out.hidden[s as usize] = false;
        }
    }
    out
}

/// The orders of `f` at the recorded cutoffs (`order` or `sorder` lines).
fn check_orders(f: &Filtration, recorded: &[Vec<&str>], what: &str) -> usize {
    assert_eq!(recorded.len(), 6, "{what}: six recorded cutoffs");
    for r in recorded {
        let cut = bits_f64(r[2]);
        match (filtration_order(f, cut, 3), r[3]) {
            (Ok(o), "ok") => {
                assert_eq!(
                    (order_digest(&o), o.order.len()),
                    (hex64(r[4]), r[5].parse().unwrap()),
                    "{what}: the order at cutoff {cut:e}"
                );
            }
            (Err(e), "err") => assert_eq!(message(&e), r[4], "{what}: the refusal at {cut:e}"),
            (got, _) => panic!("{what} at {cut:e}: got {got:?}, recorded {r:?}"),
        }
    }
    recorded.len()
}

/// One input recorded by `record_filtration`: its digest, the triangulation
/// stage, the filtration (`tag` line) and the orders.
fn check_recorded(tag: &str, name: &str, coords: &[f64]) -> usize {
    let rows = fixture();
    let m = by_tag_and_name(&rows);
    let input = &m[&("input", name)][0];
    assert_eq!(
        input[2].parse::<usize>().unwrap(),
        coords.len() / 4,
        "{name}: points"
    );
    assert_eq!(
        coords_digest(coords),
        hex64(input[3]),
        "{name}: the input generator drifted"
    );
    let filt = &m[&(tag, name)][0];
    let cells = alpha_cells(coords);
    if filt[2] == "err" {
        let e = cells.expect_err(name);
        assert_eq!(message(&e), filt[3], "{name}: the refusal");
        assert_eq!(
            message(&weighted_alpha_filtration(coords).unwrap_err()),
            filt[3]
        );
        return 1;
    }
    let cells = cells.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let rec = &m[&("cells", name)][0];
    assert_eq!(
        cells_digests(&cells),
        (hex64(rec[2]), hex64(rec[3])),
        "{name}: the triangulation stage"
    );
    let f = filtration_from_cells(coords, cells).unwrap();
    assert_eq!(
        (filtration_digest(&f), simplex_count(&f)),
        (hex64(filt[2]), filt[3].parse().unwrap()),
        "{name}: the filtration"
    );
    // (By digest: a filtration with NaN values is not equal to itself.)
    assert_eq!(
        filtration_digest(&weighted_alpha_filtration(coords).unwrap()),
        filtration_digest(&f),
        "{name}: entry point"
    );
    3 + check_orders(&f, &m[&("order", name)], name)
}

/// The filtration a native test computed for `input`: on the shared
/// triangulation for exact duplicates.
fn filtration_for(input: &Input) -> Filtration {
    if input.kind == Kind::Duplicates {
        filtration_from_cells(&input.coords, duplicate_cells(&input.coords)).unwrap()
    } else {
        weighted_alpha_filtration(&input.coords).unwrap()
    }
}

// ---- recorded --------------------------------------------------------------

/// archive/cpp:test/native/test_alpha_fast.cpp:
/// bulk_bookkeeping_matches_reference_on_a_shared_triangulation,
/// triangulation_stage_matches_reference,
/// entry_point_matches_reference_end_to_end (the C++ that equalled the frozen
/// builder there, recorded).
#[test]
fn fast_inputs_reproduce_the_recorded_cpp() {
    let rows = fixture();
    let m = by_tag_and_name(&rows);
    let inputs = fast_inputs(&sphere());
    assert_eq!(inputs.len(), rows.iter().filter(|r| r[0] == "filt").count());
    let mut checks = 0;
    for input in &inputs {
        checks += check_recorded("filt", input.name, &input.coords);
        if input.kind == Kind::Duplicates {
            let shared = duplicate_cells(&input.coords);
            let rec = &m[&("scells", input.name)][0];
            assert_eq!(
                cells_digests(&shared),
                (hex64(rec[2]), hex64(rec[3])),
                "{}: shared cells",
                input.name
            );
            let f = filtration_from_cells(&input.coords, shared).unwrap();
            let rec = &m[&("shared", input.name)][0];
            assert_eq!(
                (filtration_digest(&f), simplex_count(&f)),
                (hex64(rec[2]), rec[3].parse().unwrap()),
                "{}: the filtration on the shared triangulation",
                input.name
            );
            checks += check_orders(&f, &m[&("sorder", input.name)], input.name);
        }
    }
    assert!(checks > 200, "{checks}");
}

/// archive/cpp:test/native/test_alpha.cpp's clouds, recorded the same way.
#[test]
fn test_alpha_clouds_reproduce_the_recorded_cpp() {
    let gabriel = [
        0., 0., 0., 0.1, 1., 0., 0., 0.0, 0., 1., 0., 0.2, 0., 0., 1., 0.05,
    ];
    check_recorded("props", "gabriel_tetra", &gabriel);
    check_recorded(
        "props",
        "xorshift_999983",
        &xorshift_cloud(999983, 30, 3.0, 0.2),
    );
    check_recorded(
        "props",
        "xorshift_5550123",
        &xorshift_cloud(5550123, 35, 2.0, 0.25),
    );
    check_recorded(
        "props",
        "xorshift_778899",
        &xorshift_cloud(778899, 30, 2.0, 0.2),
    );
    check_recorded("props", "grid_3x3", &grid_3x3());
    check_recorded(
        "props",
        "coincident_three",
        &[1., 1., 1., 0.1, 1., 1., 1., 0.3, 1., 1., 1., 0.2],
    );
}

/// archive/cpp:test/native/test_alpha_fast.cpp
/// entry_point_errors_match_reference: the builder's refusals, the C++ texts.
#[test]
fn refusals_are_the_recorded_cpp_texts() {
    let bad: [&[f64]; 3] = [&[], &[0., 0., 0.], &[0., 0., 0., 0., 1., 0., 0., -1.]];
    let recorded: Vec<_> = fixture().into_iter().filter(|r| r[0] == "error").collect();
    assert_eq!(recorded.len(), bad.len());
    for (coords, r) in bad.iter().zip(&recorded) {
        let e = weighted_alpha_filtration(coords).unwrap_err();
        assert_eq!(message(&e), r[2]);
    }
}

/// archive/cpp:test/native/test_alpha_fast.cpp extreme_scale_is_triangulated:
/// the same tetrahedra at unit scale and at 1e-150, 1e-80, 1e80, 1e150
/// (Geogram's predicates overflowed there), the recorded ones.
#[test]
fn extreme_scales_are_triangulated_like_the_unit_scale() {
    let recorded: Vec<_> = fixture()
        .into_iter()
        .filter(|r| r[0] == "extreme")
        .collect();
    assert_eq!(recorded.len(), 5);
    let unit = recorded[0][2].parse::<usize>().unwrap();
    for r in &recorded {
        let scale = bits_f64(r[1]);
        let rt = regular_triangulation_3d(
            &cube(30, 3, 0.0, scale, 0.0),
            Options3 {
                require_non_negative_weights: true,
                deterministic_order: false,
            },
        )
        .unwrap();
        let mut tets: Vec<[u32; 4]> = rt
            .tets
            .iter()
            .map(|t| {
                let mut t = *t;
                t.sort_unstable();
                t
            })
            .collect();
        tets.sort_unstable();
        let mut h = Fnv::new();
        h.u64(tets.len() as u64);
        for t in &tets {
            for &v in t {
                h.u64(u64::from(v));
            }
        }
        assert_eq!(rt.tets.len(), unit, "scale {scale:e}");
        assert_eq!(
            (rt.tets.len(), h.0),
            (r[2].parse().unwrap(), hex64(r[3])),
            "scale {scale:e}"
        );
    }
}

/// archive/cpp:benchmarks/alpha_dcech/bench.cpp check mode: the large inputs
/// (up to 50,000 points in 3D, 100,000 in 1D, a 20^3 grid, 20,000 coplanar
/// points), the whole filtration and the unbounded order.
fn bench_data(name: &str) -> Vec<f64> {
    let uniform = |n: usize, d: usize, seed: u64, wmax: f64| {
        let mut u = SplitMix(seed);
        let mut c = Vec::new();
        for _ in 0..n {
            for _ in 0..d {
                c.push(u.next());
            }
            if wmax >= 0.0 {
                c.push(wmax * u.next());
            }
        }
        c
    };
    match name {
        "alpha_uniform_100" => uniform(100, 3, 111, 0.0),
        "alpha_uniform_1000" => uniform(1000, 3, 1011, 0.0),
        "alpha_uniform_10000" => uniform(10000, 3, 10011, 0.0),
        "alpha_uniform_50000" => uniform(50000, 3, 50011, 0.0),
        "alpha_weighted_10000" => uniform(10000, 3, 12, 1e-3),
        "alpha_grid_20" => {
            let mut g = Vec::new();
            for x in 0..20 {
                for y in 0..20 {
                    for z in 0..20 {
                        g.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
                    }
                }
            }
            g
        }
        "alpha_coplanar_20000" => {
            let mut u = SplitMix(13);
            let (o, a, b) = ([0.3, -0.2, 0.5], [0.6, 0.48, 0.0], [-0.36, 0.48, 0.8]);
            let mut p = Vec::new();
            for _ in 0..20000 {
                let s = u.next();
                let t = u.next();
                for d in 0..3 {
                    p.push(o[d] + s * a[d] + t * b[d]);
                }
                p.push(0.0);
            }
            p
        }
        "dcech_1d_100000" => uniform(100000, 1, 21, -1.0),
        "dcech_2d_50000" => uniform(50000, 2, 22, -1.0),
        "dcech_3d_100" => uniform(100, 3, 23, -1.0),
        "dcech_3d_10000" => uniform(10000, 3, 24, -1.0),
        "dcech_3d_50000" => uniform(50000, 3, 25, -1.0),
        other => panic!("unknown benchmark input {other}"),
    }
}

#[test]
fn benchmark_inputs_reproduce_the_recorded_cpp() {
    let recorded: Vec<_> = fixture().into_iter().filter(|r| r[0] == "bench").collect();
    assert_eq!(recorded.len(), 12);
    for r in &recorded {
        let name = r[1];
        let dim: usize = r[3].parse().unwrap();
        let data = bench_data(name);
        assert_eq!(
            coords_digest(&data),
            hex64(r[4]),
            "{name}: the input generator drifted"
        );
        let (f, repairs, merged) = if r[2] == "alpha" {
            (weighted_alpha_filtration(&data).unwrap(), 0, 0)
        } else {
            let dc = delaunay_cech_filtration(&data, dim).unwrap();
            validate_cutoff(f64::INFINITY, 3).unwrap();
            (dc.filtration, dc.repairs, dc.merged_points)
        };
        let o = filtration_order(&f, f64::INFINITY, 3).unwrap();
        assert_eq!(filtration_digest(&f), hex64(r[5]), "{name}: the filtration");
        assert_eq!(
            (order_digest(&o), o.order.len()),
            (hex64(r[6]), r[7].parse().unwrap()),
            "{name}: the order"
        );
        assert_eq!(
            (repairs, merged),
            (r[8].parse().unwrap(), r[9].parse().unwrap()),
            "{name}: counters"
        );
    }
}

// ---- the CGAL oracle of archive/cpp:test/native/test_alpha.cpp ---------------------------------------

struct CgalCase {
    name: String,
    coords: Vec<f64>,
    simplices: Vec<Vec<u32>>,
    values: Vec<f64>,
}

fn cgal_cases() -> Vec<CgalCase> {
    rows(CGAL)
        .into_iter()
        .map(|r| CgalCase {
            name: r[0].to_string(),
            coords: bits_list(r[1]),
            simplices: r[2]
                .split(';')
                .map(|s| s.split(',').map(|v| v.parse().unwrap()).collect())
                .collect(),
            values: bits_list(r[3]),
        })
        .collect()
}

/// Every simplex of `f`, by dimension then lexicographically (the
/// filtration's own order), with its value.
fn simplices_of(f: &Filtration) -> Vec<(Vec<u32>, f64)> {
    let mut out = Vec::new();
    if f.dimension < 0 {
        return out;
    }
    for d in 0..=f.dimension as usize {
        for i in 0..f.count(d) {
            out.push((
                f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)].to_vec(),
                f.values[d][i],
            ));
        }
    }
    out
}

/// archive/cpp:test/native/test_alpha.cpp alpha_matches_cgal_oracle: the same
/// simplices, every value within 1e-9 (1 + |value|) of the CGAL-backed
/// build's.
#[test]
fn alpha_matches_the_cgal_oracle() {
    let cases = cgal_cases();
    assert_eq!(cases.len(), 10);
    for c in &cases {
        let got = simplices_of(&weighted_alpha_filtration(&c.coords).unwrap());
        assert_eq!(got.len(), c.simplices.len(), "{}: simplex count", c.name);
        for (i, (s, v)) in got.iter().enumerate() {
            assert_eq!(s, &c.simplices[i], "{}: simplex {i}", c.name);
            let e = c.values[i];
            assert!(
                (v - e).abs() <= 1e-9 * (1.0 + e.abs()),
                "{}: simplex {i}: {v} vs {e}",
                c.name
            );
        }
    }
}

// ---- properties of archive/cpp:test/native/test_alpha.cpp, ported ------------------------------------

fn grid_3x3() -> Vec<f64> {
    let mut g = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            g.extend_from_slice(&[x as f64, y as f64, 0.0, 0.0]);
        }
    }
    g
}

/// The simplices kept by `filtration_order(f, bound)` as a map from vertex
/// set to value.
fn kept(f: &Filtration, bound: f64) -> BTreeMap<Vec<u32>, f64> {
    let o = filtration_order(f, bound, 3).unwrap();
    o.order
        .iter()
        .map(|&id| {
            let (d, i) = o.locate(id);
            (
                f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)].to_vec(),
                f.values[d][i],
            )
        })
        .collect()
}

fn all(f: &Filtration) -> BTreeMap<Vec<u32>, f64> {
    simplices_of(f).into_iter().collect()
}

/// Closed under faces, and no face above its coface (no tolerance).
fn assert_closed_and_monotone(m: &BTreeMap<Vec<u32>, f64>, bound: f64, what: &str) {
    for (v, &f) in m {
        assert!(f <= bound, "{what}: {v:?} above the bound");
        if v.len() < 2 {
            continue;
        }
        for skip in 0..v.len() {
            let facet: Vec<u32> = v
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != skip)
                .map(|(_, &x)| x)
                .collect();
            let g = m
                .get(&facet)
                .unwrap_or_else(|| panic!("{what}: face {facet:?} of {v:?} missing"));
            assert!(*g <= f, "{what}: face {facet:?} above {v:?}");
        }
    }
}

/// The bounded complex is the unbounded one filtered by value.
fn assert_pure_filter(coords: &[f64], bound: f64, what: &str) {
    let f = weighted_alpha_filtration(coords).unwrap();
    let full = all(&f);
    let capped = kept(&f, bound);
    let want: BTreeMap<Vec<u32>, f64> = full.into_iter().filter(|&(_, v)| !(v > bound)).collect();
    assert_eq!(capped.len(), want.len(), "{what}: count at {bound}");
    for (k, v) in &want {
        assert_eq!(
            capped.get(k).map(|x| x.to_bits()),
            Some(v.to_bits()),
            "{what}: {k:?}"
        );
    }
    if bound > 0.0 {
        // The module's entry point with the same positive bound.
        let b = alpha_bulk(coords, bound).unwrap();
        assert_eq!(b.len(), want.len(), "{what}: alpha_bulk at {bound}");
    }
}

/// alpha_vertex_filtration_is_minus_weight_when_gabriel.
#[test]
fn vertex_values_are_minus_the_weight_when_gabriel() {
    let c = [
        0., 0., 0., 0.1, 1., 0., 0., 0.0, 0., 1., 0., 0.2, 0., 0., 1., 0.05,
    ];
    let f = weighted_alpha_filtration(&c).unwrap();
    assert_eq!(f.count(0), 4);
    for i in 0..4 {
        let v = f.simplices[0][i] as usize;
        assert!((f.values[0][i] + c[4 * v + 3]).abs() <= 1e-12);
    }
}

/// alpha_face_filtration_monotone, alpha_filtration_exactly_non_decreasing.
#[test]
fn random_weighted_clouds_are_closed_and_exactly_monotone() {
    for (seed, n, scale, w) in [(999983u64, 30, 3.0, 0.2), (5550123, 35, 2.0, 0.25)] {
        let f = weighted_alpha_filtration(&xorshift_cloud(seed, n, scale, w)).unwrap();
        assert!(simplex_count(&f) > 0);
        assert_closed_and_monotone(&all(&f), f64::INFINITY, &format!("seed {seed}"));
    }
}

/// alpha_degenerate_inputs_degrade_gracefully.
#[test]
fn degenerate_inputs_give_the_lower_dimensional_complex() {
    let f = weighted_alpha_filtration(&grid_3x3()).unwrap();
    assert_eq!(simplex_count(&f), 33);
    let f =
        weighted_alpha_filtration(&[1., 1., 1., 0.1, 1., 1., 1., 0.3, 1., 1., 1., 0.2]).unwrap();
    assert_eq!(simplex_count(&f), 1);
    assert_eq!(f.simplices[0], vec![1]);
    assert!((f.values[0][0] + 0.3).abs() <= 1e-12);
}

/// alpha_bound_is_a_pure_filter_on_the_cgal_oracle_fixture.
#[test]
fn bound_is_a_pure_filter_on_the_cgal_cases() {
    for c in cgal_cases() {
        if c.values.is_empty() {
            continue;
        }
        let mut sorted = c.values.clone();
        sorted.sort_by(f64::total_cmp);
        assert_pure_filter(&c.coords, sorted[sorted.len() / 2], &c.name);
    }
}

/// alpha_bound_is_a_pure_filter_on_the_sphere_fixture.
#[test]
fn bound_is_a_pure_filter_on_the_sphere() {
    let coords = sphere();
    let f = weighted_alpha_filtration(&coords).unwrap();
    let mut values: Vec<f64> = simplices_of(&f).into_iter().map(|(_, v)| v).collect();
    values.sort_by(f64::total_cmp);
    assert_pure_filter(&coords, values[values.len() / 2], "sphere p50");
    assert_pure_filter(&coords, values[values.len() * 99 / 100], "sphere p99");
    assert_pure_filter(&coords, 2.0, "sphere 2.0");
    assert!(values[values.len() - 1] > 1e6, "the tail the cutoff is for");
}

/// alpha_bounded_complex_is_closed_and_monotone.
#[test]
fn bounded_complexes_are_closed_and_monotone() {
    let coords = sphere();
    let f = weighted_alpha_filtration(&coords).unwrap();
    for bound in [2.0, 0.5] {
        let k = kept(&f, bound);
        assert!(!k.is_empty());
        assert_closed_and_monotone(&k, bound, &format!("sphere at {bound}"));
    }
    let f = weighted_alpha_filtration(&xorshift_cloud(778899, 30, 2.0, 0.2)).unwrap();
    let k = kept(&f, 1.0);
    assert!(!k.is_empty());
    assert_closed_and_monotone(&k, 1.0, "xorshift 778899 at 1");
}

/// alpha_bound_below_minimum_higher_dimensional_value_yields_vertices_only.
#[test]
fn a_bound_below_every_edge_keeps_the_vertices() {
    let coords = sphere();
    let f = weighted_alpha_filtration(&coords).unwrap();
    let max_vertex = f.values[0]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let min_higher = (1..=f.dimension as usize)
        .flat_map(|d| f.values[d].iter().copied())
        .fold(f64::INFINITY, f64::min);
    assert!(max_vertex.is_finite() && min_higher.is_finite());
    assert!(max_vertex < min_higher);
    let k = kept(&f, 0.5 * (max_vertex + min_higher));
    assert_eq!(k.len(), f.count(0));
    assert!(k.keys().all(|v| v.len() == 1));
}

/// alpha_unbounded_default_is_bit_identical_to_the_pre_cutoff_signature:
/// no bound, +infinity and (the module's convention) a non-positive bound
/// give the same complex, bit for bit.
#[test]
fn unbounded_forms_are_identical() {
    let coords = sphere();
    let none = alpha_bulk(&coords, 0.0).unwrap();
    let inf = alpha_bulk(&coords, f64::INFINITY).unwrap();
    assert_eq!(none.flat(), inf.flat());
    let f = weighted_alpha_filtration(&coords).unwrap();
    assert_eq!(filtration_order(&f, f64::INFINITY, 3).unwrap(), none.order);
}

// ---- properties of archive/cpp:test/native/test_alpha_fast.cpp, ported --------------------------------

/// facet_tables_and_lexicographic_order: every facet entry names the facet
/// that omits that vertex; vertices ascending; each dimension in strict
/// lexicographic order.
#[test]
fn facet_tables_and_lexicographic_order() {
    for input in fast_inputs(&sphere()) {
        let f = filtration_for(&input);
        for d in 0..=f.dimension.max(-1) as usize {
            if f.dimension < 0 {
                break;
            }
            let m = d + 1;
            let n = f.count(d);
            assert_eq!(f.simplices[d].len(), n * m, "{}", input.name);
            for i in 0..n {
                let s = &f.simplices[d][i * m..(i + 1) * m];
                assert!(
                    s.windows(2).all(|w| w[0] < w[1]),
                    "{}: vertices of {s:?}",
                    input.name
                );
                if i > 0 {
                    assert!(
                        &f.simplices[d][(i - 1) * m..i * m] < s,
                        "{}: lexicographic order",
                        input.name
                    );
                }
                if d == 0 {
                    continue;
                }
                for skip in 0..m {
                    let k = f.facets[d][i * m + skip] as usize;
                    assert!(k < f.count(d - 1), "{}", input.name);
                    let t = &f.simplices[d - 1][k * d..(k + 1) * d];
                    let want: Vec<u32> = s
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != skip)
                        .map(|(_, &x)| x)
                        .collect();
                    assert_eq!(t, &want[..], "{}: facet {skip} of {s:?}", input.name);
                }
            }
        }
    }
}

/// values_are_exactly_monotone (no face above a coface; NaN input aside).
#[test]
fn values_are_exactly_monotone() {
    for input in fast_inputs(&sphere()) {
        if input.name == "huge_weights_nan" {
            continue;
        }
        let f = filtration_for(&input);
        let mut violations = 0;
        for d in 1..=f.dimension.max(0) as usize {
            let m = d + 1;
            for i in 0..f.count(d) {
                for skip in 0..m {
                    if f.values[d - 1][f.facets[d][i * m + skip] as usize] > f.values[d][i] {
                        violations += 1;
                    }
                }
            }
        }
        assert_eq!(violations, 0, "{}", input.name);
    }
}

/// filtration_order_is_the_documented_order: against (value, dimension,
/// lexicographic) by a stable sort, value bits and ranks included.
#[test]
fn filtration_order_is_the_documented_order() {
    for input in fast_inputs(&sphere()) {
        if input.name == "huge_weights_nan" {
            continue;
        }
        let f = filtration_for(&input);
        for cut in [f64::INFINITY, 0.05] {
            let mut want: Vec<(Vec<u32>, f64)> = simplices_of(&f)
                .into_iter()
                .filter(|&(_, v)| !(v > cut))
                .collect();
            want.sort_by(|a, b| {
                a.1.partial_cmp(&b.1)
                    .unwrap()
                    .then(a.0.len().cmp(&b.0.len()))
                    .then_with(|| a.0.cmp(&b.0))
            });
            let o = filtration_order(&f, cut, 3).unwrap();
            assert_eq!(o.order.len(), want.len(), "{} at {cut}", input.name);
            for (r, &id) in o.order.iter().enumerate() {
                let (d, i) = o.locate(id);
                assert_eq!(
                    &f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)],
                    &want[r].0[..],
                    "{} at {cut}",
                    input.name
                );
                assert_eq!(
                    f.values[d][i].to_bits(),
                    want[r].1.to_bits(),
                    "{} at {cut}",
                    input.name
                );
                assert_eq!(o.rank[id as usize] as usize, r);
            }
        }
    }
}

/// archive/cpp:test/native/test_alpha_fast.cpp's
/// nan_values_are_refused_by_the_ordering: weights near 1e200 on coordinates
/// near 1e-100 made the C++ power spheres NaN, and the order refused them.
/// Since 2026-10-17 (report 33) the power sphere computes every squared
/// radius (exactly where double arithmetic cannot), so there is no NaN; the
/// order accepts the complex (the recorded `order` lines of
/// `huge_weights_nan` were re-recorded for the same reason).
#[test]
fn huge_weights_give_no_nan_values() {
    let f = weighted_alpha_filtration(&cube(30, 31, 1e200, 1e-100, 0.0)).unwrap();
    assert!(f.values.iter().flatten().all(|v| !v.is_nan()));
    assert!(filtration_order(&f, f64::INFINITY, 3).is_ok());
}

/// The duplicates on the shared triangulation keep every distinct position
/// once (a sanity check of the port of duplicate_cells).
#[test]
fn shared_triangulation_hides_every_extra_copy() {
    for input in fast_inputs(&sphere())
        .into_iter()
        .filter(|i| i.kind == Kind::Duplicates)
    {
        let c = duplicate_cells(&input.coords);
        let n = input.coords.len() / 4;
        let distinct: BTreeSet<[u64; 4]> = input
            .coords
            .chunks_exact(4)
            .map(|p| {
                [
                    p[0].to_bits(),
                    p[1].to_bits(),
                    p[2].to_bits(),
                    p[3].to_bits(),
                ]
            })
            .collect();
        let shown = c.hidden.iter().filter(|&&h| !h).count();
        assert!(shown <= distinct.len() && shown < n, "{}", input.name);
    }
}

// ---- re-record helper (reports 33 and 34) ---------------------------------------

/// Every line of `cpp_alpha_native.tsv` that the builders compute (all but
/// `input`, `error`, `psphere` and `sphere`), as the Rust builds them now,
/// in the fixture's format: `cells`, `scells`, `filt`, `props`, `shared`,
/// the `order`/`sorder` lines at the recorded cutoffs, `extreme` and
/// `bench`. For the deliberate re-records of 2026-10-17.
#[test]
#[ignore = "re-record helper: prints the computed lines"]
fn print_alpha_lines() {
    let rows = fixture();
    let m = by_tag_and_name(&rows);
    let orders = |tag: &str, name: &str, f: &Filtration| {
        for r in &m[&(tag, name)] {
            let cut = bits_f64(r[2]);
            match filtration_order(f, cut, 3) {
                Ok(o) => println!(
                    "{tag}\t{name}\t{}\tok\t{:016x}\t{}",
                    r[2],
                    order_digest(&o),
                    o.order.len()
                ),
                Err(e) => println!("{tag}\t{name}\t{}\terr\t{}", r[2], message(&e)),
            }
        }
    };
    let filt = |tag: &str, name: &str, coords: &[f64]| {
        if let Ok(c) = alpha_cells(coords) {
            let (raw, sorted) = cells_digests(&c);
            println!("cells\t{name}\t{raw:016x}\t{sorted:016x}");
        }
        if let Ok(f) = weighted_alpha_filtration(coords) {
            println!(
                "{tag}\t{name}\t{:016x}\t{}",
                filtration_digest(&f),
                simplex_count(&f)
            );
            orders("order", name, &f);
        }
    };
    for input in &fast_inputs(&sphere()) {
        filt("filt", input.name, &input.coords);
        if input.kind == Kind::Duplicates {
            let shared = duplicate_cells(&input.coords);
            let (raw, sorted) = cells_digests(&shared);
            println!("scells\t{}\t{raw:016x}\t{sorted:016x}", input.name);
            let f = filtration_from_cells(&input.coords, shared).unwrap();
            println!(
                "shared\t{}\t{:016x}\t{}",
                input.name,
                filtration_digest(&f),
                simplex_count(&f)
            );
            orders("sorder", input.name, &f);
        }
    }
    let gabriel = [
        0., 0., 0., 0.1, 1., 0., 0., 0.0, 0., 1., 0., 0.2, 0., 0., 1., 0.05,
    ];
    let props: [(&str, Vec<f64>); 6] = [
        ("gabriel_tetra", gabriel.to_vec()),
        ("xorshift_999983", xorshift_cloud(999983, 30, 3.0, 0.2)),
        ("xorshift_5550123", xorshift_cloud(5550123, 35, 2.0, 0.25)),
        ("xorshift_778899", xorshift_cloud(778899, 30, 2.0, 0.2)),
        ("grid_3x3", grid_3x3()),
        (
            "coincident_three",
            vec![1., 1., 1., 0.1, 1., 1., 1., 0.3, 1., 1., 1., 0.2],
        ),
    ];
    for (name, coords) in &props {
        filt("props", name, coords);
    }
    for r in rows.iter().filter(|r| r[0] == "extreme") {
        let rt = regular_triangulation_3d(
            &cube(30, 3, 0.0, bits_f64(r[1]), 0.0),
            Options3 {
                require_non_negative_weights: true,
                deterministic_order: false,
            },
        )
        .unwrap();
        let mut tets: Vec<[u32; 4]> = rt
            .tets
            .iter()
            .map(|t| {
                let mut t = *t;
                t.sort_unstable();
                t
            })
            .collect();
        tets.sort_unstable();
        let mut h = Fnv::new();
        h.u64(tets.len() as u64);
        for t in &tets {
            for &v in t {
                h.u64(u64::from(v));
            }
        }
        println!("extreme\t{}\t{}\t{:016x}", r[1], rt.tets.len(), h.0);
    }
    for r in rows.iter().filter(|r| r[0] == "bench") {
        let dim: usize = r[3].parse().unwrap();
        let data = bench_data(r[1]);
        let (f, repairs, merged) = if r[2] == "alpha" {
            (weighted_alpha_filtration(&data).unwrap(), 0, 0)
        } else {
            let dc = delaunay_cech_filtration(&data, dim).unwrap();
            (dc.filtration, dc.repairs, dc.merged_points)
        };
        let o = filtration_order(&f, f64::INFINITY, 3).unwrap();
        println!(
            "bench\t{}\t{}\t{}\t{}\t{:016x}\t{:016x}\t{}\t{repairs}\t{merged}",
            r[1],
            r[2],
            r[3],
            r[4],
            filtration_digest(&f),
            order_digest(&o),
            o.order.len()
        );
    }
}

/// The evidence of the re-record: the alpha values of every recorded input
/// (the native tests' inputs, their clouds and the benchmark inputs up to
/// 10,000 points) within the contract of the exact reference, and the count
/// of re-recorded lines.
#[test]
fn recorded_inputs_are_within_the_contract() {
    let check = |name: &str, coords: &[f64]| {
        let Ok(f) = weighted_alpha_filtration(coords) else {
            return 0;
        };
        // The cells: a regular triangulation of the input in exact
        // arithmetic, at the input's exact rank (report 34).
        let frame = tda_core::alpha::frame::exact_frame(coords);
        let cells = alpha_cells(coords).unwrap();
        let axes: Vec<usize> = match cells.rank {
            3 => vec![0, 1, 2],
            2 => frame.axes.to_vec(),
            1 => vec![frame.axes[0]],
            _ => Vec::new(),
        };
        if !axes.is_empty() {
            exact_reference::check_regular_in(coords, &axes, &cells.cells, &cells.hidden)
                .unwrap_or_else(|e| panic!("{name}: not regular: {e}"));
        }
        let cx = exact_reference::Complex {
            top: f.dimension as usize,
            simplices: [
                &f.simplices[0],
                &f.simplices[1],
                &f.simplices[2],
                &f.simplices[3],
            ],
            facets: [&f.facets[0], &f.facets[1], &f.facets[2], &f.facets[3]],
        };
        match exact_reference::check_alpha_values(
            coords,
            &cx,
            [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
        ) {
            Ok(repairs) => repairs,
            Err(e) => panic!("{name}: {e}"),
        }
    };
    let mut repaired = Vec::new();
    for input in &fast_inputs(&sphere()) {
        if check(input.name, &input.coords) > 0 {
            repaired.push(input.name.to_string());
        }
    }
    for name in [
        "alpha_uniform_100",
        "alpha_uniform_1000",
        "alpha_uniform_10000",
        "alpha_weighted_10000",
        "alpha_grid_20",
    ] {
        if check(name, &bench_data(name)) > 0 {
            repaired.push(name.to_string());
        }
    }
    // On these inputs the exact sweep is monotone (no repair needed).
    assert!(
        repaired.is_empty(),
        "the exact sweep needs the repair: {repaired:?}"
    );
    assert_eq!(
        FIXTURE
            .lines()
            .filter(|l| l.starts_with("# before ") && !l.starts_with("# before psphere"))
            .count(),
        DELIBERATE_LINES
    );
}
