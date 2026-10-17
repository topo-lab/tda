//! The Rust weighted alpha order and the Rust reducer against GUDHI, on the
//! inputs of `archive/cpp:test/native/test_alpha_persistence.cpp`, so that
//! its comparisons outlive test/native.
//! `fixtures/alpha_native/gudhi_alpha.tsv` was written by
//! `archive/cpp:test/native/record_alpha_gudhi.cpp` (its header says how)
//! with GUDHI's own code (Gudhi::Simplex_tree, Persistent_cohomology over
//! Field_Zp), the code the module's alpha path ran before 2026-10-05:
//!
//! * `order`: the old builder's simplices, as GUDHI's simplex tree held them,
//!   in the documented order (value, dimension, lexicographic), every value
//!   bit; the Rust filtration order must list exactly these
//!   (alpha_order_is_the_documented_order_of_gudhis_simplices);
//! * `pairs`: GUDHI's cohomology pairs on that tree over Z/2, Z/3, Z/5, Z/11;
//!   the Rust reducer on the Rust order must give the same diagram, dimension
//!   0 as a multiset with -0 read as +0 (the elder rule orders it, not
//!   GUDHI's union-find), the other dimensions as a multiset of value bits
//!   (alpha_pairs_match_gudhi_cohomology);
//! * `complex`/`xpairs`: explicit filtered complexes (RP^2 with random ties,
//!   flag complexes with ties and vertex values, vertices only, one vertex at
//!   -0, a hollow and a filled tetrahedron) and GUDHI's pairs over the same
//!   fields and Z/46337 (explicit_complex_pairs_match_gudhi_cohomology,
//!   largest_field_matches_gudhi).
//!
//! **Deliberate re-record (2026-10-17, report 33).** The `order` and
//! `pairs` lines carry the alpha values, which the C++ builder computed with
//! the Gram elimination's error. The [`DELIBERATE_LINES`] lines whose outcome
//! changed with the power sphere's accuracy contract were re-recorded from
//! the Rust (its order, and its reducer's pairs, which had matched GUDHI's on
//! every recorded line before), each after the old line kept as a `# before`
//! comment. So for those inputs these lines no longer compare with GUDHI's
//! cohomology; the explicit complexes (`complex`/`xpairs`) still do. The
//! evidence: [`gudhi_inputs_are_within_the_contract`] checks every value of
//! every input against the exact reference.
//! The same day the `order` line of `coplanar_grid` at `+inf` changed once
//! more (one more `# before`): the 2D path's zero-area border triangles and
//! their long edges, valued `+inf`, are left out (not in the alpha complex,
//! `tests/alpha_coplanar_gudhi.rs`), 171 simplices instead of 191; its
//! `pairs` lines are unchanged.
//!
//! **Re-record of report 34 (2026-10-17).** Six `order` lines changed
//! again (one more `# before` each): `coplanar_grid` at `+inf` and 0.5,
//! `cubic_5` at `+inf`, 0.55 and 0.8, `fcc_6` at `+inf`. Their ties are
//! broken by the exact input with CGAL's rule now, and their complexes are
//! GUDHI's exact alpha complexes simplex for simplex, with GUDHI's values
//! and pairs (`tests/alpha_exact_gudhi.rs`, clouds `coplanar_grid_6x6`,
//! `cubic_5`, `fcc_6`). Every `pairs` line, GUDHI's cohomology, is
//! unchanged.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

mod alpha_native_common;
mod exact_reference;

use alpha_native_common::*;
use tda_core::alpha::order::filtration_order;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::alpha::Bulk;
use tda_core::persistence::{persistence_diagram, Diagram, FlatComplex};

const FIXTURE: &str = include_str!("fixtures/alpha_native/gudhi_alpha.tsv");

/// The `order` and `pairs` lines re-recorded on 2026-10-17 (64 for report
/// 33, 6 for report 34).
const DELIBERATE_LINES: usize = 70;

/// archive/cpp:test/native/test_alpha_persistence.cpp's `alpha_inputs()` (its
/// cuts are recorded).
fn alpha_input(name: &str) -> Vec<f64> {
    match name {
        "one_point" => vec![0., 0., 0., 0.],
        "coincident" => vec![1., 1., 1., 0.1, 1., 1., 1., 0.3],
        "collinear" => vec![
            0., 0., 0., 0., 1., 0., 0., 0., 2., 0., 0., 0., 5., 0., 0., 0.5,
        ],
        "coplanar_grid" => {
            let mut g = Vec::new();
            for x in 0..6 {
                for y in 0..6 {
                    g.extend_from_slice(&[x as f64, y as f64, 0., 0.]);
                }
            }
            g
        }
        "uniform_400" => cube(400, 1, 0.0, 1.0, 0.0),
        "uniform_weighted_400" => cube(400, 2, 0.002, 1.0, 0.0),
        "hidden_heavy_400" => cube(400, 3, 0.05, 1.0, 0.0),
        "cubic_5" => lattice(5, 0),
        "fcc_6" => lattice(6, 1),
        "two_clusters" => {
            let mut a = cube(120, 4, 0.0, 1.0, 0.0);
            a.extend(cube(120, 5, 0.0, 1.0, 1000.0));
            a
        }
        "huge_weights_inf" => cube(30, 30, 1e200, 1.0, 0.0),
        "uniform_3000" => cube(3000, 6, 0.0, 1.0, 0.0),
        other => panic!("unknown input {other}"),
    }
}

/// The recorder's canonical digest of a diagram (see
/// archive/cpp:test/native/record_alpha_gudhi.cpp).
fn canonical(pairs: impl Iterator<Item = (u32, f64, f64)>) -> (u64, usize) {
    let zero = |x: f64| if x == 0.0 { 0.0 } else { x };
    let mut h0: Vec<(f64, f64)> = Vec::new();
    let mut rest: Vec<(u32, f64, f64)> = Vec::new();
    let mut count = 0;
    for (d, b, e) in pairs {
        count += 1;
        if d == 0 {
            h0.push((zero(b), zero(e)));
        } else {
            rest.push((d, b, e));
        }
    }
    h0.sort_by(|x, y| {
        x.0.partial_cmp(&y.0)
            .unwrap()
            .then(x.1.partial_cmp(&y.1).unwrap())
    });
    rest.sort_by(|x, y| {
        x.0.cmp(&y.0)
            .then(x.1.partial_cmp(&y.1).unwrap())
            .then(x.2.partial_cmp(&y.2).unwrap())
            .then(x.1.to_bits().cmp(&y.1.to_bits()))
            .then(x.2.to_bits().cmp(&y.2.to_bits()))
    });
    let mut h = Fnv::new();
    h.u64(h0.len() as u64);
    for (b, e) in &h0 {
        h.f64(*b);
        h.f64(*e);
    }
    h.u64(rest.len() as u64);
    for (d, b, e) in &rest {
        h.u64(u64::from(*d));
        h.f64(*b);
        h.f64(*e);
    }
    (h.0, count)
}

fn canonical_of(dg: &Diagram) -> (u64, usize) {
    canonical(dg.pairs().iter().map(|p| (p.dimension, p.birth, p.death)))
}

/// The recorder's digest of the order (and values) of what `cut` keeps.
fn order_line(coords: &[f64], cut: f64) -> (u64, usize) {
    let f = weighted_alpha_filtration(coords).unwrap();
    let o = filtration_order(&f, cut, 3).unwrap();
    let mut h = Fnv::new();
    h.u64(o.order.len() as u64);
    for &id in &o.order {
        let (d, i) = o.locate(id);
        h.u64(d as u64 + 1);
        for &v in &f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)] {
            h.u64(u64::from(v));
        }
        h.f64(f.values[d][i]);
    }
    (h.0, o.order.len())
}

/// The canonical digest of the pairs of what `cut` keeps over Z/`field`.
fn pairs_line(coords: &[f64], cut: f64, field: i32) -> (u64, usize) {
    let filtration = weighted_alpha_filtration(coords).unwrap();
    let order = filtration_order(&filtration, cut, 3).unwrap();
    let bulk = Bulk { filtration, order };
    canonical_of(&bulk.persistence(field).unwrap())
}

/// Prints the `order` and `pairs` lines as the Rust computes them now (for
/// the deliberate re-record of 2026-10-17).
#[test]
#[ignore = "re-record helper: prints the order and pairs lines"]
fn print_order_and_pairs_lines() {
    let rows = rows(FIXTURE);
    let mut coords = Vec::new();
    for r in &rows {
        match r[0] {
            "input" => coords = alpha_input(r[1]),
            "order" => {
                let (h, n) = order_line(&coords, bits_f64(r[2]));
                println!("order\t{}\t{}\t{h:016x}\t{n}", r[1], r[2]);
            }
            "pairs" => {
                let (h, n) = pairs_line(&coords, bits_f64(r[2]), r[3].parse().unwrap());
                println!("pairs\t{}\t{}\t{}\t{h:016x}\t{n}", r[1], r[2], r[3]);
            }
            _ => {}
        }
    }
}

#[test]
fn alpha_order_and_pairs_match_gudhi() {
    let rows = rows(FIXTURE);
    let (mut orders, mut diagrams) = (0, 0);
    let mut current: Option<(String, Vec<f64>)> = None;
    for r in &rows {
        match r[0] {
            "input" => {
                let coords = alpha_input(r[1]);
                assert_eq!(coords.len() / 4, r[2].parse::<usize>().unwrap());
                assert_eq!(
                    coords_digest(&coords),
                    hex64(r[3]),
                    "{}: the input generator drifted",
                    r[1]
                );
                current = Some((r[1].to_string(), coords));
            }
            "order" => {
                let (name, coords) = current.as_ref().unwrap();
                assert_eq!(name, r[1]);
                let cut = bits_f64(r[2]);
                assert_eq!(
                    order_line(coords, cut),
                    (hex64(r[3]), r[4].parse().unwrap()),
                    "{name} at {cut:e}"
                );
                orders += 1;
            }
            "pairs" => {
                let (name, coords) = current.as_ref().unwrap();
                assert_eq!(name, r[1]);
                let cut = bits_f64(r[2]);
                let field: i32 = r[3].parse().unwrap();
                assert_eq!(
                    pairs_line(coords, cut, field),
                    (hex64(r[4]), r[5].parse().unwrap()),
                    "{name} at {cut:e} over Z/{field}"
                );
                diagrams += 1;
            }
            _ => {}
        }
    }
    assert_eq!((orders, diagrams), (25, 100));
    assert_eq!(
        FIXTURE
            .lines()
            .filter(|l| l.starts_with("# before "))
            .count(),
        DELIBERATE_LINES
    );
}

/// The evidence of the re-record: every value of every input within the
/// contract of the exact reference (`tests/exact_reference/`), the exact
/// sweep monotone (no repair needed).
#[test]
fn gudhi_inputs_are_within_the_contract() {
    for r in rows(FIXTURE).iter().filter(|r| r[0] == "input") {
        let coords = alpha_input(r[1]);
        let f = weighted_alpha_filtration(&coords).unwrap();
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
        let repairs = exact_reference::check_alpha_values(
            &coords,
            &cx,
            [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
        )
        .unwrap_or_else(|e| panic!("{}: {e}", r[1]));
        assert_eq!(repairs, 0, "{}", r[1]);
    }
}

struct Explicit {
    dims: Vec<u8>,
    values: Vec<f64>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

fn list<T: std::str::FromStr>(s: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    if s.is_empty() {
        return Vec::new();
    }
    s.split(',').map(|x| x.parse().unwrap()).collect()
}

fn explicit_complexes() -> Vec<(String, Explicit, Vec<Vec<&'static str>>)> {
    let rows = rows(FIXTURE);
    let mut out: Vec<(String, Explicit, Vec<Vec<&str>>)> = Vec::new();
    for r in rows {
        match r[0] {
            "complex" => out.push((
                r[1].to_string(),
                Explicit {
                    dims: list(r[2]),
                    values: bits_list(r[3]),
                    offsets: list(r[4]),
                    facets: list(r[5]),
                },
                Vec::new(),
            )),
            "xpairs" => {
                let last = out.last_mut().unwrap();
                assert_eq!(last.0, r[1]);
                last.2.push(r);
            }
            _ => {}
        }
    }
    out
}

fn diagram(cx: &Explicit, field: i32) -> Diagram {
    let flat = FlatComplex::cellular(&cx.dims, &cx.values, &cx.offsets, &cx.facets).unwrap();
    persistence_diagram(&flat, field).unwrap()
}

#[test]
fn explicit_complex_pairs_match_gudhi() {
    let complexes = explicit_complexes();
    assert_eq!(complexes.len(), 13);
    let mut n = 0;
    for (name, cx, recorded) in &complexes {
        assert!(!recorded.is_empty());
        for r in recorded {
            let field: i32 = r[2].parse().unwrap();
            assert_eq!(
                canonical_of(&diagram(cx, field)),
                (hex64(r[3]), r[4].parse().unwrap()),
                "{name} over Z/{field}"
            );
            n += 1;
        }
    }
    assert_eq!(n, 13 * 4 + 1, "Z/46337 on rp2_3 included");
}

/// RP^2: Betti numbers 1, 1, 1 over Z/2 and 1, 0, 0 over Z/3, so the
/// essential classes differ (the torsion case does what it is there for).
#[test]
fn torsion_of_the_projective_plane() {
    let complexes = explicit_complexes();
    let (_, rp2, _) = complexes.iter().find(|c| c.0 == "rp2_1").unwrap();
    let essential = |dg: &Diagram| -> Vec<u32> {
        dg.pairs()
            .iter()
            .filter(|p| p.death.is_infinite())
            .map(|p| p.dimension)
            .collect()
    };
    assert_eq!(essential(&diagram(rp2, 2)), vec![0, 1, 2]);
    assert_eq!(essential(&diagram(rp2, 3)), vec![0]);
}
