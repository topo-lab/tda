//! The Rust reducer (`tda_core::persistence`) against GUDHI's
//! `Persistent_cohomology`, as recorded: the checks of the native test
//! `archive/cpp:test/native/test_tree_persistence.cpp` (the C++ reducer, the
//! Rust one's oracle, against GUDHI's C++), which needed GUDHI's headers and
//! was skipped where they were missing, CI included.
//! `fixtures/persistence_gudhi/ cases.txt` holds GUDHI 3.12.0's side (written
//! by `record.py` there, through GUDHI's Python module): the complex GUDHI's
//! simplex tree built from each input and GUDHI's diagram over each field,
//! `persistence_dim_max` on.
//!
//! Per case and field, every reduction (homology, cohomology, auto) of the
//! complex must give GUDHI's diagram as a multiset of (dimension, birth,
//! death) with every bit, a zero of either sign read as one value: since
//! 2026-10-05 the reducer pairs the documented index filtration (value, then
//! dimension, then the vertex lists), not GUDHI's, so where simplices of
//! value -0 and +0 tie, a pair can end on the other zero (the native test
//! made the same allowance in dimension 0, where it compared multisets).
//! Which simplices pair is checked against a plain column reduction by
//! `persistence.rs` (`random_simplicial`) and, on GUDHI's own lists, by
//! `test/exact_simplex_pairs.test.mjs`.
//!
//! Cases: 400 random simplex lists (ties with both zeros, +-infinity, vertex
//! ids dense, negative and near 2^31 - 1, repeated vertices and simplices)
//! over Z/2, Z/3, Z/5, Z/7, Z/11 and every 40th over Z/46337; RP^2 graded
//! and all at once with more components (torsion: Z/2 against the odd
//! fields), where Z/(2^31 - 1), past GUDHI's largest field, must give
//! GUDHI's Z/3 diagram; a Rips-like 2-skeleton where the cohomology path is
//! chosen and a sparse complex where it is not; vertices only; empty.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use tda_core::complex::Complex;
use tda_core::persistence::{
    persistence_diagram, persistence_diagram_auto, persistence_diagram_cohomology,
    top_outnumbers_below, Diagram, FlatComplex,
};

const FIXTURE: &str = include_str!("fixtures/persistence_gudhi/cases.txt");

type Triple = (u32, u64, u64);

struct Case {
    name: String,
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    values: Vec<f64>,
    /// (field, GUDHI's diagram as sorted triples)
    diagrams: Vec<(i32, Vec<Triple>)>,
}

fn bits(hex: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(hex, 16).unwrap())
}

/// The bits of `x`, a zero of either sign as +0.
fn key(x: f64) -> u64 {
    if x == 0.0 {
        0
    } else {
        x.to_bits()
    }
}

fn cases() -> Vec<Case> {
    let mut out: Vec<Case> = Vec::new();
    for line in FIXTURE.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        match t.first().copied() {
            Some("case") => out.push(Case {
                name: t[1].to_string(),
                vertices: Vec::new(),
                offsets: vec![0],
                values: Vec::new(),
                diagrams: Vec::new(),
            }),
            Some("s") => {
                let c = out.last_mut().unwrap();
                c.values.push(bits(t[1]));
                c.vertices
                    .extend(t[2..].iter().map(|v| v.parse::<i32>().unwrap()));
                c.offsets.push(c.vertices.len() as u32);
            }
            Some("field") => {
                let c = out.last_mut().unwrap();
                c.diagrams.push((t[1].parse().unwrap(), Vec::new()));
            }
            Some("p") => {
                let c = out.last_mut().unwrap();
                let d = &mut c.diagrams.last_mut().unwrap().1;
                d.push((t[1].parse().unwrap(), key(bits(t[2])), key(bits(t[3]))));
            }
            _ => {}
        }
    }
    for c in &mut out {
        for (_, d) in &mut c.diagrams {
            d.sort_unstable();
        }
    }
    out
}

fn triples(dg: &Diagram) -> Vec<Triple> {
    let mut t: Vec<Triple> = dg
        .pairs()
        .iter()
        .map(|p| (p.dimension, key(p.birth), key(p.death)))
        .collect();
    t.sort_unstable();
    t
}

fn three_paths(cx: &FlatComplex, p: i32) -> [Vec<Triple>; 3] {
    [
        triples(&persistence_diagram(cx, p).unwrap()),
        triples(&persistence_diagram_cohomology(cx, p).unwrap()),
        triples(&persistence_diagram_auto(cx, p).unwrap()),
    ]
}

#[test]
fn diagrams_are_gudhis() {
    let all = cases();
    assert_eq!(all.len(), 406, "cases in the fixture");
    let mut compared = 0;
    for c in &all {
        if c.values.is_empty() {
            // GUDHI's empty tree has no pair; the Rust core has no complex
            // to view (an empty complex is no input to reduce).
            assert!(c.diagrams.iter().all(|(_, d)| d.is_empty()), "{}", c.name);
            continue;
        }
        let mut complex = Complex::from_flat(&c.vertices, &c.offsets, &c.values)
            .unwrap_or_else(|e| panic!("{}: GUDHI's complex refused: {e}", c.name));
        let view = FlatComplex::from_complex(&mut complex).unwrap();
        for (p, want) in &c.diagrams {
            for (path, got) in ["homology", "cohomology", "auto"]
                .iter()
                .zip(three_paths(&view, *p))
            {
                assert_eq!(&got, want, "{} Z/{p} {path}", c.name);
            }
            compared += 1;
        }
        if c.name.starts_with("rp2_") {
            // 2^31 - 1, past GUDHI's limit: RP^2 has 2-torsion only, so every
            // odd prime gives GUDHI's Z/3 diagram.
            let z3 = &c.diagrams.iter().find(|(p, _)| *p == 3).unwrap().1;
            for got in three_paths(&view, i32::MAX) {
                assert_eq!(&got, z3, "{} Z/(2^31 - 1)", c.name);
            }
            let z2 = &c.diagrams.iter().find(|(p, _)| *p == 2).unwrap().1;
            assert_ne!(z2, z3, "{}: torsion shows over Z/2", c.name);
        }
        if c.name == "flag_30" {
            assert!(top_outnumbers_below(&view), "flag_30 takes cohomology");
        }
        if c.name == "sparse" {
            assert!(!top_outnumbers_below(&view), "sparse takes homology");
        }
    }
    // 400 lists x 5 fields + 10 x Z/46337, RP^2 2 x 3, flag 2, sparse,
    // vertices only.
    assert_eq!(compared, 2010 + 6 + 2 + 1 + 1);
}

#[test]
fn a_held_complex_gives_the_same_diagram_twice() {
    let all = cases();
    for c in all.iter().filter(|c| !c.values.is_empty()).take(40) {
        let mut complex = Complex::from_flat(&c.vertices, &c.offsets, &c.values).unwrap();
        let view = FlatComplex::from_complex(&mut complex).unwrap();
        let first = persistence_diagram(&view, 3).unwrap();
        let second = persistence_diagram(&view, 3).unwrap();
        assert_eq!(first.pairs(), second.pairs(), "{}", c.name);
    }
}

#[test]
fn nan_is_refused() {
    let refused = Complex::from_flat(
        &[0, 1, 0, 1, 2],
        &[0, 1, 2, 4, 5],
        &[0.0, 0.0, 1.0, f64::NAN],
    );
    match refused {
        Err(err) => assert!(err.to_string().contains("NaN"), "{err}"),
        Ok(_) => panic!("a NaN value was accepted"),
    }
}
