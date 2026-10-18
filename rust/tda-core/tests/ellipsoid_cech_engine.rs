//! The Rust ellipsoidal Čech engine (`tda_core::ellipsoid::cech`) against
//! seeded cases of its native differential answered by the C++ oracle alone
//! (`test/fixtures/ellipsoid_rust/cech_engine.txt`, written by
//! `archive/cpp:benchmarks/rust_ellipsoid_cech/differential.cpp record`), so
//! that the comparison survives the C++ leaving the repository:
//!
//! * 404 MIR families (1 to 17 members, both dimensions, the eight categories
//!   of the differential, the (d+1)-subset reduction), every field of the
//!   certificate bit for bit, and the solver's refusals with their texts;
//! * 183 complexes in the header's emission order before halving (count,
//!   an FNV-1a hash of every vertex and value bit, and the full lists for up
//!   to 400 simplices): the differential's first clouds, the clouds on which
//!   mutants of the port first differed, and raw engine calls the module
//!   never makes (budgets, tolerances, iteration caps, tangent dimensions,
//!   floors), with the refusals reachable only that way.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::fs;
use std::path::PathBuf;

use tda_core::ellipsoid::cech::{self, CechOptions, CechSimplices};
use tda_core::ellipsoid::{finalize_ellipsoid, AxesMode, Ellipsoid, Error, Options};

const FORMAT: &str = "tda-wasm ellipsoidal Cech engine oracle, format 1";

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace()
        .map(|t| t.parse().unwrap_or_else(|_| panic!("not a number: {t}")))
        .collect()
}

/// `(kind, message)` of a Rust refusal, kinds as the C++ exceptions: 1
/// `invalid_argument`, 3 `runtime_error`.
fn refusal(e: &Error) -> (u32, String) {
    match e {
        Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
        Error::Invalid(m) => (1, m.clone()),
        Error::Failed(m) => (3, m.clone()),
        Error::TooLarge(m) => (2, m.clone()),
    }
}

fn fnv(s: &CechSimplices) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |x: u64| {
        for b in 0..8 {
            h ^= (x >> (8 * b)) & 0xff;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    for i in 0..s.values.len() {
        let (a, b) = (s.offsets[i] as usize, s.offsets[i + 1] as usize);
        eat((b - a) as u64);
        for &v in &s.vertices[a..b] {
            eat(u64::from(v));
        }
        eat(s.values[i].to_bits());
    }
    h
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

struct Record<'a> {
    head: Vec<&'a str>,
    lines: Vec<(&'a str, &'a str)>,
}

impl<'a> Record<'a> {
    fn get(&self, key: &str) -> Option<&'a str> {
        self.lines.iter().find(|(k, _)| *k == key).map(|&(_, v)| v)
    }
}

fn load(text: &str) -> Vec<Record<'_>> {
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(FORMAT));
    let mut out: Vec<Record<'_>> = Vec::new();
    for line in lines {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        if key == "mir" || key == "cech" {
            out.push(Record {
                head: line.split_whitespace().collect(),
                lines: Vec::new(),
            });
        } else {
            out.last_mut().expect("a record").lines.push((key, rest));
        }
    }
    out
}

fn expect_refusal(r: &Record<'_>, got: &Error, what: &str) {
    let want = r
        .get("!")
        .unwrap_or_else(|| panic!("{what}: unexpected refusal {got}"));
    let (kind, message) = want.split_once(' ').unwrap();
    assert_eq!(
        refusal(got),
        (kind.parse().unwrap(), message.to_owned()),
        "{what}"
    );
}

#[test]
fn the_engine_reproduces_the_cpp_oracle() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../test/fixtures/ellipsoid_rust/cech_engine.txt");
    let text = fs::read_to_string(&path).unwrap();
    let records = load(&text);
    let (mut families, mut certificates, mut complexes, mut listed, mut refusals) = (0, 0, 0, 0, 0);
    for (index, r) in records.iter().enumerate() {
        let what = format!("record {index} ({})", r.head.join(" "));
        if r.head[0] == "mir" {
            families += 1;
            let dim: usize = r.head[1].parse().unwrap();
            let count: usize = r.head[2].parse().unwrap();
            let tolerance: f64 = r.head[3].parse().unwrap();
            let iterations: i32 = r.head[4].parse().unwrap();
            let (c, f, l) = (
                numbers(r.get("c").unwrap()),
                numbers(r.get("f").unwrap()),
                numbers(r.get("l").unwrap()),
            );
            let mut fits = Vec::with_capacity(count);
            let mut failed = None;
            for i in 0..count {
                let mut e = Ellipsoid {
                    dim,
                    center: c[i * dim..(i + 1) * dim].to_vec(),
                    frame: f[i * dim * dim..(i + 1) * dim * dim].to_vec(),
                    semi_axes: l[i * dim..(i + 1) * dim].to_vec(),
                    ..Ellipsoid::default()
                };
                if let Err(e) = finalize_ellipsoid(&mut e) {
                    failed = Some(e);
                    break;
                }
                fits.push(e);
            }
            if let Some(e) = failed {
                expect_refusal(r, &e, &what);
                refusals += 1;
                continue;
            }
            let members: Vec<&Ellipsoid> = fits.iter().collect();
            match cech::mir(&members, tolerance, iterations) {
                Ok(m) => {
                    let want = numbers(r.get("r").unwrap_or_else(|| panic!("{what}: no result")));
                    let mut got = vec![m.radius, m.radius_lower, m.radius_upper];
                    got.extend_from_slice(&m.witness);
                    got.extend_from_slice(&m.weights);
                    got.extend_from_slice(&[
                        m.family_size as f64,
                        f64::from(m.iterations),
                        if m.converged { 1.0 } else { 0.0 },
                    ]);
                    assert_eq!(bits(&got), bits(&want), "{what}");
                    certificates += 1;
                }
                Err(e) => {
                    expect_refusal(r, &e, &what);
                    refusals += 1;
                }
            }
        } else {
            complexes += 1;
            let h = &r.head;
            let dim: usize = h[1].parse().unwrap();
            let max_simplices: usize = h[11].parse().unwrap();
            let opts = CechOptions {
                fit: Options {
                    neighborhood_size: h[2].parse().unwrap(),
                    axes_mode: if h[3] == "0" {
                        AxesMode::FixedRatio
                    } else {
                        AxesMode::PcaSingularValues
                    },
                    axes_ratio: h[4].parse().unwrap(),
                    tangent_dimension: h[5].parse().unwrap(),
                    min_semi_axis: h[6].parse().unwrap(),
                    solver_tolerance: h[7].parse().unwrap(),
                    solver_max_iterations: h[8].parse().unwrap(),
                    max_filtration: h[9].parse().unwrap(),
                },
                max_simplex_dimension: h[10].parse().unwrap(),
                max_simplices: if max_simplices == 0 {
                    usize::MAX
                } else {
                    max_simplices
                },
                mir_tolerance: h[12].parse().unwrap(),
                mir_max_iterations: h[13].parse().unwrap(),
            };
            let points = numbers(r.get("p").unwrap());
            match cech::simplices(&points, dim, &opts) {
                Ok(s) => {
                    let want = r.get("n").unwrap_or_else(|| panic!("{what}: no result"));
                    let (n, hash) = want.split_once(' ').unwrap();
                    assert_eq!(s.values.len(), n.parse::<usize>().unwrap(), "{what}: count");
                    assert_eq!(format!("{:016x}", fnv(&s)), hash, "{what}: hash");
                    if let Some(o) = r.get("o") {
                        let o: Vec<u32> = numbers(o).iter().map(|&x| x as u32).collect();
                        let v: Vec<u32> = numbers(r.get("v").unwrap())
                            .iter()
                            .map(|&x| x as u32)
                            .collect();
                        assert_eq!((&s.offsets, &s.vertices), (&o, &v), "{what}");
                        assert_eq!(
                            bits(&s.values),
                            bits(&numbers(r.get("x").unwrap())),
                            "{what}"
                        );
                        listed += 1;
                    }
                }
                Err(e) => {
                    expect_refusal(r, &e, &what);
                    refusals += 1;
                }
            }
        }
    }
    assert_eq!((families, complexes), (404, 183));
    assert!(certificates >= 390, "{certificates} certificates");
    assert!(listed >= 60, "{listed} complexes listed in full");
    assert!(refusals >= 22, "{refusals} refusals");
}
