//! The planar coupled alpha complex `tda_core::coupled_alpha`, the Rust port
//! of the C++ builder `coupled_alpha_complex_2d`
//! (archive/cpp:test/native/coupled_alpha_2d.hpp until the port,
//! archive/cpp:test/native/coupled_alpha_2d.hpp since), which computed in
//! `long double`: IEEE binary128 in the Emscripten module. The port computes
//! in a software binary128 (`coupled_alpha::binary128`).
//!
//! ORACLES
//!  * The C++ builder through the public API of @topolab/tda-wasm 0.3:
//!    tests/fixtures/coupled_alpha/cases.txt, recorded by generate.mjs in that
//!    folder (provenance in its README.md) from a build of main at c1dc2de7.
//!    84 calls: the shapes of test/coupled_alpha.test.mjs, coincident points,
//!    ±0, collinear, grid and cocircular points, two hexagon rings, 60 seeded
//!    clouds of ten kinds (uniform, scaled by 10^±30, grids, near-collinear,
//!    near-cocircular, ulp-near duplicates, parallel rows, clusters with far
//!    points, translated by 1e8, at 1e-150), 24 points in dimension 3, and the
//!    refusals. Each complex as the API returned it, every value bit.
//!  * The module's binary128 operations: tests/fixtures/coupled_alpha/
//!    binary128_ops.txt, 6,720 operand pairs (80 of each operation and
//!    operand class: ties, cancellation, exponent gaps, subnormal and
//!    overflowing results, NaN, ±∞, ±0) with the result an Emscripten build
//!    linked like the module computed
//!    (archive/cpp:test/native/coupled_alpha_oracle).
//!  * The first 500 point sets of the differential corpus (seed 20261001;
//!    3 to 13 points of ten kinds, including huge coordinates whose births
//!    overflow): tests/fixtures/coupled_alpha/differential.txt, the inputs
//!    with a hash of the Emscripten build's output (every simplex mask and
//!    value bit, or the refusal).
//!  * Outside `cargo test` (it needed Emscripten), before the drivers moved
//!    to archive/cpp: the same oracles on 22,000,000 operand pairs and on
//!    200,161 point sets with 11.5 million simplices
//!    (examples/coupled_alpha_differential.rs, run by
//!    archive/cpp:test/native/coupled_alpha_oracle/run.sh), every bit equal.
//!  * Closed forms: births of a square around its centre.
//!
//! FAILURE LIST. "how" names the test that catches it.
//!  C1  a simplex missing, extra, or valued differently from the C++ builder
//!      in any bit, or in another order after the documented ordering
//!      ............. fixtures_reproduced, differential_sample_matches_the_module
//!  C2  a refusal with another kind or message ............. fixtures_reproduced,
//!                                                            refusals_keep_the_messages
//!  C3  binary128 arithmetic not correctly rounded, NaN conventions not the
//!      module's, or musl's hypotl not followed operation for operation
//!      ............................. binary128_matches_the_module,
//!                     fixtures_reproduced, differential_sample_matches_the_module
//!  C4  the closed-form births of a symmetric configuration are off
//!      ..................................................... square_closed_forms
//!  C5  a face valued above its coface (the builder raises values to their
//!      facets') ......................... fixtures_reproduced (Require below)
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::fs;
use std::path::Path;

use tda_core::complex::{Complex, Monotonicity};
use tda_core::coupled_alpha::binary128::F128;
use tda_core::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};

struct Case {
    name: String,
    points: Vec<f64>,
    colors: Vec<f64>,
    cutoff: f64,
    maxdim: i32,
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    values: Vec<u64>,
    error: Option<(String, String)>,
}

fn bits(token: &str) -> u64 {
    u64::from_str_radix(token, 16).unwrap_or_else(|_| panic!("bad hex {token}"))
}

fn read_cases() -> Vec<Case> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/coupled_alpha/cases.txt");
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("tda-wasm coupled alpha fixtures, format 1")
    );
    let mut cases = Vec::new();
    let mut case: Option<Case> = None;
    for line in lines {
        if line.starts_with('#') {
            continue;
        }
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        let words = || rest.split_whitespace();
        match key {
            "case" => {
                case = Some(Case {
                    name: rest.to_string(),
                    points: vec![],
                    colors: vec![],
                    cutoff: 0.0,
                    maxdim: 0,
                    vertices: vec![],
                    offsets: vec![],
                    values: vec![],
                    error: None,
                })
            }
            "end" => cases.push(case.take().unwrap()),
            _ => {
                let c = case.as_mut().unwrap();
                match key {
                    "how" => {}
                    "points" => c.points = words().map(|w| f64::from_bits(bits(w))).collect(),
                    "colors" => c.colors = words().map(|w| w.parse().unwrap()).collect(),
                    "cutoff" => c.cutoff = f64::from_bits(bits(rest)),
                    "maxdim" => c.maxdim = rest.parse().unwrap(),
                    "vertices" => c.vertices = words().map(|w| w.parse().unwrap()).collect(),
                    "offsets" => c.offsets = words().map(|w| w.parse().unwrap()).collect(),
                    "values" => c.values = words().map(bits).collect(),
                    "error" => {
                        let (kind, message) = rest.split_once(' ').unwrap();
                        c.error = Some((kind.to_string(), message.to_string()));
                    }
                    other => panic!("unknown key {other}"),
                }
            }
        }
    }
    cases
}

/// A complex as the API returns it: vertices, offsets and value bits.
type Arrays = (Vec<i32>, Vec<u32>, Vec<u64>);

/// The port's complex in the documented order, as the API returns it.
fn ordered(case: &Case) -> Result<Arrays, CoupledAlphaError> {
    let s = coupled_alpha_complex_2d(&case.points, &case.colors, case.cutoff, case.maxdim)?;
    // Require: the builder's values never put a face above a coface.
    let mut c = Complex::from_flat_with(&s.vertices, &s.offsets, &s.values, Monotonicity::Require)
        .unwrap_or_else(|e| panic!("{}: {e}", case.name));
    c.prepare(true, false).unwrap();
    Ok((
        c.vertices().to_vec(),
        c.offsets().to_vec(),
        c.values().iter().map(|v| v.to_bits()).collect(),
    ))
}

#[test]
fn fixtures_reproduced() {
    let cases = read_cases();
    assert_eq!(cases.len(), 84);
    let (mut complexes, mut simplices, mut refusals) = (0, 0, 0);
    for case in &cases {
        match &case.error {
            None => {
                let (vertices, offsets, values) =
                    ordered(case).unwrap_or_else(|e| panic!("{}: {e}", case.name));
                assert_eq!(vertices, case.vertices, "{}: vertices", case.name);
                assert_eq!(offsets, case.offsets, "{}: offsets", case.name);
                assert_eq!(values, case.values, "{}: value bits", case.name);
                complexes += 1;
                simplices += values.len();
            }
            // The engine's own refusal (a JavaScript Error, not an argument check).
            Some((kind, message)) if kind == "Error" => {
                let err = ordered(case).expect_err(&case.name);
                assert_eq!(
                    err,
                    CoupledAlphaError::Overflow(message.clone()),
                    "{}",
                    case.name
                );
                refusals += 1;
            }
            // Refused by the TypeScript checks before the engine runs.
            Some(_) => {}
        }
    }
    assert_eq!((complexes, simplices, refusals), (77, 5154, 1));
}

/// One binary128 operation as the differential driver numbers and encodes it.
fn apply(op: &str, a: u128, b: u128) -> u128 {
    let (x, y) = (F128::from_bits(a), F128::from_bits(b));
    match op {
        "add" => (x + y).to_bits(),
        "sub" => (x - y).to_bits(),
        "mul" => (x * y).to_bits(),
        "div" => (x / y).to_bits(),
        "sqrt" => x.sqrt().to_bits(),
        "hypot" => x.hypot(y).to_bits(),
        "from_f64" => F128::from_f64(f64::from_bits(a as u64)).to_bits(),
        "to_f64" => u128::from(x.to_f64().to_bits()),
        "compare" => {
            u128::from(x.lt(y))
                | u128::from(x.equals(y)) << 1
                | u128::from(x.gt(y)) << 2
                | u128::from(x.lt(y) || x.equals(y)) << 3
                | u128::from(x.ge(y)) << 4
                | u128::from(x.compare(y).is_none()) << 5
        }
        "fabs" => x.abs().to_bits(),
        "isfinite" => u128::from(x.is_finite()),
        other => panic!("unknown operation {other}"),
    }
}

#[test]
fn binary128_matches_the_module() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/coupled_alpha/binary128_ops.txt");
    let text = fs::read_to_string(path).unwrap();
    let mut count = 0;
    for line in text.lines() {
        let w: Vec<&str> = line.split(' ').collect();
        let hex = |t: &str| u128::from_str_radix(t, 16).unwrap();
        let (a, b, want) = (hex(w[1]), hex(w[2]), hex(w[3]));
        assert_eq!(apply(w[0], a, b), want, "{line}");
        count += 1;
    }
    assert_eq!(count, 6720);
}

/// FNV-1a, 64 bits, as the differential driver hashes an output record.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

#[test]
fn differential_sample_matches_the_module() {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/coupled_alpha/differential.txt");
    let text = fs::read_to_string(path).unwrap();
    let mut count = 0;
    for (k, line) in text.lines().enumerate() {
        let w: Vec<&str> = line.split(' ').collect();
        let n: usize = w[0].parse().unwrap();
        let max_dim: i32 = w[1].parse().unwrap();
        let cutoff = f64::from_bits(bits(w[2]));
        let coords: Vec<f64> = w[3..3 + 2 * n]
            .iter()
            .map(|t| f64::from_bits(bits(t)))
            .collect();
        let colors: Vec<f64> = w[3 + 2 * n..3 + 3 * n]
            .iter()
            .map(|t| t.parse().unwrap())
            .collect();
        let want = bits(w[3 + 3 * n]);
        // The driver's output record: status, then the simplices (vertex mask,
        // value) in the builder's order, or the message.
        let mut out = Vec::new();
        match coupled_alpha_complex_2d(&coords, &colors, cutoff, max_dim) {
            Ok(s) => {
                out.extend_from_slice(&0i32.to_le_bytes());
                out.extend_from_slice(&(s.values.len() as u32).to_le_bytes());
                for i in 0..s.values.len() {
                    let vertices = &s.vertices[s.offsets[i] as usize..s.offsets[i + 1] as usize];
                    let mask = vertices.iter().fold(0u32, |m, &v| m | 1 << v);
                    out.extend_from_slice(&mask.to_le_bytes());
                    out.extend_from_slice(&s.values[i].to_le_bytes());
                }
            }
            Err(e) => {
                let status: i32 = if matches!(e, CoupledAlphaError::InvalidArgument(_)) {
                    1
                } else {
                    2
                };
                let m = e.to_string();
                out.extend_from_slice(&status.to_le_bytes());
                out.extend_from_slice(&(m.len() as u32).to_le_bytes());
                out.extend_from_slice(m.as_bytes());
            }
        }
        assert_eq!(fnv1a(&out), want, "record {k} ({n} points)");
        count += 1;
    }
    assert_eq!(count, 500);
}

#[test]
fn refusals_keep_the_messages() {
    let invalid = |m: &str| {
        Err(CoupledAlphaError::InvalidArgument(format!(
            "coupled_alpha_complex_2d: {m}"
        )))
    };
    let inf = f64::INFINITY;
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, 0.0, 1.0], &[0.0], inf, 3),
        invalid("expected [x,y] per binary color")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0; 50], &[0.0; 25], inf, 3),
        invalid("at most 24 labelled points")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, 0.0], &[0.0], f64::NAN, 3),
        invalid("squared radius must be non-negative")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, 0.0], &[0.0], -1.0, 3),
        invalid("squared radius must be non-negative")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, 0.0], &[0.0], inf, -1),
        invalid("skeleton dimension must be 0..3")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, f64::NAN], &[0.0], inf, 3),
        invalid("coordinates must be finite")
    );
    assert_eq!(
        coupled_alpha_complex_2d(&[0.0, 0.0], &[2.0], inf, 3),
        invalid("colors must be 0 or 1, got 2.000000 at point 0")
    );
    for (c, text) in [
        (f64::NEG_INFINITY, "-inf"),
        (f64::INFINITY, "inf"),
        (f64::NAN, "nan"),
        (-f64::NAN, "-nan"),
    ] {
        assert_eq!(
            coupled_alpha_complex_2d(&[0.0, 0.0, 1.0, 1.0], &[0.0, c], inf, 3),
            invalid(&format!("colors must be 0 or 1, got {text} at point 1"))
        );
    }
    assert_eq!(
        coupled_alpha_complex_2d(&[], &[], inf, 3).unwrap().values,
        Vec::<f64>::new()
    );
}

#[test]
fn square_closed_forms() {
    // Four survivors on a square around one deleted centre point.
    let coords = [1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0, 0.0, 0.0];
    let s =
        coupled_alpha_complex_2d(&coords, &[0.0, 0.0, 0.0, 0.0, 1.0], f64::INFINITY, 2).unwrap();
    let value = |v: &[i32]| {
        (0..s.values.len())
            .find(|&k| &s.vertices[s.offsets[k] as usize..s.offsets[k + 1] as usize] == v)
            .map(|k| s.values[k])
    };
    assert_eq!(s.values.len(), 25);
    assert_eq!(value(&[0, 1]), Some(0.5));
    assert_eq!(value(&[0, 1, 2]), Some(1.0));
    assert_eq!(value(&[0, 4]), Some(0.25));
    assert_eq!(value(&[0, 1, 4]), Some(0.5));
}
