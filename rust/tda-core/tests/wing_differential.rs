//! Seeded cases of the native differential (`benchmarks/rust_wing`) with the
//! outputs the C++ wing builder gave them, replayed without the C++:
//! `test/fixtures/wing_rust/differential.txt`, written by
//! `benchmarks/rust_wing/differential record` from the header
//! `archive/cpp:test/native/wing_complex.hpp` and the module glue it replaced
//! (its `sin` and `cos` the libm crate's, as musl's were in the module), then
//! filtered to the cases that matter (see the file's header).
//!
//! It pins what the API oracle (`wing_fixtures.rs`) cannot reach: the
//! thresholds that only bulk inputs touch (the curvature clamp 1e6, the
//! vertex-edge determinant guard 1e-14, the parallelogram slop 1e-4, the
//! q = 0 parallel-ray guard, the coincidence distance 1e-14, the inclusive
//! cutoff) and the engine's refusals below the TypeScript checks (normals of
//! the wrong length, k of 1, 2.5, NaN or 1e10, out-of-range q and theta,
//! NaN and non-positive cutoffs).
//!
//! Format: `case <id> <group>`, then `points`, `normals` (IEEE bits in hex),
//! `args <q> <theta> <max_simplex_dim> <max_eps>`, then for the complex and
//! for the geometry either `ok <count> <FNV-1a 64 of the bits>` or
//! `error <class> <message>`, and `end`. The complex's hash covers its
//! dimensions, value bits, offsets and vertices in the documented order; the
//! geometry's, its 19 doubles a point. `WING_DIFFERENTIAL=<file>` replays
//! another file of the same format (a larger pool) instead.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::fs;
use std::path::PathBuf;

use tda_core::wing;
use tda_core::Error;

const FORMAT: &str = "tda-wasm wing differential, format 1";

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(1_469_598_103_934_665_603)
    }
    fn bytes(&mut self, b: &[u8]) {
        for &x in b {
            self.0 ^= u64::from(x);
            self.0 = self.0.wrapping_mul(1_099_511_628_211);
        }
    }
}

fn doubles(s: &str) -> Vec<f64> {
    s.split_whitespace()
        .map(|h| f64::from_bits(u64::from_str_radix(h, 16).expect("hex bits")))
        .collect()
}

fn refusal(e: &Error) -> String {
    match e {
        Error::InvalidInput(m) => format!("error RangeError {m}"),
        other => format!("error Error {other}"),
    }
}

fn complex_line(points: &[f64], normals: &[f64], q: f64, theta: f64, dim: i32, eps: f64) -> String {
    match wing::complex(points, q, theta, normals, dim, eps) {
        Err(e) => refusal(&e),
        Ok(mut c) => {
            c.prepare(true, false).unwrap();
            let mut h = Fnv::new();
            h.bytes(c.dims());
            for v in c.values() {
                h.bytes(&v.to_bits().to_le_bytes());
            }
            for o in c.offsets() {
                h.bytes(&o.to_le_bytes());
            }
            for v in c.vertices() {
                h.bytes(&v.to_le_bytes());
            }
            format!("ok {} {:016x}", c.len(), h.0)
        }
    }
}

fn geometry_line(points: &[f64], normals: &[f64], q: f64, theta: f64) -> String {
    match wing::geometry(points, q, theta, normals) {
        Err(e) => refusal(&e),
        Ok(g) => {
            let mut h = Fnv::new();
            for v in &g {
                h.bytes(&v.to_bits().to_le_bytes());
            }
            format!("ok {} {:016x}", g.len(), h.0)
        }
    }
}

#[test]
fn the_recorded_differential_cases_replay_without_the_cpp() {
    let path = std::env::var_os("WING_DIFFERENTIAL")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("../../test/fixtures/wing_rust/differential.txt")
        });
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(lines.next(), Some(FORMAT));
    let (mut cases, mut refusals, mut failed) = (0usize, 0usize, Vec::new());
    let (mut id, mut points, mut normals, mut args) = (String::new(), vec![], vec![], vec![]);
    let mut want_complex = String::new();
    for line in lines {
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "case" => id = rest.to_owned(),
            "points" => points = doubles(rest),
            "normals" => normals = doubles(rest),
            "args" => args = rest.split_whitespace().map(str::to_owned).collect(),
            "complex" => want_complex = rest.to_owned(),
            "geometry" => {
                let q = doubles(&args[0])[0];
                let theta = doubles(&args[1])[0];
                let dim: i32 = args[2].parse().unwrap();
                let eps = doubles(&args[3])[0];
                let got_c = complex_line(&points, &normals, q, theta, dim, eps);
                let got_g = geometry_line(&points, &normals, q, theta);
                if got_c != want_complex || got_g != rest {
                    eprintln!(
                        "case {id}: complex {got_c} (want {want_complex}), geometry {got_g} (want {rest})"
                    );
                    failed.push(id.split_whitespace().next().unwrap().to_owned());
                }
                refusals += usize::from(want_complex.starts_with("error"))
                    + usize::from(rest.starts_with("error"));
            }
            "end" => cases += 1,
            other => panic!("unknown line {other}"),
        }
    }
    eprintln!("{cases} cases, {refusals} refusals replayed");
    assert!(cases >= 100, "{cases} cases");
    assert!(failed.is_empty(), "FAILED ids: {}", failed.join(" "));
}
