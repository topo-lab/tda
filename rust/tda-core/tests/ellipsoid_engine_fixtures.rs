//! The Rust ellipsoids and Rips-type ellipsoid complex against cases of the
//! native differential recorded from the C++ (`test/fixtures/ellipsoid_rust/
//! engine.txt`, written by
//! `archive/cpp:benchmarks/rust_ellipsoid/differential.cpp record 40`, with
//! musl's `hypot` as the module had it): 400 seeded clouds, 40 from each of
//! the differential's ten categories; clouds whose cutoff is exactly one of
//! their edge values (balls on integer grids, where the pruning bound equals
//! the birth, and seeded clouds); and the edge cases, with the engine's own
//! refusals, which the TypeScript checks keep from the API. It pins, without
//! the C++, what only the differential did before: the neighbour tie rule,
//! the solver's convergence test, the cutoff and the pruning bound at
//! equality, and the refusal texts (review 17, E1 and E2). Outputs are
//! compared through a 64-bit FNV-1a hash of their bits (the same bytes, in
//! the same order, as the recorder hashed).
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::fs;
use std::path::PathBuf;

use tda_core::ellipsoid::{self, Error};

const FORMAT: &str = "tda-wasm ellipsoid engine cases, format 1";

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
    fn bytes(&mut self, b: &[u8]) {
        for &x in b {
            self.0 ^= u64::from(x);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    fn doubles(&mut self, v: &[f64]) {
        for x in v {
            self.bytes(&x.to_bits().to_le_bytes());
        }
    }
}

fn num(s: &str) -> f64 {
    s.parse().unwrap_or_else(|_| panic!("not a number: {s}"))
}

fn kind(e: &Error) -> &'static str {
    match e {
        Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
        Error::Invalid(_) => "invalid",
        Error::Failed(_) => "failed",
        Error::TooLarge(_) => "toolarge",
    }
}

/// `ok <hash> <count>` or `error <kind> <message>` against a result.
fn check(name: &str, what: &str, want: &str, got: Result<(u64, usize), Error>) {
    match (want.split_once(' ').unwrap(), got) {
        (("ok", rest), Ok((h, n))) => assert_eq!(format!("{h:016x} {n}"), rest, "{name}: {what}"),
        (("error", rest), Err(e)) => {
            let (k, message) = rest.split_once(' ').unwrap();
            assert_eq!((kind(&e), e.message()), (k, message), "{name}: {what}");
        }
        (w, g) => panic!("{name}: {what}: recorded {w:?}, got {:?}", g.map(|x| x.1)),
    }
}

#[test]
fn the_ellipsoid_builders_reproduce_the_recorded_differential_cases() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../test/fixtures/ellipsoid_rust/engine.txt");
    let text = fs::read_to_string(&path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(lines.next(), Some(FORMAT));
    let (mut cases, mut refusals) = (0, 0);
    let mut name = "";
    let (mut d, mut args, mut points) = (0i32, Vec::new(), Vec::new());
    for line in lines {
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "case" => name = rest,
            "d" => d = rest.parse().unwrap(),
            "args" => args = rest.split(' ').map(num).collect(),
            "points" => points = rest.split_whitespace().map(num).collect(),
            "geometry" => {
                let g = ellipsoid::geometry(&points, d, args[0] as i32, args[1]).map(|flat| {
                    let mut h = Fnv::new();
                    h.doubles(&flat);
                    let stride = (2 * d.max(1) + d * d) as usize;
                    (h.0, flat.len() / stride)
                });
                if rest.starts_with("error") {
                    refusals += 1;
                }
                check(name, "geometry", rest, g);
            }
            "rips" => {
                let r = ellipsoid::rips_complex(
                    &points,
                    d,
                    args[0] as i32,
                    args[1],
                    args[2] as i32,
                    args[3],
                )
                .map(|mut c| {
                    c.prepare(true, false).unwrap();
                    let mut h = Fnv::new();
                    h.doubles(c.values());
                    for o in c.offsets() {
                        h.bytes(&o.to_le_bytes());
                    }
                    for v in c.vertices() {
                        h.bytes(&v.to_le_bytes());
                    }
                    (h.0, c.values().len())
                });
                check(name, "rips", rest, r);
                cases += 1;
            }
            _ => panic!("unknown line {key}"),
        }
    }
    assert_eq!(cases, 471);
    assert!(refusals >= 15, "{refusals} refusals");
}
