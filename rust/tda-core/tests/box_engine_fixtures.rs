//! The Rust box filtration against cases of the native differential recorded
//! from the C++ builder (`test/fixtures/box_rust/engine.txt`, written by
//! `archive/cpp:benchmarks/rust_box/differential.cpp record 60`): 600 seeded
//! clouds, 60 from each of the differential's ten categories (the 1e-200 and
//! 1e150 scales among them, where the growth solver reaches its iteration
//! cap), and its 31 edge cases, the engine's own refusals included. It pins,
//! without the C++, what before only the differential did: the solver's
//! guards, snaps, tie rules and iteration cap (through the boxes of every
//! step), and the refusal texts the TypeScript checks keep from the API
//! (review 17, B2 and B3). Outputs are compared through a 64-bit FNV-1a hash
//! of their bits (the same bytes, in the same order, as the recorder hashed).
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::fs;
use std::path::PathBuf;

use tda_core::boxes::{self, Error};

const FORMAT: &str = "tda-wasm box engine cases, format 1";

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

#[test]
fn the_box_filtration_reproduces_the_recorded_differential_cases() {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../test/fixtures/box_rust/engine.txt");
    let text = fs::read_to_string(&path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(lines.next(), Some(FORMAT));
    let (mut results, mut refusals, mut cap_hits) = (0, 0, 0);
    let mut name = "";
    let (mut d, mut args, mut points) = (0i32, Vec::new(), Vec::new());
    for line in lines {
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "case" => name = rest,
            "d" => d = rest.parse().unwrap(),
            "args" => args = rest.split(' ').map(num).collect(),
            "points" => points = rest.split_whitespace().map(num).collect(),
            "ok" | "error" => {
                let r = boxes::box_filtration(
                    &points,
                    d,
                    args[0],
                    args[1],
                    args[2] as i32,
                    args[3] as i32,
                    args[4] != 0.0,
                );
                if key == "error" {
                    let (kind, message) = rest.split_once(' ').unwrap();
                    let e = r.err().unwrap_or_else(|| panic!("{name}: no refusal"));
                    let got = match e {
                        Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
                        Error::Invalid(_) => "invalid",
                        Error::TooLarge(_) => "toolarge",
                    };
                    assert_eq!((got, e.message()), (kind, message), "{name}");
                    refusals += 1;
                    continue;
                }
                let mut b = r.unwrap_or_else(|e| panic!("{name}: {e}"));
                let want: Vec<&str> = rest.split(' ').collect();
                b.complex.prepare(true, false).unwrap();
                let mut h = Fnv::new();
                h.doubles(&[
                    f64::from(b.dimension),
                    f64::from(b.num_boxes),
                    f64::from(b.num_steps),
                    b.step_size,
                    b.alpha,
                    f64::from(b.max_birth_step),
                    b.num_edges as f64,
                    b.num_expansions as f64,
                    b.num_descent_steps as f64,
                    b.num_iteration_cap_hits as f64,
                ]);
                h.doubles(&b.box_extents);
                h.doubles(b.complex.values());
                for o in b.complex.offsets() {
                    h.bytes(&o.to_le_bytes());
                }
                for v in b.complex.vertices() {
                    h.bytes(&v.to_le_bytes());
                }
                let counts = format!(
                    "{} {} {} {}",
                    b.num_steps,
                    b.num_edges,
                    b.num_iteration_cap_hits,
                    b.complex.values().len()
                );
                assert_eq!(counts, want[1..].join(" "), "{name}: counts");
                assert_eq!(format!("{:016x}", h.0), want[0], "{name}: outputs");
                if b.num_iteration_cap_hits > 0 {
                    cap_hits += 1;
                }
                results += 1;
            }
            _ => panic!("unknown line {key}"),
        }
    }
    assert_eq!(results + refusals, 633);
    assert!(
        refusals >= 22 && cap_hits >= 10,
        "{refusals} refusals, {cap_hits} with cap hits"
    );
}
