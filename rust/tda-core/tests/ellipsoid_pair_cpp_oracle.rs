//! The Rust `finalize_ellipsoid` and `pair_birth` against the C++ they
//! replaced (`archive/cpp:test/native/ellipsoid_complex.hpp`, on branch
//! `archive/cpp` since 2026-10-16), on the pair half of the native
//! differential (`archive/cpp:benchmarks/rust_ellipsoid/differential.cpp`,
//! `checkPairs`), recorded from the C++ alone by
//! `archive/cpp:test/native/record_ellipsoid_pairs.cpp` into
//! `fixtures/ellipsoid/cpp_pairs.txt`: 480 pairs of prescribed ellipsoids
//! (centres, rotations, semi-axis profiles) in the differential's six
//! categories: generic ratios, ratios up to 1e9, minor axes down to 1e-7,
//! identical shapes and frames, centres 1e-8 to 1e-15 apart or coincident,
//! centres 1e6 apart at tolerance 1e-12. Every field is compared on its bits:
//! both ellipsoids' shape, inverse and Cholesky factor, the radius, both
//! bounds of the enclosure, mu, the iteration count and the convergence flag;
//! a refusal by its message.

use std::fs;
use std::path::PathBuf;

use tda_core::ellipsoid::{finalize_ellipsoid, pair_birth, Ellipsoid};

const FORMAT: &str = "tda-wasm ellipsoid pair oracle, format 1";

fn hex(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap_or_else(|_| panic!("not hex: {s}")))
}

fn make(dim: usize, v: &[f64]) -> Result<Ellipsoid, String> {
    let mut e = Ellipsoid {
        dim,
        center: v[..dim].to_vec(),
        frame: v[dim..dim + dim * dim].to_vec(),
        semi_axes: v[dim + dim * dim..2 * dim + dim * dim].to_vec(),
        ..Ellipsoid::default()
    };
    finalize_ellipsoid(&mut e).map_err(|e| e.message().to_string())?;
    Ok(e)
}

#[test]
fn the_pair_solver_reproduces_the_recorded_cpp_pairs() {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ellipsoid/cpp_pairs.txt");
    let text = fs::read_to_string(&path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(lines.next(), Some(FORMAT));
    let (mut solved, mut refused) = (0, 0);
    let mut categories = [[0usize; 6]; 2];
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split(' ').collect();
        assert_eq!(h[0], "pair", "{head}");
        let (case, dim, cat) = (
            h[1],
            h[2].parse::<usize>().unwrap(),
            h[3].parse::<usize>().unwrap(),
        );
        let (tol, iters) = (hex(h[4]), h[5].parse::<i32>().unwrap());
        let input: Vec<f64> = lines
            .next()
            .unwrap()
            .strip_prefix("in ")
            .unwrap()
            .split(' ')
            .map(hex)
            .collect();
        let stride = 2 * dim + dim * dim;
        assert_eq!(input.len(), 2 * stride, "case {case}");
        let want = lines.next().unwrap();
        categories[dim - 2][cat] += 1;
        let got =
            make(dim, &input[..stride]).and_then(|a| make(dim, &input[stride..]).map(|b| (a, b)));
        match (want.split_once(' ').unwrap(), got) {
            (("ok", rest), Ok((a, b))) => {
                let fields: Vec<&str> = rest.split(' ').collect();
                let m = dim * dim;
                assert_eq!(fields.len(), 6 * m + 6, "case {case}");
                let mut got_bits = Vec::new();
                for e in [&a, &b] {
                    for mat in [&e.shape, &e.inverse_shape, &e.shape_cholesky] {
                        got_bits.extend(mat.iter().map(|x| x.to_bits()));
                    }
                }
                let p = pair_birth(&a, &b, tol, iters);
                got_bits.extend([p.radius, p.radius_lower, p.radius_upper, p.mu].map(f64::to_bits));
                let want_bits: Vec<u64> = fields[..6 * m + 4]
                    .iter()
                    .map(|s| hex(s).to_bits())
                    .collect();
                if let Some(i) = (0..want_bits.len()).find(|&i| got_bits[i] != want_bits[i]) {
                    panic!(
                        "case {case} (dim {dim}, category {cat}): field {i} is {:e}, recorded {:e}",
                        f64::from_bits(got_bits[i]),
                        f64::from_bits(want_bits[i])
                    );
                }
                assert_eq!(
                    p.iterations.to_string(),
                    fields[6 * m + 4],
                    "case {case}: iterations"
                );
                assert_eq!(
                    if p.converged { "1" } else { "0" },
                    fields[6 * m + 5],
                    "case {case}: converged"
                );
                solved += 1;
            }
            (("error", message), Err(got)) => {
                assert_eq!(got, message, "case {case}");
                refused += 1;
            }
            (w, g) => panic!("case {case}: recorded {w:?}, got {:?}", g.map(|_| ())),
        }
    }
    assert_eq!(solved + refused, 480);
    assert!(refused >= 10, "{refused} refusals");
    for (d, row) in categories.iter().enumerate() {
        for (c, &n) in row.iter().enumerate() {
            assert!(n >= 30, "dim {} category {c}: {n} cases", d + 2);
        }
    }
}
