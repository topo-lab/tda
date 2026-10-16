//! The eigensolver checks of `archive/cpp:test/native/test_ellipsoid.cpp` (the C++
//! oracle's suite, on branch `archive/cpp` since 2026-10-16), ported to the
//! Rust port of `eigen_symmetric` and `cholesky` (crate-private, hence a unit
//! test), with the C++ inputs, predicates and tolerances. The C++ ran them on
//! its own solver; the Rust gives the same bits on every recorded fit
//! (`tests/ellipsoid_fixtures.rs`), and here meets the same properties.

use super::{cholesky, eigen_symmetric};

/// The C++ test's generator, verbatim.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 as i64) as f64 / i64::MAX as f64
    }
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn eigen_2x2_diagonal_is_sorted_descending() {
    let (mut values, mut vectors) = ([0.0; 3], [0.0; 9]);
    eigen_symmetric(&[1.0, 0.0, 0.0, 4.0], 2, &mut values, &mut vectors);
    assert!(close(values[0], 4.0, 1e-15));
    assert!(close(values[1], 1.0, 1e-15));
    // The dominant direction is e_y, and the sign convention makes it +e_y.
    assert!(close(vectors[0], 0.0, 1e-15));
    assert!(close(vectors[1], 1.0, 1e-15));
}

#[test]
fn eigen_matches_known_2x2() {
    let (mut values, mut vectors) = ([0.0; 3], [0.0; 9]);
    eigen_symmetric(&[2.0, 1.0, 1.0, 2.0], 2, &mut values, &mut vectors);
    assert!(close(values[0], 3.0, 1e-14));
    assert!(close(values[1], 1.0, 1e-14));
    let inv_sqrt2 = 1.0 / 2.0f64.sqrt();
    assert!(close(vectors[0].abs(), inv_sqrt2, 1e-14));
    assert!(close(vectors[1].abs(), inv_sqrt2, 1e-14));
}

#[test]
fn eigen_jacobi_reconstructs_random_symmetric() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    for trial in 0..200 {
        let dim = 2 + trial % 2;
        let mut a = [0.0; 9];
        for i in 0..dim {
            for j in i..dim {
                let x = rng.next();
                a[i * dim + j] = x;
                a[j * dim + i] = x;
            }
        }
        let (mut values, mut vectors) = ([0.0; 3], [0.0; 9]);
        eigen_symmetric(&a, dim, &mut values, &mut vectors);
        for i in 0..dim {
            for j in 0..dim {
                let d: f64 = (0..dim)
                    .map(|k| vectors[i * dim + k] * vectors[j * dim + k])
                    .sum();
                assert!(
                    close(d, if i == j { 1.0 } else { 0.0 }, 1e-13),
                    "trial {trial}"
                );
            }
        }
        for i in 1..dim {
            assert!(values[i - 1] >= values[i], "trial {trial}");
        }
        for i in 0..dim {
            for j in 0..dim {
                let mut sum = 0.0;
                for k in 0..dim {
                    sum += values[k] * vectors[k * dim + i] * vectors[k * dim + j];
                }
                assert!(close(sum, a[i * dim + j], 1e-12), "trial {trial}");
            }
        }
        // Deterministic sign: the largest-magnitude entry of each row is positive.
        for i in 0..dim {
            let mut lead = 0;
            for d in 1..dim {
                if vectors[i * dim + d].abs() > vectors[i * dim + lead].abs() {
                    lead = d;
                }
            }
            assert!(vectors[i * dim + lead] > 0.0, "trial {trial}");
        }
    }
}

#[test]
fn eigen_survives_repeated_and_zero_eigenvalues() {
    let (mut values, mut vectors) = ([0.0; 3], [0.0; 9]);
    eigen_symmetric(
        &[2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0],
        3,
        &mut values,
        &mut vectors,
    );
    for v in values {
        assert!(close(v, 2.0, 1e-14));
    }
    eigen_symmetric(&[1.0; 9], 3, &mut values, &mut vectors);
    assert!(close(values[0], 3.0, 1e-14));
    assert!(close(values[1], 0.0, 1e-14));
    assert!(close(values[2], 0.0, 1e-14));
    for i in 0..3 {
        let n: f64 = (0..3)
            .map(|k| vectors[i * 3 + k] * vectors[i * 3 + k])
            .sum();
        assert!(close(n, 1.0, 1e-13));
    }
}

#[test]
fn eigen_survives_thin_coverage_cases() {
    let cases: [(&str, [f64; 4]); 3] = [
        ("identity", [1.0, 0.0, 0.0, 1.0]),
        ("near_diagonal_b_1e-14", [1.0, 1e-14, 1e-14, 1.0]),
        ("equal_diag_antisymmetric_noise", [1.0, 1e-14, -1e-14, 1.0]),
    ];
    for (name, a) in cases {
        let (mut values, mut vectors) = ([0.0; 3], [0.0; 9]);
        eigen_symmetric(&a, 2, &mut values, &mut vectors);
        for i in 0..2 {
            assert!(values[i].is_finite(), "{name}");
            assert!(close(values[i], 1.0, 2e-14), "{name}");
            let mut n = 0.0;
            for d in 0..2 {
                assert!(vectors[i * 2 + d].is_finite(), "{name}");
                n += vectors[i * 2 + d] * vectors[i * 2 + d];
            }
            assert!(close(n, 1.0, 1e-14), "{name}");
        }
        let cross = vectors[0] * vectors[2] + vectors[1] * vectors[3];
        assert!(close(cross, 0.0, 1e-14), "{name}");
        assert!(values[0] >= values[1], "{name}");
        let s = 0.5 * (a[1] + a[2]);
        let mut l = [0.0; 4];
        assert!(
            cholesky(&[a[0], s, s, a[3]], 2, &mut l),
            "{name}: Cholesky failed"
        );
    }
}
