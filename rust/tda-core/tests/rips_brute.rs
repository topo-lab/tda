//! Randomized comparison of the Rips engine with the brute-force reduction.

mod common;

use common::{assert_same, brute_rips, euclid, Rng};
use tda_core::rips::{rips_from_distance_matrix, rips_from_points, Collapse, RipsOptions};

fn cloud(rng: &mut Rng, n: usize, dim: usize, quantized: bool) -> Vec<f64> {
    (0..n * dim)
        .map(|_| {
            if quantized {
                rng.below(4) as f64
            } else {
                rng.f64()
            }
        })
        .collect()
}

fn check_points(rng: &mut Rng, case: usize) {
    let n = rng.range(1, 11);
    let dim = rng.range(1, 4);
    let quantized = rng.below(3) == 0;
    let pts = cloud(rng, n, dim, quantized);
    let max_dim = rng.range(0, 3);
    let modulus = [2u32, 2, 3, 5, 7][rng.range(0, 4)];
    let dist =
        |i: usize, j: usize| euclid(&pts[i * dim..(i + 1) * dim], &pts[j * dim..(j + 1) * dim]);
    let threshold = match rng.below(4) {
        0 => f64::INFINITY,
        1 if n >= 2 => {
            // exactly an edge length: tests `<=`
            let i = rng.range(0, n - 2);
            let j = rng.range(i + 1, n - 1);
            dist(i, j)
        }
        _ => rng.f64() * if quantized { 4.0 } else { 1.2 },
    };
    let want = brute_rips(n, &dist, threshold, max_dim as u32, i64::from(modulus));
    for collapse in [Collapse::Never, Collapse::Always] {
        let opts = RipsOptions {
            threshold,
            max_dim,
            modulus,
            collapse,
        };
        let got = rips_from_points(&pts, dim, &opts).unwrap();
        assert_same(
            got,
            want.clone(),
            &format!("case {case}: n={n} dim={dim} q={quantized} t={threshold} maxdim={max_dim} p={modulus} {collapse:?} pts={pts:?}"),
        );
    }
}

#[test]
fn rips_points_match_brute_force() {
    let mut rng = Rng(2026);
    for case in 0..1500 {
        check_points(&mut rng, case);
    }
}

#[test]
fn rips_distance_matrix_matches_brute_force() {
    let mut rng = Rng(77);
    for case in 0..800 {
        let n = rng.range(1, 10);
        let max_dim = rng.range(0, 3);
        let modulus = [2u32, 3, 5][rng.range(0, 2)];
        // Random symmetric matrix with ties and some missing edges.
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..i {
                let v = match rng.below(6) {
                    0 => f64::INFINITY,
                    1 | 2 => rng.below(5) as f64,
                    _ => rng.f64() * 5.0,
                };
                m[i * n + j] = v;
                m[j * n + i] = v;
            }
        }
        let threshold = if rng.below(2) == 0 {
            f64::INFINITY
        } else {
            rng.f64() * 5.0
        };
        let mm = m.clone();
        let dist = move |i: usize, j: usize| mm[j * n + i];
        let want = brute_rips(n, &dist, threshold, max_dim as u32, i64::from(modulus));
        for collapse in [Collapse::Never, Collapse::Always] {
            let opts = RipsOptions {
                threshold,
                max_dim,
                modulus,
                collapse,
            };
            let got = rips_from_distance_matrix(&m, n, &opts).unwrap();
            assert_same(
                got,
                want.clone(),
                &format!("case {case}: n={n} t={threshold} maxdim={max_dim} p={modulus} {collapse:?} m={m:?}"),
            );
        }
    }
}

#[test]
fn larger_clouds_match_brute_force() {
    // Fewer, bigger cases: enough simplices for long reduction chains.
    let mut rng = Rng(5);
    for case in 0..60 {
        let n = rng.range(12, 22);
        let dim = rng.range(2, 3);
        let pts = cloud(&mut rng, n, dim, case % 4 == 0);
        let max_dim = if n <= 16 { 2 } else { 1 };
        let modulus = if case % 3 == 0 { 3 } else { 2 };
        let dist =
            |i: usize, j: usize| euclid(&pts[i * dim..(i + 1) * dim], &pts[j * dim..(j + 1) * dim]);
        let threshold = if case % 2 == 0 {
            f64::INFINITY
        } else {
            0.5 + rng.f64()
        };
        let want = brute_rips(n, &dist, threshold, max_dim, modulus);
        for collapse in [Collapse::Never, Collapse::Always] {
            let opts = RipsOptions {
                threshold,
                max_dim: max_dim as usize,
                modulus: modulus as u32,
                collapse,
            };
            let got = rips_from_points(&pts, dim, &opts).unwrap();
            assert_same(
                got,
                want.clone(),
                &format!("case {case} n={n} {collapse:?}"),
            );
        }
    }
}

/// The barycentric subdivision of the 6-vertex projective plane is a flag
/// complex, so it is the Rips complex of its 1-skeleton (edges finite, all
/// other distances infinite). Over Z/2 it has H1 = H2 = Z/2; over Z/3 both
/// vanish. Edge values depend on the face dimensions, so there are finite
/// pairs as well. Torsion is where the coefficient field matters.
#[test]
fn projective_plane_torsion() {
    let tris: [[usize; 3]; 10] = [
        [0, 1, 2],
        [0, 2, 3],
        [0, 3, 4],
        [0, 4, 5],
        [0, 5, 1],
        [1, 2, 4],
        [2, 3, 5],
        [3, 4, 1],
        [4, 5, 2],
        [5, 1, 3],
    ];
    // Faces of RP^2_6 as sorted vertex lists.
    let mut faces: Vec<Vec<usize>> = (0..6).map(|v| vec![v]).collect();
    for t in &tris {
        let mut t = t.to_vec();
        t.sort();
        for (a, b) in [(0, 1), (0, 2), (1, 2)] {
            let e = vec![t[a], t[b]];
            if !faces.contains(&e) {
                faces.push(e);
            }
        }
    }
    for t in &tris {
        let mut t = t.to_vec();
        t.sort();
        faces.push(t);
    }
    assert_eq!(faces.len(), 31);
    let n = faces.len();
    let subset =
        |a: &Vec<usize>, b: &Vec<usize>| a.len() < b.len() && a.iter().all(|x| b.contains(x));
    let mut m = vec![f64::INFINITY; n * n];
    for i in 0..n {
        m[i * n + i] = 0.0;
        for j in 0..n {
            if subset(&faces[i], &faces[j]) || subset(&faces[j], &faces[i]) {
                let (lo, hi) = if faces[i].len() < faces[j].len() {
                    (i, j)
                } else {
                    (j, i)
                };
                m[i * n + j] =
                    (faces[lo].len() + 3 * faces[hi].len()) as f64 + 0.5 * ((lo + hi) % 3) as f64;
            }
        }
    }
    for p in [2u32, 3, 5, 46337, 2_147_483_647] {
        for max_dim in 0..=3usize {
            let mm = m.clone();
            let dist = move |i: usize, j: usize| mm[j * n + i];
            let want = brute_rips(n, &dist, f64::INFINITY, max_dim as u32, i64::from(p));
            if max_dim >= 2 {
                let ess = |d: u32| {
                    want.iter()
                        .filter(|q| q.dim == d && q.death.is_infinite())
                        .count()
                };
                assert_eq!(
                    (ess(1), ess(2)),
                    if p == 2 { (1, 1) } else { (0, 0) },
                    "p={p}"
                );
            }
            for collapse in [Collapse::Never, Collapse::Always] {
                let opts = RipsOptions {
                    threshold: f64::INFINITY,
                    max_dim,
                    modulus: p,
                    collapse,
                };
                assert_same(
                    rips_from_distance_matrix(&m, n, &opts).unwrap(),
                    want.clone(),
                    &format!("rp2 p={p} maxdim={max_dim} {collapse:?}"),
                );
            }
        }
    }
}

/// The point-cloud path finds neighbours with a uniform grid for small
/// thresholds in up to 3 dimensions; the distance-matrix path scans all
/// pairs. Same distances, so the diagrams must be identical. Covers
/// lattices (distances exactly at the threshold), duplicates, large
/// coordinate offsets and thresholds so small that the grid is coarsened.
#[test]
fn grid_neighbour_search_matches_all_pairs() {
    let mut rng = Rng(99);
    for case in 0..60 {
        let n = rng.range(64, 400);
        let dim = rng.range(1, 3);
        let offset = if case % 5 == 0 { 1e6 } else { 0.0 };
        let lattice = case % 3 == 0;
        let pts: Vec<f64> = (0..n * dim)
            .map(|_| {
                offset
                    + if lattice {
                        rng.below(12) as f64 * 0.25
                    } else {
                        rng.f64()
                    }
            })
            .collect();
        let threshold = match case % 4 {
            0 if lattice => 0.25, // exactly the lattice spacing
            1 => 1e-7,            // forces a coarsened grid
            _ => 0.05 + 0.2 * rng.f64(),
        };
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..i {
                let d = euclid(&pts[j * dim..(j + 1) * dim], &pts[i * dim..(i + 1) * dim]);
                m[i * n + j] = d;
                m[j * n + i] = d;
            }
        }
        let opts = RipsOptions {
            threshold,
            max_dim: 1,
            modulus: 2,
            collapse: Collapse::Never,
        };
        let a = rips_from_points(&pts, dim, &opts).unwrap();
        let b = rips_from_distance_matrix(&m, n, &opts).unwrap();
        assert!(!a.is_empty());
        assert_same(
            a,
            b,
            &format!("case {case} n={n} dim={dim} t={threshold} lattice={lattice}"),
        );
    }
}

/// Coefficient fields past the old limit of 251 (the vendored Ripser kept a
/// coefficient in a byte), past GUDHI's 46337, up to 2^31 - 1, the largest
/// field (field.rs, Zp, says why every operation is exact up to it).
///
/// Failure list, written before check_modulus was widened (to 46337 in
/// 2026-10-05, to 2^31 - 1 in 2026-10-10):
///  1. a product of two coefficients overflowing (46336^2 inside u32 but not
///     inside i32; 2147483646^2 inside u64 only) ...... p = 46337, 2^31 - 1
///  2. an inverse wrong for some residue, from the table (p < 2^16) or by
///     Fermat (p >= 2^16) ............... field.rs unit tests, p = 65537, 2^31 - 1
///  3. a sum of two coefficients overflowing u32 (2 (p - 1) < 2^32) ... p = 2^31 - 1
///  4. the sign of a facet (-1 = p - 1) mishandled for large p .... random cases
///  5. the check rejecting a valid prime or accepting 2147483659 ... field.rs unit test, below
///  6. torsion: RP^2 over a large odd prime behaves like Z/3 ... projective_plane_torsion
#[test]
fn large_prime_fields_match_brute_force() {
    let mut rng = Rng(46337);
    for case in 0..300 {
        let n = rng.range(4, 12);
        let dim = rng.range(1, 4);
        let pts = cloud(&mut rng, n, dim, case % 3 == 0);
        let max_dim = rng.range(1, 3);
        let modulus = [257u32, 1009, 46337, 65537, 2_147_483_647][case % 5];
        let dist =
            |i: usize, j: usize| euclid(&pts[i * dim..(i + 1) * dim], &pts[j * dim..(j + 1) * dim]);
        let threshold = if case % 2 == 0 {
            f64::INFINITY
        } else {
            0.4 + rng.f64()
        };
        let want = brute_rips(n, &dist, threshold, max_dim as u32, i64::from(modulus));
        for collapse in [Collapse::Never, Collapse::Always] {
            let opts = RipsOptions {
                threshold,
                max_dim,
                modulus,
                collapse,
            };
            let got = rips_from_points(&pts, dim, &opts).unwrap();
            assert_same(
                got,
                want.clone(),
                &format!("case {case}: n={n} dim={dim} p={modulus} {collapse:?}"),
            );
        }
    }
    let opts = |modulus| RipsOptions {
        threshold: f64::INFINITY,
        max_dim: 1,
        modulus,
        collapse: Collapse::Auto,
    };
    assert!(rips_from_points(&[0.0, 1.0], 1, &opts(46349)).is_ok());
    assert!(rips_from_points(&[0.0, 1.0], 1, &opts(2_147_483_647)).is_ok());
    assert!(rips_from_points(&[0.0, 1.0], 1, &opts(2_147_483_659)).is_err());
    assert!(rips_from_points(&[0.0, 1.0], 1, &opts(46341)).is_err());
}
