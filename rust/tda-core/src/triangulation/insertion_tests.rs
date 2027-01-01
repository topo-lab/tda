//! Equality guard for every wrapper input in the unit and recorded corpora.
use super::*;

pub(super) fn cells<const N: usize>(cells: &[[u32; N]]) -> Vec<[u32; N]> {
    let mut out = cells.to_vec();
    for cell in &mut out {
        cell.sort_unstable();
    }
    out.sort_unstable();
    out
}

pub(super) fn check_3d(c: &[f64], opts: Options3, actual: &Result<RegularTriangulation3, Error>) {
    let baseline = regular_triangulation_3d_with_order(c, opts, InsertionOrder::Spatial);
    let candidate = regular_triangulation_3d_with_order(c, opts, InsertionOrder::Brio);
    match (&baseline, &candidate, actual) {
        (Ok(a), Ok(b), Ok(t)) => {
            assert_eq!(
                cells(&a.tets),
                cells(&b.tets),
                "3D insertion order, {opts:?}: {c:?}"
            );
            assert_eq!(a.hidden, b.hidden, "3D hidden/merged/repeated sites");
            assert_eq!(cells(&t.tets), cells(&a.tets));
            assert_eq!(t.hidden, a.hidden);
        }
        _ => {
            assert_eq!(baseline, candidate, "3D errors");
            assert_eq!(*actual, baseline);
        }
    }
}

pub(super) fn check_2d(c: &[f64], opts: Options2, actual: &Result<RegularTriangulation2, Error>) {
    let baseline = regular_triangulation_2d_with_order(c, opts, InsertionOrder::Spatial);
    let candidate = regular_triangulation_2d_with_order(c, opts, InsertionOrder::Brio);
    match (&baseline, &candidate, actual) {
        (Ok(a), Ok(b), Ok(t)) => {
            assert_eq!(
                cells(&a.tris),
                cells(&b.tris),
                "2D insertion order, {opts:?}: {c:?}"
            );
            assert_eq!(a.hidden, b.hidden, "2D hidden/merged/repeated sites");
            assert_eq!(cells(&t.tris), cells(&a.tris));
            assert_eq!(t.hidden, a.hidden);
        }
        _ => {
            assert_eq!(baseline, candidate, "2D errors");
            assert_eq!(*actual, baseline);
        }
    }
}

#[test]
fn repeated_positions_keep_max_weight_then_smallest_index_in_both_dimensions() {
    for det in [false, true] {
        for dim in [2, 3] {
            let mut c = Vec::new();
            let side = 9usize;
            let count = side.pow(dim as u32);
            for mut q in 0..count {
                for _ in 0..dim {
                    c.push((q % side) as f64);
                    q /= side;
                }
                c.push(0.0);
            }
            for weight in [0.5, 0.25, 0.5] {
                c.extend(std::iter::repeat_n(0.0, dim));
                c.push(weight);
            }
            let hidden = if dim == 3 {
                regular_triangulation_3d(
                    &c,
                    Options3 {
                        deterministic_order: det,
                        require_non_negative_weights: true,
                    },
                )
                .unwrap()
                .hidden
            } else {
                regular_triangulation_2d(
                    &c,
                    Options2 {
                        deterministic_order: det,
                    },
                )
                .unwrap()
                .hidden
            };
            let first_copy = count;
            assert!(hidden[0]);
            assert!(!hidden[first_copy]);
            assert!(hidden[first_copy + 1..].iter().all(|&h| h));
        }
    }
}

/// Regenerate every input in the 180,000-case 3D fuzz corpus
/// and 80,000-case 2D campaign, comparing the full wrapper results directly.
/// Run separately to keep the default unit suite short.
#[test]
#[cfg(tda_repository_tests)]
#[ignore = "full historical fuzz corpus: run with --ignored --nocapture"]
fn insertion_order_full_fuzz() {
    use super::geogram_recorded::{families, fnv1a, Rng};
    let per = 20_000;
    let mut checked3 = 0;
    for (name, count, det, merge, generate) in families(per) {
        let mut rng = Rng::new(0x9e37_79b9_7f4a_7c15 ^ fnv1a(name) ^ if det { 1 } else { 2 });
        for i in 0..count {
            let c = generate(&mut rng);
            let opts = Options3 {
                deterministic_order: det,
                require_non_negative_weights: merge,
            };
            let a = regular_triangulation_3d_with_order(&c, opts, InsertionOrder::Spatial).unwrap();
            let b = regular_triangulation_3d_with_order(&c, opts, InsertionOrder::Brio).unwrap();
            assert_eq!(
                cells(&a.tets),
                cells(&b.tets),
                "{name}, det={det}, case={i}"
            );
            assert_eq!(a.hidden, b.hidden, "{name}, det={det}, case={i}");
            checked3 += 1;
        }
        eprintln!("3D {name}, det={det}: {count} equal");
    }
    assert_eq!(checked3, 180_000);
    let mut checked2 = 0;
    for lattice in [false, true] {
        for det in [true, false] {
            let mut rng = Rng::new(0x5eed_2d00 + if lattice { 2 } else { 0 } + u64::from(det));
            for i in 0..per {
                let mut c = Vec::new();
                if lattice {
                    let side = 4 + rng.below(9);
                    let n = 4 + rng.below(side * side - 3);
                    let mut indices: Vec<i32> = memory_phase::capacity_collect!(0..side * side);
                    for k in (1..side * side).rev() {
                        indices.swap(k as usize, rng.below(k + 1) as usize);
                    }
                    for &q in &indices[..n as usize] {
                        c.extend_from_slice(&[
                            (q % side) as f64,
                            (q / side) as f64,
                            if i % 2 == 1 {
                                0.25 * rng.below(4) as f64
                            } else {
                                0.0
                            },
                        ]);
                    }
                } else {
                    let n = 3 + rng.below(400);
                    let wmax = if i % 2 == 1 { 0.02 * rng.next() } else { 0.0 };
                    for _ in 0..n {
                        let u = rng.next();
                        let v = rng.next();
                        let w = wmax * rng.next();
                        c.extend_from_slice(&[u, v, w]);
                    }
                }
                let opts = Options2 {
                    deterministic_order: det,
                };
                let a =
                    regular_triangulation_2d_with_order(&c, opts, InsertionOrder::Spatial).unwrap();
                let b =
                    regular_triangulation_2d_with_order(&c, opts, InsertionOrder::Brio).unwrap();
                assert_eq!(
                    cells(&a.tris),
                    cells(&b.tris),
                    "lattice={lattice}, det={det}, case={i}"
                );
                assert_eq!(a.hidden, b.hidden, "lattice={lattice}, det={det}, case={i}");
                checked2 += 1;
            }
            eprintln!("2D lattice={lattice}, det={det}: {per} equal");
        }
    }
    assert_eq!(checked2, 80_000);
    eprintln!("{checked3} 3D and {checked2} 2D inputs equal; no recorded fixture changed");
}
