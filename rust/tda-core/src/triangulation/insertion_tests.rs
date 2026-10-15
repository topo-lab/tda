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
    let baseline = regular_triangulation_3d_with_order(c, opts, InsertionOrder::Morton);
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
    let baseline = regular_triangulation_2d_with_order(c, opts, InsertionOrder::Morton);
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
            for q in 0..(1 << dim) {
                for d in 0..dim {
                    c.push(((q >> d) & 1) as f64);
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
            let first_copy = 1 << dim;
            assert!(hidden[0]);
            assert!(!hidden[first_copy]);
            assert!(hidden[first_copy + 1..].iter().all(|&h| h));
        }
    }
}
