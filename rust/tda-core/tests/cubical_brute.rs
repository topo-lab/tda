//! Randomized comparison of the cubical engines with an explicit cubical
//! complex reduced by the standard algorithm.

mod common;

use common::{assert_same, reduce_cells, Cell, Rng};
use topolab_tda::cubical::{cubical_2d, cubical_3d, Construction};

/// Explicit cubical complex in doubled coordinates. `ext[a]` is the doubled
/// extent along axis a (cells have coordinates `0..=ext[a]`). `value` gives
/// the filtration value of a cell from its doubled coordinates.
fn brute(
    ext: &[usize],
    value: &dyn Fn(&[usize]) -> f64,
    max_dim: u32,
    p: i64,
) -> Vec<topolab_tda::Pair> {
    let k = ext.len();
    let sizes: Vec<usize> = ext.iter().map(|e| e + 1).collect();
    let total: usize = sizes.iter().product();
    let lin = |c: &[usize]| {
        let mut i = 0;
        for a in (0..k).rev() {
            i = i * sizes[a] + c[a];
        }
        i
    };
    let mut cells = Vec::with_capacity(total);
    let mut c = vec![0usize; k];
    for i in 0..total {
        let mut rest = i;
        for a in 0..k {
            c[a] = rest % sizes[a];
            rest /= sizes[a];
        }
        let mut boundary = Vec::new();
        let mut sign = 1i64;
        for a in 0..k {
            if c[a] % 2 == 1 {
                let mut f = c.clone();
                f[a] -= 1;
                boundary.push((lin(&f), sign));
                f[a] += 2;
                boundary.push((lin(&f), -sign));
                sign = -sign;
            }
        }
        cells.push(Cell {
            dim: c.iter().filter(|&&x| x % 2 == 1).count() as u32,
            value: value(&c),
            boundary,
        });
    }
    reduce_cells(&cells, p, max_dim)
}

/// T-construction: a cell takes the minimum over the pixels containing it.
fn brute_t(values: &[f64], dims: &[usize]) -> Vec<topolab_tda::Pair> {
    brute_t_mod(values, dims, 2)
}

fn brute_t_mod(values: &[f64], dims: &[usize], p: i64) -> Vec<topolab_tda::Pair> {
    let ext: Vec<usize> = dims.iter().map(|d| 2 * d).collect();
    let k = dims.len();
    let value = |c: &[usize]| {
        let mut best = f64::INFINITY;
        let mut ranges = Vec::new();
        for a in 0..k {
            let x = c[a];
            let r: Vec<usize> = if x % 2 == 1 {
                vec![(x - 1) / 2]
            } else {
                [x / 2, x / 2 + 1]
                    .iter()
                    .filter(|&&v| v >= 1 && v <= dims[a])
                    .map(|v| v - 1)
                    .collect()
            };
            ranges.push(r);
        }
        let mut idx = vec![0usize; k];
        loop {
            let mut lin = 0;
            for a in (0..k).rev() {
                lin = lin * dims[a] + ranges[a][idx[a]];
            }
            best = best.min(values[lin]);
            let mut a = 0;
            while a < k {
                idx[a] += 1;
                if idx[a] < ranges[a].len() {
                    break;
                }
                idx[a] = 0;
                a += 1;
            }
            if a == k {
                break;
            }
        }
        best
    };
    brute(&ext, &value, k as u32, p)
}

/// V-construction: a cell takes the maximum over its vertices.
fn brute_v(values: &[f64], w: usize, h: usize) -> Vec<topolab_tda::Pair> {
    let ext = [2 * (w - 1), 2 * (h - 1)];
    let value = |c: &[usize]| {
        let xs: Vec<usize> = if c[0] % 2 == 1 {
            vec![c[0] / 2, c[0] / 2 + 1]
        } else {
            vec![c[0] / 2]
        };
        let ys: Vec<usize> = if c[1] % 2 == 1 {
            vec![c[1] / 2, c[1] / 2 + 1]
        } else {
            vec![c[1] / 2]
        };
        let mut m = f64::NEG_INFINITY;
        for &y in &ys {
            for &x in &xs {
                m = m.max(values[y * w + x]);
            }
        }
        m
    };
    brute(&ext, &value, 2, 2)
}

fn image(rng: &mut Rng, n: usize) -> Vec<f64> {
    let mode = rng.below(4);
    (0..n)
        .map(|_| match mode {
            0 => rng.below(3) as f64,        // heavy ties
            1 => rng.below(16) as f64 - 8.0, // ties, negative
            _ => rng.f64() * 2.0 - 1.0,
        })
        .collect()
}

#[test]
fn t_2d_matches_brute_force() {
    let mut rng = Rng(11);
    for case in 0..1500 {
        let (w, h) = (rng.range(1, 9), rng.range(1, 9));
        let img = image(&mut rng, w * h);
        let got = cubical_2d(&img, w, h, Construction::T).unwrap();
        assert_same(
            got,
            brute_t(&img, &[w, h]),
            &format!("case {case} {w}x{h} {img:?}"),
        );
    }
}

#[test]
fn v_2d_matches_brute_force() {
    let mut rng = Rng(12);
    for case in 0..1500 {
        let (w, h) = (rng.range(1, 9), rng.range(1, 9));
        let img = image(&mut rng, w * h);
        let got = cubical_2d(&img, w, h, Construction::V).unwrap();
        assert_same(
            got,
            brute_v(&img, w, h),
            &format!("case {case} {w}x{h} {img:?}"),
        );
    }
}

#[test]
fn t_3d_matches_brute_force() {
    let mut rng = Rng(13);
    for case in 0..1200 {
        let (w, h, d) = (rng.range(1, 6), rng.range(1, 6), rng.range(1, 5));
        let vol = image(&mut rng, w * h * d);
        let p = [2u32, 3, 5][case % 3];
        let got = cubical_3d(&vol, w, h, d, p).unwrap();
        assert_same(
            got,
            brute_t_mod(&vol, &[w, h, d], i64::from(p)),
            &format!("case {case} {w}x{h}x{d} p={p} {vol:?}"),
        );
    }
}

#[test]
fn t_3d_larger_volumes() {
    let mut rng = Rng(14);
    for case in 0..40 {
        let (w, h, d) = (rng.range(5, 9), rng.range(5, 9), rng.range(4, 8));
        let vol = image(&mut rng, w * h * d);
        let p = [2u32, 3][case % 2];
        let got = cubical_3d(&vol, w, h, d, p).unwrap();
        assert_same(
            got,
            brute_t_mod(&vol, &[w, h, d], i64::from(p)),
            &format!("case {case} {w}x{h}x{d} p={p}"),
        );
    }
}

#[test]
fn infinite_values_and_signed_zero() {
    let img = [
        0.0,
        -0.0,
        f64::INFINITY,
        1.0,
        f64::NEG_INFINITY,
        0.5,
        -0.0,
        2.0,
        0.0,
    ];
    for c in [Construction::T, Construction::V] {
        let got = cubical_2d(&img, 3, 3, c).unwrap();
        let want = if c == Construction::T {
            brute_t(&img, &[3, 3])
        } else {
            brute_v(&img, 3, 3)
        };
        assert_same(got, want, &format!("{c:?}"));
    }
    assert!(cubical_2d(&[f64::NAN], 1, 1, Construction::T).is_err());
    assert!(cubical_2d(&[1.0, 2.0], 3, 1, Construction::T).is_err());
    assert!(cubical_2d(&[], 0, 1, Construction::T).is_err());
    assert!(cubical_3d(&[1.0], 1, 1, 1, 4).is_err());
}

/// H1 of volumes over coefficient fields past 251, up to 2^31 - 1 (see
/// rips_brute.rs, large_prime_fields_match_brute_force, for the failure list).
#[test]
fn t_3d_large_prime_fields() {
    let mut rng = Rng(46338);
    for case in 0..300 {
        let (w, h, d) = (rng.range(1, 6), rng.range(1, 6), rng.range(1, 5));
        let vol = image(&mut rng, w * h * d);
        let p = [257u32, 1009, 46337, 65537, 2_147_483_647][case % 5];
        let got = cubical_3d(&vol, w, h, d, p).unwrap();
        assert_same(
            got,
            brute_t_mod(&vol, &[w, h, d], i64::from(p)),
            &format!("case {case} {w}x{h}x{d} p={p} {vol:?}"),
        );
    }
    assert!(cubical_3d(&[1.0], 1, 1, 1, 46349).is_ok());
    assert!(cubical_3d(&[1.0], 1, 1, 1, 2_147_483_647).is_ok());
    assert!(cubical_3d(&[1.0], 1, 1, 1, 2_147_483_659).is_err());
}
