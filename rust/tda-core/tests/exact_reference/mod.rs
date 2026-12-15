//! An exact reference for power spheres and the weighted alpha filtration,
//! written from the definitions and independent of the builder's code
//!. Shared by `tests/filtration_accuracy.rs`
//! (and its survey of the benchmark clouds).
//!
//! **Numbers.** Every double is an integer times a power of two; a set of
//! doubles is a set of integers on one grid `2^e` (`e` the exponent of the
//! lowest set bit among them; weights on `2^(2e)`). Values are fractions of
//! `num_bigint::BigInt`s, compared by cross-multiplication and rounded to
//! the nearest double (ties to even) by integer division.
//!
//! **Power sphere.** The sphere orthogonal to weighted points `(p_i, w_i)`,
//! centre in their affine hull: with `v_i = p_i - p_0`, the centre is `p_0 +
//! sum_j lambda_j v_j` where `G lambda = b`, `G_ij = 2 v_i . v_j` (the Gram
//! matrix) and `b_i = |v_i|^2 - w_i + w_0`; the squared radius is `|c -
//! p_0|^2 - w_0`. Solved by Cramer's rule (`lambda_j = det G_j / det G`), not
//! by the builder's closed forms. When `det G = 0` the points are affinely
//! dependent: the sphere is that of the first largest independent subset (in
//! lexicographic order of positions) if every other point is orthogonal to
//! it, else there is none (`Val::Inf`).
//!
//! **Alpha values.** The definition's sweep (H. Edelsbrunner, "The union of
//! balls and its dual shape", 1995; the procedure of GUDHI's
//! `Alpha_complex::create_complex` and of the builder's documentation), on
//! the builder's simplices, decreasing dimension, each dimension in
//! lexicographic order: an unassigned simplex takes its own squared radius;
//! then for each facet, an assigned facet takes the minimum with the
//! simplex's value, and an unassigned facet whose power sphere has the
//! simplex's opposite vertex at negative power distance (not Gabriel) takes
//! the simplex's value. Every comparison and every sign is exact.
//! [`alpha_values_min_over_cofaces`] gives the other common reading
//! (attached: the minimum over all cofaces) for a consistency check.

#![allow(dead_code, clippy::needless_range_loop)]

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cmp::Ordering;

/// An exact value: a fraction with a positive denominator, or `+inf` (no
/// orthogonal sphere).
#[derive(Clone, Debug)]
pub enum Val {
    Fin(BigInt, BigInt),
    Inf,
}

impl Val {
    pub fn cmp(&self, o: &Val) -> Ordering {
        match (self, o) {
            (Val::Inf, Val::Inf) => Ordering::Equal,
            (Val::Inf, _) => Ordering::Greater,
            (_, Val::Inf) => Ordering::Less,
            (Val::Fin(a, b), Val::Fin(c, d)) => (a * d).cmp(&(c * b)),
        }
    }

    pub fn min(self, o: Val) -> Val {
        if o.cmp(&self) == Ordering::Less {
            o
        } else {
            self
        }
    }

    /// The value times `2^k`.
    pub fn times_pow2(self, k: i64) -> Val {
        match self {
            Val::Inf => Val::Inf,
            Val::Fin(n, d) => {
                if k >= 0 {
                    Val::Fin(n << (k as usize), d)
                } else {
                    Val::Fin(n, d << ((-k) as usize))
                }
            }
        }
    }

    /// The nearest double (ties to even; `+inf` for `Inf` and beyond the
    /// range).
    pub fn round(&self) -> f64 {
        match self {
            Val::Inf => f64::INFINITY,
            Val::Fin(n, d) => round_frac(n, d),
        }
    }

    pub fn is_zero(&self) -> bool {
        matches!(self, Val::Fin(n, _) if n.is_zero())
    }

    /// `|y - self| / |self|` rounded to a double (`0` when both are zero,
    /// `inf` when only `self` is).
    pub fn rel_err(&self, y: f64) -> f64 {
        match self {
            Val::Inf => {
                if y == f64::INFINITY {
                    0.0
                } else {
                    f64::INFINITY
                }
            }
            Val::Fin(n, d) => {
                if !y.is_finite() {
                    return f64::INFINITY;
                }
                let (ym, ye) = decode(y);
                if n.is_zero() {
                    return if ym == 0 { 0.0 } else { f64::INFINITY };
                }
                // (y - n/d) / (n/d) = (y d - n) / n with y = ym 2^ye.
                let (a, b) = if ye >= 0 {
                    ((BigInt::from(ym) * d) << (ye as usize), n.clone())
                } else {
                    (BigInt::from(ym) * d, n.clone() << ((-ye) as usize))
                };
                round_frac(&(a - &b).abs(), &b.abs())
            }
        }
    }
}

/// `x = m 2^e` with `m` odd (or `(0, 0)`), `x` finite.
pub fn decode(x: f64) -> (i64, i64) {
    if x == 0.0 {
        return (0, 0);
    }
    let bits = x.to_bits();
    let sign = if bits >> 63 == 1 { -1i64 } else { 1 };
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = (bits & ((1u64 << 52) - 1)) as i64;
    let (mut m, mut e) = if exp == 0 {
        (frac, -1074)
    } else {
        (frac | (1i64 << 52), exp - 1075)
    };
    while m & 1 == 0 {
        m >>= 1;
        e += 1;
    }
    (sign * m, e)
}

/// The double nearest to `n / d` (`d > 0`), ties to even.
pub fn round_frac(n: &BigInt, d: &BigInt) -> f64 {
    assert!(d.is_positive());
    if n.is_zero() {
        return 0.0;
    }
    let neg = n.is_negative();
    let a = n.abs();
    let scaled = |e: i64| -> (BigInt, BigInt) {
        if e >= 0 {
            (a.clone(), d << (e as usize))
        } else {
            (a.clone() << ((-e) as usize), d.clone())
        }
    };
    // 2^52 <= a / (d 2^e) < 2^53.
    let mut e = a.bits() as i64 - d.bits() as i64 - 53;
    loop {
        let (x, y) = scaled(e);
        let q = &x / &y;
        if q.bits() > 53 {
            e += 1;
        } else if q.bits() < 53 {
            e -= 1;
        } else {
            break;
        }
    }
    if e < -1074 {
        e = -1074;
    }
    let (x, y) = scaled(e);
    let (mut q, r) = x.div_rem(&y);
    match (&r << 1usize).cmp(&y) {
        Ordering::Greater => q += 1,
        Ordering::Equal if q.is_odd() => q += 1,
        _ => {}
    }
    let mut v = q.to_u64().unwrap() as f64; // at most 2^53: exact
    let mut k = e;
    while k > 0 {
        let s = k.min(512);
        v *= f64::from_bits(((1023 + s) as u64) << 52);
        k -= s;
    }
    while k < 0 {
        let s = (-k).min(512);
        v *= f64::from_bits(((1023 - s) as u64) << 52);
        k += s;
    }
    if neg {
        -v
    } else {
        v
    }
}

/// The distance in units in the last place between two doubles (across
/// zero, `-0` = `+0`).
pub fn ulps(a: f64, b: f64) -> u64 {
    if a == b {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    let key = |x: f64| -> i128 {
        let bits = x.to_bits() as i64;
        if bits < 0 {
            -((bits & i64::MAX) as i128)
        } else {
            bits as i128
        }
    };
    (key(a) - key(b)).unsigned_abs() as u64
}

/// A weighted point as integers on a grid.
#[derive(Clone, Debug)]
pub struct IPt {
    pub p: [BigInt; 3],
    pub w: BigInt,
}

/// The grid exponent of `[x, y, z, w]` rows.
pub fn grid_of(rows: &[[f64; 4]]) -> i64 {
    let mut e = i64::MAX;
    for r in rows {
        for &x in &r[..3] {
            if x != 0.0 {
                e = e.min(decode(x).1);
            }
        }
        if r[3] != 0.0 {
            e = e.min(decode(r[3]).1.div_euclid(2));
        }
    }
    if e == i64::MAX {
        0
    } else {
        e
    }
}

fn to_int(x: f64, e: i64) -> BigInt {
    let (m, xe) = decode(x);
    if m == 0 {
        return BigInt::zero();
    }
    assert!(xe >= e);
    BigInt::from(m) << ((xe - e) as usize)
}

pub fn ipt(r: &[f64; 4], e: i64) -> IPt {
    IPt {
        p: [to_int(r[0], e), to_int(r[1], e), to_int(r[2], e)],
        w: to_int(r[3], 2 * e),
    }
}

fn sub3(a: &[BigInt; 3], b: &[BigInt; 3]) -> [BigInt; 3] {
    [&a[0] - &b[0], &a[1] - &b[1], &a[2] - &b[2]]
}

fn dot3(a: &[BigInt; 3], b: &[BigInt; 3]) -> BigInt {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

/// A sphere in integer units: centre `p0 + x / det`, squared radius `r2n /
/// det^2`.
#[derive(Clone, Debug)]
pub struct ESphere {
    pub p0: [BigInt; 3],
    pub x: [BigInt; 3],
    pub det: BigInt,
    pub r2n: BigInt,
}

impl ESphere {
    /// The squared radius in integer units (times `2^(2e)` for the input's).
    pub fn value(&self) -> Val {
        Val::Fin(self.r2n.clone(), &self.det * &self.det)
    }

    /// The sign of the power distance of `q`: `|q - c|^2 - r2 - w_q`.
    pub fn power_sign(&self, q: &IPt) -> i32 {
        let dq = sub3(&q.p, &self.p0);
        let y = [
            &self.det * &dq[0] - &self.x[0],
            &self.det * &dq[1] - &self.x[1],
            &self.det * &dq[2] - &self.x[2],
        ];
        let s = dot3(&y, &y) - &self.r2n - &q.w * &self.det * &self.det;
        match s.sign() {
            num_bigint::Sign::Minus => -1,
            num_bigint::Sign::NoSign => 0,
            num_bigint::Sign::Plus => 1,
        }
    }
}

fn det2(a: &BigInt, b: &BigInt, c: &BigInt, d: &BigInt) -> BigInt {
    a * d - b * c
}

fn det3(m: &[[BigInt; 3]; 3]) -> BigInt {
    &m[0][0] * det2(&m[1][1], &m[1][2], &m[2][1], &m[2][2])
        - &m[0][1] * det2(&m[1][0], &m[1][2], &m[2][0], &m[2][2])
        + &m[0][2] * det2(&m[1][0], &m[1][1], &m[2][0], &m[2][1])
}

/// Cramer on the Gram system; `None` when `det G = 0`.
fn sphere_independent(pts: &[&IPt]) -> Option<ESphere> {
    let p0 = &pts[0];
    let k = pts.len() - 1;
    if k == 0 {
        return Some(ESphere {
            p0: p0.p.clone(),
            x: [BigInt::zero(), BigInt::zero(), BigInt::zero()],
            det: BigInt::one(),
            r2n: -p0.w.clone(),
        });
    }
    let v: Vec<[BigInt; 3]> = (1..=k).map(|i| sub3(&pts[i].p, &p0.p)).collect();
    let g = |i: usize, j: usize| BigInt::from(2) * dot3(&v[i], &v[j]);
    let b: Vec<BigInt> = (0..k)
        .map(|i| dot3(&v[i], &v[i]) - &pts[i + 1].w + &p0.w)
        .collect();
    let (det, lam): (BigInt, Vec<BigInt>) = match k {
        1 => (g(0, 0), vec![b[0].clone()]),
        2 => {
            let (a, bb, c, d) = (g(0, 0), g(0, 1), g(1, 0), g(1, 1));
            let det = det2(&a, &bb, &c, &d);
            (
                det,
                vec![det2(&b[0], &bb, &b[1], &d), det2(&a, &b[0], &c, &b[1])],
            )
        }
        3 => {
            let m: [[BigInt; 3]; 3] = [
                [g(0, 0), g(0, 1), g(0, 2)],
                [g(1, 0), g(1, 1), g(1, 2)],
                [g(2, 0), g(2, 1), g(2, 2)],
            ];
            let det = det3(&m);
            let lam = (0..3)
                .map(|c| {
                    let mut mc = m.clone();
                    for r in 0..3 {
                        mc[r][c] = b[r].clone();
                    }
                    det3(&mc)
                })
                .collect();
            (det, lam)
        }
        _ => unreachable!(),
    };
    if det.is_zero() {
        return None;
    }
    let mut x = [BigInt::zero(), BigInt::zero(), BigInt::zero()];
    for i in 0..k {
        for c in 0..3 {
            x[c] += &lam[i] * &v[i][c];
        }
    }
    let r2n = dot3(&x, &x) - &p0.w * &det * &det;
    Some(ESphere {
        p0: p0.p.clone(),
        x,
        det,
        r2n,
    })
}

/// The orthogonal sphere centred in the affine hull, `None` when there is
/// none (dependent points whose constraints disagree).
pub fn sphere(pts: &[&IPt]) -> Option<ESphere> {
    if let Some(s) = sphere_independent(pts) {
        return Some(s);
    }
    let m = pts.len();
    for size in (1..m).rev() {
        let mut subsets: Vec<Vec<usize>> = (0u32..1 << m)
            .filter(|mask| mask.count_ones() as usize == size)
            .map(|mask| (0..m).filter(|&i| mask >> i & 1 == 1).collect())
            .collect();
        subsets.sort();
        for idx in subsets {
            let sub: Vec<&IPt> = idx.iter().map(|&i| pts[i]).collect();
            if let Some(s) = sphere_independent(&sub) {
                let ok = (0..m)
                    .filter(|i| !idx.contains(i))
                    .all(|i| s.power_sign(pts[i]) == 0);
                return if ok { Some(s) } else { None };
            }
        }
    }
    unreachable!("a single point has a sphere")
}

/// The exact squared radius of the power sphere of `[x, y, z, w]` rows.
pub fn squared_radius(rows: &[[f64; 4]]) -> Val {
    let e = grid_of(rows);
    let pts: Vec<IPt> = rows.iter().map(|r| ipt(r, e)).collect();
    let refs: Vec<&IPt> = pts.iter().collect();
    match sphere(&refs) {
        Some(s) => s.value().times_pow2(2 * e),
        None => Val::Inf,
    }
}

/// A filtration's simplices as the reference reads them: `simplices[d]` the
/// vertex ids of dimension `d` (`d + 1` per simplex, increasing, the
/// simplices in lexicographic order), `facets[d][(d + 1) i + s]` the index of
/// the facet of simplex `i` that omits its `s`-th vertex.
pub struct Complex<'a> {
    pub top: usize,
    pub simplices: [&'a [u32]; 4],
    pub facets: [&'a [u32]; 4],
}

impl Complex<'_> {
    pub fn count(&self, d: usize) -> usize {
        if d > self.top {
            0
        } else {
            self.simplices[d].len() / (d + 1)
        }
    }
}

/// The exact alpha values of a complex's simplices (`coords` as `[x, y, z,
/// w]` rows), by the definition's sweep and then the builder's repair
/// (each simplex raised to its facets' values, which changes nothing on a
/// Delaunay triangulation); also returns which simplices were attached
/// (took a coface's value as unassigned non-Gabriel facets).
pub fn alpha_values(coords: &[f64], cx: &Complex) -> (Vec<Vec<Val>>, Vec<Vec<bool>>) {
    let (v, a, _) = alpha_values_and_repairs(coords, cx);
    (v, a)
}

/// [`alpha_values`] and the number of values the repair raised (0 when
/// the sweep is monotone, as on a Delaunay triangulation).
pub fn alpha_values_and_repairs(
    coords: &[f64],
    cx: &Complex,
) -> (Vec<Vec<Val>>, Vec<Vec<bool>>, usize) {
    let rows: Vec<[f64; 4]> = coords
        .chunks_exact(4)
        .map(|c| [c[0], c[1], c[2], c[3]])
        .collect();
    let e = grid_of(&rows);
    let pts: Vec<IPt> = rows.iter().map(|r| ipt(r, e)).collect();
    let top = cx.top;
    let sphere_of = |d: usize, i: usize| -> Option<ESphere> {
        let m = d + 1;
        let ids = &cx.simplices[d][i * m..i * m + m];
        let refs: Vec<&IPt> = ids.iter().map(|&v| &pts[v as usize]).collect();
        sphere(&refs)
    };
    let mut val: Vec<Vec<Option<Val>>> = (0..=top).map(|d| vec![None; cx.count(d)]).collect();
    let mut attached: Vec<Vec<bool>> = (0..=top).map(|d| vec![false; cx.count(d)]).collect();
    let mut cache: Vec<Option<Option<ESphere>>> = Vec::new();
    let mut repairs = 0usize;
    for d in (0..=top).rev() {
        let m = d + 1;
        let mut lower: Vec<Option<Option<ESphere>>> = if d > 0 {
            vec![None; cx.count(d - 1)]
        } else {
            Vec::new()
        };
        for i in 0..cx.count(d) {
            if val[d][i].is_none() {
                let s = match cache.get(i).cloned().flatten() {
                    Some(s) => s,
                    None => sphere_of(d, i),
                };
                val[d][i] = Some(match s {
                    Some(s) => s.value().times_pow2(2 * e),
                    None => Val::Inf,
                });
            }
            if d == 0 {
                continue;
            }
            let fi = val[d][i].clone().unwrap();
            let s = &cx.simplices[d][i * m..i * m + m];
            for skip in 0..m {
                let fj = cx.facets[d][i * m + skip] as usize;
                if let Some(t) = val[d - 1][fj].take() {
                    val[d - 1][fj] = Some(t.min(fi.clone()));
                } else {
                    if lower[fj].is_none() {
                        lower[fj] = Some(sphere_of(d - 1, fj));
                    }
                    let gabriel = match lower[fj].as_ref().unwrap() {
                        Some(ls) => ls.power_sign(&pts[s[skip] as usize]) >= 0,
                        None => true,
                    };
                    if !gabriel {
                        val[d - 1][fj] = Some(fi.clone());
                        attached[d - 1][fj] = true;
                    }
                }
            }
        }
        cache = lower;
    }
    let mut vals: Vec<Vec<Val>> = val
        .into_iter()
        .map(|v| v.into_iter().map(|x| x.unwrap()).collect())
        .collect();
    // The builder's repair, exactly: every simplex at least its facets
    // (ascending). On a Delaunay (regular) triangulation the sweep is
    // monotone and this changes nothing; on another triangulation it is
    // what the builder's output means.
    for d in 1..=top {
        let m = d + 1;
        for i in 0..cx.count(d) {
            for skip in 0..m {
                let fj = cx.facets[d][i * m + skip] as usize;
                if vals[d - 1][fj].cmp(&vals[d][i]) == Ordering::Greater {
                    vals[d][i] = vals[d - 1][fj].clone();
                    repairs += 1;
                }
            }
        }
    }
    (vals, attached, repairs)
}

/// The other reading: an attached simplex takes the minimum over all its
/// cofaces' values (the radius function as the minimum over its dual
/// face); equal to [`alpha_values`] on a Delaunay triangulation.
pub fn alpha_values_min_over_cofaces(
    cx: &Complex,
    vals: &[Vec<Val>],
    attached: &[Vec<bool>],
) -> Vec<Vec<Val>> {
    let mut alt = vals.to_vec();
    for d in (0..cx.top).rev() {
        let m = d + 2;
        let mut mins: Vec<Option<Val>> = vec![None; cx.count(d)];
        for i in 0..cx.count(d + 1) {
            for skip in 0..m {
                let fj = cx.facets[d + 1][i * m + skip] as usize;
                let v = alt[d + 1][i].clone();
                mins[fj] = Some(match mins[fj].take() {
                    None => v,
                    Some(x) => x.min(v),
                });
            }
        }
        for j in 0..cx.count(d) {
            if attached[d][j] {
                alt[d][j] = mins[j].clone().unwrap();
            }
        }
    }
    alt
}

/// Whether every tetrahedron of `cx` (3D, unweighted rows) has no input point
/// strictly inside its circumsphere: the triangulation is Delaunay.
pub fn is_delaunay(coords: &[f64], cx: &Complex) -> bool {
    let rows: Vec<[f64; 4]> = coords
        .chunks_exact(4)
        .map(|c| [c[0], c[1], c[2], c[3]])
        .collect();
    let e = grid_of(&rows);
    let pts: Vec<IPt> = rows.iter().map(|r| ipt(r, e)).collect();
    for t in cx.simplices[3].chunks_exact(4) {
        let refs: Vec<&IPt> = t.iter().map(|&v| &pts[v as usize]).collect();
        let Some(s) = sphere(&refs) else { continue };
        for (q, p) in pts.iter().enumerate() {
            if !t.contains(&(q as u32)) && s.power_sign(p) < 0 {
                return false;
            }
        }
    }
    true
}

/// The accuracy contract: within `2^-44` of the exact value, relatively,
/// when that value's nearest double is a normal number; that nearest double
/// otherwise (zero of either sign, subnormal, `+-inf`, or `+inf` for no
/// sphere).
pub fn within_contract(exact: &Val, got: f64) -> bool {
    let r = exact.round();
    if r == 0.0 {
        return got == 0.0;
    }
    if r.is_infinite() || r.abs() < f64::MIN_POSITIVE {
        return got.to_bits() == r.to_bits();
    }
    exact.rel_err(got) <= 1.0 / 17_592_186_044_416.0
}

/// Checks every value of a weighted alpha filtration (as `Complex` plus its
/// values per dimension) against the exact values: `Ok(repairs)` with the
/// number of exact values the repair raised (the sweep was not monotone:
/// the triangulation is not Delaunay), `Err` naming the number outside the
/// contract and the worst.
pub fn check_alpha_values(
    coords: &[f64],
    cx: &Complex,
    values: [&[f64]; 4],
) -> Result<usize, String> {
    let (exact, _, repairs) = alpha_values_and_repairs(coords, cx);
    let mut outside = 0usize;
    let mut worst = (0.0f64, 0usize, 0usize);
    for d in 0..=cx.top {
        for i in 0..cx.count(d) {
            let got = values[d][i];
            if !within_contract(&exact[d][i], got) {
                outside += 1;
                let r = exact[d][i].rel_err(got);
                if r >= worst.0 {
                    worst = (r, d, i);
                }
            }
        }
    }
    if outside == 0 {
        Ok(repairs)
    } else {
        Err(format!(
            "{outside} values outside the contract, worst relative {:e} (dimension {}, value {:e}, exact {:e})",
            worst.0,
            worst.1,
            values[worst.1][worst.2],
            exact[worst.1][worst.2].round()
        ))
    }
}

/// Whether `cells` (`dim + 1` vertex ids each; `dim` 2 or 3) and the
/// `hidden` flags are a regular (weighted Delaunay) triangulation of
/// `rows` (`dim` coordinates and a weight per site) in exact arithmetic:
///
/// 1. every cell is positively oriented;
/// 2. every facet is in one or two cells; the two cells of an interior
///    facet lie on opposite sides of it, and the vertex of each opposite
///    the facet has non-negative power distance to the other's orthogonal
///    sphere (locally regular);
/// 3. the boundary is locally convex (two boundary facets sharing a ridge:
///    the vertex of one lies on the other's inner side or on it) and, when
///    the input is small, every site lies on the inner side of every
///    boundary facet or on it;
/// 4. the cells are connected through interior facets;
/// 5. the sites in no cell are exactly the hidden ones, and each lies in
///    a cell whose orthogonal sphere it has non-negative power distance to
///    (a repeat of a vertex's position: a weight at most that vertex's).
///
/// 1 to 4 make the cells a triangulation of the convex hull whose lifted
/// surface is locally, hence globally, convex; with 5 it is the lower hull
/// of all lifted sites. Ties (power distance 0) are allowed: on degenerate
/// input every regular triangulation passes. `Err` names the first
/// violation.
pub fn check_regular(
    rows: &[f64],
    dim: usize,
    cells: &[u32],
    hidden: &[bool],
) -> Result<(), String> {
    let stride = dim + 1;
    let r4: Vec<f64> = rows
        .chunks_exact(stride)
        .flat_map(|r| {
            let mut x = [0.0; 4];
            x[..dim].copy_from_slice(&r[..dim]);
            x[3] = r[dim];
            x
        })
        .collect();
    let axes: Vec<usize> = (0..dim).collect();
    check_regular_in(&r4, &axes, cells, hidden)
}

/// [`check_regular`] for points of space `coords` (`[x, y, z, w]` rows)
/// of affine rank `axes.len()` (1 to 3), whose cells are triangulated in the
/// coordinates `axes` (each projection one to one on the affine hull): the
/// orientations are those of the projections, the spheres and power
/// distances those of the points in space. This is the lower-rank alpha and
/// Delaunay–Čech builders' setting (`alpha::frame::exact_frame`).
pub fn check_regular_in(
    coords: &[f64],
    axes: &[usize],
    cells: &[u32],
    hidden: &[bool],
) -> Result<(), String> {
    use std::collections::HashMap;
    let dim = axes.len();
    let n = coords.len() / 4;
    let r4: Vec<[f64; 4]> = coords
        .chunks_exact(4)
        .map(|r| [r[0], r[1], r[2], r[3]])
        .collect();
    let e = grid_of(&r4);
    let pts: Vec<IPt> = r4.iter().map(|r| ipt(r, e)).collect();
    let m = dim + 1;
    // The orientation of dim + 1 points in the coordinates `axes`.
    let orient = |ids: &[u32]| -> i32 {
        let q = |k: usize, a: usize| {
            &pts[ids[k] as usize].p[axes[a]] - &pts[ids[0] as usize].p[axes[a]]
        };
        let det = match dim {
            1 => q(1, 0),
            2 => det2(&q(1, 0), &q(1, 1), &q(2, 0), &q(2, 1)),
            _ => det3(&[
                [q(1, 0), q(1, 1), q(1, 2)],
                [q(2, 0), q(2, 1), q(2, 2)],
                [q(3, 0), q(3, 1), q(3, 2)],
            ]),
        };
        match det.sign() {
            num_bigint::Sign::Minus => -1,
            num_bigint::Sign::NoSign => 0,
            num_bigint::Sign::Plus => 1,
        }
    };
    let ncells = cells.len() / m;
    let mut spheres: Vec<ESphere> = Vec::with_capacity(ncells);
    for (c, cell) in cells.chunks_exact(m).enumerate() {
        if orient(cell) <= 0 {
            return Err(format!("cell {c} {cell:?} is not positively oriented"));
        }
        let refs: Vec<&IPt> = cell.iter().map(|&v| &pts[v as usize]).collect();
        spheres.push(sphere(&refs).ok_or_else(|| format!("cell {c} has no orthogonal sphere"))?);
    }
    // facet (sorted ids) -> (cell, opposite vertex)
    let mut facets: HashMap<Vec<u32>, Vec<(usize, u32)>> = HashMap::new();
    for (c, cell) in cells.chunks_exact(m).enumerate() {
        for k in 0..m {
            let mut f: Vec<u32> = cell
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != k)
                .map(|(_, &v)| v)
                .collect();
            f.sort_unstable();
            facets.entry(f).or_default().push((c, cell[k]));
        }
    }
    // The side of `q` against facet `f` (sorted ids): the orientation of
    // (f, q), compared with that of (f, inner) for the cell's own vertex.
    let side = |f: &[u32], q: u32| -> i32 {
        let mut ids = f.to_vec();
        ids.push(q);
        orient(&ids)
    };
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); ncells];
    let mut boundary: Vec<(Vec<u32>, i32)> = Vec::new();
    for (f, owners) in &facets {
        match owners.as_slice() {
            [(c, a)] => {
                let s = side(f, *a);
                debug_assert_ne!(s, 0);
                boundary.push((f.clone(), s));
                let _ = c;
            }
            [(c1, a1), (c2, a2)] => {
                if side(f, *a1) * side(f, *a2) >= 0 {
                    return Err(format!("cells {c1} and {c2} overlap across facet {f:?}"));
                }
                if spheres[*c1].power_sign(&pts[*a2 as usize]) < 0
                    || spheres[*c2].power_sign(&pts[*a1 as usize]) < 0
                {
                    return Err(format!("facet {f:?} is not locally regular"));
                }
                adj[*c1].push(*c2);
                adj[*c2].push(*c1);
            }
            more => return Err(format!("facet {f:?} is in {} cells", more.len())),
        }
    }
    // The boundary is locally convex: for two boundary facets sharing a
    // ridge, the vertex of one that is not on the other lies on the
    // other's inner side or on it. With the cells connected and every
    // other site located in a cell (below) this makes the boundary the
    // convex hull's; on small inputs every site is also tested against
    // every boundary facet directly.
    let mut ridges: HashMap<Vec<u32>, Vec<usize>> = HashMap::new();
    for (b, (f, _)) in boundary.iter().enumerate() {
        for k in 0..f.len() {
            let r: Vec<u32> = f
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != k)
                .map(|(_, &v)| v)
                .collect();
            ridges.entry(r).or_default().push(b);
        }
    }
    for (r, bs) in &ridges {
        for &b1 in bs {
            for &b2 in bs {
                let (f, s) = &boundary[b1];
                for &q in &boundary[b2].0 {
                    if !r.contains(&q) && side(f, q) * s < 0 {
                        return Err(format!(
                            "the boundary is not convex at facet {f:?}: site {q}"
                        ));
                    }
                }
            }
        }
    }
    if boundary.len() * n <= 4_000_000 {
        for (f, s) in &boundary {
            for q in 0..n as u32 {
                if side(f, q) * s < 0 {
                    return Err(format!("site {q} lies outside the boundary facet {f:?}"));
                }
            }
        }
    }
    if ncells > 0 {
        let mut seen = vec![false; ncells];
        let mut stack = vec![0usize];
        seen[0] = true;
        while let Some(c) = stack.pop() {
            for &d in &adj[c] {
                if !seen[d] {
                    seen[d] = true;
                    stack.push(d);
                }
            }
        }
        if seen.iter().any(|&s| !s) {
            return Err("the cells are not connected".into());
        }
    }
    let mut in_cell = vec![false; n];
    for &v in cells {
        in_cell[v as usize] = true;
    }
    for q in 0..n {
        if in_cell[q] == hidden[q] {
            return Err(format!(
                "site {q}: hidden flag {} but in a cell: {}",
                hidden[q], in_cell[q]
            ));
        }
        if !hidden[q] {
            continue;
        }
        if let Some(v) = (0..n).find(|&v| in_cell[v] && pts[v].p == pts[q].p) {
            if pts[q].w > pts[v].w {
                return Err(format!("site {q} repeats vertex {v} with a larger weight"));
            }
            continue;
        }
        let inside = cells.chunks_exact(m).position(|cell| {
            (0..m).all(|k| {
                let mut ids = cell.to_vec();
                ids[k] = q as u32;
                orient(&ids) >= 0
            })
        });
        let Some(c) = inside else {
            return Err(format!("hidden site {q} is in no cell"));
        };
        if spheres[c].power_sign(&pts[q]) < 0 {
            return Err(format!(
                "hidden site {q} has negative power distance to cell {c}"
            ));
        }
    }
    Ok(())
}

/// Reconstruct the faces without computing floating-point alpha values.
/// Confirm every range refusal against rational arithmetic, including
/// cancellation and the distinction between a missing sphere and overflow.
pub fn check_range_error(
    coords: &[f64],
    err: &topolab_tda::Error,
) -> topolab_tda::alpha::Filtration {
    use topolab_tda::alpha::{faces::faces_from_cells, weighted::alpha_cells, Filtration};
    let mut cells = alpha_cells(coords).unwrap();
    assert_ne!(cells.rank, 0);
    let mut f = Filtration::default();
    faces_from_cells(coords.len() / 4, &mut cells, &mut f).unwrap();
    let cx = Complex {
        top: f.dimension as usize,
        simplices: std::array::from_fn(|d| f.simplices[d].as_slice()),
        facets: std::array::from_fn(|d| f.facets[d].as_slice()),
    };
    let (values, _) = alpha_values(coords, &cx);
    let finite = || {
        values
            .iter()
            .flatten()
            .filter(|x| matches!(x, Val::Fin(_, _)))
    };
    let msg = if finite().any(|x| x.round().is_infinite()) {
        "a squared radius overflows double precision; rescale the points"
    } else {
        assert!(finite().any(|x| !x.is_zero() && x.round() == 0.), "{err:?}");
        "a nonzero squared radius rounds to zero in double precision; rescale the points"
    };
    assert_eq!(*err, topolab_tda::Error::InvalidInput(msg.into()));
    f
}
