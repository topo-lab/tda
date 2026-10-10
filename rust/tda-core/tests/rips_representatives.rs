//! Representatives of Rips persistence (cycles and cocycles), checked against
//! the explicit complex on random small inputs.
//!
//! Failure list, written before `rips::representatives`:
//!  1. the pairs differing from `rips_from_points` (collapsed or not) ........ pairs
//!  2. a finite pair of a requested dimension without a representative or
//!     with two; an essential pair without a cocycle; a representative of a
//!     dimension not requested ............................................ bookkeeping
//!  3. `pair` not increasing, offsets inconsistent with the arrays ............. layout
//!  4. simplices malformed (arity, order, range, duplicates) or absent from
//!     the complex (above the threshold, an infinite matrix entry) ............ layout
//!  5. coefficients zero or not normalized to (-p/2, p/2] ................... layout
//!  6. a cycle with a non-zero boundary (signed, over Z/p) ........................ Z1
//!  7. a cycle with a simplex above the birth or without one at the birth ......... Z2
//!  8. a cycle of another bar: in Z(K_<b) + B(K_<d) (jointly for bars of
//!     equal value) ...................................................... Z3, rank
//!  9. a cycle that outlives its death: not in Z(K_<b) + B(K_d) ............. Z4, rank
//! 10. a cocycle with a non-zero coboundary below the death (inside the
//!     complex for an essential bar) ....................................... C1
//! 11. a cocycle supported below the birth or above the death ................. C2
//! 12. a cocycle whose coboundary vanishes on every simplex of the death value
//!     (it would extend over the death) ...................................... C3
//! 13. cocycles and cycles of the bars of one value pairing singularly (a
//!     cocycle trivial at the birth, or dependent representatives) ...... pairing
//! 14. the field: signs dropped for p > 2, overflow for large p ... p in {3, 5, 7, 46337, 2^31 - 1}
//! 15. ties (lattices, duplicate points, equal matrix entries) breaking any of
//!     the above ........................................................ quantized inputs
//! 16. the distance-matrix path disagreeing with the point path ............ same output
//! 17. asking for fewer dimensions changing the pairs or the other
//!     representatives ................................................. subsets
mod common;

use common::{assert_same, euclid, Rng};
use std::collections::HashMap;
use tda_core::rips::{
    rips_from_distance_matrix, rips_from_points, rips_representatives_from_distance_matrix,
    rips_representatives_from_points, Collapse, RepresentativeKind, RipsOptions,
    RipsRepresentatives,
};
use tda_core::Pair;

/// The explicit complex: every simplex up to `max_size` vertices with a
/// finite diameter `<= threshold`, with its diameter.
struct Complex {
    n: usize,
    p: i64,
    threshold: f64,
    d: Vec<f64>,
    index: HashMap<Vec<u32>, usize>,
    simplices: Vec<(Vec<u32>, f64)>,
}

impl Complex {
    fn new(
        n: usize,
        dist: &dyn Fn(usize, usize) -> f64,
        threshold: f64,
        max_size: usize,
        p: i64,
    ) -> Self {
        let mut d = vec![f64::INFINITY; n * n];
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    d[i * n + j] = dist(i.min(j), i.max(j));
                }
            }
        }
        let mut simplices = Vec::new();
        let mut index = HashMap::new();
        let mut layer: Vec<(Vec<u32>, f64)> = (0..n as u32).map(|v| (vec![v], 0.0)).collect();
        for size in 1..=max_size {
            let mut next = Vec::new();
            for (s, val) in &layer {
                index.insert(s.clone(), simplices.len());
                simplices.push((s.clone(), *val));
                if size < max_size {
                    let last = *s.last().unwrap() as usize;
                    for x in last + 1..n {
                        let mut m = *val;
                        let ok = s.iter().all(|&y| {
                            let e = d[y as usize * n + x];
                            m = m.max(e);
                            e.is_finite() && e <= threshold
                        });
                        if ok {
                            let mut t = s.clone();
                            t.push(x as u32);
                            next.push((t, m));
                        }
                    }
                }
            }
            layer = next;
        }
        Complex {
            n,
            p,
            threshold,
            d,
            index,
            simplices,
        }
    }

    fn diam(&self, s: &[u32]) -> f64 {
        let mut m = 0.0f64;
        for a in 0..s.len() {
            for b in 0..a {
                m = m.max(self.d[s[a] as usize * self.n + s[b] as usize]);
            }
        }
        m
    }

    fn norm(&self, c: i64) -> i64 {
        c.rem_euclid(self.p)
    }

    /// Simplices of `size` vertices with diameter in [lo, hi].
    fn of_size(&self, size: usize, lo: f64, hi: f64) -> Vec<usize> {
        (0..self.simplices.len())
            .filter(|&i| {
                let (s, v) = &self.simplices[i];
                s.len() == size && *v >= lo && *v <= hi
            })
            .collect()
    }

    fn boundary(&self, s: &[u32]) -> Vec<(usize, i64)> {
        (0..s.len())
            .map(|i| {
                let mut f = s.to_vec();
                f.remove(i);
                (self.index[&f], if i % 2 == 0 { 1 } else { -1 })
            })
            .collect()
    }

    fn inv(&self, a: i64) -> i64 {
        let (mut b, mut e, mut r) = (self.norm(a), self.p - 2, 1i64);
        while e > 0 {
            if e & 1 == 1 {
                r = r * b % self.p;
            }
            b = b * b % self.p;
            e >>= 1;
        }
        r
    }

    /// Rank of a set of sparse vectors over Z/p (dense elimination by pivot).
    fn rank(&self, vecs: &[HashMap<usize, i64>]) -> usize {
        let mut piv: HashMap<usize, HashMap<usize, i64>> = HashMap::new();
        let mut rank = 0;
        for v in vecs {
            let mut v: HashMap<usize, i64> = v
                .iter()
                .map(|(&k, &c)| (k, self.norm(c)))
                .filter(|&(_, c)| c != 0)
                .collect();
            while let Some(&top) = v.keys().max() {
                let Some(row) = piv.get(&top) else {
                    let inv = self.inv(v[&top]);
                    let row = v.iter().map(|(&k, &c)| (k, c * inv % self.p)).collect();
                    piv.insert(top, row);
                    rank += 1;
                    break;
                };
                let f = v[&top];
                for (&k, &c) in row {
                    let e = v.entry(k).or_insert(0);
                    *e = (*e - f * c).rem_euclid(self.p);
                }
                v.retain(|_, c| *c != 0);
            }
        }
        rank
    }
}

/// One representative as (simplex, coefficient) pairs.
fn rep_of(r: &RipsRepresentatives, i: usize) -> Vec<(Vec<u32>, i64)> {
    let reps = &r.representatives;
    let dim = r.pairs[reps.pair[i] as usize].dim as usize;
    let (s0, s1) = (
        reps.simplex_start[i] as usize,
        reps.simplex_start[i + 1] as usize,
    );
    let v0 = reps.vertex_start[i] as usize;
    (s0..s1)
        .map(|s| {
            let at = v0 + (s - s0) * (dim + 1);
            (
                reps.vertices[at..at + dim + 1].to_vec(),
                i64::from(reps.coefficients[s]),
            )
        })
        .collect()
}

fn check_layout(
    r: &RipsRepresentatives,
    cx: &Complex,
    kind: RepresentativeKind,
    dims: &[usize],
    ctx: &str,
) {
    let reps = &r.representatives;
    let count = reps.pair.len();
    assert_eq!(reps.simplex_start.len(), count + 1, "{ctx}");
    assert_eq!(reps.vertex_start.len(), count + 1, "{ctx}");
    assert_eq!(reps.simplex_start[0], 0, "{ctx}");
    assert_eq!(reps.vertex_start[0], 0, "{ctx}");
    assert_eq!(
        reps.simplex_start[count] as usize,
        reps.coefficients.len(),
        "{ctx}"
    );
    assert_eq!(
        reps.vertex_start[count] as usize,
        reps.vertices.len(),
        "{ctx}"
    );
    for i in 1..count {
        assert!(
            reps.pair[i] > reps.pair[i - 1],
            "{ctx}: pair not increasing"
        );
    }
    let mut has = vec![false; r.pairs.len()];
    for i in 0..count {
        let j = reps.pair[i] as usize;
        has[j] = true;
        let dim = r.pairs[j].dim as usize;
        let ns = (reps.simplex_start[i + 1] - reps.simplex_start[i]) as usize;
        assert!(ns > 0, "{ctx}: empty representative");
        assert_eq!(
            (reps.vertex_start[i + 1] - reps.vertex_start[i]) as usize,
            ns * (dim + 1),
            "{ctx}: vertex count"
        );
        let mut seen = std::collections::HashSet::new();
        for (s, c) in rep_of(r, i) {
            assert!(
                s.windows(2).all(|w| w[0] < w[1]),
                "{ctx}: {s:?} not ascending"
            );
            assert!(
                s.iter().all(|&v| (v as usize) < cx.n),
                "{ctx}: vertex range"
            );
            assert!(cx.index.contains_key(&s), "{ctx}: {s:?} not in the complex");
            assert!(seen.insert(s.clone()), "{ctx}: {s:?} twice");
            assert!(
                c != 0 && (c as f64) > -(cx.p as f64) / 2.0 && (c as f64) <= cx.p as f64 / 2.0,
                "{ctx}: coefficient {c}"
            );
            if cx.p == 2 {
                assert_eq!(c, 1, "{ctx}");
            }
        }
    }
    for (j, pair) in r.pairs.iter().enumerate() {
        let want = dims.contains(&(pair.dim as usize))
            && (kind == RepresentativeKind::Cocycles || pair.death.is_finite());
        assert_eq!(has[j], want, "{ctx}: pair {j} {pair:?} representative");
    }
}

fn check_cycle(cx: &Complex, pair: &Pair, z: &[(Vec<u32>, i64)], ctx: &str) {
    let k = pair.dim as usize;
    // Z1
    if k == 0 {
        assert_eq!(
            cx.norm(z.iter().map(|x| x.1).sum()),
            0,
            "{ctx}: H0 cycle does not sum to 0"
        );
    } else {
        let mut b: HashMap<usize, i64> = HashMap::new();
        for (s, c) in z {
            for (f, sg) in cx.boundary(s) {
                *b.entry(f).or_insert(0) += sg * c;
            }
        }
        assert!(
            b.values().all(|&c| cx.norm(c) == 0),
            "{ctx}: boundary non-zero"
        );
    }
    // Z2
    let top = z
        .iter()
        .map(|(s, _)| cx.diam(s))
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(
        top.to_bits(),
        pair.birth.to_bits(),
        "{ctx}: longest simplex {top}"
    );
}

fn check_cocycle(cx: &Complex, pair: &Pair, f: &[(Vec<u32>, i64)], ctx: &str) {
    let k = pair.dim as usize;
    // C2
    for (s, _) in f {
        let d = cx.diam(s);
        assert!(d >= pair.birth, "{ctx}: {s:?} below the birth");
        assert!(d <= pair.death, "{ctx}: {s:?} above the death");
    }
    let low = f
        .iter()
        .map(|(s, _)| cx.diam(s))
        .fold(f64::INFINITY, f64::min);
    assert_eq!(
        low.to_bits(),
        pair.birth.to_bits(),
        "{ctx}: birth not attained"
    );
    // C1, C3 over the cofacets in the complex.
    let val: HashMap<&[u32], i64> = f.iter().map(|(s, c)| (s.as_slice(), *c)).collect();
    let mut at_death = false;
    for t in cx.of_size(k + 2, 0.0, f64::INFINITY) {
        let (s, dt) = &cx.simplices[t];
        let mut c = 0i64;
        for i in 0..s.len() {
            let mut face = s.clone();
            face.remove(i);
            if let Some(&v) = val.get(face.as_slice()) {
                c += if i % 2 == 0 { v } else { -v };
            }
        }
        if cx.norm(c) == 0 {
            continue;
        }
        assert!(
            *dt >= pair.death,
            "{ctx}: coboundary non-zero on {s:?} at {dt} below the death"
        );
        if *dt == pair.death {
            at_death = true;
        }
    }
    if pair.death.is_finite() {
        assert!(at_death, "{ctx}: coboundary vanishes at the death");
    }
}

/// Z3 and Z4 for the cycles of one bar value, by ranks: projecting away the
/// simplices below b, z is in Z(K_<b) + B(K_t) iff it is in the span of the
/// projected boundaries of the (k+1)-simplices of K_t.
fn check_cycles_rank(cx: &Complex, pair: &Pair, zs: &[Vec<(Vec<u32>, i64)>], ctx: &str) {
    let k = pair.dim as usize;
    let (b, d) = (pair.birth, pair.death);
    let proj = |v: &mut HashMap<usize, i64>| v.retain(|&i, _| cx.simplices[i].1 >= b);
    let gens = |upto_strict: bool| -> Vec<HashMap<usize, i64>> {
        cx.of_size(k + 2, b, d)
            .into_iter()
            .filter(|&t| !upto_strict || cx.simplices[t].1 < d)
            .map(|t| {
                let mut v: HashMap<usize, i64> =
                    cx.boundary(&cx.simplices[t].0).into_iter().collect();
                proj(&mut v);
                v
            })
            .collect()
    };
    let zv: Vec<HashMap<usize, i64>> = zs
        .iter()
        .map(|z| {
            let mut v: HashMap<usize, i64> = z.iter().map(|(s, c)| (cx.index[s], *c)).collect();
            proj(&mut v);
            v
        })
        .collect();
    let below = gens(true);
    let r0 = cx.rank(&below);
    let mut with = below.clone();
    with.extend(zv.iter().cloned());
    assert_eq!(
        cx.rank(&with),
        r0 + zs.len(),
        "{ctx}: Z3 (born at b, alive until d) fails"
    );
    let upto = gens(false);
    let r1 = cx.rank(&upto);
    for z in &zv {
        let mut w = upto.clone();
        w.push(z.clone());
        assert_eq!(cx.rank(&w), r1, "{ctx}: Z4 (dies at d) fails");
    }
}

fn pairing(cx: &Complex, f: &[(Vec<u32>, i64)], z: &[(Vec<u32>, i64)]) -> i64 {
    let fv: HashMap<&[u32], i64> = f.iter().map(|(s, c)| (s.as_slice(), *c)).collect();
    cx.norm(
        z.iter()
            .map(|(s, c)| fv.get(s.as_slice()).map_or(0, |v| v * c))
            .sum(),
    )
}

fn det_nonzero(cx: &Complex, m: Vec<Vec<i64>>) -> bool {
    let rows: Vec<HashMap<usize, i64>> = m
        .into_iter()
        .map(|r| r.into_iter().enumerate().filter(|&(_, c)| c != 0).collect())
        .collect();
    cx.rank(&rows) == rows.len()
}

#[allow(clippy::too_many_arguments)]
fn check_all(
    cx: &Complex,
    cyc: &RipsRepresentatives,
    coc: &RipsRepresentatives,
    plain: Vec<Pair>,
    max_dim: usize,
    ranks: bool,
    ctx: &str,
) {
    let dims: Vec<usize> = (0..=max_dim).collect();
    assert_same(cyc.pairs.clone(), plain, &format!("{ctx}: pairs"));
    assert_eq!(cyc.pairs, coc.pairs, "{ctx}: pairs depend on the kind");
    check_layout(
        cyc,
        cx,
        RepresentativeKind::Cycles,
        &dims,
        &format!("{ctx} cycles"),
    );
    check_layout(
        coc,
        cx,
        RepresentativeKind::Cocycles,
        &dims,
        &format!("{ctx} cocycles"),
    );
    let index_of = |r: &RipsRepresentatives| -> HashMap<usize, usize> {
        r.representatives
            .pair
            .iter()
            .enumerate()
            .map(|(i, &j)| (j as usize, i))
            .collect()
    };
    let (zi, fi) = (index_of(cyc), index_of(coc));
    let mut groups: HashMap<(u32, u64, u64), Vec<usize>> = HashMap::new();
    for (j, pair) in cyc.pairs.iter().enumerate() {
        let f = rep_of(coc, fi[&j]);
        check_cocycle(cx, pair, &f, &format!("{ctx} cocycle {j} {pair:?}"));
        if pair.death.is_finite() {
            let z = rep_of(cyc, zi[&j]);
            check_cycle(cx, pair, &z, &format!("{ctx} cycle {j} {pair:?}"));
            groups
                .entry((pair.dim, pair.birth.to_bits(), pair.death.to_bits()))
                .or_default()
                .push(j);
        }
    }
    for js in groups.values() {
        let zs: Vec<_> = js.iter().map(|&j| rep_of(cyc, zi[&j])).collect();
        let fs: Vec<_> = js.iter().map(|&j| rep_of(coc, fi[&j])).collect();
        let m = fs
            .iter()
            .map(|f| zs.iter().map(|z| pairing(cx, f, z)).collect())
            .collect();
        let pair = &cyc.pairs[js[0]];
        assert!(
            det_nonzero(cx, m),
            "{ctx}: pairing matrix of {pair:?} x{} singular",
            js.len()
        );
        if ranks {
            if pair.dim == 0 {
                // A 0-cycle is a boundary iff it sums to zero on every component.
                let comps = |t: f64, strict: bool| {
                    let n = cx.n;
                    let mut parent: Vec<usize> = (0..n).collect();
                    fn find(p: &mut [usize], mut x: usize) -> usize {
                        while p[x] != x {
                            p[x] = p[p[x]];
                            x = p[x];
                        }
                        x
                    }
                    for i in 0..n {
                        for j in 0..i {
                            let e = cx.d[i * n + j];
                            if e <= cx.threshold && (if strict { e < t } else { e <= t }) {
                                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                                parent[a] = b;
                            }
                        }
                    }
                    (0..n).map(|x| find(&mut parent, x)).collect::<Vec<_>>()
                };
                let (lt, le) = (comps(pair.death, true), comps(pair.death, false));
                let sums = |z: &[(Vec<u32>, i64)], comp: &[usize]| -> HashMap<usize, i64> {
                    let mut m = HashMap::new();
                    for (s, c) in z {
                        *m.entry(comp[s[0] as usize]).or_insert(0) += c;
                    }
                    m.into_iter()
                        .map(|(k, c)| (k, cx.norm(c)))
                        .filter(|&(_, c)| c != 0)
                        .collect()
                };
                let before: Vec<_> = zs.iter().map(|z| sums(z, &lt)).collect();
                assert_eq!(
                    cx.rank(&before),
                    zs.len(),
                    "{ctx}: H0 cycles {pair:?} not independent before the death"
                );
                for z in &zs {
                    assert!(
                        sums(z, &le).is_empty(),
                        "{ctx}: H0 cycle {pair:?} not a boundary at the death"
                    );
                }
            } else {
                check_cycles_rank(cx, pair, &zs, &format!("{ctx} {pair:?} x{}", js.len()));
            }
        }
    }
}

fn opts(threshold: f64, max_dim: usize, modulus: u32) -> RipsOptions {
    RipsOptions {
        threshold,
        max_dim,
        modulus,
        collapse: Collapse::Auto,
    }
}

#[test]
fn point_clouds_against_the_explicit_complex() {
    let mut rng = Rng(424242);
    for case in 0..700 {
        let n = rng.range(1, 11);
        let dim = rng.range(1, 3);
        let quantized = rng.below(3) == 0;
        let pts: Vec<f64> = (0..n * dim)
            .map(|_| {
                if quantized {
                    rng.below(3) as f64
                } else {
                    rng.f64()
                }
            })
            .collect();
        let max_dim = rng.range(0, if n <= 8 { 3 } else { 2 });
        let modulus = [2u32, 2, 3, 5, 7, 46337, 2_147_483_647][rng.range(0, 6)];
        let dist =
            |i: usize, j: usize| euclid(&pts[i * dim..(i + 1) * dim], &pts[j * dim..(j + 1) * dim]);
        let threshold = match rng.below(4) {
            0 if n >= 2 => dist(0, n - 1),
            1 => rng.f64() * if quantized { 3.0 } else { 1.0 },
            _ => f64::INFINITY,
        };
        let o = opts(threshold, max_dim, modulus);
        let dims: Vec<usize> = (0..=max_dim).collect();
        let cyc =
            rips_representatives_from_points(&pts, dim, &o, RepresentativeKind::Cycles, &dims)
                .unwrap();
        let coc =
            rips_representatives_from_points(&pts, dim, &o, RepresentativeKind::Cocycles, &dims)
                .unwrap();
        let cx = Complex::new(n, &dist, threshold, max_dim + 2, i64::from(modulus));
        let plain = rips_from_points(&pts, dim, &o).unwrap();
        let ctx = format!("case {case}: n={n} dim={dim} q={quantized} t={threshold} k={max_dim} p={modulus} pts={pts:?}");
        check_all(&cx, &cyc, &coc, plain, max_dim, n <= 9, &ctx);
    }
}

#[test]
fn distance_matrices_against_the_explicit_complex() {
    let mut rng = Rng(8080);
    for case in 0..500 {
        let n = rng.range(1, 10);
        let max_dim = rng.range(0, 2);
        let modulus = [2u32, 3, 5][rng.range(0, 2)];
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..i {
                let v = match rng.below(6) {
                    0 => f64::INFINITY,
                    1 | 2 => rng.below(4) as f64,
                    _ => rng.f64() * 4.0,
                };
                m[i * n + j] = v;
                m[j * n + i] = v;
            }
        }
        let threshold = if rng.below(2) == 0 {
            f64::INFINITY
        } else {
            rng.f64() * 4.0
        };
        let o = opts(threshold, max_dim, modulus);
        let dims: Vec<usize> = (0..=max_dim).collect();
        let cyc =
            rips_representatives_from_distance_matrix(&m, n, &o, RepresentativeKind::Cycles, &dims)
                .unwrap();
        let coc = rips_representatives_from_distance_matrix(
            &m,
            n,
            &o,
            RepresentativeKind::Cocycles,
            &dims,
        )
        .unwrap();
        let mm = m.clone();
        let dist = move |i: usize, j: usize| mm[j * n + i];
        let cx = Complex::new(n, &dist, threshold, max_dim + 2, i64::from(modulus));
        let plain = rips_from_distance_matrix(&m, n, &o).unwrap();
        let ctx = format!("case {case}: n={n} t={threshold} k={max_dim} p={modulus} m={m:?}");
        check_all(&cx, &cyc, &coc, plain, max_dim, true, &ctx);
    }
}

#[test]
fn larger_clouds_keep_every_check() {
    let mut rng = Rng(77);
    for case in 0..40 {
        let n = rng.range(12, 18);
        let dim = rng.range(2, 3);
        let pts: Vec<f64> = (0..n * dim).map(|_| rng.f64()).collect();
        let max_dim = if case % 3 == 0 { 2 } else { 1 };
        let modulus = [2u32, 3][case % 2];
        let dist =
            |i: usize, j: usize| euclid(&pts[i * dim..(i + 1) * dim], &pts[j * dim..(j + 1) * dim]);
        let o = opts(f64::INFINITY, max_dim, modulus);
        let dims: Vec<usize> = (0..=max_dim).collect();
        let cyc =
            rips_representatives_from_points(&pts, dim, &o, RepresentativeKind::Cycles, &dims)
                .unwrap();
        let coc =
            rips_representatives_from_points(&pts, dim, &o, RepresentativeKind::Cocycles, &dims)
                .unwrap();
        let cx = Complex::new(n, &dist, f64::INFINITY, max_dim + 2, i64::from(modulus));
        let plain = rips_from_points(&pts, dim, &o).unwrap();
        check_all(
            &cx,
            &cyc,
            &coc,
            plain,
            max_dim,
            true,
            &format!("case {case} n={n}"),
        );
    }
}

#[test]
fn matrix_path_and_dimension_subsets_agree() {
    let mut rng = Rng(5150);
    for case in 0..60 {
        let n = rng.range(2, 14);
        let dim = rng.range(1, 3);
        let pts: Vec<f64> = (0..n * dim).map(|_| rng.f64()).collect();
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..i {
                let v = euclid(&pts[j * dim..(j + 1) * dim], &pts[i * dim..(i + 1) * dim]);
                m[i * n + j] = v;
                m[j * n + i] = v;
            }
        }
        let max_dim = 1 + case % 2;
        let o = opts(
            if case % 3 == 0 { 0.5 } else { f64::INFINITY },
            max_dim,
            [2, 3][case % 2],
        );
        for kind in [RepresentativeKind::Cycles, RepresentativeKind::Cocycles] {
            let all: Vec<usize> = (0..=max_dim).collect();
            let a = rips_representatives_from_points(&pts, dim, &o, kind, &all).unwrap();
            let b = rips_representatives_from_distance_matrix(&m, n, &o, kind, &all).unwrap();
            assert_eq!(a, b, "case {case} {kind:?}: matrix path differs");
            let none = rips_representatives_from_points(&pts, dim, &o, kind, &[]).unwrap();
            assert_eq!(none.pairs, a.pairs, "case {case}");
            assert!(none.representatives.pair.is_empty());
            for d in 0..=max_dim {
                let one = rips_representatives_from_points(&pts, dim, &o, kind, &[d, max_dim + 3])
                    .unwrap();
                assert_eq!(one.pairs, a.pairs, "case {case}");
                let keep: Vec<usize> = (0..a.representatives.pair.len())
                    .filter(|&i| a.pairs[a.representatives.pair[i] as usize].dim as usize == d)
                    .collect();
                assert_eq!(
                    one.representatives.pair.len(),
                    keep.len(),
                    "case {case} H{d}"
                );
                for (x, &i) in keep.iter().enumerate() {
                    assert_eq!(rep_of(&one, x), rep_of(&a, i), "case {case} H{d} rep {i}");
                }
            }
        }
    }
}

#[test]
fn invalid_input_is_refused() {
    let o = opts(f64::INFINITY, 1, 2);
    let kind = RepresentativeKind::Cycles;
    assert!(rips_representatives_from_points(&[], 2, &o, kind, &[1]).is_err());
    assert!(rips_representatives_from_points(&[0.0, f64::NAN], 1, &o, kind, &[1]).is_err());
    assert!(
        rips_representatives_from_points(&[0.0, 1.0], 1, &opts(f64::NAN, 1, 2), kind, &[1])
            .is_err()
    );
    assert!(
        rips_representatives_from_points(&[0.0, 1.0], 1, &opts(1.0, 1, 4), kind, &[1]).is_err()
    );
    assert!(
        rips_representatives_from_points(&[0.0, 1.0], 1, &opts(1.0, 99, 2), kind, &[1]).is_err()
    );
    assert!(
        rips_representatives_from_distance_matrix(&[0.0, -1.0, -1.0, 0.0], 2, &o, kind, &[1])
            .is_err()
    );
    assert!(
        rips_representatives_from_distance_matrix(&[0.0, 1.0, 1.0], 2, &o, kind, &[1]).is_err()
    );
}
