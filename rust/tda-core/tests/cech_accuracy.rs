//! The accuracy contract of the Čech family's filtration values, against the exact reference of
//! `tests/exact_ball/`: every value of the full Čech complex
//! (`geometry::cech`, dimensions 1 to 4) and of the Delaunay–Čech complex
//! (`alpha::delaunay_cech`, dimensions 1 to 3) is the radius of the smallest
//! ball enclosing the simplex's vertices within `2^-44` relatively (its
//! nearest double outside [2^-1021, 2^1023)), never NaN; the full Čech
//! complex keeps exactly the simplices whose exact radius is at most the
//! cutoff; and the persistence pairs of the builders' order are those of the
//! exact values' order, simplex for simplex.
//!
//! `survey` (ignored) prints accuracy measurements on the corpus
//! (`CA_SURVEY=all` for the large clouds too).

#![allow(clippy::needless_range_loop)]

mod exact_ball;
mod exact_reference;

use exact_ball::*;
use exact_reference::ulps;
use std::cmp::Ordering;
use std::collections::HashMap;
use topolab_tda::alpha::delaunay_cech::delaunay_cech_filtration;
use topolab_tda::geometry::cech::cech_complex;
use topolab_tda::persistence::{persistence_diagram, FilteredCells};

/// splitmix64: the same doubles on every platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1) on the 2^-53 grid.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }
    /// Roughly normal (sum of uniforms), for directions.
    fn normalish(&mut self) -> f64 {
        (0..6).map(|_| self.unit()).sum::<f64>() - 3.0
    }
}

fn pow2(k: i32) -> f64 {
    let mut v = 1.0f64;
    let mut k = k;
    while k > 0 {
        let s = k.min(1000);
        v *= f64::from_bits(((1023 + s) as u64) << 52);
        k -= s;
    }
    while k < 0 {
        let s = (-k).min(1000);
        v *= f64::from_bits(((1023 - s) as u64) << 52);
        k += s;
    }
    v
}

/// A cloud: name, dimension, points, the full Čech cutoff and simplex
/// dimension cap.
struct Cloud {
    name: String,
    dim: usize,
    points: Vec<f64>,
    radius: f64,
    max_dim: i32,
}

fn uniform(rng: &mut Rng, n: usize, dim: usize) -> Vec<f64> {
    (0..n * dim).map(|_| rng.unit()).collect()
}

/// Points on the unit sphere `S^(dim-1)` (rounded), radially perturbed by
/// `noise`.
fn sphere(rng: &mut Rng, n: usize, dim: usize, noise: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(n * dim);
    while out.len() < n * dim {
        let p: Vec<f64> = (0..dim).map(|_| rng.normalish()).collect();
        let r = p.iter().map(|x| x * x).sum::<f64>().sqrt();
        if r < 0.1 {
            continue;
        }
        let s = (1.0 + noise * (rng.unit() - 0.5)) / r;
        out.extend(p.iter().map(|x| x * s));
    }
    out
}

fn lattice(dim: usize, side: usize, step: f64) -> Vec<f64> {
    let total = side.pow(dim as u32);
    let mut out = Vec::with_capacity(total * dim);
    for id in 0..total {
        let mut k = id;
        for _ in 0..dim {
            out.push((k % side) as f64 * step);
            k /= side;
        }
    }
    out
}

fn scaled(points: &[f64], k: i32) -> Vec<f64> {
    let f = pow2(k);
    points.iter().map(|x| x * f).collect()
}

/// The corpus: small enough for the brute-force reference on the full Čech
/// complex.
fn corpus() -> Vec<Cloud> {
    let mut rng = Rng(35);
    let mut out = Vec::new();
    let mut add = |name: &str, dim: usize, points: Vec<f64>, radius: f64, max_dim: i32| {
        out.push(Cloud {
            name: name.to_string(),
            dim,
            points,
            radius,
            max_dim,
        })
    };
    add("uniform 1D 40", 1, uniform(&mut rng, 40, 1), 0.05, 2);
    add("uniform 2D 60", 2, uniform(&mut rng, 60, 2), 0.15, 3);
    add("uniform 3D 50", 3, uniform(&mut rng, 50, 3), 0.25, 3);
    add("uniform 3D 25, dim 4", 3, uniform(&mut rng, 25, 3), 0.3, 4);
    add("uniform 4D 30", 4, uniform(&mut rng, 30, 4), 0.4, 4);
    // Near-degenerate.
    add(
        "near-collinear 2D 40 (band 1e-9)",
        2,
        (0..40)
            .flat_map(|_| {
                let t = rng.unit();
                [t, 0.5 * t + 1e-9 * rng.unit()]
            })
            .collect(),
        0.2,
        3,
    );
    add(
        "near-cocircular 2D 40 (1e-12)",
        2,
        sphere(&mut rng, 40, 2, 1e-12),
        0.6,
        3,
    );
    add(
        "near-cospherical 3D 40 (1e-12)",
        3,
        sphere(&mut rng, 40, 3, 1e-12),
        0.6,
        3,
    );
    add(
        "near-cospherical 4D 30 (1e-12)",
        4,
        sphere(&mut rng, 30, 4, 1e-12),
        0.7,
        4,
    );
    add(
        "sheet 3D 40 (thickness 1e-7)",
        3,
        (0..40)
            .flat_map(|_| [rng.unit(), rng.unit(), 1e-7 * rng.unit()])
            .collect(),
        0.3,
        3,
    );
    add("lattice Z^2 6x6", 2, lattice(2, 6, 1.0), 1.5, 3);
    add("lattice 0.1 Z^2 6x6", 2, lattice(2, 6, 0.1), 0.15, 3);
    add("lattice Z^3 3^3", 3, lattice(3, 3, 1.0), 1.0, 3);
    add("lattice 0.1 Z^3 3^3", 3, lattice(3, 3, 0.1), 0.1, 3);
    add("lattice Z^4 2^4", 4, lattice(4, 2, 1.0), 1.0, 4);
    add(
        "fcc 2^3 cells",
        3,
        {
            let mut v = Vec::new();
            for x in 0..2 {
                for y in 0..2 {
                    for z in 0..2 {
                        for o in [
                            [0.0, 0.0, 0.0],
                            [0.5, 0.5, 0.0],
                            [0.5, 0.0, 0.5],
                            [0.0, 0.5, 0.5],
                        ] {
                            v.extend([x as f64 + o[0], y as f64 + o[1], z as f64 + o[2]]);
                        }
                    }
                }
            }
            v
        },
        0.8,
        3,
    );
    // Cutoffs above the circumradius of the sphere: sets of four and more
    // near-cocircular (near-cospherical) points.
    add(
        "near-cocircular 2D 12 (1e-12), r 1.1",
        2,
        sphere(&mut rng, 12, 2, 1e-12),
        1.1,
        3,
    );
    add(
        "near-cospherical 3D 12 (1e-12), r 1.1",
        3,
        sphere(&mut rng, 12, 3, 1e-12),
        1.1,
        4,
    );
    add(
        "near-cospherical 4D 10 (1e-12), r 1.1",
        4,
        sphere(&mut rng, 10, 4, 1e-12),
        1.1,
        5,
    );
    add(
        "near-cospherical 3D 12 (1e-15), r 1.1",
        3,
        sphere(&mut rng, 12, 3, 1e-15),
        1.1,
        4,
    );
    // Exactly cocircular: the 12 integer points on the circle of radius 5.
    add(
        "cocircular Z^2, radius 5",
        2,
        vec![
            5.0, 0.0, 4.0, 3.0, 3.0, 4.0, 0.0, 5.0, -3.0, 4.0, -4.0, 3.0, -5.0, 0.0, -4.0, -3.0,
            -3.0, -4.0, 0.0, -5.0, 3.0, -4.0, 4.0, -3.0,
        ],
        5.5,
        3,
    );
    // Acute needles: (0, 0), (1, 0), (1 - d, e) with d = e^2 / 2, far apart.
    add(
        "acute needles 2D",
        2,
        (0..12)
            .flat_map(|k| {
                let e = pow2(-(4 + 2 * k));
                let x = 4.0 * k as f64;
                [x, 0.0, x + 1.0, 0.0, x + 1.0 - e * e / 2.0, e]
            })
            .collect(),
        0.6,
        2,
    );
    // Acute simplices with one edge so short that the square of the area or of
    // the volume has few bits left above the least double, or none: the edge
    // from (0, .., 0) to (0, .., t) and the points (1.25, y, t / 2), |y| = 0.5.
    let rims: [&[&[f64]]; 3] = [
        &[&[]],
        &[&[0.5], &[-0.5]],
        &[
            &[0.5, 0.0],
            &[-0.25, 0.4330127018922193],
            &[-0.25, -0.4330127018922193],
        ],
    ];
    for (rim, dim) in rims.into_iter().zip(2..) {
        let mut points = Vec::new();
        for g in 0..14 {
            let t = match g {
                0 => pow2(-536),
                _ => 1.2 * pow2(-511 - 2 * g),
            };
            let mut point = |x: f64, y: &[f64], z: f64| {
                points.push(4.0 * f64::from(g) + x);
                points.extend(y);
                points.push(z);
            };
            let origin = vec![0.0; dim - 2];
            point(0.0, &origin, 0.0);
            point(0.0, &origin, t);
            for y in rim {
                point(1.25, y, 0.5 * t);
            }
        }
        add(
            &format!("needles {dim}D, one edge 2^-513 to 2^-537"),
            dim,
            points,
            0.8,
            dim as i32,
        );
    }
    // Far from the origin.
    let base = uniform(&mut rng, 40, 3);
    add(
        "uniform 3D 40 at 1e6",
        3,
        base.iter().map(|x| 1e6 + x).collect(),
        0.3,
        3,
    );
    add(
        "uniform 3D 40 at 1e12",
        3,
        base.iter().map(|x| 1e12 + x).collect(),
        0.3,
        3,
    );
    // Extreme scales.
    let base2 = uniform(&mut rng, 40, 2);
    let base3 = uniform(&mut rng, 30, 3);
    let base4 = uniform(&mut rng, 25, 4);
    for k in [-1070, -1040, -600, -540, 520, 600, 1000, 1020] {
        add(
            &format!("uniform 2D 40 times 2^{k}"),
            2,
            scaled(&base2, k),
            0.2 * pow2(k),
            3,
        );
        add(
            &format!("uniform 3D 30 times 2^{k}"),
            3,
            scaled(&base3, k),
            0.3 * pow2(k),
            3,
        );
        add(
            &format!("uniform 4D 25 times 2^{k}"),
            4,
            scaled(&base4, k),
            0.45 * pow2(k),
            4,
        );
    }
    // Differences beyond the double range.
    add(
        "uniform 2D 12 in [-2^1023, 2^1023)",
        2,
        (0..24)
            .map(|_| (2.0 * rng.unit() - 1.0) * pow2(1023))
            .collect(),
        f64::MAX,
        2,
    );
    add(
        "uniform 3D 10 in [-2^1023, 2^1023)",
        3,
        (0..30)
            .map(|_| (2.0 * rng.unit() - 1.0) * pow2(1023))
            .collect(),
        f64::MAX,
        3,
    );
    out
}

/// Bigger clouds for the survey only.
fn large_corpus() -> Vec<Cloud> {
    let mut rng = Rng(3535);
    vec![
        Cloud {
            name: "uniform 3D 400".into(),
            dim: 3,
            points: uniform(&mut rng, 400, 3),
            radius: 0.15,
            max_dim: 3,
        },
        Cloud {
            name: "uniform 4D 120".into(),
            dim: 4,
            points: uniform(&mut rng, 120, 4),
            radius: 0.3,
            max_dim: 4,
        },
        Cloud {
            name: "near-cospherical 3D 300 (1e-12)".into(),
            dim: 3,
            points: sphere(&mut rng, 300, 3, 1e-12),
            radius: 0.3,
            max_dim: 3,
        },
    ]
}

// ---- complexes with values ---------------------------------------------------

/// Simplices (ascending vertex lists) with the builder's values.
struct Valued {
    simplices: Vec<Vec<u32>>,
    values: Vec<f64>,
}

fn full_cech(c: &Cloud) -> Valued {
    let nerve = cech_complex(&c.points, c.dim, c.radius, c.max_dim, usize::MAX).unwrap();
    let mut out = Valued {
        simplices: Vec::new(),
        values: Vec::new(),
    };
    for level in &nerve.levels {
        for (row, &v) in level.vertices.chunks_exact(level.width).zip(&level.values) {
            out.simplices.push(row.to_vec());
            out.values.push(v);
        }
    }
    out
}

/// The Delaunay–Čech filtration, `Err` with the builder's message when it
/// refuses the cloud, `Ok(None)` above dimension 3.
fn dcech_checked(c: &Cloud) -> Result<Option<Valued>, String> {
    if c.dim > 3 {
        return Ok(None);
    }
    let f = delaunay_cech_filtration(&c.points, c.dim)
        .map_err(|e| e.to_string())?
        .filtration;
    let mut out = Valued {
        simplices: Vec::new(),
        values: Vec::new(),
    };
    for d in 0..=f.dimension.max(0) as usize {
        for i in 0..f.count(d) {
            out.simplices
                .push(f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)].to_vec());
            out.values.push(f.values[d][i]);
        }
    }
    Ok(Some(out))
}

/// The exact full Čech complex the contract demands: every vertex set of at
/// most `max_dim + 1` points all of whose allowed values (the exact radius
/// within 2^-44, or its nearest double) are at most the cutoff, by
/// expansion (a superset's ball is never smaller), with the exact squared
/// radii. A builder must keep these and may keep, besides, simplices with
/// some allowed value at most the cutoff ([`allowed_at_or_below`]).
fn exact_full_cech(c: &Cloud) -> HashMap<Vec<u32>, Q> {
    let n = c.points.len() / c.dim;
    let mut out = HashMap::new();
    let mut level: Vec<Vec<u32>> = (0..n as u32).map(|v| vec![v]).collect();
    for s in &level {
        out.insert(s.clone(), Q::zero());
    }
    for _ in 1..=c.max_dim {
        let mut next = Vec::new();
        for s in &level {
            for v in s[s.len() - 1] + 1..n as u32 {
                let mut t = s.clone();
                t.push(v);
                // All facets present.
                let closed = (0..t.len()).all(|j| {
                    let f: Vec<u32> = t
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| i != j)
                        .map(|(_, &x)| x)
                        .collect();
                    out.contains_key(&f)
                });
                if !closed {
                    continue;
                }
                let q = simplex_r2(&c.points, c.dim, &t);
                if allowed_at_or_below(&q, c.radius).1 {
                    out.insert(t.clone(), q);
                    next.push(t);
                }
            }
        }
        level = next;
    }
    out
}

/// Whether two diagrams (`(dimension, birth, death)`) are within `delta` in
/// the bottleneck distance of the logarithms of their values (values
/// equal, or both positive and finite with `|ln(a / b)| <= delta`; a point
/// may go to the diagonal when `ln(death / birth) <= 2 delta`). Two
/// filtrations of one complex whose values are within a relative `eps` of
/// each other have logarithms within `-ln(1 - eps)`, so by the stability
/// theorem (Cohen-Steiner, Edelsbrunner, Harer 2007) their diagrams are
/// that close.
fn diagrams_close(x: &[(u32, f64, f64)], y: &[(u32, f64, f64)], delta: f64) -> bool {
    let close = |a: f64, b: f64| {
        a == b
            || (a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() && (a / b).ln().abs() <= delta)
    };
    let to_diag = |p: &(u32, f64, f64)| {
        p.1 == p.2 || (p.1 > 0.0 && p.2.is_finite() && (p.2 / p.1).ln() <= 2.0 * delta)
    };
    let dims: std::collections::BTreeSet<u32> = x.iter().chain(y).map(|p| p.0).collect();
    for d in dims {
        let xs: Vec<&(u32, f64, f64)> = x.iter().filter(|p| p.0 == d).collect();
        let ys: Vec<&(u32, f64, f64)> = y.iter().filter(|p| p.0 == d).collect();
        let (nx, ny) = (xs.len(), ys.len());
        // Left: xs then the diagonal copies of ys; right: ys then the
        // diagonal copies of xs.
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nx + ny];
        for i in 0..nx {
            for j in 0..ny {
                if close(xs[i].1, ys[j].1) && close(xs[i].2, ys[j].2) {
                    adj[i].push(j);
                }
            }
            if to_diag(xs[i]) {
                adj[i].push(ny + i);
            }
        }
        for j in 0..ny {
            if to_diag(ys[j]) {
                adj[nx + j].push(j);
            }
            for i in 0..nx {
                adj[nx + j].push(ny + i);
            }
        }
        // Kuhn's augmenting paths.
        let mut owner: Vec<Option<usize>> = vec![None; nx + ny];
        fn augment(
            u: usize,
            adj: &[Vec<usize>],
            seen: &mut [bool],
            owner: &mut [Option<usize>],
        ) -> bool {
            for &v in &adj[u] {
                if seen[v] {
                    continue;
                }
                seen[v] = true;
                if owner[v].is_none() || augment(owner[v].unwrap(), adj, seen, owner) {
                    owner[v] = Some(u);
                    return true;
                }
            }
            false
        }
        for u in 0..nx + ny {
            let mut seen = vec![false; nx + ny];
            if !augment(u, &adj, &mut seen, &mut owner) {
                return false;
            }
        }
    }
    true
}

/// A persistence pair as simplices.
type SimplexPair = (u32, Vec<u32>, Option<Vec<u32>>);

/// The pairs `(dimension, birth simplex, death simplex)` of the order given
/// by `cmp` on indices into `simplices`, ties by dimension then
/// lexicographically.
fn pairs_of(simplices: &[Vec<u32>], cmp: &dyn Fn(usize, usize) -> Ordering) -> Vec<SimplexPair> {
    let mut order: Vec<usize> = (0..simplices.len()).collect();
    order.sort_by(|&a, &b| {
        cmp(a, b)
            .then(simplices[a].len().cmp(&simplices[b].len()))
            .then(simplices[a].cmp(&simplices[b]))
    });
    let mut rank = HashMap::new();
    for (r, &i) in order.iter().enumerate() {
        rank.insert(simplices[i].clone(), r as u32);
    }
    struct View {
        dims: Vec<u32>,
        facets: Vec<Vec<u32>>,
    }
    impl FilteredCells for View {
        fn num_cells(&self) -> u32 {
            self.dims.len() as u32
        }
        fn dimension(&self, k: u32) -> u32 {
            self.dims[k as usize]
        }
        fn value(&self, k: u32) -> f64 {
            k as f64
        }
        fn facets<'a>(&'a self, k: u32, _buf: &'a mut Vec<u32>) -> &'a [u32] {
            &self.facets[k as usize]
        }
    }
    let view = View {
        dims: order
            .iter()
            .map(|&i| simplices[i].len() as u32 - 1)
            .collect(),
        facets: order
            .iter()
            .map(|&i| {
                let s = &simplices[i];
                if s.len() < 2 {
                    return Vec::new();
                }
                (0..s.len())
                    .map(|j| {
                        let f: Vec<u32> = s
                            .iter()
                            .enumerate()
                            .filter(|&(t, _)| t != j)
                            .map(|(_, &x)| x)
                            .collect();
                        rank[&f]
                    })
                    .collect()
            })
            .collect(),
    };
    let dg = persistence_diagram(&view, 2).unwrap();
    let mut out = Vec::new();
    for p in dg.pairs() {
        out.push((
            p.dimension,
            simplices[order[p.birth_cell as usize]].clone(),
            p.death_cell.map(|c| simplices[order[c as usize]].clone()),
        ));
    }
    out.sort();
    out
}

/// What the survey and the tests measure on one complex.
#[derive(Default, Debug)]
struct Report {
    simplices: usize,
    outside: usize,
    nan: usize,
    worst_rel: f64,
    worst_ulps: u64,
    worst_at: String,
    /// Full Čech: kept with an exact radius above the cutoff, and missing
    /// with one at or below it.
    extra: usize,
    missing: usize,
    same_order: bool,
    same_pairs: bool,
    /// When the pairs differ: whether the diagrams are within the
    /// contract's bound in the bottleneck distance of the logarithms.
    close_diagrams: bool,
    pairs: usize,
}

fn measure(points: &[f64], dim: usize, cx: &Valued, exact: &HashMap<Vec<u32>, Q>) -> Report {
    let mut rep = Report {
        simplices: cx.simplices.len(),
        ..Report::default()
    };
    let mut ex: Vec<Q> = Vec::with_capacity(cx.simplices.len());
    for (s, &got) in cx.simplices.iter().zip(&cx.values) {
        let q = match exact.get(s) {
            Some(q) => q.clone(),
            None => simplex_r2(points, dim, s),
        };
        if got.is_nan() {
            rep.nan += 1;
        }
        if !radius_within_contract(&q, got) {
            rep.outside += 1;
        }
        let rel = radius_rel_err(&q, got);
        let u = ulps(got, round_sqrt(&q));
        if rel > rep.worst_rel || (rel == rep.worst_rel && u > rep.worst_ulps) {
            rep.worst_rel = rel;
            rep.worst_at = format!("{s:?}: {got:e}, exact {:e}", round_sqrt(&q));
        }
        rep.worst_ulps = rep.worst_ulps.max(u);
        ex.push(q);
    }
    // The best order doubles can give: the exact values' nearest doubles
    // (exact values closer than that tie there, and the tie rule decides).
    let near: Vec<f64> = ex.iter().map(round_sqrt).collect();
    let builder_cmp = |a: usize, b: usize| cx.values[a].total_cmp(&cx.values[b]);
    let exact_cmp = |a: usize, b: usize| near[a].total_cmp(&near[b]);
    let key = |cmp: &dyn Fn(usize, usize) -> Ordering| {
        let mut order: Vec<usize> = (0..cx.simplices.len()).collect();
        order.sort_by(|&a, &b| {
            cmp(a, b)
                .then(cx.simplices[a].len().cmp(&cx.simplices[b].len()))
                .then(cx.simplices[a].cmp(&cx.simplices[b]))
        });
        order
    };
    rep.same_order = key(&builder_cmp) == key(&exact_cmp);
    let pb = pairs_of(&cx.simplices, &builder_cmp);
    let pe = pairs_of(&cx.simplices, &exact_cmp);
    rep.pairs = pe.len();
    rep.same_pairs = pb == pe;
    rep.close_diagrams = rep.same_pairs || {
        let index: HashMap<&Vec<u32>, usize> = cx
            .simplices
            .iter()
            .enumerate()
            .map(|(i, s)| (s, i))
            .collect();
        let values = |pairs: &[SimplexPair], v: &dyn Fn(usize) -> f64| {
            pairs
                .iter()
                .map(|(d, b, e)| {
                    (
                        *d,
                        v(index[b]),
                        e.as_ref().map_or(f64::INFINITY, |e| v(index[e])),
                    )
                })
                .collect::<Vec<_>>()
        };
        let db = values(&pb, &|i| cx.values[i]);
        let de = values(&pe, &|i| near[i]);
        diagrams_close(&db, &de, BOUND * 1.01)
    };
    rep
}

// A distinct pair with a radius rounding to zero must be refused.
// Use the independent rational ball reference on the original points.
fn has_underflowing_edge(c: &Cloud) -> bool {
    let n = (c.points.len() / c.dim) as u32;
    (0..n).any(|i| {
        (0..i).any(|j| {
            let q = simplex_r2(&c.points, c.dim, &[j, i]);
            q.cmp(&Q::zero()) == Ordering::Greater && round_sqrt(&q) == 0.
        })
    })
}

fn measure_full(c: &Cloud) -> Report {
    let rescaled;
    let c = if c.radius.is_subnormal() && has_underflowing_edge(c) {
        let result = cech_complex(&c.points, c.dim, c.radius, c.max_dim, usize::MAX);
        assert!(
            matches!(result, Err(topolab_tda::Error::InvalidInput(m))
            if m.contains("rounds to zero") && m.contains("rescale the points")),
            "{}",
            c.name
        );
        // Still check every simplex and the diagram on the same cloud
        // just above the subnormal range.
        rescaled = Cloud {
            name: format!("{} times 2^64", c.name),
            dim: c.dim,
            points: scaled(&c.points, 64),
            radius: c.radius * pow2(64),
            max_dim: c.max_dim,
        };
        &rescaled
    } else {
        c
    };
    let cx = full_cech(c);
    let exact = exact_full_cech(c);
    let mut rep = measure(&c.points, c.dim, &cx, &exact);
    let kept: std::collections::HashSet<&Vec<u32>> = cx.simplices.iter().collect();
    // Kept although no allowed value is at most the cutoff; missing although
    // every allowed value is.
    rep.extra = cx
        .simplices
        .iter()
        .filter(|s| {
            !exact.contains_key(*s)
                && !allowed_at_or_below(&simplex_r2(&c.points, c.dim, s), c.radius).0
        })
        .count();
    rep.missing = exact.keys().filter(|s| !kept.contains(s)).count();
    rep
}

fn line(kind: &str, c: &Cloud, r: &Report) -> String {
    format!(
        "{kind:6} | {:40} | {:7} | {:5} | {:3} | {:9.2e} | {:12} | {:3}/{:3} | {:5} | {:5} | {:5} | {:5} | {}",
        c.name,
        r.simplices,
        r.outside,
        r.nan,
        r.worst_rel,
        r.worst_ulps,
        r.extra,
        r.missing,
        r.same_order,
        r.same_pairs,
        r.close_diagrams,
        r.pairs,
        r.worst_at
    )
}

#[test]
fn reference_self_checks() {
    // 3-4-5 right triangle: the hypotenuse's diametral ball, radius 2.5.
    let q = meb_r2(&[0.0, 0.0, 3.0, 0.0, 0.0, 4.0], 2);
    assert_eq!(round_sqrt(&q), 2.5);
    // An acute triangle: circumradius of (0,0), (2,0), (1,1): 1.
    assert_eq!(round_sqrt(&meb_r2(&[0.0, 0.0, 2.0, 0.0, 1.0, 1.0], 2)), 1.0);
    // Obtuse: (0,0), (4,0), (2,0.5): the long edge.
    assert_eq!(round_sqrt(&meb_r2(&[0.0, 0.0, 4.0, 0.0, 2.0, 0.5], 2)), 2.0);
    // Regular tetrahedron on alternate cube corners: radius sqrt(3).
    let t = [
        1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, 1.0, -1.0, -1.0, -1.0, 1.0,
    ];
    assert_eq!(round_sqrt(&meb_r2(&t, 3)), 3f64.sqrt());
    // A 4-simplex's vertices e_1..e_4 and 0 in R^4: the centre (1/4, ..)? No:
    // the circumcentre is (1/2, 1/2, 1/2, 1/2), radius 1, inside the hull?
    // Barycentric coordinates of the centre: 1/2 each on e_i, -1 on 0: not
    // inside, so the ball is that of e_1..e_4: centre (1/4,..), r^2 = 3/4.
    let mut s = vec![0.0; 4];
    for i in 0..4 {
        let mut p = vec![0.0; 4];
        p[i] = 1.0;
        s.extend(p);
    }
    assert_eq!(round_sqrt(&meb_r2(&s, 4)), 0.75f64.sqrt());
    // round_sqrt agrees with the correctly rounded sqrt on doubles.
    let mut rng = Rng(1);
    for _ in 0..2000 {
        let x = rng.unit() * pow2((rng.next() % 2000) as i32 - 1000);
        let (m, e) = exact_reference::decode(x);
        let q = Q {
            num: num_bigint::BigInt::from(m),
            den: num_bigint::BigInt::from(1),
        };
        let q = if e >= 0 {
            Q {
                num: q.num << e as usize,
                den: q.den,
            }
        } else {
            Q {
                num: q.num,
                den: q.den << (-e) as usize,
            }
        };
        assert_eq!(round_sqrt(&q).to_bits(), x.sqrt().to_bits(), "{x:e}");
        assert!(radius_within_contract(&q, x.sqrt()));
    }
    // Beyond the range.
    let big = Q {
        num: num_bigint::BigInt::from(1) << 2100usize,
        den: num_bigint::BigInt::from(1),
    };
    assert_eq!(round_sqrt(&big), f64::INFINITY);
    let tiny = Q {
        num: num_bigint::BigInt::from(1),
        den: num_bigint::BigInt::from(1) << 2200usize,
    };
    assert_eq!(round_sqrt(&tiny), 0.0);
    let sub = Q {
        num: num_bigint::BigInt::from(1),
        den: num_bigint::BigInt::from(1) << 2100usize,
    };
    assert_eq!(round_sqrt(&sub), pow2(-1050));
}

/// Whether a report meets the contract: values, no NaN, the complex at the
/// cutoff, and the diagram within the bound of the exact values' (the pairs
/// may differ where exact values are closer than the bound).
fn holds(r: &Report) -> bool {
    r.outside == 0 && r.nan == 0 && r.extra == 0 && r.missing == 0 && r.close_diagrams
}

#[test]
fn cech_values_are_within_the_contract() {
    let mut failures = Vec::new();
    for c in corpus() {
        let r = measure_full(&c);
        if !holds(&r) {
            failures.push(line("cech", &c, &r));
        }
    }
    assert!(
        failures.is_empty(),
        "{} clouds fail:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn delaunay_cech_values_are_within_the_contract() {
    let mut failures = Vec::new();
    for c in corpus() {
        match dcech_checked(&c) {
            Ok(None) => {}
            Err(m) if m.contains("rescale the points") => {
                assert!(
                    m.contains("rounds to zero") && has_underflowing_edge(&c),
                    "{}: {m}",
                    c.name
                );
            }
            // The triangulation's own refusals are not this contract's; a
            // refusal for a NaN radius is.
            Err(m) if !m.contains("NaN") => {}
            Err(m) => failures.push(format!("{}: {m}", c.name)),
            Ok(Some(cx)) => {
                let r = measure(&c.points, c.dim, &cx, &HashMap::new());
                if !holds(&r) {
                    failures.push(line("dcech", &c, &r));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} clouds fail:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
#[ignore = "survey: prints the measurement of report 35"]
fn survey() {
    let mut clouds = corpus();
    if std::env::var("CA_SURVEY").as_deref() == Ok("all") {
        clouds.extend(large_corpus());
    }
    println!("kind   | cloud                                    | simpl.  | out   | NaN | worst rel | worst ulps   | extra/miss | order | pairs | close | count | worst at");
    for c in &clouds {
        let r = measure_full(c);
        println!("{}", line("cech", c, &r));
        match dcech_checked(c) {
            Ok(None) => {}
            Ok(Some(cx)) => println!(
                "{}",
                line("dcech", c, &measure(&c.points, c.dim, &cx, &HashMap::new()))
            ),
            Err(m) => println!("dcech  | {:40} | refused: {m}", c.name),
        }
    }
}

/// Classes of a few ulps (at most 8, more than 0) in a Delaunay–Čech
/// diagram, by dimension, birth and death.
fn ulp_classes(b: &topolab_tda::alpha::Bulk, value: &dyn Fn(usize, usize) -> f64) -> usize {
    let dg = b.persistence(2).unwrap();
    dg.pairs()
        .iter()
        .filter(|p| {
            let Some(dc) = p.death_cell else { return false };
            let (bd, bi) = b.order.locate(b.order.order[p.birth_cell as usize]);
            let (dd, di) = b.order.locate(b.order.order[dc as usize]);
            let u = ulps(value(bd, bi), value(dd, di));
            u > 0 && u <= 8
        })
        .count()
}

/// Inputs whose ideal configuration has exact ties that their rounding
/// splits by less than the arithmetic's error (a symmetric polytope, decimal
/// and rotated lattices): the Delaunay–Čech diagram has no class of a few
/// ulps that the diagram of the exact radii's nearest doubles lacks. The
/// value rule gives a simplex its largest facet's value where its exact
/// radius is provably within 2^-44 of it (`circumball::snap_to_facet`);
/// without that, the icosahedron's tetrahedron [2, 4, 5, 14] came out one
/// ulp above its facet and made an H2 class of that length.
#[test]
fn delaunay_cech_has_no_ulp_classes_the_exact_values_lack() {
    use topolab_tda::alpha::order::filtration_order;
    use topolab_tda::alpha::{delaunay_cech_bulk, Bulk};
    let gr = (1.0 + 5f64.sqrt()) / 2.0;
    let mut ico: Vec<f64> = [
        [0.0, 1.0, gr],
        [0.0, -1.0, gr],
        [0.0, 1.0, -gr],
        [0.0, -1.0, -gr],
        [1.0, gr, 0.0],
        [-1.0, gr, 0.0],
        [1.0, -gr, 0.0],
        [-1.0, -gr, 0.0],
        [gr, 0.0, 1.0],
        [-gr, 0.0, 1.0],
        [gr, 0.0, -1.0],
        [-gr, 0.0, -1.0],
    ]
    .iter()
    .flatten()
    .copied()
    .collect();
    for i in 0..8 {
        let s = |b: i32| if i & b != 0 { 1.0 } else { -1.0 };
        ico.extend([s(1), s(2), s(4)]);
    }
    // A rotation by an angle whose sine and cosine are exact rationals
    // (3/5, 4/5) rounded: the same bits on every platform.
    let rot: Vec<f64> = lattice(2, 9, 0.1)
        .chunks_exact(2)
        .flat_map(|p| [0.8 * p[0] - 0.6 * p[1], 0.6 * p[0] + 0.8 * p[1]])
        .collect();
    let cases: Vec<(&str, Vec<f64>, usize, Vec<f64>)> = vec![
        ("icosahedron and cube", ico, 3, vec![1.2, 2.0]),
        ("grid 9x9 step 0.1 rotated", rot, 2, vec![0.06, 0.12]),
        ("grid 9x9 step 0.1", lattice(2, 9, 0.1), 2, vec![0.06, 0.12]),
        ("grid 4^3 step 0.1", lattice(3, 4, 0.1), 3, vec![0.06, 0.1]),
    ];
    for (name, p, dim, radii) in cases {
        for r in radii {
            let b = delaunay_cech_bulk(&p, dim as i32, r, dim as i32, false).unwrap();
            let f = &b.filtration;
            let ours = ulp_classes(&b, &|d, i| f.values[d][i]);
            let mut ex = f.clone();
            for d in 1..=f.dimension as usize {
                for i in 0..f.count(d) {
                    let s = &f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)];
                    ex.values[d][i] = round_sqrt(&simplex_r2(&p, dim, s));
                }
            }
            let order = filtration_order(&ex, r, dim).unwrap();
            let exact_bulk = Bulk {
                filtration: ex.clone(),
                order,
            };
            let exact = ulp_classes(&exact_bulk, &|d, i| ex.values[d][i]);
            assert!(
                ours <= exact,
                "{name} r={r}: {ours} classes of a few ulps, the exact values' nearest doubles {exact}"
            );
        }
    }
}

// ---- typical accuracy -------------------------------------------------------------

/// A noisy torus in R^3 (radii 1 and 0.4, noise 0.02 per coordinate), the
/// shape of the benchmark clouds, from `Rng` (sines and cosines of the
/// platform: only inputs, compared with their own exact radii).
fn torus3(rng: &mut Rng, n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(3 * n);
    for _ in 0..n {
        let (u, v) = (
            std::f64::consts::TAU * rng.unit(),
            std::f64::consts::TAU * rng.unit(),
        );
        let w = 1.0 + 0.4 * v.cos();
        out.extend([
            w * u.cos() + 0.02 * rng.normalish(),
            w * u.sin() + 0.02 * rng.normalish(),
            0.4 * v.sin() + 0.02 * rng.normalish(),
        ]);
    }
    out
}

/// The flat torus in R^4, `(cos u, sin u, cos v, sin v)`, with noise 0.02.
fn torus4(rng: &mut Rng, n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(4 * n);
    for _ in 0..n {
        let (u, v) = (
            std::f64::consts::TAU * rng.unit(),
            std::f64::consts::TAU * rng.unit(),
        );
        out.extend([u.cos(), u.sin(), v.cos(), v.sin()].map(|x| x + 0.02 * rng.normalish()));
    }
    out
}

/// Ulps from the exact radius's nearest double, every simplex above the
/// vertices.
fn ulps_of(points: &[f64], dim: usize, cx: &Valued) -> Vec<u64> {
    cx.simplices
        .iter()
        .zip(&cx.values)
        .filter(|(s, _)| s.len() > 1)
        .map(|(s, &v)| ulps(v, round_sqrt(&simplex_r2(points, dim, s))))
        .collect()
}

/// The common case is as accurate as a double allows: on uniform clouds in
/// dimension 1 to 4 and on noisy tori in 3D and 4D, through both builders,
/// the median value is at most 1 ulp from the exact radius's nearest double
/// and the worst at most 4.
#[test]
fn typical_values_are_within_an_ulp_or_so() {
    let mut rng = Rng(3501);
    let clouds = vec![
        Cloud {
            name: "uniform 1D 200".into(),
            dim: 1,
            points: uniform(&mut rng, 200, 1),
            radius: 0.02,
            max_dim: 2,
        },
        Cloud {
            name: "uniform 2D 200".into(),
            dim: 2,
            points: uniform(&mut rng, 200, 2),
            radius: 0.08,
            max_dim: 2,
        },
        Cloud {
            name: "uniform 3D 150".into(),
            dim: 3,
            points: uniform(&mut rng, 150, 3),
            radius: 0.15,
            max_dim: 3,
        },
        Cloud {
            name: "uniform 4D 60".into(),
            dim: 4,
            points: uniform(&mut rng, 60, 4),
            radius: 0.3,
            max_dim: 4,
        },
        Cloud {
            name: "torus 3D 200".into(),
            dim: 3,
            points: torus3(&mut rng, 200),
            radius: 0.3,
            max_dim: 3,
        },
        Cloud {
            name: "torus 4D 80".into(),
            dim: 4,
            points: torus4(&mut rng, 80),
            radius: 0.4,
            max_dim: 4,
        },
    ];
    let mut failures = Vec::new();
    for c in &clouds {
        let mut kinds = vec![("cech", full_cech(c))];
        if let Ok(Some(d)) = dcech_checked(c) {
            kinds.push(("dcech", d));
        }
        for (kind, cx) in kinds {
            let mut u = ulps_of(&c.points, c.dim, &cx);
            u.sort_unstable();
            let (median, worst) = (u[u.len() / 2], *u.last().unwrap());
            let over = u.iter().filter(|&&x| x > 1).count();
            println!(
                "{kind} {}: {} values, median {median}, worst {worst} ulps, {over} above 1",
                c.name,
                u.len()
            );
            if median > 1 || worst > 4 {
                failures.push(format!(
                    "{kind} {}: median {median}, worst {worst} ulps",
                    c.name
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The README's eight points on the unit circle (the bits JavaScript's
/// `Math.cos` and `Math.sin` give): every exact radius of a triangle there
/// rounds to 1, and the H1 class dies at exactly 1 in both complexes.
#[test]
fn the_readme_circle_dies_at_one() {
    let bits = [
        "3ff0000000000000",
        "0000000000000000",
        "3fe6a09e667f3bcd",
        "3fe6a09e667f3bcc",
        "3c91a62633145c07",
        "3ff0000000000000",
        "bfe6a09e667f3bcc",
        "3fe6a09e667f3bcd",
        "bff0000000000000",
        "3ca1a62633145c07",
        "bfe6a09e667f3bce",
        "bfe6a09e667f3bcc",
        "bcaa79394c9e8a0a",
        "bff0000000000000",
        "3fe6a09e667f3bcb",
        "bfe6a09e667f3bce",
    ];
    let points: Vec<f64> = bits
        .iter()
        .map(|h| f64::from_bits(u64::from_str_radix(h, 16).unwrap()))
        .collect();
    let c = Cloud {
        name: "README circle".into(),
        dim: 2,
        points,
        radius: f64::INFINITY,
        max_dim: 2,
    };
    for (kind, cx) in [
        ("cech", full_cech(&c)),
        ("dcech", dcech_checked(&c).unwrap().unwrap()),
    ] {
        let pairs = pairs_of(&cx.simplices, &|a, b| cx.values[a].total_cmp(&cx.values[b]));
        let value = |s: &Vec<u32>| cx.values[cx.simplices.iter().position(|t| t == s).unwrap()];
        let deaths: Vec<f64> = pairs
            .iter()
            .filter(|(d, _, death)| *d == 1 && death.is_some())
            .map(|(_, b, death)| (value(b), value(death.as_ref().unwrap())))
            .filter(|(b, e)| b < e)
            .map(|(_, e)| e)
            .collect();
        assert_eq!(deaths, vec![1.0], "{kind}: H1 deaths");
    }
}
