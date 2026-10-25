//! The k-fold cover builder against an exact reference written from the
//! definition, on exactly degenerate (cospherical, cocircular) lattice input.
//!
//! # The definition
//!
//! For a finite X in R^3 and k >= 1, the order-k Voronoi domain of a k-subset
//! Q is `dom(Q) = {z : max_{q in Q} |z - q| <= min_{p not in Q} |z - p|}`, the
//! points whose k nearest neighbours can be taken to be Q. The order-k
//! Delaunay mosaic `Del_k(X)` is its dual: its vertices are the k-subsets
//! with a 3-dimensional domain (each drawn at the centroid of Q), and a cell
//! is the convex hull of the vertices whose domains share a face. Its radius
//! function is `R_k(C) = min { d_k(z)^2 : z in the closed dual face of C }`,
//! with `d_k(z)` the distance from z to its k-th nearest point
//! (Edelsbrunner and Osang, "The Multi-cover Persistence of Euclidean
//! Balls", SoCG 2018; the builder cites it and its successor arXiv:2011.03617).
//! For k = 1 this is the Delaunay mosaic with the smallest empty sphere.
//!
//! Nothing below reads the builder's code; everything is exact integer
//! arithmetic (`i128`, every operation checked) on the input scaled to
//! integers by a power of two.
//!
//! **Radii as a sphere program.** The closed dual face of the cell spanned by
//! the vertices Q_1..Q_m is `V = dom(Q_1) ∩ ... ∩ dom(Q_m)`. With
//! `I = ∩ Q_i` and `U = ∪ Q_i`, a point z lies in V iff some sphere about z
//! has `X ∩ open ball ⊆ I` and `U ⊆ closed ball` (then every Q_i is a set of
//! k nearest points at z), and the smallest such radius is `d_k(z)`. Writing
//! `w = |z|^2 - r^2`, every condition is linear in `(z, w)` and `r^2 = |z|^2 -
//! w` is convex, so the minimum is a KKT point: it minimizes the objective on
//! the affine set of its active constraints (points on the sphere), where the
//! objective is `|z - s|^2` for an active point s, minimized at the
//! circumcentre of the active points taken in their own affine hull. So
//! `R_k = min rho^2` over the *candidate spheres* — the smallest circumsphere
//! of each affinely independent set of 1 to 4 points of X — that satisfy
//! `In(S) ⊆ I` and `U ⊆ In(S) ∪ On(S)`; no feasible candidate means V is
//! empty and the vertices span no cell. If the vertices lie in a cell, V is the
//! dual face of the smallest cell holding them, so a simplex that subdivides
//! a cell gets that cell's (or face's) value from its own vertices.
//!
//! **Cells.** A vertex of the order-k Voronoi diagram is the centre of a
//! sphere whose points `On(S)` span R^3 affinely, with `|In(S)| < k <=
//! |In(S)| + |On(S)| - 1`; its 3-cell is the convex hull of the centroids of
//! `In(S) ∪ G` over the `(k - |In(S)|)`-subsets G of On(S). The mosaic's
//! vertices are those hulls' extreme points (a polytope vertex is the sum of
//! a unique subset); the hulls are computed by brute force (supporting planes
//! through three points, then supporting lines in each facet).
//!
//! # What is compared
//!
//! On degenerate input the cells are polytopes, not simplices, and the
//! builder returns a triangulation of them chosen by its symbolic
//! perturbation. So "the same complex" means: the same vertex set; every
//! simplex lies in a cell of `Del_k` (its sphere program is feasible); every
//! tetrahedron has positive volume and lies in one 3-cell; the tetrahedra of
//! each 3-cell have pairwise disjoint interiors (an exact separating plane)
//! and fill its volume exactly, so they tile it; they meet face to face (a
//! triangle on a facet of a cell is a face of exactly one of that cell's
//! tetrahedra, a triangle inside a cell of exactly two), so the tilings are
//! triangulations that agree on shared facets; the complex is closed, pure
//! and of Euler characteristic 1. Every value is compared with the correctly
//! rounded `R_k`; the allowed distance in ulps is stated per case below.
//! (Until 2026-10-16 the disjointness and face-to-face checks were missing,
//! so overlapping tetrahedra with compensating holes passed:
//! `overlapping_tetrahedra_are_rejected`.)

mod exact_reference;

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use tda_core::kfold::{kfold_cover_complex_3d, KFoldCover};

// ---------------------------------------------------------------- integers

type V3 = [i128; 3];

fn mul(a: i128, b: i128) -> i128 {
    a.checked_mul(b)
        .expect("i128 overflow in the exact reference")
}
fn add(a: i128, b: i128) -> i128 {
    a.checked_add(b)
        .expect("i128 overflow in the exact reference")
}
fn sub(a: i128, b: i128) -> i128 {
    a.checked_sub(b)
        .expect("i128 overflow in the exact reference")
}
fn sub3(a: V3, b: V3) -> V3 {
    [sub(a[0], b[0]), sub(a[1], b[1]), sub(a[2], b[2])]
}
fn add3(a: V3, b: V3) -> V3 {
    [add(a[0], b[0]), add(a[1], b[1]), add(a[2], b[2])]
}
fn scale3(s: i128, a: V3) -> V3 {
    [mul(s, a[0]), mul(s, a[1]), mul(s, a[2])]
}
fn dot3(a: V3, b: V3) -> i128 {
    add(add(mul(a[0], b[0]), mul(a[1], b[1])), mul(a[2], b[2]))
}
fn cross3(a: V3, b: V3) -> V3 {
    [
        sub(mul(a[1], b[2]), mul(a[2], b[1])),
        sub(mul(a[2], b[0]), mul(a[0], b[2])),
        sub(mul(a[0], b[1]), mul(a[1], b[0])),
    ]
}
fn det3(a: V3, b: V3, c: V3) -> i128 {
    dot3(a, cross3(b, c))
}
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
fn gcd_u(a: u128, b: u128) -> u128 {
    let (mut a, mut b) = (a, b);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// `a/b` against `c/d` (b, d > 0) by continued fractions: no products, so no
/// overflow.
fn frac_cmp(mut a: u128, mut b: u128, mut c: u128, mut d: u128) -> Ordering {
    loop {
        let (q1, r1, q2, r2) = (a / b, a % b, c / d, c % d);
        let o = if q1 != q2 {
            q1.cmp(&q2)
        } else {
            match (r1 == 0, r2 == 0) {
                (true, true) => Ordering::Equal,
                (true, false) => Ordering::Less,
                (false, true) => Ordering::Greater,
                (false, false) => {
                    // a/b = q + r1/b: r1/b against r2/d is d/r2 against b/r1.
                    (a, b, c, d) = (d, r2, b, r1);
                    continue;
                }
            }
        };
        return o;
    }
}

/// A non-negative rational.
#[derive(Clone, Copy, Debug)]
struct Frac {
    num: u128,
    den: u128,
}
impl Frac {
    fn new(num: u128, den: u128) -> Frac {
        let g = gcd_u(num, den).max(1);
        Frac {
            num: num / g,
            den: den / g,
        }
    }
    fn cmp(&self, o: &Frac) -> Ordering {
        frac_cmp(self.num, self.den, o.num, o.den)
    }
}

// ------------------------------------------------------ correct rounding

/// A positive dyadic `m 2^e`.
#[derive(Clone, Copy)]
struct Dyadic {
    m: u128,
    e: i32,
}
fn dyadic(x: f64) -> Dyadic {
    assert!(x.is_finite() && x > 0.0 && x.is_normal());
    let b = x.to_bits();
    Dyadic {
        m: ((b & ((1u64 << 52) - 1)) | (1u64 << 52)) as u128,
        e: ((b >> 52) & 0x7ff) as i32 - 1075,
    }
}
fn midpoint(a: Dyadic, b: Dyadic) -> Dyadic {
    let e = a.e.min(b.e);
    Dyadic {
        m: (a.m << (a.e - e)) + (b.m << (b.e - e)),
        e: e - 1,
    }
}
fn cmp_frac_dyadic(q: Frac, x: Dyadic) -> Ordering {
    if x.e >= 0 {
        assert!(x.e < 70);
        frac_cmp(q.num, q.den, x.m << x.e, 1)
    } else {
        assert!(-x.e < 127, "value too small for the rounding helper");
        frac_cmp(q.num, q.den, x.m, 1u128 << (-x.e))
    }
}
fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}
fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
/// The double nearest to `q` (q > 0, normal range) and whether it equals q.
fn round_frac(q: Frac) -> (f64, bool) {
    if q.num == 0 {
        return (0.0, true);
    }
    let mut c = q.num as f64 / q.den as f64;
    loop {
        let lo = midpoint(dyadic(next_down(c)), dyadic(c));
        let hi = midpoint(dyadic(c), dyadic(next_up(c)));
        if cmp_frac_dyadic(q, lo) == Ordering::Less {
            c = next_down(c);
        } else if cmp_frac_dyadic(q, hi) == Ordering::Greater {
            c = next_up(c);
        } else {
            assert!(
                cmp_frac_dyadic(q, lo) != Ordering::Equal
                    && cmp_frac_dyadic(q, hi) != Ordering::Equal,
                "a rounding tie"
            );
            return (c, cmp_frac_dyadic(q, dyadic(c)) == Ordering::Equal);
        }
    }
}

// ----------------------------------------------------------------- input

/// The cloud as integers: `coords = pts / 2^shift`.
struct Cloud {
    pts: Vec<V3>,
    shift: u32,
}
fn integer_cloud(coords: &[f64]) -> Cloud {
    let mut shift = 0u32;
    for &x in coords {
        assert!(x.is_finite());
        while (x * f64::from(1u32 << shift)).fract() != 0.0 {
            shift += 1;
            assert!(shift < 20, "coordinate {x} is not a short dyadic rational");
        }
    }
    let s = f64::from(1u32 << shift);
    let pts = coords
        .chunks(3)
        .map(|c| [(c[0] * s) as i128, (c[1] * s) as i128, (c[2] * s) as i128])
        .collect::<Vec<_>>();
    assert!(pts.len() <= 128);
    Cloud { pts, shift }
}

// ------------------------------------------------------- candidate spheres

/// A candidate sphere: the points strictly inside and on it, its squared
/// radius in integer units, and whether the points on it span R^3.
#[derive(Clone, Copy)]
struct Sphere {
    inside: u128,
    on: u128,
    r2: Frac,
    full: bool,
}

/// The smallest circumsphere of `p[idx]` (centre in their affine hull) as
/// `(N, D)`, centre `N / D`, or `None` if they are affinely dependent.
fn circumsphere(p: &[V3], idx: &[usize]) -> Option<(V3, i128)> {
    let o = p[idx[0]];
    let v: Vec<V3> = idx[1..].iter().map(|&i| sub3(p[i], o)).collect();
    let b: Vec<i128> = v.iter().map(|&x| dot3(x, x)).collect();
    let g = |i: usize, j: usize| dot3(v[i], v[j]);
    // The centre is o + sum mu_i v_i with G mu = b / 2: mu = adj(G) b / (2 det).
    let (det, w): (i128, Vec<i128>) = match v.len() {
        0 => (1, vec![]),
        1 => (g(0, 0), vec![b[0]]),
        2 => {
            let det = sub(mul(g(0, 0), g(1, 1)), mul(g(0, 1), g(0, 1)));
            let w0 = sub(mul(g(1, 1), b[0]), mul(g(0, 1), b[1]));
            let w1 = sub(mul(g(0, 0), b[1]), mul(g(0, 1), b[0]));
            (det, vec![w0, w1])
        }
        3 => {
            let m = |i: usize, j: usize| g(i, j);
            // Cofactors of the symmetric 3 x 3 Gram matrix.
            let c = |i: usize, j: usize| {
                let r: Vec<usize> = (0..3).filter(|&x| x != i).collect();
                let s: Vec<usize> = (0..3).filter(|&x| x != j).collect();
                let minor = sub(
                    mul(m(r[0], s[0]), m(r[1], s[1])),
                    mul(m(r[0], s[1]), m(r[1], s[0])),
                );
                if (i + j) % 2 == 0 {
                    minor
                } else {
                    -minor
                }
            };
            let det = add(
                add(mul(m(0, 0), c(0, 0)), mul(m(0, 1), c(0, 1))),
                mul(m(0, 2), c(0, 2)),
            );
            let w = (0..3)
                .map(|i| (0..3).fold(0, |acc, j| add(acc, mul(c(j, i), b[j]))))
                .collect();
            (det, w)
        }
        _ => unreachable!(),
    };
    if det == 0 {
        return None;
    }
    let mut d = mul(2, det);
    let mut n = scale3(d, o);
    for (i, &vi) in v.iter().enumerate() {
        n = add3(n, scale3(w[i], vi));
    }
    if d < 0 {
        d = -d;
        n = [-n[0], -n[1], -n[2]];
    }
    let g = gcd(gcd(gcd(n[0], n[1]), n[2]), d);
    Some(([n[0] / g, n[1] / g, n[2] / g], d / g))
}

/// Every candidate sphere, one per (inside, on) pair (the smallest), sorted
/// by squared radius.
fn candidate_spheres(p: &[V3]) -> Vec<Sphere> {
    let n = p.len();
    let mut best: HashMap<(u128, u128), Sphere> = HashMap::new();
    let mut visit = |idx: &[usize]| {
        let Some((c, d)) = circumsphere(p, idx) else {
            return;
        };
        let dist = |q: V3| {
            let x = sub3(scale3(d, q), c);
            dot3(x, x)
        };
        let r = dist(p[idx[0]]);
        let (mut inside, mut on) = (0u128, 0u128);
        for (i, &q) in p.iter().enumerate() {
            match dist(q).cmp(&r) {
                Ordering::Less => inside |= 1 << i,
                Ordering::Equal => on |= 1 << i,
                Ordering::Greater => {}
            }
        }
        let s = Sphere {
            inside,
            on,
            r2: Frac::new(r as u128, mul(d, d) as u128),
            full: idx.len() == 4,
        };
        best.entry((inside, on))
            .and_modify(|t| {
                t.full |= s.full;
                if s.r2.cmp(&t.r2) == Ordering::Less {
                    t.r2 = s.r2;
                }
            })
            .or_insert(s);
    };
    for a in 0..n {
        visit(&[a]);
        for b in a + 1..n {
            visit(&[a, b]);
            for c in b + 1..n {
                visit(&[a, b, c]);
                for e in c + 1..n {
                    visit(&[a, b, c, e]);
                }
            }
        }
    }
    let mut out: Vec<Sphere> = best.into_values().collect();
    out.sort_by(|a, b| a.r2.cmp(&b.r2));
    out
}

/// `R_k` of the cell spanned by vertices with intersection `i` and union `u`
/// (integer units), or `None` if they span no cell.
fn radius(spheres: &[Sphere], i: u128, u: u128) -> Option<Frac> {
    spheres
        .iter()
        .find(|s| s.inside & !i == 0 && u & !(s.inside | s.on) == 0)
        .map(|s| s.r2)
}

// ------------------------------------------------------------------ cells

fn bits(mask: u128) -> Vec<usize> {
    (0..128).filter(|&i| mask >> i & 1 == 1).collect()
}

fn sum_of(p: &[V3], mask: u128) -> V3 {
    bits(mask)
        .into_iter()
        .fold([0; 3], |acc, i| add3(acc, p[i]))
}

/// The extreme points of `pts` (indices), six times the volume of their
/// hull (a 3-polytope) and its facets (each the extreme points on it).
fn hull(pts: &[V3]) -> (Vec<usize>, i128, Vec<Vec<usize>>) {
    let n = pts.len();
    let mut seen: HashSet<Vec<usize>> = HashSet::new();
    let mut facets: Vec<(V3, usize, Vec<usize>)> = Vec::new();
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                let mut nrm = cross3(sub3(pts[b], pts[a]), sub3(pts[c], pts[a]));
                if nrm == [0, 0, 0] {
                    continue;
                }
                let (mut pos, mut neg, mut members) = (false, false, Vec::new());
                for (t, &q) in pts.iter().enumerate() {
                    match dot3(nrm, sub3(q, pts[a])).signum() {
                        1 => pos = true,
                        -1 => neg = true,
                        _ => members.push(t),
                    }
                    if pos && neg {
                        break;
                    }
                }
                if pos && neg {
                    continue;
                }
                if pos {
                    nrm = [-nrm[0], -nrm[1], -nrm[2]];
                }
                if seen.insert(members.clone()) {
                    facets.push((nrm, a, members));
                }
            }
        }
    }
    // Each facet's polygon: its edges are the supporting lines' extreme pairs.
    let mut vertex_set: Vec<usize> = Vec::new();
    // (normal, a point of the plane, polygon vertices, polygon edges)
    type Polygon = (V3, usize, Vec<usize>, Vec<(usize, usize)>);
    let mut polygons: Vec<Polygon> = Vec::new();
    for (nrm, a0, members) in facets {
        let mut edges: HashSet<(usize, usize)> = HashSet::new();
        for (x, &a) in members.iter().enumerate() {
            for &b in &members[x + 1..] {
                let e = sub3(pts[b], pts[a]);
                let (mut pos, mut neg, mut line) = (false, false, Vec::new());
                for &t in &members {
                    match dot3(nrm, cross3(e, sub3(pts[t], pts[a]))).signum() {
                        1 => pos = true,
                        -1 => neg = true,
                        _ => line.push(t),
                    }
                }
                if pos && neg {
                    continue;
                }
                let key = |t: &&usize| dot3(e, sub3(pts[**t], pts[a]));
                let lo = *line.iter().min_by_key(key).unwrap();
                let hi = *line.iter().max_by_key(key).unwrap();
                edges.insert((lo.min(hi), lo.max(hi)));
            }
        }
        let mut verts: Vec<usize> = edges.iter().flat_map(|&(x, y)| [x, y]).collect();
        verts.sort_unstable();
        verts.dedup();
        vertex_set.extend(&verts);
        polygons.push((nrm, a0, verts, edges.into_iter().collect()));
    }
    vertex_set.sort_unstable();
    vertex_set.dedup();
    // Pulling triangulation from the first vertex: pyramids over the facets
    // not through it, each facet fanned from its first vertex.
    let v0 = pts[vertex_set[0]];
    let mut six_vol = 0i128;
    for (nrm, a0, verts, edges) in &polygons {
        if dot3(*nrm, sub3(v0, pts[*a0])) == 0 {
            continue;
        }
        let f1 = verts[0];
        for &(x, y) in edges {
            if x == f1 || y == f1 {
                continue;
            }
            six_vol = add(
                six_vol,
                det3(sub3(pts[f1], v0), sub3(pts[x], v0), sub3(pts[y], v0)).abs(),
            );
        }
    }
    let facets = polygons.into_iter().map(|p| p.2).collect();
    (vertex_set, six_vol, facets)
}

/// A 3-cell of `Del_k`: its vertices (k-subsets as bit masks) and six times
/// its volume in the coordinates of the subset sums (k times the centroids).
struct Cell {
    verts: Vec<u128>,
    six_vol: i128,
    /// Its facets, each as the sorted vertex masks on it.
    facets: Vec<Vec<u128>>,
}

fn combinations(items: &[usize], g: usize, f: &mut impl FnMut(u128)) {
    fn rec(items: &[usize], g: usize, start: usize, acc: u128, f: &mut impl FnMut(u128)) {
        if g == 0 {
            f(acc);
            return;
        }
        for i in start..=items.len() - g {
            rec(items, g - 1, i + 1, acc | 1 << items[i], f);
        }
    }
    rec(items, g, 0, 0, f);
}

fn cells(p: &[V3], spheres: &[Sphere], k: usize) -> Vec<Cell> {
    let mut out = Vec::new();
    for s in spheres.iter().filter(|s| s.full) {
        let n_in = s.inside.count_ones() as usize;
        let on = bits(s.on);
        if n_in >= k || k - n_in >= on.len() {
            continue;
        }
        let mut points: Vec<V3> = Vec::new();
        let mut subsets: Vec<Vec<u128>> = Vec::new();
        let mut index: HashMap<V3, usize> = HashMap::new();
        combinations(&on, k - n_in, &mut |g| {
            let q = s.inside | g;
            let x = sum_of(p, q);
            let i = *index.entry(x).or_insert_with(|| {
                points.push(x);
                subsets.push(Vec::new());
                points.len() - 1
            });
            subsets[i].push(q);
        });
        let (ext, six_vol, facet_points) = hull(&points);
        assert!(six_vol > 0);
        let subset = |i: usize| {
            assert_eq!(
                subsets[i].len(),
                1,
                "a polytope vertex is the sum of one subset"
            );
            subsets[i][0]
        };
        let verts = ext.into_iter().map(subset).collect();
        let facets = facet_points
            .into_iter()
            .map(|f| {
                let mut m: Vec<u128> = f.into_iter().map(subset).collect();
                m.sort_unstable();
                m
            })
            .collect();
        out.push(Cell {
            verts,
            six_vol,
            facets,
        });
    }
    out
}

/// Whether some plane has the tetrahedron `a` on one closed side and `b` on
/// the other (then their interiors are disjoint). For two convex polytopes it
/// is enough to try the face normals of each and the cross products of an
/// edge of each (the separating axis theorem).
fn separated(a: &[V3], b: &[V3]) -> bool {
    let edges = |t: &[V3]| -> Vec<V3> {
        let mut e = Vec::new();
        for i in 0..t.len() {
            for j in i + 1..t.len() {
                e.push(sub3(t[j], t[i]));
            }
        }
        e
    };
    let faces = |t: &[V3]| -> Vec<V3> {
        (0..4)
            .map(|skip| {
                let f: Vec<V3> = (0..4).filter(|&j| j != skip).map(|j| t[j]).collect();
                cross3(sub3(f[1], f[0]), sub3(f[2], f[0]))
            })
            .collect()
    };
    let mut normals = faces(a);
    normals.extend(faces(b));
    for ea in edges(a) {
        for eb in edges(b) {
            normals.push(cross3(ea, eb));
        }
    }
    normals.into_iter().filter(|n| *n != [0, 0, 0]).any(|n| {
        let pa: Vec<i128> = a.iter().map(|&x| dot3(n, x)).collect();
        let pb: Vec<i128> = b.iter().map(|&x| dot3(n, x)).collect();
        let (amin, amax) = (*pa.iter().min().unwrap(), *pa.iter().max().unwrap());
        let (bmin, bmax) = (*pb.iter().min().unwrap(), *pb.iter().max().unwrap());
        amax <= bmin || bmax <= amin
    })
}

// ------------------------------------------------------------- comparison

/// What the comparison found for one build.
#[derive(Debug, Default)]
struct Outcome {
    refused: Option<String>,
    simplices: usize,
    /// Mosaic vertices only in the builder's output / only in the reference.
    extra_vertices: Vec<Vec<usize>>,
    missing_vertices: Vec<Vec<usize>>,
    /// Simplices whose vertices span no cell of `Del_k`.
    outside: Vec<Vec<i32>>,
    /// Tetrahedra of zero volume.
    flat: Vec<Vec<i32>>,
    /// 3-cells whose tetrahedra do not fill them: (cell, its 6 vol, theirs).
    unfilled: Vec<(usize, i128, i128)>,
    /// Pairs of tetrahedra of one cell whose interiors meet.
    overlapping: Vec<(Vec<i32>, Vec<i32>)>,
    /// Triangles not matched as a face-to-face triangulation requires: on a
    /// facet of a cell, one tetrahedron of that cell; inside a cell, two.
    unmatched: Vec<Vec<i32>>,
    not_closed: usize,
    not_pure: usize,
    /// Euler characteristic of the whole complex (1: the mosaic is a
    /// subdivision of a convex polytope).
    euler: i64,
    /// Value histogram: distance in ulps to the correctly rounded R_k.
    ulps: HashMap<u64, usize>,
    /// Values whose R_k is a double, and how many of them the builder hit.
    representable: usize,
    representable_hit: usize,
    /// Non-finite values where the exact lattice radius is finite.
    clamped: usize,
    wrongly_clamped: usize,
    value_errors: usize,
    /// The worst value: (simplex, builder's value, R_k as num/den).
    worst: Option<(Vec<i32>, f64, u128, u128, u64)>,
    /// The largest distance in ulps per distinct `R_k` (`num/den`, in the
    /// input's units).
    by_value: HashMap<(u128, u128), u64>,
    /// The builder answered with its exact enumeration.
    exact_fallback: bool,
}

impl Outcome {
    fn max_ulps(&self) -> u64 {
        self.ulps.keys().copied().max().unwrap_or(0)
    }
    fn structural_ok(&self) -> bool {
        self.extra_vertices.is_empty()
            && self.missing_vertices.is_empty()
            && self.outside.is_empty()
            && self.flat.is_empty()
            && self.unfilled.is_empty()
            && self.overlapping.is_empty()
            && self.unmatched.is_empty()
            && self.not_closed == 0
            && self.not_pure == 0
            && self.euler == 1
            && self.wrongly_clamped == 0
            && self.value_errors == 0
    }
}

fn compare(coords: &[f64], k: usize) -> Outcome {
    let cloud = integer_cloud(coords);
    let built = match kfold_cover_complex_3d(coords, k as i32, f64::INFINITY, 3) {
        Ok(c) => c,
        Err(e) => {
            return Outcome {
                refused: Some(format!("{e:?}")),
                ..Outcome::default()
            }
        }
    };
    compare_built(&cloud, k, &built)
}

fn compare_built(cloud: &Cloud, k: usize, built: &KFoldCover) -> Outcome {
    let p = &cloud.pts;
    let spheres = candidate_spheres(p);
    let cells = cells(p, &spheres, k);
    let mut out = Outcome {
        simplices: built.len(),
        exact_fallback: built.diagnostics.used_exact_fallback,
        ..Outcome::default()
    };

    // Vertices.
    let mask: Vec<u128> = built
        .mosaic_vertices
        .chunks(k)
        .map(|q| q.iter().fold(0u128, |m, &i| m | 1 << i))
        .collect();
    let built_set: HashSet<u128> = mask.iter().copied().collect();
    let ref_set: HashSet<u128> = cells.iter().flat_map(|c| c.verts.iter().copied()).collect();
    out.extra_vertices = built_set.difference(&ref_set).map(|&m| bits(m)).collect();
    out.missing_vertices = ref_set.difference(&built_set).map(|&m| bits(m)).collect();

    // Simplices: closed, pure; values.
    let simplex =
        |s: usize| &built.vertices[built.offsets[s] as usize..built.offsets[s + 1] as usize];
    let all: HashSet<Vec<i32>> = (0..built.len()).map(|s| simplex(s).to_vec()).collect();
    let mut faces_of_tets: HashSet<Vec<i32>> = HashSet::new();
    for s in 0..built.len() {
        let v = simplex(s);
        if v.len() == 4 {
            for sub_mask in 1u32..16 {
                faces_of_tets.insert(
                    (0..4)
                        .filter(|&j| sub_mask >> j & 1 == 1)
                        .map(|j| v[j])
                        .collect(),
                );
            }
        }
        if v.len() > 1 {
            for skip in 0..v.len() {
                let f: Vec<i32> = (0..v.len()).filter(|&j| j != skip).map(|j| v[j]).collect();
                if !all.contains(&f) {
                    out.not_closed += 1;
                }
            }
        }
    }
    out.not_pure = all.iter().filter(|s| !faces_of_tets.contains(*s)).count();
    out.euler = all
        .iter()
        .map(|s| if s.len() % 2 == 1 { 1 } else { -1 })
        .sum();

    let to_original = |r: Frac| {
        Frac::new(
            r.num,
            mul(r.den as i128, 1i128 << (2 * cloud.shift)) as u128,
        )
    };
    let mut cache: HashMap<(u128, u128), Option<Frac>> = HashMap::new();
    for s in 0..built.len() {
        let v = simplex(s);
        let (i, u) = v.iter().fold((u128::MAX, 0u128), |(i, u), &x| {
            (i & mask[x as usize], u | mask[x as usize])
        });
        let r = *cache
            .entry((i, u))
            .or_insert_with(|| radius(&spheres, i, u));
        let Some(r) = r else {
            out.outside.push(v.to_vec());
            continue;
        };
        let r = to_original(r);
        let value = built.values[s];
        let exact_value = exact_reference::Val::Fin(
            num_bigint::BigInt::from(r.num),
            num_bigint::BigInt::from(r.den),
        );
        if !exact_reference::within_contract(&exact_value, value) {
            out.value_errors += 1;
        }
        if value == f64::INFINITY {
            out.clamped += 1;
            out.wrongly_clamped += 1;
            continue;
        }
        let (nearest, exact) = round_frac(r);
        let d = if nearest == 0.0 {
            if value == 0.0 {
                0
            } else {
                u64::MAX
            }
        } else if value > 0.0 {
            value.to_bits().abs_diff(nearest.to_bits())
        } else {
            u64::MAX
        };
        *out.ulps.entry(d).or_default() += 1;
        let e = out.by_value.entry((r.num, r.den)).or_default();
        *e = (*e).max(d);
        if exact {
            out.representable += 1;
            if d == 0 {
                out.representable_hit += 1;
            }
        }
        if out.worst.as_ref().is_none_or(|w| d > w.4) {
            out.worst = Some((v.to_vec(), value, r.num, r.den, d));
        }
    }

    // Tetrahedra fill the 3-cells.
    let sums: Vec<V3> = mask.iter().map(|&m| sum_of(p, m)).collect();
    let mut cells_of: HashMap<u128, Vec<usize>> = HashMap::new();
    for (c, cell) in cells.iter().enumerate() {
        for &v in &cell.verts {
            cells_of.entry(v).or_default().push(c);
        }
    }
    let mut filled = vec![0i128; cells.len()];
    let mut tets_of: Vec<Vec<Vec<i32>>> = vec![Vec::new(); cells.len()];
    for s in 0..built.len() {
        let v = simplex(s);
        if v.len() != 4 {
            continue;
        }
        let x: Vec<V3> = v.iter().map(|&i| sums[i as usize]).collect();
        let vol = det3(sub3(x[1], x[0]), sub3(x[2], x[0]), sub3(x[3], x[0])).abs();
        if vol == 0 {
            out.flat.push(v.to_vec());
            continue;
        }
        let mut common: Option<Vec<usize>> = None;
        for &i in v {
            let cs = cells_of.get(&mask[i as usize]).cloned().unwrap_or_default();
            common = Some(match common {
                None => cs,
                Some(c) => c.into_iter().filter(|x| cs.contains(x)).collect(),
            });
        }
        match common.unwrap().as_slice() {
            [c] => {
                filled[*c] = add(filled[*c], vol);
                tets_of[*c].push(v.to_vec());
            }
            _ => out.outside.push(v.to_vec()),
        }
    }

    // The tetrahedra of each cell have disjoint interiors (an exact
    // separating plane: a face plane of either, or one spanned by an edge of
    // each, which suffices for two convex polytopes) ...
    let at = |i: i32| sums[i as usize];
    for tets in &tets_of {
        for (x, t1) in tets.iter().enumerate() {
            for t2 in &tets[x + 1..] {
                if !separated(
                    &t1.iter().map(|&i| at(i)).collect::<Vec<_>>(),
                    &t2.iter().map(|&i| at(i)).collect::<Vec<_>>(),
                ) {
                    out.overlapping.push((t1.clone(), t2.clone()));
                }
            }
        }
    }
    // ... and meet face to face: a triangle on a facet of a cell is a face of
    // exactly one of that cell's tetrahedra, one inside a cell of exactly two.
    // With the volumes, this makes the tetrahedra a triangulation of each cell
    // whose triangulations agree on shared facets.
    let mut count: HashMap<(Vec<i32>, usize), usize> = HashMap::new();
    let mut triangles: HashSet<Vec<i32>> = HashSet::new();
    for (c, tets) in tets_of.iter().enumerate() {
        for t in tets {
            for skip in 0..4 {
                let tri: Vec<i32> = (0..4).filter(|&j| j != skip).map(|j| t[j]).collect();
                *count.entry((tri.clone(), c)).or_default() += 1;
                triangles.insert(tri);
            }
        }
    }
    for tri in &triangles {
        let masks: Vec<u128> = tri.iter().map(|&i| mask[i as usize]).collect();
        let mut holders: Option<Vec<usize>> = None;
        for m in &masks {
            let cs = cells_of.get(m).cloned().unwrap_or_default();
            holders = Some(match holders {
                None => cs,
                Some(h) => h.into_iter().filter(|x| cs.contains(x)).collect(),
            });
        }
        for c in holders.unwrap_or_default() {
            let on_facet = cells[c]
                .facets
                .iter()
                .any(|f| masks.iter().all(|m| f.binary_search(m).is_ok()));
            let want = if on_facet { 1 } else { 2 };
            if count.get(&(tri.clone(), c)).copied().unwrap_or(0) != want {
                out.unmatched.push(tri.clone());
                break;
            }
        }
    }
    for (c, cell) in cells.iter().enumerate() {
        if filled[c] != cell.six_vol {
            out.unfilled.push((c, cell.six_vol, filled[c]));
        }
    }
    out
}

// ------------------------------------------------------------------ inputs

fn grid(nx: usize, ny: usize, nz: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                out.extend_from_slice(&[x as f64, y as f64, z as f64]);
            }
        }
    }
    out
}

/// The 12 integer points of the circle x^2 + y^2 = 25 in the plane z = 0,
/// scaled by 1/4 (rational, exactly representable), and two apexes on the
/// axis at height 1/2.
fn circle_with_apexes() -> Vec<f64> {
    let mut out = Vec::new();
    for &(x, y) in &[
        (5, 0),
        (4, 3),
        (3, 4),
        (0, 5),
        (-3, 4),
        (-4, 3),
        (-5, 0),
        (-4, -3),
        (-3, -4),
        (0, -5),
        (3, -4),
        (4, -3),
    ] {
        out.extend_from_slice(&[f64::from(x) / 4.0, f64::from(y) / 4.0, 0.0]);
    }
    out.extend_from_slice(&[0.0, 0.0, 0.5, 0.0, 0.0, -0.5]);
    out
}

struct Xorshift(u64);
impl Xorshift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
}

/// `n` distinct points of the `side^3` lattice, a seeded choice.
fn lattice_subset(side: usize, n: usize, seed: u64) -> Vec<f64> {
    let mut r = Xorshift(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    let mut all: Vec<usize> = (0..side * side * side).collect();
    for i in (1..all.len()).rev() {
        all.swap(i, (r.next() % (i as u64 + 1)) as usize);
    }
    let mut out = Vec::new();
    for &c in &all[..n] {
        out.extend_from_slice(&[
            (c % side) as f64,
            (c / side % side) as f64,
            (c / side / side) as f64,
        ]);
    }
    out
}

/// `n` distinct integer points of the ball |p|^2 <= 30, chosen so that most
/// lie on a few spheres about the origin (|p|^2 in {9, 14, 21, 26, 29}),
/// the rest inside: many exactly cospherical subsets at small depth.
fn shell_subset(n: usize, seed: u64) -> Vec<f64> {
    let mut r = Xorshift(seed.wrapping_mul(0xd1b5_4a32_d192_ed03) | 1);
    let mut on: Vec<[i64; 3]> = Vec::new();
    let mut inner: Vec<[i64; 3]> = Vec::new();
    for x in -5i64..=5 {
        for y in -5i64..=5 {
            for z in -5i64..=5 {
                let q = x * x + y * y + z * z;
                if [9, 14, 21, 26, 29].contains(&q) {
                    on.push([x, y, z]);
                } else if q < 9 {
                    inner.push([x, y, z]);
                }
            }
        }
    }
    let mut pick = |v: &mut Vec<[i64; 3]>, m: usize, out: &mut Vec<f64>| {
        for i in 0..m {
            let j = i + (r.next() % (v.len() - i) as u64) as usize;
            v.swap(i, j);
            out.extend(v[i].iter().map(|&c| c as f64));
        }
    };
    let mut out = Vec::new();
    let n_inner = n / 4;
    pick(&mut inner, n_inner, &mut out);
    pick(&mut on, n - n_inner, &mut out);
    out
}

/// Scales integer points by the odd part of their number, so that the
/// builder's centring (sum, then divide by n) is exact; the mosaic is the
/// same, every squared radius scales by the square of that factor.
fn exact_centring(pts: &[f64]) -> Vec<f64> {
    let n = pts.len() / 3;
    let odd = (n >> n.trailing_zeros()) as f64;
    pts.iter().map(|x| x * odd).collect()
}

fn points(rows: &[[i32; 3]]) -> Vec<f64> {
    exact_centring(
        &rows
            .iter()
            .flat_map(|r| r.map(f64::from))
            .collect::<Vec<_>>(),
    )
}

// ------------------------------------------------------------------- tests

fn describe(name: &str, k: usize, o: &Outcome) -> String {
    if let Some(r) = &o.refused {
        return format!("{name} k={k}: refused: {}", &r[..r.len().min(160)]);
    }
    let mut h: Vec<_> = o.ulps.iter().collect();
    h.sort();
    format!(
        "{name} k={k}: {} simplices; extra {:?} missing {:?} outside {} flat {} unfilled {:?} \
         not_closed {} not_pure {} euler {} overlapping {} unmatched {} clamped {} (wrong {}); accuracy_errors {}; ulps {:?}; representable {}/{}; worst {:?}",
        o.simplices,
        o.extra_vertices,
        o.missing_vertices,
        o.outside.len(),
        o.flat.len(),
        o.unfilled,
        o.not_closed,
        o.not_pure,
        o.euler,
        o.overlapping.len(),
        o.unmatched.len(),
        o.clamped,
        o.wrongly_clamped,
        o.value_errors,
        h,
        o.representable_hit,
        o.representable,
        o.worst
    )
}

/// The build is the definition's mosaic (see the module documentation) and
/// every value is the double nearest to `R_k`, except the values listed as
/// `(num, den, ulps)`: `R_k = num/den` in the input's units, and the builder's
/// value is at most `ulps` ulps from the nearest double (the radii are
/// computed in double by the power sphere's elimination; the listed values
/// are those it does not round correctly, measured on 2026-10-16).
fn assert_exact(name: &str, coords: &[f64], k: usize, listed: &[(u128, u128, u64)]) -> Outcome {
    let o = compare(coords, k);
    assert!(o.refused.is_none(), "{}", describe(name, k, &o));
    assert!(o.structural_ok(), "{}", describe(name, k, &o));
    for (&(num, den), &d) in &o.by_value {
        let allowed = listed
            .iter()
            .find(|l| l.0 == num && l.1 == den)
            .map_or(0, |l| l.2);
        assert!(
            d <= allowed,
            "{name} k={k}: R_k = {num}/{den} is {d} ulps from the nearest double (allowed {allowed})"
        );
    }
    o
}

const OCTAHEDRON_AND_CENTRE: [[i32; 3]; 7] = [
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [0, 0, 0],
];

fn named_k1() -> Vec<(&'static str, Vec<f64>)> {
    let mut cube_and_centre = grid(2, 2, 2);
    cube_and_centre.extend_from_slice(&[0.5, 0.5, 0.5]);
    let mut cube_and_faces = grid(2, 2, 2);
    for d in 0..3 {
        for s in [0.0, 1.0] {
            let mut q = [0.5; 3];
            q[d] = s;
            cube_and_faces.extend_from_slice(&q);
        }
    }
    let mut grid_and_apexes = grid(4, 4, 1);
    grid_and_apexes.extend_from_slice(&[1.5, 1.5, 1.0, 1.5, 1.5, -1.0]);
    vec![
        ("cube corners", grid(2, 2, 2)),
        ("3x3x3 grid", grid(3, 3, 3)),
        ("4x4x2 grid", grid(4, 4, 2)),
        ("4x2x2 grid", grid(4, 2, 2)),
        ("4x4 grid + apexes", grid_and_apexes),
        ("octahedron + centre", points(&OCTAHEDRON_AND_CENTRE)),
        ("cube + centre", cube_and_centre),
        ("cube + face centres", cube_and_faces),
        ("circle + apexes", circle_with_apexes()),
    ]
}

/// The listed values of [`lattices_at_k_1_are_the_definitions_mosaic`]; every
/// other value of those builds is the double nearest to `R_1`.
/// `(num, den, ulps)`: see [`assert_exact`].
type Listed = &'static [(u128, u128, u64)];

const K1_LISTED: &[(&str, Listed)] = &[
    (
        "4x4 grid + apexes",
        &[(9, 20, 1), (17, 16, 2), (21, 20, 1), (33, 16, 4)],
    ),
    ("cube + face centres", &[(1, 6, 1)]),
    (
        "circle + apexes",
        &[(841, 1600, 1), (841, 1696, 1), (841, 1824, 1)],
    ),
];

/// Integer lattices and other exactly cospherical clouds at k = 1, where the
/// builder answers: the Delaunay mosaic of the definition (cubes, squares and
/// other non-simplicial cells triangulated), every value correctly rounded
/// except where listed.
#[test]
fn lattices_at_k_1_are_the_definitions_mosaic() {
    for (name, pts) in named_k1() {
        let listed = K1_LISTED
            .iter()
            .find(|l| l.0 == name)
            .map_or(&[][..], |l| l.1);
        assert_exact(name, &pts, 1, listed);
    }
}

#[test]
fn a_planar_grid_is_refused() {
    let o = compare(&grid(4, 4, 1), 1);
    assert!(
        o.refused
            .as_deref()
            .is_some_and(|m| m.contains("full 3D affine rank (got rank 2)")),
        "{o:?}"
    );
}

/// Twelve cocircular points and two apexes at k = 2: every sphere through
/// the circle and one apex holds the other apex, so the order-2 mosaic has a
/// 13-point cell at depth 1, which the last level's triangulation splits on
/// its own; the builder's answer is the definition's mosaic.
#[test]
fn a_circle_with_apexes_at_k_2_is_the_definitions_mosaic() {
    assert_exact(
        "circle + apexes",
        &circle_with_apexes(),
        2,
        &[
            (761, 1280, 2),
            (841, 256, 206),
            (841, 1280, 3),
            (841, 1536, 1),
            (841, 1600, 1),
            (841, 1696, 1),
            (841, 1824, 1),
        ],
    );
}

/// The smallest inputs found (by deleting points while the comparison still
/// failed) on which the level sweep, before 2026-10-16, returned a complex
/// that is not the order-2 mosaic. Each is now refused (exactly cospherical
/// within the depth that matters) or answered by the exact enumeration.
const FIVE_COSPHERICAL: [[i32; 3]; 5] = [[2, 1, 2], [0, 2, 0], [2, 0, 0], [0, 2, 1], [1, 0, 0]];
const COLLINEAR_TRIPLE: [[i32; 3]; 5] = [[3, 1, 3], [1, 1, 1], [1, 2, 3], [3, 0, 0], [2, 1, 2]];
const NON_VERTEX: [[i32; 3]; 6] = [
    [1, 1, 0],
    [0, 2, 0],
    [1, 2, 0],
    [0, 2, 2],
    [2, 2, 0],
    [0, 1, 1],
];
const COPLANAR_FOUR: [[i32; 3]; 5] = [[0, 0, 1], [3, 3, 1], [1, 3, 2], [2, 2, 3], [0, 1, 1]];

fn refused(name: &str, coords: &[f64], k: usize) -> String {
    let o = compare(coords, k);
    match o.refused {
        Some(m) => m,
        None => panic!("{}", describe(name, k, &o)),
    }
}

/// Five exactly cospherical points at k = 2. The order-2 mosaic has one cell
/// for their sphere (the hull of the ten pair centroids, nine of them
/// vertices). The sweep covered four fifths of it, because the level-1 and
/// level-2 triangulations split it by different perturbations, and in the
/// 8-point lattice subset it came from (`3^3 subset 8 seed 1`) it valued the
/// edge {1,7}-{2,7} at 2.7 where R_2 = 11/4. Now refused: the exact
/// enumeration meets the zero in-sphere sign.
#[test]
fn five_cospherical_points_at_k_2() {
    let m = refused("five cospherical", &points(&FIVE_COSPHERICAL), 2);
    assert!(
        m.contains(
            "degenerate input: the order-1 cell {} + {0,1,2,4} and its neighbour are exactly \
             cospherical: point 3 lies on the sphere through points {0,1,2,4}"
        ),
        "{m}"
    );
}

/// A collinear triple: the sweep's order-2 complex had two tetrahedra of zero
/// volume and eight simplices spanning no cell. From 2026-10-16 the exact
/// enumeration answered (no five of the points are cospherical) with the
/// definition's mosaic; since 2026-10-17 (exact lifted heights, report 34)
/// the level sweep's own triangulations give it.
#[test]
fn a_collinear_triple_at_k_2() {
    let o = assert_exact(
        "collinear triple",
        &points(&COLLINEAR_TRIPLE),
        2,
        &[(450, 11, 1), (625, 12, 2), (750, 11, 1), (3825, 4, 19)],
    );
    assert!(!o.exact_fallback);
}

/// The sweep's order-2 complex had a vertex {0,3}, no 2-subset with a
/// 3-dimensional order-2 Voronoi domain, and Euler characteristic 2: a
/// spurious 2-cycle that never dies. Now refused (five cospherical points):
/// from 2026-10-16 by the sweep's check of neighbouring cells (point 5 on
/// the sphere through points {0,2,3,4}); since 2026-10-17 (exact lifted
/// heights, report 34) the level-2 triangulation itself finds the order-2
/// site {0,3} redundant first, and the exact signs meet the zero.
#[test]
fn a_non_vertex_at_k_2() {
    let m = refused("non-vertex", &points(&NON_VERTEX), 2);
    assert!(
        m.contains(
            "1 of 13 order-2 sites are redundant in the lifted weighted Delaunay (first: {0,3})"
        ) && m.contains("an exact zero in-sphere sign"),
        "{m}"
    );
}

/// Four coplanar points: the sweep's order-2 complex had a tetrahedron of
/// zero volume and four simplices spanning no cell. From 2026-10-16 the
/// exact enumeration answered with the definition's mosaic; since
/// 2026-10-17 (exact lifted heights, report 34) the level sweep's own
/// triangulations give it.
#[test]
fn four_coplanar_points_at_k_2() {
    let o = assert_exact(
        "coplanar four",
        &points(&COPLANAR_FOUR),
        2,
        &[(825, 4, 2), (875, 4, 2), (1375, 12, 4), (2475, 32, 1)],
    );
    assert!(!o.exact_fallback);
}

fn corpus(seeds: u64) -> Vec<(String, Vec<f64>)> {
    let mut cases = Vec::new();
    for seed in 1..=seeds {
        cases.push((format!("shell 16 seed {seed}"), shell_subset(16, seed)));
        cases.push((format!("shell 8 seed {seed}"), shell_subset(8, seed)));
        cases.push((
            format!("3^3 subset 8 seed {seed}"),
            lattice_subset(3, 8, seed),
        ));
        cases.push((
            format!("4^3 subset 8 seed {seed}"),
            lattice_subset(4, 8, seed),
        ));
        cases.push((
            format!("3^3 subset 16 seed {seed}"),
            lattice_subset(3, 16, seed),
        ));
        cases.push((
            format!("4^3 subset 16 seed {seed}"),
            lattice_subset(4, 16, seed),
        ));
        cases.push((
            format!("6^3 subset 16 seed {seed}"),
            lattice_subset(6, 16, seed),
        ));
        cases.push((
            format!("8^3 subset 16 seed {seed}"),
            lattice_subset(8, 16, seed),
        ));
        cases.push((
            format!("5^3 subset 32 seed {seed}"),
            lattice_subset(5, 32, seed),
        ));
        cases.push((
            format!("8^3 subset 32 seed {seed}"),
            lattice_subset(8, 32, seed),
        ));
    }
    cases
}

/// Seeded subsets of integer lattices and of integer spheres, k = 1 to 5:
/// every build is refused or is the definition's mosaic, with every value
/// within `CORPUS_MAX_ULPS` of the double nearest to `R_k`.
#[test]
fn lattice_subsets_are_refused_or_the_definitions_mosaic() {
    let mut answered = [0usize; 6];
    let mut bad = Vec::new();
    for (name, pts) in corpus(25) {
        for (k, count) in answered.iter_mut().enumerate().skip(1) {
            let o = compare(&pts, k);
            if o.refused.is_some() {
                continue;
            }
            *count += 1;
            if !o.structural_ok() || o.max_ulps() > CORPUS_MAX_ULPS {
                bad.push(describe(&name, k, &o));
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} builds differ from the definition, e.g.\n{}",
        bad.len(),
        bad[..bad.len().min(5)].join("\n")
    );
    println!("answered by k: {answered:?}");
}

/// The largest distance allowed between a value and the double nearest to
/// its `R_k` on the corpus: the power sphere's accuracy contract (relative
/// `2^-44`, at most 512 ulps; report 33). Measured on 2026-10-16, before
/// that contract: 33,010 ulps (relative 4.8e-12), the edge [4, 14] of `8^3
/// subset 32 seed 15` at k = 1, valued 98.7500000004691 where `R_1 = 395/4`
/// (the Gram-system elimination of the power sphere lost digits on thin
/// tetrahedra).
const CORPUS_MAX_ULPS: u64 = 512;

/// `R_k` of every simplex of `built` in the input's units (`None` when the
/// sphere program is infeasible), as in [`compare_built`].
fn reference_radii(cloud: &Cloud, k: usize, built: &KFoldCover) -> Vec<Option<Frac>> {
    let p = &cloud.pts;
    let spheres = candidate_spheres(p);
    let mask: Vec<u128> = built
        .mosaic_vertices
        .chunks(k)
        .map(|q| q.iter().fold(0u128, |m, &i| m | 1 << i))
        .collect();
    (0..built.len())
        .map(|s| {
            let v = &built.vertices[built.offsets[s] as usize..built.offsets[s + 1] as usize];
            let (i, u) = v.iter().fold((u128::MAX, 0u128), |(i, u), &x| {
                (i & mask[x as usize], u | mask[x as usize])
            });
            radius(&spheres, i, u).map(|r| {
                Frac::new(
                    r.num,
                    mul(r.den as i128, 1i128 << (2 * cloud.shift)) as u128,
                )
            })
        })
        .collect()
}

/// The cases of the k = 1 and k = 2 tests scaled by `2^-t` so that their
/// values fall in the subnormal range (or round to 0): the same mosaic, and
/// every value whose unit-scale value is the nearest double of `R_k` is the
/// nearest double of `R_k 2^-2t` (rounded once; report 33 and an external review
/// of c757fd1a, where the builder rounded twice).
#[test]
#[allow(clippy::needless_range_loop)]
fn scaled_into_the_subnormal_range_values_are_the_nearest_doubles() {
    use num_bigint::BigInt;
    let mut cases: Vec<(&str, Vec<f64>, usize)> =
        named_k1().into_iter().map(|(n, p)| (n, p, 1)).collect();
    cases.push(("circle + apexes", circle_with_apexes(), 2));
    let (mut checked, mut subnormal) = (0usize, 0usize);
    for (name, pts, k) in cases {
        let cloud = integer_cloud(&pts);
        let unit = kfold_cover_complex_3d(&pts, k as i32, f64::INFINITY, 3).unwrap();
        let radii = reference_radii(&cloud, k, &unit);
        for t in [508u32, 512, 515, 518, 521, 524, 527, 530, 534, 538] {
            let c = (0..t).fold(1.0f64, |x, _| x * 0.5);
            let scaled: Vec<f64> = pts.iter().map(|x| x * c).collect();
            let b = kfold_cover_complex_3d(&scaled, k as i32, f64::INFINITY, 3).unwrap();
            assert_eq!(
                (&b.mosaic_vertices, &b.vertices, &b.offsets),
                (&unit.mosaic_vertices, &unit.vertices, &unit.offsets),
                "{name} k={k} 2^-{t}: another complex"
            );
            for s in 0..unit.len() {
                let Some(r) = radii[s] else { continue };
                if unit.values[s].is_infinite() || unit.values[s] != round_frac(r).0 {
                    continue;
                }
                let want = exact_reference::round_frac(
                    &BigInt::from(r.num),
                    &(BigInt::from(r.den) << (2 * t as usize)),
                );
                subnormal += (want != 0.0 && want < f64::MIN_POSITIVE) as usize;
                checked += 1;
                // (A zero of either sign: the vertices are -0, R_k = 0.)
                assert!(
                    b.values[s].to_bits() == want.to_bits() || (want == 0.0 && b.values[s] == 0.0),
                    "{name} k={k} 2^-{t}: simplex {s} is {:e}, R_k 2^-2t rounds to {want:e}",
                    b.values[s]
                );
            }
        }
    }
    assert!(subnormal > 200, "{subnormal} subnormal values of {checked}");
}

#[test]
#[ignore = "survey: prints the comparison on a larger corpus (SEEDS, default 40)"]
fn survey() {
    let seeds: u64 = std::env::var("SEEDS").map_or(40, |v| v.parse().unwrap());
    let mut cases: Vec<(String, Vec<f64>)> = named_k1()
        .into_iter()
        .map(|(n, p)| (n.to_string(), p))
        .collect();
    cases.extend(corpus(seeds));
    for (name, pts) in &cases {
        let n = pts.len() / 3;
        for k in 1..=5.min(n - 3) {
            let o = compare(pts, k);
            let tag = if o.refused.is_none() && !o.structural_ok() {
                "BAD "
            } else {
                ""
            };
            println!("{tag}{}", describe(name, k, &o));
            if o.refused.is_none() {
                assert!(
                    o.structural_ok() && o.max_ulps() <= CORPUS_MAX_ULPS,
                    "{}",
                    describe(name, k, &o)
                );
            }
        }
    }
}

#[test]
#[ignore = "prints the per-value tables of the named k = 1 cases"]
fn print_k1_tables() {
    let mut cases: Vec<(&str, Vec<f64>, usize)> =
        named_k1().into_iter().map(|(n, p)| (n, p, 1)).collect();
    cases.push(("circle + apexes", circle_with_apexes(), 2));
    cases.push(("collinear triple", points(&COLLINEAR_TRIPLE), 2));
    cases.push(("coplanar four", points(&COPLANAR_FOUR), 2));
    for (name, pts, k) in cases {
        let o = compare(&pts, k);
        let mut v: Vec<_> = o.by_value.iter().filter(|e| *e.1 > 0).collect();
        v.sort();
        println!(
            "k={k} (\"{name}\", &{:?}),",
            v.iter()
                .map(|((a, b), d)| (*a, *b, **d))
                .collect::<Vec<_>>()
        );
    }
}

/// A malformed triangulation of the cube (corner `i` is `(i>>2 & 1, i>>1 & 1,
/// i & 1)`): the tetrahedra 1257, 0135, 1347, 0567, 0126 and 0125 with all
/// their faces have all 8 vertices, are closed and pure, have Euler
/// characteristic 1, six volumes 1 summing to the cube's 6, and every simplex
/// lies in the cube's cell; but 1257 and 1347 share their centroid, which is
/// inside both. The reference must reject it at k = 1 and, labelling corner i
/// with its complementary 7-subset, at k = 7 (found by an adversarial review,
/// 2026-10-16).
fn malformed_cube(k: usize) -> KFoldCover {
    let tets: [[i32; 4]; 6] = [
        [1, 2, 5, 7],
        [0, 1, 3, 5],
        [1, 3, 4, 7],
        [0, 5, 6, 7],
        [0, 1, 2, 6],
        [0, 1, 2, 5],
    ];
    let mut simplices: Vec<Vec<i32>> = Vec::new();
    for t in &tets {
        for m in 1u32..16 {
            let s: Vec<i32> = (0..4).filter(|&j| m >> j & 1 == 1).map(|j| t[j]).collect();
            if !simplices.contains(&s) {
                simplices.push(s);
            }
        }
    }
    simplices.sort_by(|a, b| a.len().cmp(&b.len()).then(a.cmp(b)));
    let mut out = KFoldCover::default();
    for i in 0..8i32 {
        if k == 1 {
            out.mosaic_vertices.push(i);
        } else {
            out.mosaic_vertices.extend((0..8).filter(|&j| j != i));
        }
    }
    out.offsets.push(0);
    for s in &simplices {
        out.vertices.extend(s);
        out.offsets.push(out.vertices.len() as u32);
        out.values.push(if s.len() == 1 { 0.0 } else { 0.75 });
    }
    out.diagnostics.num_mosaic_vertices = 8;
    out.diagnostics.squared_radius_bound = f64::INFINITY;
    out
}

#[test]
fn overlapping_tetrahedra_are_rejected() {
    let cloud = integer_cloud(&grid(2, 2, 2));
    for k in [1, 7] {
        let o = compare_built(&cloud, k, &malformed_cube(k));
        assert!(
            !o.structural_ok(),
            "k = {k}: accepted: {}",
            describe("malformed cube", k, &o)
        );
        assert!(
            o.overlapping.iter().any(|(a, b)| {
                (a == &vec![1, 2, 5, 7] && b == &vec![1, 3, 4, 7])
                    || (b == &vec![1, 2, 5, 7] && a == &vec![1, 3, 4, 7])
            }),
            "k = {k}: {:?}",
            o.overlapping
        );
    }
}

/// Issue #77 (report 34): rounded centring silently changed the order-k
/// mosaic of these 18 integer points. On 5cbd4c5e: at k=3, 12 out-of-cell
/// and 4 flat simplices; at k=4, 5 extra vertices, 190 out-of-cell and 48
/// flat simplices, and a radius 2.25 instead of 2.43. Exact translation and
/// exact subset lifts (report 36) must give the input's mosaic and radii.
#[test]
fn rounded_centring_is_not_the_mosaic() {
    let rows: [[i32; 3]; 18] = [
        [-3, 6, -6],
        [4, 1, 8],
        [-3, -6, 6],
        [4, -7, -4],
        [7, 4, -4],
        [-4, 1, -8],
        [-4, 8, -1],
        [-1, -4, 8],
        [1, -4, 5],
        [1, 2, 3],
        [-6, 4, -5],
        [-3, -6, -5],
        [-6, -11, -19],
        [13, -14, 4],
        [-5, 6, -3],
        [-3, 10, 1],
        [-6, 6, -2],
        [-6, 7, -3],
    ];
    let coords: Vec<f64> = rows.iter().flat_map(|r| r.map(f64::from)).collect();
    let mut cases = vec![("issue 77", coords.clone())];
    // Found by checking each one-point deletion with this exact reference
    // on 5cbd4c5e: these all silently produce out-of-cell or flat simplices.
    for drop in [0usize, 3, 16] {
        cases.push((
            "one-point deletion",
            coords
                .chunks_exact(3)
                .enumerate()
                .filter(|(i, _)| *i != drop)
                .flat_map(|(_, p)| p.iter().copied())
                .collect(),
        ));
    }
    // Translated and anisotropically scaled near-degenerate clouds: the
    // rational reference checks the input, independently of centring.
    for (name, shift, scale) in [
        ("translated", 16.0, 1.0),
        ("half scale", 0.0, 0.5),
        ("far translated", 1024.0, 2.0),
    ] {
        cases.push((name, coords.iter().map(|x| x * scale + shift).collect()));
    }
    for (name, coords) in cases {
        let cloud = integer_cloud(&coords);
        for k in [3usize, 4] {
            let built = kfold_cover_complex_3d(&coords, k as i32, f64::INFINITY, 3).unwrap();
            let o = compare_built(&cloud, k, &built);
            assert!(
                o.structural_ok() && o.max_ulps() <= CORPUS_MAX_ULPS,
                "{}",
                describe(name, k, &o)
            );
        }
    }
}

/// Report 36 re-records: exact enumeration chooses another triangulation
/// on these degenerate k=1 clouds. Check the whole mosaic and each radius
/// with the rational definition, rather than comparing tie diagonals.
#[test]
fn rerecorded_integer_clouds_are_the_exact_mosaic() {
    let text = include_str!("fixtures/kfold/cpp_builder.tsv");
    for cloud in [29usize, 46] {
        let line = text
            .lines()
            .find(|l| l.starts_with(&format!("cloud\t{cloud}\t")))
            .unwrap();
        let coords: Vec<f64> = line
            .splitn(4, '\t')
            .nth(3)
            .unwrap()
            .split_whitespace()
            .map(|s| f64::from_bits(u64::from_str_radix(s, 16).unwrap()))
            .collect();
        let o = compare(&coords, 1);
        assert!(
            o.refused.is_none() && o.structural_ok() && o.max_ulps() <= CORPUS_MAX_ULPS,
            "{}",
            describe(&format!("recorded {cloud}"), 1, &o)
        );
    }
}

/// Arbitrary binary64 coordinates need BigInt rather than the lattice
/// checker's i128. Enumerate the same candidate spheres and exact signs.
fn check_binary64_radii(coords: &[f64], k: usize) {
    let rows: Vec<[f64; 4]> = coords
        .chunks_exact(3)
        .map(|p| [p[0], p[1], p[2], 0.0])
        .collect();
    let e = exact_reference::grid_of(&rows);
    let p: Vec<_> = rows.iter().map(|r| exact_reference::ipt(r, e)).collect();
    let mut spheres = Vec::new();
    for mask in 1u128..1u128 << p.len() {
        if mask.count_ones() > 4 {
            continue;
        }
        let active: Vec<_> = bits(mask).iter().map(|&i| &p[i]).collect();
        if let Some(s) = exact_reference::sphere(&active) {
            let (mut inside, mut on) = (0u128, 0u128);
            for (i, q) in p.iter().enumerate() {
                match s.power_sign(q) {
                    -1 => inside |= 1 << i,
                    0 => on |= 1 << i,
                    _ => {}
                }
            }
            spheres.push((inside, on, s.value().times_pow2(2 * e)));
        }
    }
    let built = kfold_cover_complex_3d(coords, k as i32, f64::INFINITY, 3).unwrap();
    for s in 0..built.len() {
        let mut intersection = (1u128 << p.len()) - 1;
        let mut union = 0;
        for &v in &built.vertices[built.offsets[s] as usize..built.offsets[s + 1] as usize] {
            let mask = built.mosaic_vertices[v as usize * k..(v as usize + 1) * k]
                .iter()
                .fold(0u128, |a, &i| a | 1 << i);
            intersection &= mask;
            union |= mask;
        }
        let exact = spheres
            .iter()
            .filter(|(i, o, _)| i & !intersection == 0 && union & !(i | o) == 0)
            .map(|(_, _, r)| r)
            .min_by(|a, b| a.cmp(b))
            .expect("feasible exact sphere");
        assert!(
            exact_reference::within_contract(exact, built.values[s]),
            "k={k} simplex {s}: {} versus {}",
            built.values[s],
            exact.round()
        );
    }
}

fn nonconvex_upstream_cluster(k: usize) {
    let coords = [
        0., 0., 3., 0., -1.5, -1.8, -0.07, 3.67, -2.03, -2.37, 3.08, 2.49, 2.32, 4.37, 0.4, 0.,
        -1.5, 0.,
    ];
    check_binary64_radii(&coords, k);
}

#[test]
fn nonconvex_upstream_k2() {
    nonconvex_upstream_cluster(2);
}
#[test]
fn nonconvex_upstream_k3() {
    nonconvex_upstream_cluster(3);
}

#[test]
fn random_nonconvex_small_clusters_match_exact_mosaics() {
    let (mut answered, mut formerly_clipped, mut affected_builds) = (0, 0, 0);
    let (mut values, mut max_ulps) = (0, 0);
    for seed in 1..=100u64 {
        let mut state = seed;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 15) as f64 - 7.
        };
        let mut coords = vec![
            -32., 0., 0., 32., 0., 0., 0., -32., 0., 0., 32., 0., 0., 0., -32., 0., 0., 32.,
        ];
        for x in &mut coords {
            *x += next();
        }
        coords.extend([next(), next(), next()]);
        for k in 2..=4 {
            let o = compare(&coords, k);
            if o.refused.is_none() {
                answered += 1;
                values += o.simplices;
                max_ulps = max_ulps.max(o.max_ulps());
                assert!(
                    o.structural_ok() && o.max_ulps() <= CORPUS_MAX_ULPS,
                    "{}",
                    describe(&format!("nonconvex {seed}"), k, &o)
                );
                let c = kfold_cover_complex_3d(&coords, k as i32, f64::INFINITY, 3).unwrap();
                let clipped = c
                    .values
                    .iter()
                    .filter(|&&v| v.is_finite() && v > c.diagnostics.squared_radius_bound)
                    .count();
                if clipped > 0 {
                    affected_builds += 1;
                    formerly_clipped += clipped;
                    println!("formerly clipped seed={seed} k={k} values={clipped}");
                }
            }
        }
    }
    println!("nonconvex random: answered={answered}/300 affected_builds={affected_builds} formerly_clipped_values={formerly_clipped}");
    println!("random exact values={values} max_ulps={max_ulps}");
    assert!(answered > 250);
    assert!(formerly_clipped > 0);
}

/// Exact evidence for the deliberate fixture re-records. Candidate active
/// supports come from the on-sets of top cells above the old threshold;
/// every subset is projected in exact arithmetic and tested against all
/// original input points. Unchanged values use the existing oracle tests.
fn audit_restored_fixture_radii(only_regression: bool) {
    use tda_core::kfold::{kfold_cover_complex_3d_brute_force, kfold_cover_complex_3d_with_cap};
    let mut checked = 0;
    let texts = if let Ok(path) = std::env::var("KFOLD_EXTRA_EVIDENCE") {
        vec![std::fs::read_to_string(path).unwrap()]
    } else {
        vec![
            include_str!("fixtures/kfold/cpp_builder.tsv").to_string(),
            include_str!("fixtures/kfold/cpp_native_extra.tsv").to_string(),
        ]
    };
    for text in texts {
        let mut clouds = HashMap::new();
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<_> = line.split('\t').collect();
            if f[0] == "cloud" {
                clouds.insert(
                    f[1].to_string(),
                    f.get(3)
                        .unwrap_or(&"")
                        .split_whitespace()
                        .map(|s| f64::from_bits(u64::from_str_radix(s, 16).unwrap()))
                        .collect::<Vec<_>>(),
                );
            } else if f[0] == "build" {
                if only_regression && (f[1] != "45" || f[2] != "2") {
                    continue;
                }
                let coords = &clouds[f[1]];
                let order: i32 = f[2].parse().unwrap();
                if order < 1 {
                    continue;
                }
                let k = order as usize;
                let cutoff = f64::from_bits(u64::from_str_radix(f[3], 16).unwrap());
                let cap = f[4].parse().unwrap();
                let c = if f[5] == "1" {
                    kfold_cover_complex_3d_brute_force(coords, k as i32, cutoff, cap)
                } else {
                    kfold_cover_complex_3d_with_cap(
                        coords,
                        k as i32,
                        cutoff,
                        cap,
                        f[6].parse().unwrap(),
                    )
                };
                let Ok(c) = c else { continue };
                let bound = c.diagnostics.squared_radius_bound;
                if !c.values.iter().any(|&v| v.is_finite() && v > bound) {
                    continue;
                }
                // Rebuild without a dimension cap/cutoff to recover all top supports.
                let full = kfold_cover_complex_3d_with_cap(
                    coords,
                    k as i32,
                    f64::INFINITY,
                    3,
                    f[6].parse().unwrap(),
                )
                .unwrap();
                let labels = |c: &KFoldCover, s: usize| {
                    let mut intersection: Option<HashSet<i32>> = None;
                    let mut union = HashSet::new();
                    for &v in &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] {
                        let label: HashSet<_> = c.mosaic_vertices
                            [v as usize * k..(v as usize + 1) * k]
                            .iter()
                            .copied()
                            .collect();
                        union.extend(&label);
                        intersection =
                            Some(intersection.map_or(label.clone(), |a| {
                                a.intersection(&label).copied().collect()
                            }));
                    }
                    (intersection.unwrap(), union)
                };
                let mut supports = HashSet::new();
                for s in 0..full.len() {
                    if full.values[s] <= bound || full.offsets[s + 1] - full.offsets[s] != 4 {
                        continue;
                    }
                    let (inside, union) = labels(&full, s);
                    let on: Vec<_> = union.difference(&inside).copied().collect();
                    for mask in 1usize..1usize << on.len() {
                        if mask.count_ones() > 4 {
                            continue;
                        }
                        let mut active: Vec<_> = on
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| mask >> i & 1 == 1)
                            .map(|(_, &v)| v)
                            .collect();
                        active.sort_unstable();
                        supports.insert(active);
                    }
                }
                let rows: Vec<_> = coords
                    .chunks_exact(3)
                    .map(|p| [p[0], p[1], p[2], 0.])
                    .collect();
                let e = exact_reference::grid_of(&rows);
                let pts: Vec<_> = rows.iter().map(|r| exact_reference::ipt(r, e)).collect();
                let mut candidates = Vec::new();
                for support in supports {
                    let active: Vec<_> = support.iter().map(|&v| &pts[v as usize]).collect();
                    if let Some(sphere) = exact_reference::sphere(&active) {
                        let value = sphere.value().times_pow2(2 * e);
                        let wps: Vec<_> = support
                            .iter()
                            .map(|&v| tda_core::geometry::power_sphere::WeightedPoint {
                                p: rows[v as usize][..3].try_into().unwrap(),
                                w: 0.,
                            })
                            .collect();
                        let production = tda_core::geometry::power_sphere::power_sphere(&wps)
                            .unwrap()
                            .r2;
                        assert!(
                            exact_reference::within_contract(&value, production),
                            "SUPPORT cloud={} support={support:?} production={production} exact={}",
                            f[1],
                            value.round()
                        );
                        if value.round() <= bound {
                            continue;
                        }
                        let mut inside = HashSet::new();
                        let mut covered = HashSet::new();
                        for (v, p) in pts.iter().enumerate() {
                            let sign = sphere.power_sign(p);
                            if sign < 0 {
                                inside.insert(v as i32);
                            }
                            if sign <= 0 {
                                covered.insert(v as i32);
                            }
                        }
                        candidates.push((inside, covered, value));
                    }
                }
                let mut count = 0;
                for s in 0..c.len() {
                    let got = c.values[s];
                    if !got.is_finite() || got <= bound {
                        continue;
                    }
                    let (i, u) = labels(&c, s);
                    let exact = candidates
                        .iter()
                        .filter(|(inside, covered, _)| inside.is_subset(&i) && u.is_subset(covered))
                        .map(|(_, _, r)| r)
                        .min_by(|a, b| a.cmp(b))
                        .expect("exact feasible support for restored radius");
                    if !exact_reference::within_contract(exact, got) {
                        let closest = candidates
                            .iter()
                            .min_by(|a, b| {
                                (a.2.round() - got)
                                    .abs()
                                    .total_cmp(&(b.2.round() - got).abs())
                            })
                            .unwrap();
                        println!(
                            "FAIL labels i={i:?} u={u:?} closest={} inside={:?} covered={:?}",
                            closest.2.round(),
                            closest.0,
                            closest.1
                        );
                    }
                    assert!(
                        exact_reference::within_contract(exact, got),
                        "cloud {} k={k} simplex {s}: {got} exact {}",
                        f[1],
                        exact.round()
                    );
                    count += 1;
                }
                checked += count;
                println!(
                    "RESTORED cloud={} k={k} label={} values={count}",
                    f[1], f[7]
                );
            }
        }
    }
    println!("restored exact values checked={checked}");
    assert!(checked > 0);
}

#[test]
fn large_radius_fcc_intervals_obey_exact_inside_constraints() {
    audit_restored_fixture_radii(true);
}

#[test]
#[ignore = "re-record evidence over both native fixture corpora"]
fn restored_fixture_radii_have_exact_feasible_supports() {
    audit_restored_fixture_radii(false);
}

#[test]
fn local_nearly_collinear_clusters_have_exact_radii() {
    for seed in 1..=32 {
        let t = seed as f64;
        let mut coords = vec![-1., -1., -1., 1., -1., 1., -1., 1., 1., 1., 1., -1.];
        for p in [[0., 0., 0.], [1., 2., 3.], [2., 4., 6.], [1., -1., 2.]] {
            coords.extend([
                0.5 + p[0] * 1e-8,
                0.5 + p[1] * 1e-8 + t * 1e-16,
                0.5 + p[2] * 1e-8 + t * t * 1e-16,
            ]);
        }
        for k in [1, 2, 3] {
            check_binary64_radii(&coords, k);
        }
    }
}
