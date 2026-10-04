//! Ladder filtrations from data and from random models.
//!
//! - [`rips_ladder`]: the thinning model of [HNOX] §5.2 with Vietoris–Rips
//!   complexes: the upper row is the Rips filtration of a point cloud `P`, the
//!   lower row that of a subset `P' ⊆ P`, at `n` thresholds. Because
//!   `Rips(P', r)` is exactly the full subcomplex of `Rips(P, r)` on `P'`, the
//!   two rows are the general model (5.1) with `K = Rips(P, r_n)`,
//!   `f_2 = diameter` and `f_1 = diameter on simplices of P'`, `+∞` elsewhere.
//! - [`clique_ladder`]: the clique complex model of [HNOX] §5.3.1 (random
//!   edge values `t_e`, `t_e·t̃_e`).
//! - [`random_ladder`]: random complexes with random monotone entry columns,
//!   for property tests.

use std::collections::HashMap;

use crate::complex::{LadderFiltration, NEVER};
use crate::error::LadderError;
use crate::rng::SplitMix64;

/// First threshold index `i` (1-based) with `value ≤ thresholds[i−1]`, or
/// NEVER.
fn entry_column(value: f64, thresholds: &[f64]) -> u32 {
    match thresholds.iter().position(|&t| value <= t) {
        Some(i) => i as u32 + 1,
        None => NEVER,
    }
}

/// A flag (clique) complex up to `max_dim` on `m` vertices from a weighted
/// edge list, as vertex lists with the max edge weight of each simplex.
/// Vertices get weight `vertex_weight`. Simplices are listed by dimension, so
/// faces precede cofaces.
fn flag_complex(
    m: usize,
    edges: &[(u32, u32, f64)],
    vertex_weight: f64,
    max_dim: usize,
) -> (Vec<Vec<u32>>, Vec<f64>) {
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); m];
    let mut w: HashMap<(u32, u32), f64> = HashMap::with_capacity(edges.len());
    for &(a, b, x) in edges {
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        adj[a as usize].push(b);
        w.insert((a, b), x);
    }
    for a in adj.iter_mut() {
        a.sort_unstable();
    }
    let mut simplices: Vec<Vec<u32>> = (0..m as u32).map(|v| vec![v]).collect();
    let mut values: Vec<f64> = vec![vertex_weight; m];
    // Expand cliques by increasing dimension: extend a clique by a common
    // neighbour larger than its last vertex.
    let mut layer: Vec<(Vec<u32>, f64)> = (0..m as u32).map(|v| (vec![v], vertex_weight)).collect();
    for _ in 1..=max_dim {
        let mut next = Vec::new();
        for (clique, val) in &layer {
            let last = *clique.last().unwrap();
            for &u in &adj[last as usize] {
                if clique.iter().all(|&x| w.contains_key(&(x, u))) {
                    let v = clique.iter().map(|&x| w[&(x, u)]).fold(*val, f64::max);
                    let mut c = clique.clone();
                    c.push(u);
                    next.push((c, v));
                }
            }
        }
        for (c, v) in &next {
            simplices.push(c.clone());
            values.push(*v);
        }
        layer = next;
    }
    (simplices, values)
}

/// The Rips thinning ladder (§5.2 with Rips in place of Čech).
///
/// `points` is `count × dim` row-major; `in_lower[i]` says whether point `i`
/// survives the thinning (is in `P'`); `thresholds` are the strictly
/// increasing radii `r_1 < … < r_n` (a simplex enters at the first `r_i` not
/// smaller than its diameter); simplices up to `max_dim` are built.
pub fn rips_ladder(
    points: &[f64],
    dim: usize,
    in_lower: &[bool],
    thresholds: &[f64],
    max_dim: usize,
) -> Result<LadderFiltration, LadderError> {
    if dim == 0 || points.len() % dim != 0 {
        return Err(LadderError::invalid("points must be a count × dim array"));
    }
    let count = points.len() / dim;
    if in_lower.len() != count {
        return Err(LadderError::invalid(
            "in_lower must have one entry per point",
        ));
    }
    if points.iter().chain(thresholds).any(|x| !x.is_finite()) {
        return Err(LadderError::invalid("points and thresholds must be finite"));
    }
    if thresholds.is_empty() || thresholds.windows(2).any(|w| w[0] >= w[1]) {
        return Err(LadderError::invalid(
            "thresholds must be non-empty and strictly increasing",
        ));
    }
    let r_max = *thresholds.last().unwrap();
    let mut edges = Vec::new();
    for a in 0..count {
        for b in a + 1..count {
            let d2: f64 = (0..dim)
                .map(|k| (points[a * dim + k] - points[b * dim + k]).powi(2))
                .sum();
            let d = d2.sqrt();
            if d <= r_max {
                edges.push((a as u32, b as u32, d));
            }
        }
    }
    let (simplices, values) = flag_complex(count, &edges, 0.0, max_dim);
    let n = thresholds.len() as u32;
    let upper: Vec<u32> = values
        .iter()
        .map(|&v| entry_column(v, thresholds))
        .collect();
    let lower: Vec<u32> = simplices
        .iter()
        .zip(&upper)
        .map(|(s, &u)| {
            if s.iter().all(|&v| in_lower[v as usize]) {
                u
            } else {
                NEVER
            }
        })
        .collect();
    LadderFiltration::from_simplices(n, &simplices, &lower, &upper)
}

/// The clique complex model of [HNOX] §5.3.1 on `m` vertices: each edge `e`
/// gets independent uniform `t_e`, `t̃_e`; the lower row is the clique complex
/// of `{e : t_e ≤ t_i}` and the upper row that of `{e : t_e·t̃_e ≤ t_i}`, at
/// the thresholds `t_i = i / n`. Simplices up to `max_dim`.
pub fn clique_ladder(rng: &mut SplitMix64, m: usize, n: u32, max_dim: usize) -> LadderFiltration {
    let mut lower_edges = Vec::new();
    let mut upper_edges = Vec::new();
    for a in 0..m as u32 {
        for b in a + 1..m as u32 {
            let t = rng.next_f64();
            let tt = rng.next_f64();
            lower_edges.push((a, b, t));
            upper_edges.push((a, b, t * tt));
        }
    }
    let thresholds: Vec<f64> = (1..=n).map(|i| i as f64 / n as f64).collect();
    let (simplices, up_vals) = flag_complex(m, &upper_edges, 0.0, max_dim);
    let (simplices_l, low_vals) = flag_complex(m, &lower_edges, 0.0, max_dim);
    debug_assert_eq!(simplices, simplices_l); // complete graph: same cliques
    let upper = up_vals
        .iter()
        .map(|&v| entry_column(v, &thresholds))
        .collect::<Vec<_>>();
    let lower = low_vals
        .iter()
        .map(|&v| entry_column(v, &thresholds))
        .collect::<Vec<_>>();
    LadderFiltration::from_simplices(n, &simplices, &lower, &upper)
        .expect("the clique model is a valid ladder filtration")
}

/// A random 2-complex on `v` vertices (edges with probability `p_edge`,
/// triangles over present edges with probability `p_tri`) with random entry
/// columns, made monotone. Some simplices never enter the lower row.
pub fn random_ladder(
    rng: &mut SplitMix64,
    n: u32,
    v: usize,
    p_edge: f64,
    p_tri: f64,
) -> LadderFiltration {
    random_ladder_dim(rng, n, v, p_edge, p_tri, 0.0)
}

/// As [`random_ladder`], with tetrahedra over present triangles with
/// probability `p_tet` (for `H_2`).
pub fn random_ladder_dim(
    rng: &mut SplitMix64,
    n: u32,
    v: usize,
    p_edge: f64,
    p_tri: f64,
    p_tet: f64,
) -> LadderFiltration {
    let mut simplices: Vec<Vec<u32>> = (0..v as u32).map(|x| vec![x]).collect();
    let mut present: std::collections::HashSet<Vec<u32>> = simplices.iter().cloned().collect();
    for a in 0..v as u32 {
        for b in a + 1..v as u32 {
            if rng.chance(p_edge) {
                simplices.push(vec![a, b]);
                present.insert(vec![a, b]);
            }
        }
    }
    for a in 0..v as u32 {
        for b in a + 1..v as u32 {
            for c in b + 1..v as u32 {
                let ok = [[a, b], [a, c], [b, c]]
                    .iter()
                    .all(|e| present.contains(e.as_slice()));
                if ok && rng.chance(p_tri) {
                    simplices.push(vec![a, b, c]);
                    present.insert(vec![a, b, c]);
                }
            }
        }
    }
    if p_tet > 0.0 {
        for a in 0..v as u32 {
            for b in a + 1..v as u32 {
                for c in b + 1..v as u32 {
                    for d in c + 1..v as u32 {
                        let faces = [[a, b, c], [a, b, d], [a, c, d], [b, c, d]];
                        if faces.iter().all(|t| present.contains(t.as_slice())) && rng.chance(p_tet)
                        {
                            simplices.push(vec![a, b, c, d]);
                            present.insert(vec![a, b, c, d]);
                        }
                    }
                }
            }
        }
    }
    let index: HashMap<Vec<u32>, usize> = simplices
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();
    let mut upper = vec![0u32; simplices.len()];
    let mut lower = vec![0u32; simplices.len()];
    // Simplices are listed faces-first, so one pass makes the entries monotone.
    for (i, s) in simplices.iter().enumerate() {
        let mut u = rng.range(1, n as u64) as u32;
        let mut l = if rng.chance(0.2) {
            NEVER
        } else {
            rng.range(u as u64, n as u64) as u32
        };
        if s.len() > 1 {
            for skip in 0..s.len() {
                let f: Vec<u32> = s
                    .iter()
                    .enumerate()
                    .filter(|&(k, _)| k != skip)
                    .map(|(_, &x)| x)
                    .collect();
                let fi = index[&f];
                u = u.max(upper[fi]);
                if lower[fi] == NEVER {
                    l = NEVER;
                } else if l != NEVER {
                    l = l.max(lower[fi]);
                }
            }
        }
        if l != NEVER && l < u {
            l = u;
        }
        upper[i] = u;
        lower[i] = l;
    }
    LadderFiltration::from_simplices(n, &simplices, &lower, &upper)
        .expect("random_ladder builds a valid ladder filtration")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rips_rows() {
        // A square with side 1; the lower row drops one corner.
        let pts = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0];
        let lf = rips_ladder(&pts, 2, &[true, true, true, false], &[0.5, 1.0, 1.5], 2).unwrap();
        assert_eq!(lf.n(), 3);
        // 4 vertices, 6 edges (diagonals √2 ≤ 1.5), 4 triangles
        assert_eq!(lf.len(), 14);
    }

    #[test]
    fn models_validate() {
        let mut rng = SplitMix64::new(3);
        for _ in 0..20 {
            let lf = clique_ladder(&mut rng, 7, 4, 2);
            assert_eq!(lf.n(), 4);
            let lf = random_ladder_dim(&mut rng, 5, 6, 0.6, 0.5, 0.5);
            assert_eq!(lf.n(), 5);
        }
    }
}
