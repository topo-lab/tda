//! The two ways to find the 4-rhomboids: the level sweep (EO'20 Algorithm 1)
//! and the exhaustive enumeration with exact in-sphere signs.

use super::insphere;
use super::table::{difference, insert_sorted, intersect, sort_unique, union};
use super::Diagnostics;
use crate::triangulation::exact::{in_sphere_3d_sos, orient3d};
use crate::triangulation::{
    regular_triangulation_3d, subset::SubsetSites, triangulate_subsets, Options3,
};
use crate::Error;
use std::collections::HashMap;

/// A 4-rhomboid: `A_in` ascending and `A_on` ascending.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct TopRhomboid {
    pub(super) inside: Vec<i32>,
    pub(super) on: [i32; 4],
}

/// The level sweep stopped because its lifted triangulation reported a site
/// redundant; the text summarizes the sites.
pub(super) struct HiddenSite(pub(super) String);

/// What the level sweep found: the 4-rhomboids, and for k >= 2 the first
/// sign that the input is exactly degenerate in a way the sweep cannot
/// handle ([`not_a_rhomboid`], [`cospherical_neighbours`]); the caller then
/// decides with exact signs.
pub(super) struct Sweep {
    pub(super) tops: Vec<TopRhomboid>,
    pub(super) degenerate: Option<String>,
}

fn triangulate_level(
    pts: &[f64],
    verts: &[&[i32]],
    j: usize,
) -> Result<crate::triangulation::RegularTriangulation3, Error> {
    if j == 1 {
        let rows: Vec<f64> = memory_phase::capacity_collect!(verts.iter().flat_map(|v| {
            let a = v[0] as usize;
            [pts[3 * a], pts[3 * a + 1], pts[3 * a + 2], 0.0]
        }));
        regular_triangulation_3d(
            &rows,
            Options3 {
                require_non_negative_weights: false,
                deterministic_order: true,
            },
        )
    } else {
        triangulate_subsets(&SubsetSites::new(pts, verts, j))
    }
}

fn point(pts: &[f64], i: usize) -> [f64; 3] {
    [pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]]
}

/// Level-by-level construction of the vertex sets and the 4-rhomboids
/// (EO'20 Algorithm 1) on the centred points `pts`. The outer error is a
/// refusal; the inner one, a redundant level site (the caller decides with
/// exact signs).
pub(super) fn top_rhomboids_by_levels(
    pts: &[f64],
    n: usize,
    k: usize,
    diag: &mut Diagnostics,
) -> Result<Result<Sweep, HiddenSite>, Error> {
    let mut tops = Vec::new();
    let mut degenerate: Option<String> = None;
    // level_sets[j]: the j-subsets of level j, a flat table of stride j.
    let mut level_sets: Vec<Vec<i32>> =
        memory_phase::capacity_repeat!(Vec::new(), k + 1, (k) as u64 + 1u64);
    level_sets[1] = memory_phase::capacity_collect!(0..n as i32);

    for j in 1..=k {
        let mut flat = core::mem::take(&mut level_sets[j]);
        sort_unique(&mut flat, j);
        let count = flat.len() / j;
        if count < 4 {
            return Err(Error::InvalidInput(format!(
                "order_k_delaunay_mosaic_3d: the order-{j} Delaunay mosaic has only {count} vertices; k is \
                 too large for this point set"
            )));
        }
        let verts: Vec<&[i32]> = memory_phase::capacity_collect!(flat.chunks_exact(j));

        let rt = triangulate_level(pts, &verts, j)?;
        let mut first_hidden = count;
        for (i, &h) in rt.hidden.iter().enumerate() {
            if !h {
                continue;
            }
            diag.hidden_level_vertices += 1;
            first_hidden = first_hidden.min(i);
        }
        if diag.hidden_level_vertices > 0 {
            // Every vertex of Del_j has a non-empty power cell here, so a
            // hidden site means the sweep's Del_j is wrong (exactly
            // cospherical input, or order-j cells below what the double
            // lifted sites resolve): stop, the caller decides exactly.
            let subset =
                memory_phase::capacity_collect!(verts[first_hidden].iter().map(|a| a.to_string()))
                    .join(",");
            return Ok(Err(HiddenSite(format!(
                "{} of {count} order-{j} sites are redundant in the lifted weighted Delaunay (first: {{{subset}}})",
                diag.hidden_level_vertices
            ))));
        }
        // Both triangulators mark every site outside the tetrahedra
        // hidden. An empty triangulation therefore returned above.

        // First-generation cells by facet (three level sites), for the
        // cospherical-neighbour test; only below level k.
        let mut by_facet: HashMap<[u32; 3], u32> = HashMap::new();
        for tet in &rt.tets {
            // EO'20 Lemma 3: first generation iff the four j-subsets meet in
            // j - 1 points; Lemma 2 then gives A_in and A_on.
            let mut inter: Vec<i32> = verts[tet[0] as usize].to_vec();
            for t in 1..4 {
                if inter.is_empty() {
                    break;
                }
                inter = intersect(&inter, verts[tet[t] as usize]);
            }
            if inter.len() != j - 1 {
                continue;
            }
            let mut uni: Vec<i32> = verts[tet[0] as usize].to_vec();
            for t in 1..4 {
                uni = union(&uni, verts[tet[t] as usize]);
            }
            let on = difference(&uni, &inter);
            // Four distinct j-sets, each extending the same (j-1)-set
            // by one distinct point.
            let on: [i32; 4] = on.try_into().expect("four first-generation sites");

            // Exact degeneracy (k >= 2; at k = 1 the mosaic is one
            // triangulation). The first reason is kept and the sweep goes
            // on, so a later redundant site still reports as before.
            if k >= 2 && degenerate.is_none() {
                degenerate = not_a_rhomboid(pts, &inter, &on);
                if degenerate.is_none() && j < k {
                    degenerate =
                        cospherical_neighbours(pts, &verts, &inter, &on, tet, &mut by_facet)
                            .map(|why| format!("the order-{j} cell {why}"));
                }
            }

            // Keep the rhomboid if its depth-k slice is non-empty.
            if j - 1 < k && j + 3 >= k {
                tops.push(TopRhomboid {
                    inside: inter.clone(),
                    on,
                });
            }
            // The generation-2 and -3 slices feed later levels (EO'20
            // Theorem 5).
            for g in 2..=3usize {
                let target = j + g - 1;
                if target > k {
                    continue;
                }
                for mask in 1..16u32 {
                    if mask.count_ones() as usize != g {
                        continue;
                    }
                    let mut q = inter.clone();
                    for b in 0..4 {
                        if (mask >> b) & 1 == 1 {
                            insert_sorted(&mut q, on[b]);
                        }
                    }
                    level_sets[target].extend_from_slice(&q);
                }
            }
        }
    }
    diag.num_top_rhomboids = tops.len();
    Ok(Ok(Sweep { tops, degenerate }))
}

fn list(v: &[i32]) -> String {
    memory_phase::capacity_collect!(v.iter().map(|a| a.to_string())).join(",")
}

/// `exact::orient3d` behind Shewchuk's static filter (the triangulation's
/// `predicates::orient3d` filter, whose exact stage is not scaled and would
/// overflow on the large coordinates `exact::orient3d` takes).
fn orient3d_filtered(p: [&[f64; 3]; 4]) -> i32 {
    const U: f64 = f64::EPSILON / 2.0;
    const O3D_ERRBOUND: f64 = (7.0 + 56.0 * U) * U;
    let a = [0, 1, 2].map(|d| p[1][d] - p[0][d]);
    let b = [0, 1, 2].map(|d| p[2][d] - p[0][d]);
    let c = [0, 1, 2].map(|d| p[3][d] - p[0][d]);
    let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - b[0] * (a[1] * c[2] - a[2] * c[1])
        + c[0] * (a[1] * b[2] - a[2] * b[1]);
    let perm = a[0].abs() * ((b[1] * c[2]).abs() + (b[2] * c[1]).abs())
        + b[0].abs() * ((a[1] * c[2]).abs() + (a[2] * c[1]).abs())
        + c[0].abs() * ((a[1] * b[2]).abs() + (a[2] * b[1]).abs());
    let bound = O3D_ERRBOUND * perm;
    if perm > 1e-200 && perm.is_finite() && (det > bound || -det > bound) {
        return if det > 0.0 { 1 } else { -1 };
    }
    orient3d(p)
}

/// The side of point `x` of the sphere through the four points `on`
/// (negative inside, 0 on it, positive outside), exact. `side4_3d` is
/// `sign(Delta4) sign(r)`, which does not depend on the order of the four.
fn sphere_side(pts: &[f64], on: &[i32; 4], x: i32) -> i32 {
    let p = |i: i32| point(pts, i as usize);
    let q = [p(on[0]), p(on[1]), p(on[2]), p(on[3])];
    insphere::side4([&q[0], &q[1], &q[2], &q[3]], &p(x), &mut None)
}

/// `None` if the first-generation cell with these `A_in` and `A_on` is the
/// rhomboid EO'20 Lemma 2 reads it as: the four points of `A_on` span a
/// sphere and every point of `A_in` lies strictly inside it (exact signs),
/// which holds in general position; otherwise the reason.
///
/// On exactly degenerate input a level's triangulation splits a
/// non-simplicial cell by its own symbolic perturbation, which the other
/// levels do not share. A first-generation tetrahedron of such a split need
/// not be a rhomboid (a point it reads as inside lies on the sphere, or its
/// `A_on` is flat), and its slices overlap the slices of the lower levels'
/// rhomboids or are flat (`tests/kfold_exact_reference.rs`).
fn not_a_rhomboid(pts: &[f64], inside: &[i32], on: &[i32; 4]) -> Option<String> {
    let j = inside.len() + 1;
    let p = |i: i32| point(pts, i as usize);
    if orient3d_filtered([&p(on[0]), &p(on[1]), &p(on[2]), &p(on[3])]) == 0 {
        return Some(format!(
            "the order-{j} cell {{{}}} + {{{}}} is flat: points {{{}}} are exactly coplanar",
            list(inside),
            list(on),
            list(on)
        ));
    }
    for &a in inside {
        let side = sphere_side(pts, on, a);
        if side >= 0 {
            return Some(format!(
                "the order-{j} cell {{{}}} + {{{}}} is no rhomboid: point {a} lies {} the sphere through points {{{}}}",
                list(inside),
                list(on),
                if side == 0 { "exactly on" } else { "outside" },
                list(on)
            ));
        }
    }
    None
}

/// `None` unless this first-generation cell shares a facet with an earlier
/// one of the same level whose fourth point lies exactly on this cell's
/// sphere; then the reason. Such a pair is the split of an exactly
/// cospherical cell (five or more points on one sphere with `|A_in|` points
/// inside) by this level's perturbation. Below level k that split feeds the
/// next levels, which split the same sphere's later slices by their own
/// perturbations: the slices then leave holes in `Del_k` (five cospherical
/// points at k = 2 covered four fifths of their order-2 cell). At level k
/// the split is used once and is consistent, so the test runs below k only.
fn cospherical_neighbours(
    pts: &[f64],
    verts: &[&[i32]],
    inside: &[i32],
    on: &[i32; 4],
    tet: &[u32; 4],
    by_facet: &mut HashMap<[u32; 3], u32>,
) -> Option<String> {
    for drop in 0..4 {
        let mut key = [0u32; 3];
        let mut w = 0;
        for (s, &v) in tet.iter().enumerate() {
            if s != drop {
                key[w] = v;
                w += 1;
            }
        }
        key.sort_unstable();
        match by_facet.get(&key) {
            // Two first-generation cells sharing three sites share A_in
            // (the sites' intersection): the other's fourth site is A_in
            // plus one point.
            Some(&other) => {
                let x = difference(verts[other as usize], inside);
                if x.len() == 1 && sphere_side(pts, on, x[0]) == 0 {
                    return Some(format!(
                        "{{{}}} + {{{}}} and its neighbour are exactly cospherical: point {} lies on \
                         the sphere through points {{{}}}",
                        list(inside),
                        list(on),
                        x[0],
                        list(on)
                    ));
                }
            }
            None => {
                by_facet.insert(key, tet[drop]);
            }
        }
    }
    None
}

/// Every quadruple whose circumsphere holds at most k - 1 points (and at
/// least k - 4) is a 4-rhomboid with `A_in` = the points strictly inside.
///
/// `checked = false`: in-sphere signs with Simulation of Simplicity
/// (Geogram's convention, the index as priority), the oracle of the level
/// sweep; never `None`. `checked = true`: exact signs without perturbation,
/// `None` at the first exact zero (five exactly cospherical points: the
/// mosaic is not unique).
pub(super) fn top_rhomboids_brute_force(
    pts: &[f64],
    n: usize,
    k: usize,
    checked: bool,
) -> Option<Vec<TopRhomboid>> {
    let mut tops = Vec::new();
    let p = |i: i32| point(pts, i as usize);
    let n = n as i32;
    let mut inside: Vec<i32> = Vec::new();
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                for d in c + 1..n {
                    let mut q = [a, b, c, d];
                    let o = orient3d([&p(q[0]), &p(q[1]), &p(q[2]), &p(q[3])]);
                    if o == 0 {
                        continue; // coplanar: no circumsphere
                    }
                    if o < 0 {
                        q.swap(0, 1);
                    }
                    let pq = [p(q[0]), p(q[1]), p(q[2]), p(q[3])];
                    let mut exact_stage = None;
                    inside.clear();
                    for x in 0..n {
                        if x == a || x == b || x == c || x == d {
                            continue;
                        }
                        let px = p(x);
                        let five = [&pq[0], &pq[1], &pq[2], &pq[3], &px];
                        let is_inside = if checked {
                            let side = insphere::side4(
                                [&pq[0], &pq[1], &pq[2], &pq[3]],
                                &px,
                                &mut exact_stage,
                            );
                            if side == 0 {
                                return None;
                            }
                            side < 0
                        } else {
                            let idx =
                                [q[0] as u32, q[1] as u32, q[2] as u32, q[3] as u32, x as u32];
                            in_sphere_3d_sos(five, idx) > 0
                        };
                        if is_inside {
                            inside.push(x);
                            if inside.len() > k - 1 {
                                break;
                            }
                        }
                    }
                    let m = inside.len();
                    if m > k - 1 || m + 4 < k {
                        continue;
                    }
                    tops.push(TopRhomboid {
                        inside: inside.clone(),
                        on: [a, b, c, d],
                    });
                }
            }
        }
    }
    Some(tops)
}

#[test]
fn sweep_contracts() {
    let p = [
        0., 0., 0., 1., 0., 0., 0., 1., 0., 1., 1., 0., 0., 0., 1., 2., 2., 2., 0.5, 0.5, 0.5,
    ];
    assert!(
        matches!(top_rhomboids_by_levels(&p[..9],3,1,&mut Diagnostics::default()),Err(Error::InvalidInput(m)) if m.contains("only 3 vertices"))
    );
    assert!(not_a_rhomboid(&p, &[], &[0, 1, 2, 3])
        .unwrap()
        .contains("exactly coplanar"));
    let on = [0, 1, 2, 4];
    assert_eq!(not_a_rhomboid(&p,&[3],&on).unwrap(),"the order-2 cell {3} + {0,1,2,4} is no rhomboid: point 3 lies exactly on the sphere through points {0,1,2,4}");
    // The four edge midpoints of a square have affine rank two.
    assert_eq!(
        triangulate_level(&p, &[&[0, 1], &[0, 2], &[1, 3], &[2, 3]], 2),
        Err(Error::InvalidInput(
            "order_k_delaunay_mosaic_3d: exact level sites have affine rank below 3".into()
        ))
    );
    let mut nonfinite = p;
    nonfinite[0] = f64::INFINITY;
    assert_eq!(
        top_rhomboids_by_levels(&nonfinite, 7, 2, &mut Diagnostics::default()).err(),
        Some(Error::InvalidInput(
            "regular_triangulation_3d: coordinates and weights must be finite".into()
        ))
    );
    assert!(not_a_rhomboid(&p, &[5], &on).unwrap().contains("outside"));
    assert!(not_a_rhomboid(&p, &[6], &on).is_none());
}
