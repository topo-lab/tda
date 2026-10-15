//! The two ways to find the 4-rhomboids: the level sweep (EO'20 Algorithm 1)
//! and the exhaustive enumeration with exact in-sphere signs.

use super::insphere;
use super::table::{difference, insert_sorted, intersect, sort_unique, union};
use super::Diagnostics;
use crate::triangulation::exact::in_sphere_3d_sos;
use crate::triangulation::predicates::orient3d;
use crate::triangulation::{regular_triangulation_3d, Options3};
use crate::Error;

/// A 4-rhomboid: `A_in` ascending and `A_on` ascending.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct TopRhomboid {
    pub(super) inside: Vec<i32>,
    pub(super) on: [i32; 4],
}

/// The level sweep stopped because its lifted triangulation reported a site
/// redundant; the text summarizes the sites.
pub(super) struct HiddenSite(pub(super) String);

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
) -> Result<Result<Vec<TopRhomboid>, HiddenSite>, Error> {
    let mut tops = Vec::new();
    // level_sets[j]: the j-subsets of level j, a flat table of stride j.
    let mut level_sets: Vec<Vec<i32>> = vec![Vec::new(); k + 1];
    level_sets[1] = (0..n as i32).collect();

    let mut lifted: Vec<f64> = Vec::new();
    for j in 1..=k {
        let mut flat = core::mem::take(&mut level_sets[j]);
        sort_unique(&mut flat, j);
        let count = flat.len() / j;
        if count < 4 {
            return Err(Error::InvalidInput(format!(
                "kfold_cover_complex_3d: the order-{j} Delaunay mosaic has only {count} vertices; k is \
                 too large for this point set"
            )));
        }
        let verts: Vec<&[i32]> = flat.chunks_exact(j).collect();

        // loc(v) and wt(v), EO'20 Algorithm 1 lines 18-22.
        lifted.clear();
        lifted.resize(4 * count, 0.0);
        for (i, v) in verts.iter().enumerate() {
            let mut centre = [0.0f64; 3];
            let mut sum_sq = 0.0f64;
            for &a in v.iter() {
                let a = a as usize;
                for d in 0..3 {
                    centre[d] += pts[3 * a + d];
                }
                for d in 0..3 {
                    let c = pts[3 * a + d];
                    sum_sq += c * c;
                }
            }
            for d in 0..3 {
                centre[d] /= j as f64;
            }
            sum_sq /= j as f64;
            let mut loc_sq = 0.0f64;
            for d in 0..3 {
                loc_sq += centre[d] * centre[d];
            }
            lifted[4 * i] = centre[0];
            lifted[4 * i + 1] = centre[1];
            lifted[4 * i + 2] = centre[2];
            lifted[4 * i + 3] = loc_sq - sum_sq;
        }

        let rt = regular_triangulation_3d(
            &lifted,
            Options3 {
                require_non_negative_weights: false,
                deterministic_order: true,
            },
        )?;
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
            let subset = verts[first_hidden]
                .iter()
                .map(|a| a.to_string())
                .collect::<Vec<_>>()
                .join(",");
            return Ok(Err(HiddenSite(format!(
                "{} of {count} order-{j} sites are redundant in the lifted weighted Delaunay (first: {{{subset}}})",
                diag.hidden_level_vertices
            ))));
        }
        if rt.tets.is_empty() {
            return Err(Error::InvalidInput(format!(
                "kfold_cover_complex_3d: the order-{j} mosaic produced no cells (degenerate input?)"
            )));
        }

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
            if on.len() != 4 {
                continue; // cannot happen for distinct vertices
            }
            let on = [on[0], on[1], on[2], on[3]];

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
    Ok(Ok(tops))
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
                    let o = orient3d(&p(q[0]), &p(q[1]), &p(q[2]), &p(q[3]));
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
