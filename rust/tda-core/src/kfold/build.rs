//! From the 4-rhomboids to the filtered complex: the rhomboid face poset,
//! the interval sweep that assigns radii, the monotonicity repair and the
//! emission of the mosaic cells (octahedra split).

use super::sides::{
    circumcentre_side_magnitude, circumcentre_side_value, dot_diff_sign, SIGN_GUARD,
};
use super::sweep::TopRhomboid;
use super::table::{insert_sorted, sort_unique, Index};
use super::{scalbn, Diagnostics, OrderKDelaunayMosaic, Ties};
use crate::geometry::power_sphere::{
    squared_radius_scaled, WeightedPoint, NORMAL_SAFE_HI, NORMAL_SAFE_LO,
};
use crate::geometry::{cpp_max, cpp_min};
use crate::triangulation::exact;

/// See "Degeneracy", point 3, in the module documentation.
const RADIUS_BOUND_FACTOR: f64 = 4.0;

fn point(pts: &[f64], i: i32) -> [f64; 3] {
    let i = i as usize;
    [pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]]
}

/// The rhomboid tables: `keys[m]` holds the rhomboids with `|A_on| = m`, as
/// records of `k + m` entries (`A_in` padded with -1 to k slots, then
/// `A_on`).
struct Tables {
    k: usize,
    keys: [Vec<i32>; 5],
    /// Hash indexes of the finished tables (built after the face poset).
    index: Vec<Index>,
}

impl Tables {
    fn stride(&self, m: usize) -> usize {
        self.k + m
    }

    fn count(&self, m: usize) -> usize {
        self.keys[m].len() / self.stride(m)
    }

    /// Record `i` of `keys[m]`: (`A_in`, `A_on`).
    fn record(&self, m: usize, i: usize) -> (&[i32], &[i32]) {
        let s = self.stride(m);
        let rec = &self.keys[m][i * s..(i + 1) * s];
        let in_size = rec[..self.k].iter().take_while(|&&x| x >= 0).count();
        (&rec[..in_size], &rec[self.k..])
    }

    /// The rhomboid is kept iff its depth-k slice is non-empty and matters
    /// for `Del_k`: `|A_in| <= k - 1` and `|A_in| + m >= k` for m >= 1,
    /// `|A_in| = k` for m = 0 (the mosaic vertices).
    fn keep(&self, in_size: usize, m: usize) -> bool {
        if m == 0 {
            return in_size == self.k;
        }
        in_size < self.k && in_size + m >= self.k
    }

    fn write_key(&self, out: &mut Vec<i32>, inside: &[i32], on: &[i32]) {
        for i in 0..self.k {
            out.push(if i < inside.len() { inside[i] } else { -1 });
        }
        out.extend_from_slice(on);
    }

    fn find(&self, m: usize, key: &[i32]) -> Option<usize> {
        self.index[m].find(&self.keys[m], self.stride(m), key)
    }
}

/// The shared builder of both discovery paths.
#[allow(clippy::too_many_arguments)]
pub(super) fn from_top_rhomboids(
    pts: &[f64],
    coords: &[f64],
    n: usize,
    k: usize,
    tops: &[TopRhomboid],
    max_squared_radius: f64,
    max_simplex_dim: i32,
    mut diag: Diagnostics,
    ties: Ties,
    value_exp: i32,
) -> OrderKDelaunayMosaic {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    // Scale-aware bound on squared radii.
    let mut lo = [pts[0], pts[1], pts[2]];
    let mut hi = lo;
    for i in 1..n {
        for d in 0..3 {
            lo[d] = cpp_min(lo[d], pts[3 * i + d]);
            hi[d] = cpp_max(hi[d], pts[3 * i + d]);
        }
    }
    let mut diameter_sq = 0.0f64;
    for d in 0..3 {
        diameter_sq += (hi[d] - lo[d]) * (hi[d] - lo[d]);
    }
    let radius_bound = if diameter_sq > 0.0 {
        RADIUS_BOUND_FACTOR * diameter_sq
    } else {
        f64::INFINITY
    };
    // `pts` are the centred input times 2^(-value_exp / 2) (`prepare_points`):
    // every squared radius below is in those units and leaves this function
    // times 2^value_exp, rounded once.
    diag.squared_radius_reference = scalbn(radius_bound, value_exp);
    diag.k = k;
    diag.num_points = n;

    // --- rhomboid tables, one per |A_on| ----------------------------------
    let mut t = Tables {
        k,
        keys: Default::default(),
        index: Vec::new(),
    };
    let mut keys4 = Vec::new();
    for rho in tops {
        if !t.keep(rho.inside.len(), 4) {
            continue;
        }
        t.write_key(&mut keys4, &rho.inside, &rho.on);
    }
    sort_unique(&mut keys4, t.stride(4));
    t.keys[4] = keys4;

    // Facets of a rhomboid: one point of A_on moves out of the sphere (A_in
    // unchanged) or inside it (A_in grows).
    let mut scratch_on: Vec<i32> = memory_phase::capacity_vec!(4, 4u64);
    let mut scratch_in: Vec<i32> = memory_phase::capacity_vec!(k + 1, (k) as u64 + 1u64);
    for m in (0..=3).rev() {
        let mut facets = Vec::new();
        for i in 0..t.count(m + 1) {
            let (inside, on) = t.record(m + 1, i);
            for drop in 0..=m {
                scratch_on.clear();
                for (s, &x) in on.iter().enumerate() {
                    if s != drop {
                        scratch_on.push(x);
                    }
                }
                if t.keep(inside.len(), m) {
                    t.write_key(&mut facets, inside, &scratch_on);
                }
                if t.keep(inside.len() + 1, m) && inside.len() < k {
                    scratch_in.clear();
                    scratch_in.extend_from_slice(inside);
                    insert_sorted(&mut scratch_in, on[drop]);
                    t.write_key(&mut facets, &scratch_in, &scratch_on);
                }
            }
        }
        sort_unique(&mut facets, t.stride(m));
        t.keys[m] = facets;
    }
    t.index = memory_phase::capacity_collect!((0..=4).map(|m| Index::new(&t.keys[m], t.stride(m))));

    // --- interval sweep, decreasing dimension -----------------------------
    let mut value: [Vec<f64>; 5] = Default::default();
    for m in 0..=4 {
        value[m] = memory_phase::capacity_repeat!(f64::NAN, t.count(m), (t.count(m)) as u64);
    }
    let mut member_in: Vec<i32> = memory_phase::capacity_vec!(k + 4, (k) as u64 + 4u64);
    let mut member_on: Vec<i32> = memory_phase::capacity_vec!(4, 4u64);
    let mut member_key: Vec<i32> = memory_phase::capacity_vec!(k + 4, (k) as u64 + 4u64);
    for m in (1..=4).rev() {
        for i in 0..t.count(m) {
            if !value[m][i].is_nan() {
                continue; // already inside an interval
            }
            let (inside, on) = t.record(m, i);

            let Some((mut r2, wps)) = interval_maximum_radius(coords, inside, on, value_exp) else {
                diag.incomplete_rhomboid_intervals += 1;
                continue;
            };
            // The emitted value is r2 2^value_exp. Where that leaves
            // [2^-1021, 2^1023), the scaling could round a second time (a
            // subnormal, or an overflow the exact value does not reach): the
            // value is then rounded once in the input's units (the nearest
            // double there) and brought to these units, exactly.
            if r2 != 0.0
                && r2 != f64::INFINITY
                && !(NORMAL_SAFE_LO..NORMAL_SAFE_HI).contains(&scalbn(r2, value_exp))
            {
                let r2_input = cpp_max(squared_radius_scaled(&wps[..m], 0), 0.0);
                r2 = if r2_input == f64::INFINITY {
                    // Keep comparisons in scaled units finite; diagnostics
                    // count overflow after conversion to input units.
                    2.0 * scalbn(f64::MAX, -value_exp)
                } else {
                    scalbn(r2_input, -value_exp)
                };
                debug_assert_eq!(scalbn(r2, value_exp).to_bits(), r2_input.to_bits());
            }
            value[m][i] = r2;

            // A_I: the points of A_on that carry an inclusion constraint.
            let mut a_i_mask = 0u32;
            if m <= 2 {
                a_i_mask = (1 << m) - 1;
            } else if m == 3 {
                for s in 0..3 {
                    let pa = point(pts, on[s]);
                    let pb = point(pts, on[(s + 1) % 3]);
                    let pc = point(pts, on[(s + 2) % 3]);
                    let sign = dot_diff_sign(&pa, &pb, &pc);
                    if sign > 0 || (sign == 0 && ties.three) {
                        a_i_mask |= 1 << s;
                    }
                }
            } else {
                for s in 0..4 {
                    let mut q = [[0.0f64; 3]; 4];
                    q[0] = point(pts, on[s]);
                    let mut w = 1;
                    for r in 0..4 {
                        if r != s {
                            q[w] = point(pts, on[r]);
                            w += 1;
                        }
                    }
                    let refs = [&q[0], &q[1], &q[2], &q[3]];
                    let (v, _) = circumcentre_side_value(refs);
                    let sc = circumcentre_side_magnitude(refs);
                    let inside_side = if v.abs() > SIGN_GUARD * sc {
                        v > 0.0
                    } else {
                        diag.exact_sign_fallbacks += 1;
                        let sign = exact::circumcentre_side_sign(&q[0], &q[1], &q[2], &q[3]);
                        sign > 0 || (sign == 0 && ties.four)
                    };
                    if inside_side {
                        a_i_mask |= 1 << s;
                    }
                }
            }

            // Assign r2 to the interval [A_in + A_I, rho]: its members are
            // (A_in + B, (A_I \ B) + E), B in A_I, E in A_on \ A_I.
            let rest_mask = ((1u32 << m) - 1) & !a_i_mask;
            let mut b_mask = a_i_mask;
            loop {
                let mut e_mask = rest_mask;
                loop {
                    member_in.clear();
                    member_in.extend_from_slice(inside);
                    member_on.clear();
                    for s in 0..m {
                        if (b_mask >> s) & 1 == 1 {
                            insert_sorted(&mut member_in, on[s]);
                        } else if (a_i_mask >> s) & 1 == 1 || (e_mask >> s) & 1 == 1 {
                            member_on.push(on[s]);
                        }
                    }
                    let mm = member_on.len();
                    if t.keep(member_in.len(), mm) && member_in.len() <= k {
                        member_key.clear();
                        t.write_key(&mut member_key, &member_in, &member_on);
                        // This face was generated by the facet loop above. Drop
                        // the outside points first, then move B inside. Depth k
                        // is retained at every step, including the last vertex.
                        let at = t.find(mm, &member_key).expect("kept interval face");
                        if value[mm][at].is_nan() {
                            value[mm][at] = r2;
                        }
                    }
                    if e_mask == 0 {
                        break;
                    }
                    e_mask = (e_mask - 1) & rest_mask;
                }
                if b_mask == 0 {
                    break;
                }
                b_mask = (b_mask - 1) & a_i_mask;
            }
        }
    }

    repair_values(
        &t,
        &mut value,
        &mut diag,
        &mut scratch_in,
        &mut scratch_on,
        &mut member_key,
    );
    emit_mosaic(
        &t,
        &value,
        diag,
        max_squared_radius,
        max_simplex_dim,
        value_exp,
    )
}

fn repair_values(
    t: &Tables,
    value: &mut [Vec<f64>; 5],
    diag: &mut Diagnostics,
    scratch_in: &mut Vec<i32>,
    scratch_on: &mut Vec<i32>,
    member_key: &mut Vec<i32>,
) {
    // Unassigned rhomboids are an anomaly (not in general position): they
    // take the smallest value among their cofaces, the count is reported.
    //
    // Its policy and the m=1 exclusion have independent mathematical unit
    // tests.
    // There is no equivalence claim for all valid degenerate inputs:
    // after the sweep only vertices and `m = 1` rhomboids with a non-empty
    // A_in can be unassigned (every other unassigned rhomboid is processed as
    // a maximum and takes a value). At k = 1 the latter cannot be kept, and a
    // vertex {a} is unassigned only if its one parent (∅, {a}) was taken by
    // an interval with A_I = ∅, i.e. a tetrahedron or triangle with no side
    // sign >= 0: impossible for a triangle (two acute angles) or a non-flat
    // tetrahedron (barycentric coordinates sum to 1), and for a flat
    // cocircular tetrahedron the polynomial is exactly 0, read as inclusion.
    // Not covered: flat tetrahedra with three collinear sites, and k >= 2
    // (where coverage rests on EO'20 Lemma 6, a general-position statement).
    // So this pass stays.
    let missing: usize = value
        .iter()
        .map(|v| v.iter().filter(|x| x.is_nan()).count())
        .sum();
    if missing > 0 {
        diag.incomplete_rhomboid_intervals += missing;
        for m in (1..=4).rev() {
            for i in 0..t.count(m) {
                let v = value[m][i];
                if v.is_nan() {
                    continue;
                }
                let (inside, on) = t.record(m, i);
                for drop in 0..m {
                    scratch_on.clear();
                    for (s, &x) in on.iter().enumerate() {
                        if s != drop {
                            scratch_on.push(x);
                        }
                    }
                    for variant in 0..2 {
                        scratch_in.clear();
                        scratch_in.extend_from_slice(inside);
                        if variant == 1 {
                            insert_sorted(scratch_in, on[drop]);
                        }
                        if !t.keep(scratch_in.len(), m - 1) {
                            continue;
                        }
                        member_key.clear();
                        t.write_key(member_key, scratch_in, scratch_on);
                        let Some(at) = t.find(m - 1, member_key) else {
                            continue;
                        };
                        let target = &mut value[m - 1][at];
                        lower_to_coface(target, v);
                    }
                }
            }
        }
        for vs in value.iter_mut() {
            for v in vs.iter_mut() {
                if v.is_nan() {
                    *v = f64::INFINITY;
                }
            }
        }
    }

    // --- monotonicity repair (ascending, rounding-safe) -------------------
    for m in 1..=4 {
        for i in 0..t.count(m) {
            let (inside, on) = t.record(m, i);
            for drop in 0..m {
                scratch_on.clear();
                for (s, &x) in on.iter().enumerate() {
                    if s != drop {
                        scratch_on.push(x);
                    }
                }
                for variant in 0..2 {
                    scratch_in.clear();
                    scratch_in.extend_from_slice(inside);
                    if variant == 1 {
                        insert_sorted(scratch_in, on[drop]);
                    }
                    if !t.keep(scratch_in.len(), m - 1) {
                        continue;
                    }
                    member_key.clear();
                    t.write_key(member_key, scratch_in, scratch_on);
                    let Some(at) = t.find(m - 1, member_key) else {
                        continue;
                    };
                    value[m][i] = cpp_max(value[m][i], value[m - 1][at]);
                }
            }
        }
    }
}

fn emit_mosaic(
    t: &Tables,
    value: &[Vec<f64>; 5],
    mut diag: Diagnostics,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    value_exp: i32,
) -> OrderKDelaunayMosaic {
    let k = t.k;
    let unscale = |v: f64| scalbn(v, value_exp);
    // --- mosaic vertices --------------------------------------------------
    let num_vertices = t.count(0);
    let mosaic_vertices = t.keys[0].clone();
    diag.num_mosaic_vertices = num_vertices;

    // --- emit the mosaic cells, splitting octahedra -----------------------
    // A simplex of d + 1 vertices is kept as a 128-bit key of its sorted ids
    // (32 bits each, sign bit flipped, the first id most significant), so
    // the keys of one dimension sort in the lexicographic order of the
    // lists.
    let mut emitted: [Vec<(u128, f64)>; 4] = Default::default();
    let max_dim = i64::from(max_simplex_dim);
    let mut emit = |verts: &mut [i32], f: f64| {
        if verts.len() as i64 - 1 > max_dim {
            return;
        }
        let f = unscale(f);
        if !(f <= max_squared_radius) {
            return;
        }
        verts.sort_unstable();
        let key = verts.iter().fold(0u128, |key, &x| {
            (key << 32) | u128::from(x as u32 ^ 0x8000_0000)
        });
        emitted[verts.len() - 1].push((key, f));
    };

    for i in 0..num_vertices {
        if !unscale(value[0][i]).is_finite() {
            diag.cells_with_nonfinite_squared_radius += 1;
        }
        emit(&mut [i as i32], value[0][i]);
    }
    let mut cells = num_vertices;
    diag.mosaic_cells_by_dim[0] = cells;

    let mut cell_ids: Vec<i32> = Vec::new();
    let mut masks: Vec<u32> = Vec::new();
    let mut subset: Vec<i32> = memory_phase::capacity_vec!(k, (k) as u64);
    for m in 2..=4usize {
        for i in 0..t.count(m) {
            let (inside, on) = t.record(m, i);
            let g = k as i64 - inside.len() as i64;
            if g < 1 || g > m as i64 - 1 {
                continue; // a vertex slice, already emitted
            }
            let g = g as u32;
            cells += 1;
            diag.mosaic_cells_by_dim[m - 1] += 1;
            let f = value[m][i];
            if !unscale(f).is_finite() {
                diag.cells_with_nonfinite_squared_radius += 1;
            }
            // Vertices of the generation-g slice: A_in + Q, |Q| = g.
            cell_ids.clear();
            masks.clear();
            let mut complete = true;
            for mask in 0..(1u32 << m) {
                if mask.count_ones() != g {
                    continue;
                }
                subset.clear();
                subset.extend_from_slice(inside);
                for b in 0..m {
                    if (mask >> b) & 1 == 1 {
                        insert_sorted(&mut subset, on[b]);
                    }
                }
                let Some(id) = t.find(0, &subset) else {
                    complete = false;
                    break;
                };
                cell_ids.push(id as i32);
                masks.push(mask);
            }
            if !complete {
                // A vertex of this cell is missing: emitting the others would
                // hand out a lower-dimensional simplex at this cell's radius.
                diag.incomplete_rhomboid_intervals += 1;
                continue;
            }
            if m == 4 && g == 2 {
                // Octahedron: vertices are the 2-subsets of A_on. Split along
                // {0,1}-{2,3}; the equator is {0,2}, {0,3}, {1,3}, {1,2}.
                diag.num_octahedra += 1;
                let id_of = |mask: u32| {
                    masks
                        .iter()
                        .position(|&x| x == mask)
                        .map_or(-1, |t| cell_ids[t])
                };
                let (d0, d1) = (id_of(0b0011), id_of(0b1100));
                let eq = [id_of(0b0101), id_of(0b1001), id_of(0b1010), id_of(0b0110)];
                emit(&mut [d0, d1], f);
                for s in 0..4 {
                    emit(&mut [d0, d1, eq[s]], f);
                    emit(&mut [d0, d1, eq[s], eq[(s + 1) % 4]], f);
                }
            } else {
                emit(&mut cell_ids, f);
            }
        }
    }
    diag.num_mosaic_cells = cells;

    finish(emitted, mosaic_vertices, diag)
}

fn finish(
    mut emitted: [Vec<(u128, f64)>; 4],
    mosaic_vertices: Vec<i32>,
    mut diag: Diagnostics,
) -> OrderKDelaunayMosaic {
    // --- deduplicate (smallest value) and sort ----------------------------
    // By size, then lexicographically; equal vertex lists are duplicates
    // (none occur), kept once at the smaller value.
    let total: usize = emitted.iter().map(Vec::len).sum();
    let mut vertices: Vec<i32> = memory_phase::capacity_vec!(total * 3, (total) as u64 * 3u64);
    let mut offsets: Vec<u32> = memory_phase::capacity_vec!(total + 1, (total) as u64 + 1u64);
    offsets.push(0);
    let mut values: Vec<f64> = memory_phase::capacity_vec!(total, (total) as u64);
    for (d, list) in emitted.iter_mut().enumerate() {
        list.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.partial_cmp(&b.1).unwrap_or(core::cmp::Ordering::Equal))
        });
        let mut last: Option<u128> = None;
        for &(key, f) in list.iter() {
            if last == Some(key) {
                diag.duplicate_simplices += 1;
                let l = values.len() - 1;
                values[l] = cpp_min(values[l], f);
                continue;
            }
            last = Some(key);
            for j in (0..=d).rev() {
                vertices.push(((key >> (32 * j)) as u32 ^ 0x8000_0000) as i32);
            }
            offsets.push(vertices.len() as u32);
            values.push(f);
        }
    }

    OrderKDelaunayMosaic {
        mosaic_vertices,
        vertices,
        offsets,
        values,
        diagnostics: diag,
    }
}

/// A one-point contact cannot maximize an interval with a distinct enclosed
/// point: its enclosing sphere must touch an enclosed point too. Keeping
/// this as a separate operation lets the mathematical boundary be tested
/// even when the exact discovery path never produces an incomplete poset.
pub(super) fn interval_maximum_radius(
    coords: &[f64],
    inside: &[i32],
    on: &[i32],
    value_exp: i32,
) -> Option<(f64, [WeightedPoint; 4])> {
    if on.len() == 1 && !inside.is_empty() {
        return None;
    }
    let mut wps = [WeightedPoint::default(); 4];
    for (w, &a) in wps.iter_mut().zip(on) {
        *w = WeightedPoint {
            p: point(coords, a),
            w: 0.0,
        };
    }
    Some((
        cpp_max(squared_radius_scaled(&wps[..on.len()], -value_exp), 0.0),
        wps,
    ))
}

pub(super) fn lower_to_coface(target: &mut f64, coface: f64) {
    if target.is_nan() || coface < *target {
        *target = coface;
    }
}

#[cfg(test)]
mod mosaic_contracts {
    use super::*;

    #[test]
    fn partial_poset_recovers_smallest_known_coface() {
        // At depth 1 the two contacts {0,1} and {1,2} have squared
        // radii 4 and 1 (positions 0,4,6). The isolated contact {3}
        // has no witness. Omit vertex 2 to exercise incomplete emission.
        let mut t = Tables {
            k: 1,
            keys: Default::default(),
            index: Vec::new(),
        };
        t.keys[0] = vec![0, 1, 3];
        t.keys[1] = vec![-1, 0, -1, 1, -1, 2, -1, 3];
        t.keys[2] = vec![-1, 0, 1, -1, 1, 2];
        t.index = (0..5)
            .map(|m| Index::new(&t.keys[m], t.stride(m)))
            .collect();
        let mut values = [
            vec![f64::NAN; 3],
            vec![f64::NAN; 4],
            vec![4., 1.],
            vec![],
            vec![],
        ];
        let mut diag = Diagnostics::default();
        repair_values(
            &t,
            &mut values,
            &mut diag,
            &mut vec![],
            &mut vec![],
            &mut vec![],
        );
        assert_eq!(diag.incomplete_rhomboid_intervals, 7);
        assert_eq!(values[0], [4., 1., f64::INFINITY]);
        assert_eq!(values[1], [4., 1., 1., f64::INFINITY]);
        assert_eq!(values[2], [4., 1.]);
        let out = emit_mosaic(&t, &values, diag, 4., 1, 0);
        assert_eq!(out.diagnostics.incomplete_rhomboid_intervals, 8);
        assert_eq!(out.diagnostics.cells_with_nonfinite_squared_radius, 1);
        assert_eq!(out.vertices, [0, 1, 0, 1]);
        assert_eq!(out.offsets, [0, 1, 2, 4]);
        assert_eq!(out.values, [4., 1., 4.]);
    }

    #[test]
    fn duplicate_keys_have_one_birth_at_the_earliest_radius() {
        let v = |i: u32| u128::from(i ^ 0x8000_0000);
        let edge = (v(0) << 32) | v(1);
        let out = finish(
            [
                vec![(v(1), 0.), (v(0), 0.)],
                vec![(edge, 4.), (edge, 1.), (edge, 2.)],
                vec![],
                vec![],
            ],
            vec![0, 1],
            Diagnostics::default(),
        );
        assert_eq!(out.diagnostics.duplicate_simplices, 2);
        assert_eq!(out.vertices, [0, 1, 0, 1]);
        assert_eq!(out.offsets, [0, 1, 2, 4]);
        assert_eq!(out.values, [0., 0., 1.]);
    }

    #[test]
    fn zero_diameter_and_no_depth_one_intersection() {
        let top = TopRhomboid {
            inside: vec![0],
            on: [1, 2, 3, 4],
        };
        let out = from_top_rhomboids(
            &[0.; 15],
            &[0.; 15],
            5,
            1,
            &[top],
            f64::INFINITY,
            3,
            Diagnostics::default(),
            Ties::INCLUDE,
            0,
        );
        assert!(out.values.is_empty());
        assert_eq!(out.offsets, [0]);
        assert_eq!(out.diagnostics.squared_radius_reference, f64::INFINITY);
    }
}

#[test]
fn missing_interval_contracts() {
    // A partial order-two mosaic: the sole top cell has a central
    // interior site, but none of the incident depth-one top cells.
    let coords = [
        0., 0., 0., 1., 1., 1., 1., -1., -1., -1., 1., -1., -1., -1., 1.,
    ];
    let top = TopRhomboid {
        inside: vec![0],
        on: [1, 2, 3, 4],
    };
    let c = from_top_rhomboids(
        &coords,
        &coords,
        5,
        2,
        &[top],
        f64::INFINITY,
        3,
        Diagnostics::default(),
        Ties::INCLUDE,
        0,
    );
    assert!(c.diagnostics.incomplete_rhomboid_intervals > 0);
    // The nearest known coface for every missing contact is an edge
    // of the tetrahedron with squared half-length 2.
    assert_eq!(c.values.iter().filter(|&&r| r == 2.).count(), 10);
}
