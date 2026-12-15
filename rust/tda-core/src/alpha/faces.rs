//! The simplices of a triangulation: every face of every cell, each dimension
//! as one lexicographically sorted array with its facet table. Integer-only;
//! the result is unique.

use super::{order::too_many, Filtration};
use crate::Error;

/// The triangulation stage: the affine rank, and the cells at that rank.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cells {
    /// Affine rank of the input, 0 to 3.
    pub rank: u32,
    /// Rank 0 (coincident input): the surviving point.
    pub best: u32,
    /// Rank >= 1: `rank + 1` point indices per cell, as the triangulation
    /// returned them.
    pub cells: Vec<u32>,
    /// Per input point: in no cell.
    pub hidden: Vec<bool>,
}

/// A row being sorted: its first column is the bucket it sits in; columns 1
/// to 3 are packed into `hi` (columns 1 and 2) and `lo` (column 3), so that
/// `(hi, lo)` order is lexicographic order of the rest of the row.
#[derive(Clone, Copy, Default)]
struct SortRow {
    hi: u64,
    lo: u32,
    tag: u32,
}

/// Sorts `count` rows of `width` ascending ids in `[0, n)` lexicographically
/// and merges duplicates. `row(r, out)` writes row `r`. The distinct rows go
/// to `unique` in order; `index_of[r]` is the position of row `r` among
/// them. Bucketed by first column (a counting pass), then each bucket sorted
/// on the packed rest.
fn sort_unique_rows(
    count: usize,
    width: usize,
    reserve_rows: usize,
    n: usize,
    row: impl Fn(usize, &mut [u32; 4]),
    unique: &mut Vec<u32>,
    index_of: &mut Vec<u32>,
) {
    let mut start = memory_phase::capacity_repeat!(0u32, n + 1, (n) as u64 + 1u64);
    let mut v = [0u32; 4];
    for r in 0..count {
        row(r, &mut v);
        start[v[0] as usize + 1] += 1;
    }
    for a in 0..n {
        start[a + 1] += start[a];
    }
    let mut rows = memory_phase::capacity_repeat!(SortRow::default(), count, (count) as u64);
    {
        let mut at: Vec<u32> = start[..n].to_vec();
        for r in 0..count {
            row(r, &mut v);
            let mut s = SortRow {
                hi: 0,
                lo: 0,
                tag: r as u32,
            };
            if width >= 2 {
                s.hi = u64::from(v[1]) << 32;
            }
            if width >= 3 {
                s.hi |= u64::from(v[2]);
            }
            if width >= 4 {
                s.lo = v[3];
            }
            let slot = &mut at[v[0] as usize];
            rows[*slot as usize] = s;
            *slot += 1;
        }
    }
    index_of.clear();
    memory_phase::capacity_resize!(index_of, count, (count) as u64, 0);
    unique.clear();
    memory_phase::capacity_reserve!(
        unique,
        reserve_rows * width,
        (reserve_rows) as u64 * (width) as u64,
        reserve
    );
    let mut distinct = 0u32;
    for a in 0..n {
        let bucket = &mut rows[start[a] as usize..start[a + 1] as usize];
        if bucket.len() > 1 {
            bucket.sort_unstable_by_key(|x| (x.hi, x.lo));
        }
        for k in 0..bucket.len() {
            let it = bucket[k];
            if k == 0 || it.hi != bucket[k - 1].hi || it.lo != bucket[k - 1].lo {
                unique.push(a as u32);
                if width >= 2 {
                    unique.push((it.hi >> 32) as u32);
                }
                if width >= 3 {
                    unique.push(it.hi as u32);
                }
                if width >= 4 {
                    unique.push(it.lo);
                }
                distinct += 1;
            }
            index_of[it.tag as usize] = distinct - 1;
        }
    }
}

/// Emit edges in (lower vertex, upper vertex) order. For triangle (a,b,c),
/// two edges start at a. Those triangles are already contiguous. Bucket just
/// the third edge by b, then sort each lower vertex's distinct neighbours.
fn triangle_edges(
    triangles: &[u32],
    n: usize,
    tetrahedra: usize,
    limit: usize,
    edges: &mut Vec<u32>,
    facets: &mut Vec<u32>,
) -> Result<(), Error> {
    let count = triangles.len() / 3;
    // Each triangle is either an input cell or one of the checked tetrahedron faces.
    debug_assert!(count < limit);
    let mut starts = memory_phase::capacity_repeat!(0u32, n + 1, n as u64 + 1);
    for t in triangles.chunks_exact(3) {
        starts[t[1] as usize] += 1;
    }
    let mut end = 0;
    for slot in &mut starts {
        end += *slot;
        *slot = end;
    }
    let mut by_middle = memory_phase::capacity_repeat!(0u32, count, count as u64);
    for (i, t) in triangles.chunks_exact(3).enumerate() {
        let start = &mut starts[t[1] as usize];
        *start -= 1;
        by_middle[*start as usize] = i as u32;
    }

    edges.clear();
    // Euler's formula for a triangulated ball gives E = V + F - T - 1.
    let estimate = (n + count).saturating_sub(tetrahedra).min(triangles.len());
    memory_phase::capacity_reserve!(edges, 2 * estimate, 2 * estimate as u64, reserve);
    memory_phase::capacity_resize!(facets, triangles.len(), triangles.len() as u64, 0);
    let mut index = memory_phase::capacity_repeat!(u32::MAX, n, n as u64);
    let mut neighbors = Vec::new();
    let mut first = 0;
    for v in 0..n {
        let begin = first;
        while first < triangles.len() && triangles[first] == v as u32 {
            first += 3;
        }
        let direct = &triangles[begin..first];
        let indirect = &by_middle[starts[v] as usize..starts[v + 1] as usize];
        let mut visit = |w: u32| {
            if index[w as usize] == u32::MAX {
                neighbors.push(w);
                index[w as usize] = 0;
            }
        };
        for t in direct.chunks_exact(3) {
            visit(t[1]);
            visit(t[2]);
        }
        for &i in indirect {
            visit(triangles[3 * i as usize + 2]);
        }
        if edges.len() / 2 + neighbors.len() >= limit {
            return Err(too_many());
        }
        neighbors.sort_unstable();
        for &w in &neighbors {
            index[w as usize] = (edges.len() / 2) as u32;
            edges.extend_from_slice(&[v as u32, w]);
        }
        for (t, f) in direct
            .chunks_exact(3)
            .zip(facets[begin..first].chunks_exact_mut(3))
        {
            f[1] = index[t[2] as usize];
            f[2] = index[t[1] as usize];
        }
        for &i in indirect {
            let j = 3 * i as usize;
            facets[j] = index[triangles[j + 2] as usize];
        }
        for w in neighbors.drain(..) {
            index[w as usize] = u32::MAX;
        }
    }
    Ok(())
}

/// The simplices of a triangulation of rank >= 1 on points `0..n`, without
/// values: every face of every cell, each dimension as one sorted array with
/// its facet table, and as vertices every non-hidden point and every edge
/// endpoint. Sets `f.dimension` and every `f.simplices[d]` and
/// `f.facets[d]`; leaves the values alone.
///
/// Consumes `tri.cells` (sorted in place, then dropped), so the cells are
/// not copied.
pub fn faces_from_cells(n: usize, tri: &mut Cells, f: &mut Filtration) -> Result<(), Error> {
    checked_faces(n, tri, f, u32::MAX as usize)
}

// The index value reserved for an absent face is an exclusive bound.
fn checked_faces(n: usize, tri: &mut Cells, f: &mut Filtration, limit: usize) -> Result<(), Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let top = tri.rank as usize;
    f.dimension = tri.rank as i32;

    // Top dimension: each cell's vertices ascending, cells in order.
    {
        let m = top + 1;
        let mut cells = core::mem::take(&mut tri.cells);
        let count = cells.len() / m;
        if count.max(n) >= limit {
            return Err(too_many());
        }
        for i in 0..count {
            cells[i * m..i * m + m].sort_unstable();
        }
        let mut unused = Vec::new();
        sort_unique_rows(
            count,
            m,
            count,
            n,
            |r, out| out[..m].copy_from_slice(&cells[r * m..r * m + m]),
            &mut f.simplices[top],
            &mut unused,
        );
    }

    // Facets, dimension by dimension, down to the edges.
    if top >= 3 {
        let d = 3;
        let m = d + 1;
        let (lower, upper) = f.simplices.split_at_mut(d);
        let upper = &upper[0];
        if upper.len() >= limit {
            return Err(too_many());
        }
        sort_unique_rows(
            upper.len(),
            d,
            // For a tetrahedral ball, F = 2T + V_boundary - 2.
            // This is a reservation hint; other inputs can grow the vector.
            upper.len().min(upper.len() / 2 + n),
            n,
            |r, out| {
                let (i, skip) = (r / m, r % m);
                let mut at = 0;
                for j in 0..m {
                    if j != skip {
                        out[at] = upper[i * m + j];
                        at += 1;
                    }
                }
            },
            &mut lower[d - 1],
            &mut f.facets[d],
        );
    }

    if top >= 2 {
        let tetrahedra = f.simplices[3].len() / 4;
        let (lower, upper) = f.simplices.split_at_mut(2);
        triangle_edges(
            &upper[0],
            n,
            tetrahedra,
            limit,
            &mut lower[1],
            &mut f.facets[2],
        )?;
    }

    // Vertices: every non-hidden point and every edge endpoint.
    let mut present: Vec<bool> = memory_phase::capacity_collect!(tri.hidden.iter().map(|&h| !h));
    memory_phase::capacity_resize!(present, n, (n) as u64, false);
    let (vertices, upper) = f.simplices.split_at_mut(1);
    let (vertices, edges) = (&mut vertices[0], &upper[0]);
    for &v in edges.iter() {
        present[v as usize] = true;
    }
    let mut vertex_index = memory_phase::capacity_repeat!(0u32, n, (n) as u64);
    vertices.clear();
    memory_phase::capacity_reserve!(vertices, n, (n) as u64, reserve);
    for v in 0..n {
        if !present[v] {
            continue;
        }
        vertex_index[v] = vertices.len() as u32;
        vertices.push(v as u32);
    }
    let facets = &mut f.facets[1];
    facets.clear();
    memory_phase::capacity_resize!(facets, edges.len(), (edges.len()) as u64, 0);
    for e in 0..edges.len() / 2 {
        facets[2 * e] = vertex_index[edges[2 * e + 1] as usize]; // omits the 1st
        facets[2 * e + 1] = vertex_index[edges[2 * e] as usize]; // omits the 2nd
    }
    Ok(())
}

#[test]
fn single_vertex_rows_group_by_id_alone() {
    let mut rows = vec![];
    let mut ranks = vec![];
    let ids = [4, 2, 4, 1, 1];
    sort_unique_rows(
        ids.len(),
        1,
        1,
        5,
        |i, row| row[0] = ids[i],
        &mut rows,
        &mut ranks,
    );
    assert_eq!(rows, [1, 2, 4]);
    assert_eq!(ranks, [2, 1, 2, 0, 0]);
}

#[test]
fn reserved_face_index_checks_both_expansion_steps() {
    // Two tetrahedra share a face, generating eight candidate triangles,
    // seven distinct triangles and nine distinct edges on five vertices.
    let cells = Cells {
        rank: 3,
        cells: vec![0, 1, 2, 3, 0, 1, 2, 4],
        ..Cells::default()
    };
    for limit in [8, 9] {
        let mut f = Filtration::default();
        assert_eq!(
            checked_faces(5, &mut cells.clone(), &mut f, limit),
            Err(too_many())
        );
        assert_eq!(f.count(2), if limit == 8 { 0 } else { 7 });
    }
    let mut f = Filtration::default();
    checked_faces(5, &mut cells.clone(), &mut f, 10).unwrap();
    assert_eq!([f.count(1), f.count(2), f.count(3)], [9, 7, 2]);
}
