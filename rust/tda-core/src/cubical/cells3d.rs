//! H1 of a 3D T-construction by persistent cohomology over the cells.
//!
//! **Order.** Every cell is owned by the earliest (lowest rank) voxel that
//! contains it, and takes that voxel's value. Cells are ordered by
//! `(owner rank, dimension, local index in the owner's 3x3x3 closure)`.
//! Faces of a cell are contained in a superset of its voxels, so they have an
//! owner of lower or equal rank, and equal owners put lower dimensions
//! first: this is a filtration refining the values. Keys encode that order:
//! `owner_rank << 8 | dim << 5 | local`.
//!
//! **H0 and clearing.** Visiting voxels by rank and, inside a voxel, its
//! owned vertices then edges, a union-find over vertices finds the edges
//! that merge components: the H0 pairs and the edges cleared from the H1
//! reduction.
//!
//! **Apparent pairs.** If voxel `p` owns edge `e`, every voxel containing
//! `e` is at least as late as `p`, so of the four faces containing `e` the
//! two that are faces of `p` are owned by `p` and come first. The earliest
//! cofacet of `e` is the one of those with the smaller local index; `e` is
//! its latest facet iff `e` has the largest local index among that face's
//! edges owned by `p`. Both tests are local to `p`.
//!
//! **Reduction.** The remaining positive edges are reduced over Z/p in
//! decreasing order with implicit oriented coboundaries (four faces per
//! edge), a pivot map, and each reduced column stored explicitly. Unlike H0
//! and H2, H1 of a volume can depend on the field (a loop winding twice
//! around a solid torus is twice its core: zero over Z/2, not over Z/3).

use super::OUTSIDE;
use crate::field::{Field, Zp, Z2};
use crate::heap::{Entry, MinHeap};
use crate::pivots::PivotMap;
use crate::{memory, Error, Pair};

/// Position `j` in a voxel's 3x3x3 neighbourhood / closure:
/// `j = (oz + 1) * 9 + (oy + 1) * 3 + (ox + 1)`, offsets in {-1, 0, 1}.
#[inline(always)]
fn offs(j: usize) -> [i32; 3] {
    [
        (j % 3) as i32 - 1,
        ((j / 3) % 3) as i32 - 1,
        (j / 9) as i32 - 1,
    ]
}

#[inline(always)]
fn local(o: [i32; 3]) -> usize {
    ((o[2] + 1) * 9 + (o[1] + 1) * 3 + (o[0] + 1)) as usize
}

fn dim_of(j: usize) -> usize {
    offs(j).iter().filter(|&&x| x == 0).count()
}

/// Static tables over the 27 local cells.
struct Tables {
    /// For local cell `o`: mask of neighbourhood positions of the voxels
    /// containing it (the centre bit 13 excluded).
    contain: [u32; 27],
    /// Edge locals, in increasing local index.
    edges: [usize; 12],
    /// Vertex locals, in increasing local index.
    verts: [usize; 8],
    /// For an edge local: its endpoint vertex locals.
    edge_ends: [[usize; 2]; 27],
    /// For an edge local: the two faces of the voxel containing it, the
    /// smaller local first.
    edge_faces: [[usize; 2]; 27],
    /// For a face local: its four edge locals.
    face_edges: [[usize; 4]; 27],
    /// For an edge local: the three other voxels containing it
    /// (neighbourhood positions).
    edge_others: [[usize; 3]; 27],
    /// For an edge local: its four cofaces, each as the two voxels sharing
    /// the face (neighbourhood positions) and the face's local index in each.
    edge_cof: [[[usize; 4]; 4]; 27],
    /// For an edge local and each of its cofaces: whether the edge has
    /// coefficient -1 in the face's boundary (cubical orientation: the lower
    /// face along the j-th extended axis has sign (-1)^(j-1), the upper face
    /// the opposite).
    edge_cof_neg: [[bool; 4]; 27],
}

fn sub(a: [i32; 3], b: [i32; 3]) -> [i32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

impl Tables {
    fn new() -> Self {
        let mut t = Tables {
            contain: [0; 27],
            edges: [0; 12],
            verts: [0; 8],
            edge_ends: [[0; 2]; 27],
            edge_faces: [[0; 2]; 27],
            face_edges: [[0; 4]; 27],
            edge_others: [[0; 3]; 27],
            edge_cof: [[[0; 4]; 4]; 27],
            edge_cof_neg: [[false; 4]; 27],
        };
        let (mut edge_count, mut vert_count) = (0, 0);
        for o in 0..27 {
            let c = offs(o);
            let mut mask = 0u32;
            for j in 0..27 {
                let d = offs(j);
                let ok = (0..3).all(|a| d[a] == 0 || (c[a] != 0 && d[a] == c[a]));
                if ok && j != 13 {
                    mask |= 1 << j;
                }
            }
            t.contain[o] = mask;
            match dim_of(o) {
                0 => {
                    t.verts[vert_count] = o;
                    vert_count += 1;
                }
                1 => {
                    t.edges[edge_count] = o;
                    edge_count += 1;
                    let a = (0..3).find(|&a| c[a] == 0).unwrap();
                    let (mut lo, mut hi) = (c, c);
                    lo[a] = -1;
                    hi[a] = 1;
                    t.edge_ends[o] = [local(lo), local(hi)];
                    let mut f = [0; 2];
                    let mut fi = 0;
                    for b in 0..3 {
                        if c[b] != 0 {
                            let mut g = c;
                            g[b] = 0;
                            f[fi] = local(g);
                            fi += 1;
                        }
                    }
                    f.sort_unstable();
                    t.edge_faces[o] = [f[0], f[1]];
                    // Voxels around the edge: p, p + o_b e_b, p + o_c e_c, both.
                    let (b, cc) = {
                        let mut nz = (0..3).filter(|&x| c[x] != 0);
                        (nz.next().unwrap(), nz.next().unwrap())
                    };
                    let mut vb = [0i32; 3];
                    vb[b] = c[b];
                    let mut vc = [0i32; 3];
                    vc[cc] = c[cc];
                    let mut vbc = [0i32; 3];
                    vbc[b] = c[b];
                    vbc[cc] = c[cc];
                    let v0 = [0i32; 3];
                    t.edge_others[o] = [local(vb), local(vc), local(vbc)];
                    for (k, (x, y)) in [(v0, vc), (v0, vb), (vb, vbc), (vc, vbc)]
                        .into_iter()
                        .enumerate()
                    {
                        t.edge_cof[o][k] = [local(x), local(sub(y, x)), local(y), local(sub(x, y))];
                        // Face position in doubled coordinates relative to
                        // the voxel centre: the midpoint of the two voxel
                        // centres (2x and 2y). It extends along the edge's
                        // axis a and along one more axis f, where it sits
                        // one step above (edge = lower face) or below it.
                        let face = [x[0] + y[0], x[1] + y[1], x[2] + y[2]];
                        let f = (0..3)
                            .find(|&ax| ax != a && (face[ax] - c[ax]).abs() == 1)
                            .expect("the face extends along one more axis");
                        let lower = face[f] - c[f] == 1;
                        let first = f < a; // f is the face's first extended axis
                        t.edge_cof_neg[o][k] = lower != first;
                    }
                }
                2 => {
                    let mut e = [0; 4];
                    let mut ei = 0;
                    for a in 0..3 {
                        if c[a] == 0 {
                            for s in [-1, 1] {
                                let mut g = c;
                                g[a] = s;
                                e[ei] = local(g);
                                ei += 1;
                            }
                        }
                    }
                    t.face_edges[o] = [e[0], e[1], e[2], e[3]];
                }
                _ => {}
            }
        }
        t
    }
}

struct Grid<'a> {
    order: &'a [u32],
    rank: &'a [u32],
    /// Per padded voxel: mask of neighbourhood positions holding an earlier
    /// voxel. Computed in one streaming pass in memory order, so the passes
    /// in rank order (random memory order) read one word per voxel instead
    /// of 26 scattered ranks.
    early: Vec<u32>,
    nb: [isize; 27],
    /// Offset from a voxel's padded index to the index of its corner vertex,
    /// per vertex local.
    voff: [isize; 27],
    t: Tables,
}

#[inline(always)]
fn key(rank: u32, dim: usize, local: usize) -> u64 {
    (u64::from(rank) << 8) | ((dim as u64) << 5) | local as u64
}

impl Grid<'_> {
    #[inline(always)]
    fn rank_at(&self, p: usize, j: usize) -> u32 {
        self.rank[(p as isize + self.nb[j]) as usize]
    }

    /// Mask of neighbourhood positions holding an earlier voxel than p.
    #[inline(always)]
    fn earlier(&self, p: usize) -> u32 {
        self.early[p]
    }

    /// Index of the vertex at local corner `o` of the voxel at padded index
    /// `p`. Vertices live on a grid with the padded voxel grid's strides:
    /// vertex `(x, y, z)` (each in `0..=extent`) is `(z * h2 + y) * w2 + x`,
    /// and voxel `(x, y, z)` has padded index `((z+1) * h2 + y+1) * w2 + x+1`,
    /// so a corner is a fixed offset from the voxel: no division needed.
    #[inline(always)]
    fn vertex_index(&self, p: usize, o: usize) -> usize {
        (p as isize + self.voff[o]) as usize
    }

    /// Faces containing the edge with key `k` (up to four keys), each with
    /// whether the edge has sign -1 in that face's boundary.
    #[inline]
    fn coboundary(&self, k: u64, out: &mut [(u64, bool); 4]) -> usize {
        let r = (k >> 8) as u32;
        let oe = (k & 31) as usize;
        let p = self.order[r as usize] as usize;
        let mut n = 0;
        for (f, &neg) in self.t.edge_cof[oe].iter().zip(&self.t.edge_cof_neg[oe]) {
            let ra = if f[0] == 13 { r } else { self.rank_at(p, f[0]) };
            let rb = self.rank_at(p, f[2]);
            if ra < rb {
                out[n] = (key(ra, 2, f[1]), neg);
                n += 1;
            } else if rb != OUTSIDE {
                out[n] = (key(rb, 2, f[3]), neg);
                n += 1;
            }
        }
        n
    }

    /// If face `k` is the apparent cofacet of its latest edge, that edge.
    #[inline]
    fn apparent_edge(&self, k: u64) -> Option<u64> {
        let r = (k >> 8) as u32;
        let of = (k & 31) as usize;
        let p = self.order[r as usize] as usize;
        let early = self.earlier(p);
        let mut best: Option<usize> = None;
        for &oe in &self.t.face_edges[of] {
            if early & self.t.contain[oe] == 0 && best.is_none_or(|b| oe > b) {
                best = Some(oe);
            }
        }
        let oe = best?;
        if self.t.edge_faces[oe][0] == of {
            Some(key(r, 1, oe))
        } else {
            None
        }
    }
}

/// Appends the H0 and H1 pairs of the volume to `out`.
pub(super) fn h0_h1(
    vals: &[f64],
    order: &[u32],
    rank: &[u32],
    dims: [usize; 3],
    modulus: u32,
    out: &mut Vec<Pair>,
) -> Result<(), Error> {
    let [w, h, d] = dims;
    let (w2, h2) = (w + 2, h + 2);
    let mut nb = [0isize; 27];
    for (j, slot) in nb.iter_mut().enumerate() {
        let o = offs(j);
        *slot = (o[2] as isize * h2 as isize + o[1] as isize) * w2 as isize + o[0] as isize;
    }
    let mut voff = [0isize; 27];
    for (o, slot) in voff.iter_mut().enumerate() {
        let c = offs(o);
        let (dx, dy, dz) = ((c[0] + 1) / 2, (c[1] + 1) / 2, (c[2] + 1) / 2);
        // corner (x+dx, y+dy, z+dz) minus voxel padded index (x+1, y+1, z+1)
        *slot =
            ((dz as isize - 1) * h2 as isize + (dy as isize - 1)) * w2 as isize + (dx as isize - 1);
    }
    let mut early = memory::filled(rank.len(), 0u32)?;
    for z in 1..=d {
        for y in 1..=h {
            let row = (z * h2 + y) * w2;
            for p in row + 1..=row + w {
                let r = rank[p];
                let mut m = 0u32;
                for (j, &o) in nb.iter().enumerate() {
                    if rank[(p as isize + o) as usize] < r {
                        m |= 1 << j;
                    }
                }
                early[p] = m;
            }
        }
    }
    let g = Grid {
        order,
        rank,
        early,
        nb,
        voff,
        t: Tables::new(),
    };
    // ---- Pass 1: H0 over vertices and edges, and the H1 columns.
    let nverts = w2 * h2 * (d + 2);
    let mut parent: Vec<u32> = memory::filled(nverts, 0)?;
    let mut birth: Vec<u32> = memory::filled(nverts, 0)?; // rank of the owning voxel
    let mut cols: Vec<u64> = Vec::new();
    for (r, &p) in order.iter().enumerate() {
        let r = r as u32;
        let p = p as usize;
        let early = g.earlier(p);
        for &o in &g.t.verts {
            if early & g.t.contain[o] == 0 {
                let i = g.vertex_index(p, o);
                parent[i] = i as u32;
                birth[i] = r;
            }
        }
        for &o in &g.t.edges {
            if early & g.t.contain[o] != 0 {
                continue;
            }
            let [e0, e1] = g.t.edge_ends[o];
            let a = find(&mut parent, g.vertex_index(p, e0) as u32);
            let b = find(&mut parent, g.vertex_index(p, e1) as u32);
            if a != b {
                let (young, old) = if birth[a as usize] > birth[b as usize] {
                    (a, b)
                } else {
                    (b, a)
                };
                let bv = vals[birth[young as usize] as usize];
                if vals[r as usize] > bv {
                    memory::push(
                        out,
                        Pair {
                            dim: 0,
                            birth: bv,
                            death: vals[r as usize],
                        },
                    )?;
                }
                parent[young as usize] = old;
                continue;
            }
            // Positive edge: apparent with its earliest cofacet?
            let f = g.t.edge_faces[o][0];
            let latest = g.t.face_edges[f]
                .iter()
                .copied()
                .filter(|&oe| early & g.t.contain[oe] == 0)
                .max()
                .expect("e itself is owned");
            if latest != o {
                memory::push_named(&mut cols, key(r, 1, o), "cubical-h1-columns")?;
            }
        }
    }
    if !order.is_empty() {
        memory::push(
            out,
            Pair {
                dim: 0,
                birth: vals[0],
                death: f64::INFINITY,
            },
        )?;
    }
    drop(parent);
    drop(birth);
    // ---- Pass 2: reduce the H1 columns, latest first.
    cols.reverse();
    if modulus == 2 {
        reduce_h1(&g, &Z2, &cols, vals, out)?;
    } else {
        reduce_h1(&g, &Zp::try_new(modulus)?, &cols, vals, out)?;
    }
    Ok(())
}

/// Cohomology reduction of the H1 columns (edges, latest first). Coboundaries
/// are four faces, so each reduced column is stored explicitly (without its
/// pivot) rather than re-enumerated from the reduction matrix.
fn reduce_h1<F: Field>(
    g: &Grid<'_>,
    f: &F,
    cols: &[u64],
    vals: &[f64],
    out: &mut Vec<Pair>,
) -> Result<(), Error> {
    let mut pivots = PivotMap::try_with_capacity(cols.len())?;
    let mut r_off: Vec<u32> = memory::filled(1, 0)?;
    let mut r_store: Vec<Entry<F::E>> = Vec::new();
    let mut piv_coef: Vec<F::E> = Vec::new();
    let mut heap: MinHeap<F::E> = MinHeap::new();
    let mut raw = [(0u64, false); 4];
    let mut cof: Vec<Entry<F::E>> = memory::capacity(4)?;
    let value = |k: u64| vals[(k >> 8) as usize];
    for &e in cols {
        let birth_v = value(e);
        let n = g.coboundary(e, &mut raw);
        cof.clear();
        cof.extend(raw[..n].iter().map(|&(k, neg)| Entry {
            key: k,
            c: f.sign(neg),
        }));
        cof.sort_unstable_by_key(|x| x.key);
        let Some(&first) = cof.first() else {
            memory::push(
                out,
                Pair {
                    dim: 1,
                    birth: birth_v,
                    death: f64::INFINITY,
                },
            )?;
            continue;
        };
        if !pivots.contains(first.key) && g.apparent_edge(first.key).is_none() {
            pivots.try_insert(first.key, piv_coef.len() as u32)?;
            memory::push(&mut piv_coef, first.c)?;
            memory::extend(&mut r_store, &cof[1..])?;
            memory::push(&mut r_off, r_store.len() as u32)?;
            if value(first.key) > birth_v {
                memory::push(
                    out,
                    Pair {
                        dim: 1,
                        birth: birth_v,
                        death: value(first.key),
                    },
                )?;
            }
            continue;
        }
        heap.clear();
        for &x in &cof {
            heap.try_push(x)?;
        }
        loop {
            let Some(p) = heap.pop_pivot(f) else {
                memory::push(
                    out,
                    Pair {
                        dim: 1,
                        birth: birth_v,
                        death: f64::INFINITY,
                    },
                )?;
                break;
            };
            if let Some(slot) = pivots.get(p.key) {
                let factor = f.neg(f.mul(p.c, f.inv(piv_coef[slot as usize])));
                let (s, t) = (
                    r_off[slot as usize] as usize,
                    r_off[slot as usize + 1] as usize,
                );
                for x in &r_store[s..t] {
                    heap.try_push(Entry {
                        key: x.key,
                        c: f.mul(factor, x.c),
                    })?;
                }
            } else if let Some(fe) = g.apparent_edge(p.key) {
                let n = g.coboundary(fe, &mut raw);
                let neg = raw[..n]
                    .iter()
                    .find(|x| x.0 == p.key)
                    .expect("the apparent face is a coface")
                    .1;
                let factor = f.neg(f.mul(p.c, f.inv(f.sign(neg))));
                for &(k, ng) in &raw[..n] {
                    if k > p.key {
                        heap.try_push(Entry {
                            key: k,
                            c: f.mul(factor, f.sign(ng)),
                        })?;
                    }
                }
            } else {
                pivots.try_insert(p.key, piv_coef.len() as u32)?;
                memory::push(&mut piv_coef, p.c)?;
                while let Some(x) = heap.pop_pivot(f) {
                    memory::push(&mut r_store, x)?;
                }
                memory::push(&mut r_off, r_store.len() as u32)?;
                if value(p.key) > birth_v {
                    memory::push(
                        out,
                        Pair {
                            dim: 1,
                            birth: birth_v,
                            death: value(p.key),
                        },
                    )?;
                }
                break;
            }
        }
    }
    Ok(())
}

#[inline(always)]
fn find(parent: &mut [u32], mut x: u32) -> u32 {
    loop {
        let p = parent[x as usize];
        if p == x {
            return x;
        }
        let g = parent[p as usize];
        parent[x as usize] = g;
        x = g;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every edge's coboundary from the tables equals the faces containing
    /// it and their signs computed from absolute doubled coordinates
    /// (lower face along the j-th extended axis: (-1)^(j-1); upper: minus).
    #[test]
    fn coboundary_signs_match_geometry() {
        let (w, h, d) = (3usize, 4usize, 3usize);
        let n = w * h * d;
        // Distinct values in a scrambled order, so owners vary.
        let values: Vec<f64> = (0..n).map(|i| ((i * 7919) % n) as f64).collect();
        let s = super::super::sort_padded_for_tests(&values, &[w, h, d]);
        let (w2, h2) = (w + 2, h + 2);
        let mut nb = [0isize; 27];
        for (j, slot) in nb.iter_mut().enumerate() {
            let o = offs(j);
            *slot = (o[2] as isize * h2 as isize + o[1] as isize) * w2 as isize + o[0] as isize;
        }
        let early: Vec<u32> = (0..s.rank.len())
            .map(|p| {
                if s.rank[p] == OUTSIDE {
                    return 0;
                }
                nb.iter()
                    .enumerate()
                    .filter(|&(_, &o)| s.rank[(p as isize + o) as usize] < s.rank[p])
                    .fold(0u32, |m, (j, _)| m | 1 << j)
            })
            .collect();
        let g = Grid {
            order: &s.order,
            rank: &s.rank,
            early,
            nb,
            voff: [0; 27],
            t: Tables::new(),
        };
        let coords = |p: usize| {
            let x = p % w2;
            let y = (p / w2) % h2;
            let z = p / (w2 * h2);
            [x as i64 - 1, y as i64 - 1, z as i64 - 1]
        };
        let doubled = |k: u64| {
            let r = (k >> 8) as usize;
            let o = offs((k & 31) as usize);
            let v = coords(s.order[r] as usize);
            [
                2 * v[0] + 1 + i64::from(o[0]),
                2 * v[1] + 1 + i64::from(o[1]),
                2 * v[2] + 1 + i64::from(o[2]),
            ]
        };
        let mut checked = 0;
        for (r, &p) in s.order.iter().enumerate() {
            let early = g.earlier(p as usize);
            for &o in &g.t.edges {
                if early & g.t.contain[o] != 0 {
                    continue;
                }
                let ek = key(r as u32, 1, o);
                let e = doubled(ek);
                let mut out = [(0u64, false); 4];
                let m = g.coboundary(ek, &mut out);
                for &(fk, neg) in &out[..m] {
                    let f = doubled(fk);
                    let diff: Vec<usize> = (0..3).filter(|&a| f[a] != e[a]).collect();
                    assert_eq!(diff.len(), 1, "face must differ from the edge on one axis");
                    let x = diff[0];
                    let lower = f[x] - e[x] == 1;
                    let ext: Vec<usize> = (0..3).filter(|&a| f[a] % 2 == 1).collect();
                    let j = ext.iter().position(|&a| a == x).unwrap();
                    let coef = if lower { 1 } else { -1 } * if j == 0 { 1 } else { -1 };
                    assert_eq!(neg, coef < 0, "edge {e:?} face {f:?}");
                    checked += 1;
                }
            }
        }
        assert!(checked > 50);
    }
}
