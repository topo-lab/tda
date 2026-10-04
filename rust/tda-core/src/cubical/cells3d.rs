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
//! **Reduction.** The remaining positive edges are reduced over Z/2 in
//! decreasing order with implicit coboundaries (four faces per edge), a
//! pivot map, and the reduction matrix stored as edge lists, as in
//! `rips/reduce.rs`. Cubical complexes in R^3 have no torsion, so Z/2 gives
//! the diagram for every field.

use super::OUTSIDE;
use crate::heap::{Entry, MinHeap};
use crate::pivots::PivotMap;
use crate::field::Z2;
use crate::Pair;

/// Position `j` in a voxel's 3x3x3 neighbourhood / closure:
/// `j = (oz + 1) * 9 + (oy + 1) * 3 + (ox + 1)`, offsets in {-1, 0, 1}.
#[inline(always)]
fn offs(j: usize) -> [i32; 3] {
    [(j % 3) as i32 - 1, ((j / 3) % 3) as i32 - 1, (j / 9) as i32 - 1]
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
    edges: Vec<usize>,
    /// Vertex locals, in increasing local index.
    verts: Vec<usize>,
    /// For an edge local: its endpoint vertex locals.
    edge_ends: [[usize; 2]; 27],
    /// For an edge local: the two faces of the voxel containing it, the
    /// smaller local first.
    edge_faces: [[usize; 2]; 27],
    /// For a face local: its four edge locals.
    face_edges: [[usize; 4]; 27],
}

impl Tables {
    fn new() -> Self {
        let mut t = Tables {
            contain: [0; 27],
            edges: Vec::new(),
            verts: Vec::new(),
            edge_ends: [[0; 2]; 27],
            edge_faces: [[0; 2]; 27],
            face_edges: [[0; 4]; 27],
        };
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
                0 => t.verts.push(o),
                1 => {
                    t.edges.push(o);
                    let a = (0..3).find(|&a| c[a] == 0).unwrap();
                    let (mut lo, mut hi) = (c, c);
                    lo[a] = -1;
                    hi[a] = 1;
                    t.edge_ends[o] = [local(lo), local(hi)];
                    let mut f = Vec::new();
                    for b in 0..3 {
                        if c[b] != 0 {
                            let mut g = c;
                            g[b] = 0;
                            f.push(local(g));
                        }
                    }
                    f.sort_unstable();
                    t.edge_faces[o] = [f[0], f[1]];
                }
                2 => {
                    let mut e = Vec::new();
                    for a in 0..3 {
                        if c[a] == 0 {
                            for s in [-1, 1] {
                                let mut g = c;
                                g[a] = s;
                                e.push(local(g));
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
    vals: &'a [f64],
    order: &'a [u32],
    rank: &'a [u32],
    w: usize,
    h: usize,
    d: usize,
    w2: usize,
    h2: usize,
    nb: [isize; 27],
    t: Tables,
}

#[inline(always)]
fn key(rank: u32, dim: usize, local: usize) -> u64 {
    (u64::from(rank) << 8) | ((dim as u64) << 5) | local as u64
}

impl Grid<'_> {
    /// Mask of neighbourhood positions holding an earlier voxel than rank r.
    #[inline(always)]
    fn earlier(&self, p: usize, r: u32) -> u32 {
        let mut m = 0u32;
        for j in 0..27 {
            if j != 13 && self.rank[(p as isize + self.nb[j]) as usize] < r {
                m |= 1 << j;
            }
        }
        m
    }

    /// Unpadded voxel coordinates of padded index p.
    #[inline(always)]
    fn coords(&self, p: usize) -> [i64; 3] {
        let x = p % self.w2;
        let y = (p / self.w2) % self.h2;
        let z = p / (self.w2 * self.h2);
        [x as i64 - 1, y as i64 - 1, z as i64 - 1]
    }

    #[inline(always)]
    fn padded(&self, v: [i64; 3]) -> usize {
        (((v[2] + 1) as usize * self.h2) + (v[1] + 1) as usize) * self.w2 + (v[0] + 1) as usize
    }

    fn vertex_index(&self, v: [i64; 3], o: [i32; 3]) -> usize {
        let x = (v[0] + i64::from(o[0] + 1) / 2) as usize;
        let y = (v[1] + i64::from(o[1] + 1) / 2) as usize;
        let z = (v[2] + i64::from(o[2] + 1) / 2) as usize;
        (z * (self.h + 1) + y) * (self.w + 1) + x
    }

    /// Doubled coordinates of a cell given by key.
    fn cell(&self, k: u64) -> [i64; 3] {
        let r = (k >> 8) as usize;
        let o = offs((k & 31) as usize);
        let v = self.coords(self.order[r] as usize);
        [
            2 * v[0] + 1 + i64::from(o[0]),
            2 * v[1] + 1 + i64::from(o[1]),
            2 * v[2] + 1 + i64::from(o[2]),
        ]
    }

    /// Key of the cell with doubled coordinates `c` (inside the grid).
    fn key_of(&self, c: [i64; 3]) -> u64 {
        // Containing voxels: odd axis -> one voxel, even axis -> two.
        let mut best = (OUTSIDE, [0i64; 3]);
        let lo = |x: i64| if x % 2 == 1 { (x - 1) / 2 } else { x / 2 - 1 };
        let hi = |x: i64| if x % 2 == 1 { (x - 1) / 2 } else { x / 2 };
        for z in lo(c[2])..=hi(c[2]) {
            for y in lo(c[1])..=hi(c[1]) {
                for x in lo(c[0])..=hi(c[0]) {
                    let r = self.rank[self.padded([x, y, z])];
                    if r < best.0 {
                        best = (r, [x, y, z]);
                    }
                }
            }
        }
        let v = best.1;
        let o = [
            (c[0] - 2 * v[0] - 1) as i32,
            (c[1] - 2 * v[1] - 1) as i32,
            (c[2] - 2 * v[2] - 1) as i32,
        ];
        let dim = (c[0] & 1) + (c[1] & 1) + (c[2] & 1);
        key(best.0, dim as usize, local(o))
    }

    /// Faces containing the edge with key `k` (up to four keys).
    fn coboundary(&self, k: u64, out: &mut [u64; 4]) -> usize {
        let c = self.cell(k);
        let ext = [2 * self.w as i64, 2 * self.h as i64, 2 * self.d as i64];
        let mut n = 0;
        for b in 0..3 {
            if c[b] & 1 == 1 {
                continue; // the edge's own direction
            }
            for s in [-1i64, 1] {
                let mut f = c;
                f[b] += s;
                if f[b] > 0 && f[b] < ext[b] {
                    out[n] = self.key_of(f);
                    n += 1;
                }
            }
        }
        n
    }

    /// If face `k` is the apparent cofacet of its latest edge, that edge.
    fn apparent_edge(&self, k: u64) -> Option<u64> {
        let r = (k >> 8) as u32;
        let of = (k & 31) as usize;
        let p = self.order[r as usize] as usize;
        let early = self.earlier(p, r);
        let mut best = None;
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
    out: &mut Vec<Pair>,
) {
    let [w, h, d] = dims;
    let (w2, h2) = (w + 2, h + 2);
    let mut nb = [0isize; 27];
    for (j, slot) in nb.iter_mut().enumerate() {
        let o = offs(j);
        *slot = (o[2] as isize * h2 as isize + o[1] as isize) * w2 as isize + o[0] as isize;
    }
    let g = Grid {
        vals,
        order,
        rank,
        w,
        h,
        d,
        w2,
        h2,
        nb,
        t: Tables::new(),
    };
    // ---- Pass 1: H0 over vertices and edges, and the H1 columns.
    let nverts = (w + 1) * (h + 1) * (d + 1);
    let mut parent: Vec<u32> = vec![0; nverts];
    let mut birth: Vec<u32> = vec![0; nverts]; // rank of the owning voxel
    let mut cols: Vec<u64> = Vec::new();
    for (r, &p) in order.iter().enumerate() {
        let r = r as u32;
        let p = p as usize;
        let early = g.earlier(p, r);
        let v = g.coords(p);
        for &o in &g.t.verts {
            if early & g.t.contain[o] == 0 {
                let i = g.vertex_index(v, offs(o));
                parent[i] = i as u32;
                birth[i] = r;
            }
        }
        for &o in &g.t.edges {
            if early & g.t.contain[o] != 0 {
                continue;
            }
            let [e0, e1] = g.t.edge_ends[o];
            let a = find(&mut parent, g.vertex_index(v, offs(e0)) as u32);
            let b = find(&mut parent, g.vertex_index(v, offs(e1)) as u32);
            if a != b {
                let (young, old) = if birth[a as usize] > birth[b as usize] {
                    (a, b)
                } else {
                    (b, a)
                };
                let bv = vals[birth[young as usize] as usize];
                if vals[r as usize] > bv {
                    out.push(Pair {
                        dim: 0,
                        birth: bv,
                        death: vals[r as usize],
                    });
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
                cols.push(key(r, 1, o));
            }
        }
    }
    if !order.is_empty() {
        out.push(Pair {
            dim: 0,
            birth: vals[0],
            death: f64::INFINITY,
        });
    }
    // ---- Pass 2: reduce the H1 columns, latest first.
    cols.reverse();
    let mut pivots = PivotMap::with_capacity(cols.len());
    let mut v_off: Vec<u32> = vec![0];
    let mut v_store: Vec<u64> = Vec::new();
    let mut heap: MinHeap<()> = MinHeap::new();
    let mut vcol: Vec<u64> = Vec::new();
    let mut cof = [0u64; 4];
    let value = |k: u64| vals[(k >> 8) as usize];
    for &e in &cols {
        let birth_v = value(e);
        let n = g.coboundary(e, &mut cof);
        let first = cof[..n].iter().copied().min();
        let Some(first) = first else {
            out.push(Pair {
                dim: 1,
                birth: birth_v,
                death: f64::INFINITY,
            });
            continue;
        };
        if !pivots.contains(first) && g.apparent_edge(first).is_none() {
            pivots.insert(first, (v_off.len() - 1) as u32);
            v_store.push(e);
            v_off.push(v_store.len() as u32);
            if value(first) > birth_v {
                out.push(Pair {
                    dim: 1,
                    birth: birth_v,
                    death: value(first),
                });
            }
            continue;
        }
        heap.clear();
        for &k in &cof[..n] {
            heap.push(Entry { key: k, c: () });
        }
        vcol.clear();
        vcol.push(e);
        loop {
            let Some(pk) = heap.pop_pivot(&Z2).map(|x| x.key) else {
                out.push(Pair {
                    dim: 1,
                    birth: birth_v,
                    death: f64::INFINITY,
                });
                break;
            };
            if let Some(slot) = pivots.get(pk) {
                let (s, t) = (v_off[slot as usize] as usize, v_off[slot as usize + 1] as usize);
                for i in s..t {
                    let ve = v_store[i];
                    vcol.push(ve);
                    let n = g.coboundary(ve, &mut cof);
                    for &k in &cof[..n] {
                        if k > pk {
                            heap.push(Entry { key: k, c: () });
                        }
                    }
                }
            } else if let Some(fe) = g.apparent_edge(pk) {
                vcol.push(fe);
                let n = g.coboundary(fe, &mut cof);
                for &k in &cof[..n] {
                    if k > pk {
                        heap.push(Entry { key: k, c: () });
                    }
                }
            } else {
                pivots.insert(pk, (v_off.len() - 1) as u32);
                vcol.sort_unstable();
                // Z/2: keep keys that occur an odd number of times.
                let mut i = 0;
                while i < vcol.len() {
                    let mut j = i + 1;
                    while j < vcol.len() && vcol[j] == vcol[i] {
                        j += 1;
                    }
                    if (j - i) % 2 == 1 {
                        v_store.push(vcol[i]);
                    }
                    i = j;
                }
                v_off.push(v_store.len() as u32);
                if value(pk) > birth_v {
                    out.push(Pair {
                        dim: 1,
                        birth: birth_v,
                        death: value(pk),
                    });
                }
                break;
            }
        }
    }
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
