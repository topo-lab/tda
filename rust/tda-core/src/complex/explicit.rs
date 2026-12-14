//! An explicit complex given as CSR arrays, validated and put in the
//! documented order.
//!
//! Input: `values[i]` is the value of simplex `i`, whose vertex ids are
//! `vertices[offsets[i]..offsets[i + 1]]` in any order; simplices in any
//! order. Required, and refused with a message naming the simplex
//! otherwise:
//!
//! * the CSR arrays are consistent (`offsets` of length `n + 1`, starting at
//!   0, non-decreasing, ending at `vertices.len()`);
//! * no simplex is empty, lists a vertex twice or is listed twice;
//! * no value is NaN (`+inf`, `-inf` and `-0` are fine);
//! * closed: every face of every simplex is listed (checking the facets of
//!   every simplex is enough), its vertices included;
//! * monotone: no face has a larger value than a coface
//!   ([`Monotonicity::Require`], what [`Complex::from_flat`] asks of a
//!   caller's complex). A builder's own complex may carry a face one ulp
//!   above a coface where its values come from separate arithmetic per
//!   simplex (the full Čech complex); [`Monotonicity::Keep`] accepts such a
//!   face and keeps its value, and [`Complex::lowered`] gives the copy that
//!   persistence reads.
//!
//! Nothing missing is added, nothing is lowered and nothing repeated is
//! merged without a word (GUDHI's `insert_simplex_and_subfaces`, which this
//! replaced in 2026-10, did all three).
//!
//! Messages list a simplex's vertex ids in increasing order, as the
//! complex lists them.
//!
//! Method: vertex ids are mapped to ordinals in decreasing id order (see
//! `mod.rs`: a row of decreasing ordinals is then the increasing id list);
//! each simplex's ordinals are sorted decreasingly; each dimension is sorted
//! in colex order (a radix sort
//! of packed keys when the ordinals of a simplex fit in 64 bits, a
//! comparison sort otherwise; nothing when the input is already in that
//! order); then every facet is looked up in a bounded dense edge table when eligible,
//! or by binary search among simplices of the same largest ordinal. [`Complex::prepare`] gives the
//! documented order from there.

use super::{
    alloc, find_facets, radix_sort_fallible, too_many, with_capacity, Block, Complex, FacetError,
    Ids, Monotonicity, MAX_DIMENSION, MAX_SIMPLICES,
};
use crate::Error;

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// Ordinal lookup (decreasing id order): dense over `[min, max]` when that
/// range is small, binary search in the increasing ids otherwise.
enum Ordinals {
    Dense { min: i64, table: Vec<u32> },
    Sorted(Vec<i32>),
}

impl Ordinals {
    #[inline]
    fn get(&self, id: i32) -> Option<u32> {
        match self {
            Ordinals::Dense { min, table } => {
                let k = i64::from(id) - min;
                if k < 0 || k as usize >= table.len() {
                    return None;
                }
                let o = table[k as usize];
                (o != u32::MAX).then_some(o)
            }
            Ordinals::Sorted(ids) => ids
                .binary_search(&id)
                .ok()
                .map(|r| (ids.len() - 1 - r) as u32),
        }
    }
}

fn fmt_ids(ids: &[i32]) -> String {
    let parts: Vec<String> = memory_phase::capacity_collect!(ids.iter().map(i32::to_string));
    format!("[{}]", parts.join(", "))
}

/// The ids of input simplex `i`, increasing, for messages.
fn input_ids(vertices: &[i32], offsets: &[u32], i: usize) -> String {
    let mut ids = vertices[offsets[i] as usize..offsets[i + 1] as usize].to_vec();
    ids.sort_unstable();
    fmt_ids(&ids)
}

/// One dimension while it is being assembled: rows of decreasing ordinals,
/// values, and the input index of each simplex.
struct Staging {
    width: usize,
    verts: Vec<u32>,
    values: Vec<f64>,
    input: Vec<u32>,
    sorted: bool,
}

impl Staging {
    fn len(&self) -> usize {
        self.values.len()
    }

    /// Sorts the rows in colex order (lexicographic on decreasing rows).
    fn sort(&mut self, nv: usize) -> Result<(), Error> {
        let n = self.len();
        let w = self.width;
        if self.sorted || n < 2 {
            return Ok(());
        }
        let bits = (usize::BITS - (nv.max(2) - 1).leading_zeros()) as usize;
        let mut perm: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
        if bits * w <= 64 {
            let mut keys: Vec<u64> = with_capacity(n)?;
            for i in 0..n {
                let mut k = 0u64;
                for &o in &self.verts[i * w..(i + 1) * w] {
                    k = (k << bits) | u64::from(o);
                }
                keys.push(k);
            }
            radix_sort_fallible(&mut keys, &mut perm)?;
        } else {
            let verts = &self.verts;
            perm.sort_unstable_by(|&a, &b| {
                let (a, b) = (a as usize, b as usize);
                verts[a * w..(a + 1) * w].cmp(&verts[b * w..(b + 1) * w])
            });
        }
        let mut verts = with_capacity(self.verts.len())?;
        let mut values = with_capacity(n)?;
        let mut input = with_capacity(n)?;
        for &p in &perm {
            let p = p as usize;
            verts.extend_from_slice(&self.verts[p * w..(p + 1) * w]);
            values.push(self.values[p]);
            input.push(self.input[p]);
        }
        self.verts = verts;
        self.values = values;
        self.input = input;
        self.sorted = true;
        Ok(())
    }
}

impl Complex {
    /// Validates an explicit complex and puts it in the documented order
    /// (see the module documentation of `explicit.rs` for what is
    /// required). Facets are computed here, so a complex that comes back is
    /// ready for persistence.
    pub fn from_flat(vertices: &[i32], offsets: &[u32], values: &[f64]) -> Result<Complex, Error> {
        Complex::from_flat_with(vertices, offsets, values, Monotonicity::Require)
    }

    /// [`Complex::from_flat`] with the monotonicity requirement chosen:
    /// [`Monotonicity::Keep`] accepts a face valued above a coface and keeps
    /// both values (the complex is then ordered by them, so such a coface
    /// comes before its face; [`Complex::lowered`] gives the copy to reduce).
    /// Everything else is checked as by `from_flat`.
    pub fn from_flat_with(
        vertices: &[i32],
        offsets: &[u32],
        values: &[f64],
        monotonicity: Monotonicity,
    ) -> Result<Complex, Error> {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(6);
        let n = values.len();
        if offsets.len() != n + 1 || offsets[0] != 0 || offsets[n] as usize != vertices.len() {
            return Err(invalid(format!(
                "offsets must have length n + 1 = {} (one per value, plus one), start at 0 and \
                 end at vertices.length = {}",
                n + 1,
                vertices.len()
            )));
        }
        if n > MAX_SIMPLICES {
            return Err(too_many("the complex", n));
        }
        let mut max_width = 0usize;
        for i in 0..n {
            if offsets[i + 1] < offsets[i] {
                return Err(invalid(format!(
                    "offsets must be non-decreasing; offsets[{}] = {} < offsets[{i}] = {}",
                    i + 1,
                    offsets[i + 1],
                    offsets[i]
                )));
            }
            let w = (offsets[i + 1] - offsets[i]) as usize;
            if w == 0 {
                return Err(invalid(format!("simplex {i} is empty")));
            }
            if w > MAX_DIMENSION + 1 {
                return Err(invalid(format!(
                    "simplex {i} has {w} vertices; at most {} are supported",
                    MAX_DIMENSION + 1
                )));
            }
            max_width = max_width.max(w);
        }
        if let Some(i) = values.iter().position(|v| v.is_nan()) {
            return Err(invalid(format!("the value of simplex {i} is NaN")));
        }

        // ---- vertices: the 0-simplices define the ordinals --------------------
        let mut vertex_simplices: Vec<(i32, u32)> = Vec::new();
        for i in 0..n {
            if offsets[i + 1] - offsets[i] == 1 {
                vertex_simplices.push((vertices[offsets[i] as usize], i as u32));
            }
        }
        vertex_simplices.sort_unstable();
        for w in vertex_simplices.windows(2) {
            if w[0].0 == w[1].0 {
                return Err(invalid(format!(
                    "simplices {} and {} are the same simplex [{}]",
                    w[0].1.min(w[1].1),
                    w[0].1.max(w[1].1),
                    w[0].0
                )));
            }
        }
        let nv = vertex_simplices.len();
        // Ordinal -> id, decreasing.
        let ids: Vec<i32> =
            memory_phase::capacity_collect!(vertex_simplices.iter().rev().map(|&(id, _)| id));
        let ordinals = if nv == 0 {
            Ordinals::Sorted(Vec::new())
        } else {
            let (min, max) = (i64::from(ids[nv - 1]), i64::from(ids[0]));
            let span = (max - min + 1) as usize;
            if span <= (4 * nv).max(1 << 16) {
                let mut table = alloc(span, u32::MAX)?;
                for (o, &id) in ids.iter().enumerate() {
                    table[(i64::from(id) - min) as usize] = o as u32;
                }
                Ordinals::Dense { min, table }
            } else {
                Ordinals::Sorted(memory_phase::capacity_collect!(vertex_simplices
                    .iter()
                    .map(|&(id, _)| id)))
            }
        };

        // ---- every simplex as decreasing ordinals, by dimension ----------------
        let mut counts =
            memory_phase::capacity_repeat!(0usize, max_width.max(1), (max_width.max(1)) as u64);
        for i in 0..n {
            counts[(offsets[i + 1] - offsets[i]) as usize - 1] += 1;
        }
        let mut staging: Vec<Staging> =
            memory_phase::capacity_vec!(counts.len(), (counts.len()) as u64);
        for (d, &c) in counts.iter().enumerate() {
            staging.push(Staging {
                width: d + 1,
                verts: with_capacity(c * (d + 1))?,
                values: with_capacity(c)?,
                input: with_capacity(c)?,
                sorted: true,
            });
        }
        // The vertex block: ordinal order, which is decreasing id order.
        for &(id, i) in vertex_simplices.iter().rev() {
            let s = &mut staging[0];
            s.verts.push(ordinals.get(id).unwrap());
            s.values.push(values[i as usize]);
            s.input.push(i);
        }
        let mut row = [0u32; MAX_DIMENSION + 1];
        for i in 0..n {
            let (a, b) = (offsets[i] as usize, offsets[i + 1] as usize);
            let w = b - a;
            if w == 1 {
                continue;
            }
            for (t, &id) in vertices[a..b].iter().enumerate() {
                row[t] = match ordinals.get(id) {
                    Some(o) => o,
                    None => {
                        return Err(invalid(format!(
                            "the complex is not closed: simplex {i} {} has the vertex {id}, \
                             which is not a simplex of the complex",
                            input_ids(vertices, offsets, i)
                        )))
                    }
                };
            }
            let r = &mut row[..w];
            r.sort_unstable_by(|x, y| y.cmp(x));
            if let Some(t) = r.windows(2).position(|p| p[0] == p[1]) {
                let id = ids[r[t] as usize];
                return Err(invalid(format!(
                    "simplex {i} lists the vertex {id} twice; a simplex is a set of distinct vertices"
                )));
            }
            let s = &mut staging[w - 1];
            if s.sorted && !s.input.is_empty() {
                let prev = &s.verts[s.verts.len() - w..];
                if prev >= &*r {
                    s.sorted = false;
                }
            }
            s.verts.extend_from_slice(r);
            s.values.push(values[i]);
            s.input.push(i as u32);
        }
        drop(ordinals);

        // ---- colex order and repeated simplices ----------------------------------
        for s in staging.iter_mut() {
            s.sort(nv)?;
            let w = s.width;
            for k in 1..s.len() {
                if crate::slices::same(&s.verts[(k - 1) * w..k * w], &s.verts[k * w..(k + 1) * w]) {
                    let (x, y) = (s.input[k - 1], s.input[k]);
                    return Err(invalid(format!(
                        "simplices {} and {} are the same simplex {}",
                        x.min(y),
                        x.max(y),
                        input_ids(vertices, offsets, x as usize)
                    )));
                }
            }
        }

        // ---- blocks, facets, closure and monotonicity ---------------------------------
        let mut blocks: Vec<Block> =
            memory_phase::capacity_vec!(staging.len(), (staging.len()) as u64);
        let mut inputs: Vec<Vec<u32>> =
            memory_phase::capacity_vec!(staging.len(), (staging.len()) as u64);
        for s in staging {
            let mut b = Block::new(s.width);
            b.verts = s.verts;
            b.values = s.values;
            b.index_first(nv)?;
            blocks.push(b);
            inputs.push(s.input);
        }
        for d in 1..blocks.len() {
            let (lo, hi) = blocks.split_at_mut(d);
            let (lower, upper) = (&lo[d - 1], &mut hi[0]);
            if upper.len() == 0 {
                continue;
            }
            let facets = match find_facets(lower, upper) {
                Ok(f) => f,
                Err(FacetError::OutOfMemory(e)) => return Err(e),
                Err(FacetError::Missing(i, j)) => {
                    let row = upper.row(i);
                    let face: Vec<i32> = memory_phase::capacity_collect!(row
                        .iter()
                        .enumerate()
                        .filter(|&(t, _)| t != j)
                        .map(|(_, &o)| ids[o as usize]));
                    return Err(invalid(format!(
                        "the complex is not closed: simplex {} {} has the face {}, which is not in \
                         the complex (list every face: missing faces are not added)",
                        inputs[d][i],
                        input_ids(vertices, offsets, inputs[d][i] as usize),
                        fmt_ids(&face)
                    )));
                }
            };
            let w = upper.width;
            if monotonicity == Monotonicity::Require {
                // The first violation in lexicographic order on the
                // increasing vertex lists is named: the last violating row
                // in block order, and its last violating facet.
                let above =
                    |i: usize, j: usize| lower.values[facets[i * w + j] as usize] > upper.values[i];
                let mut last = None;
                for i in 0..upper.len() {
                    if (0..w).any(|j| above(i, j)) {
                        last = Some(i);
                    }
                }
                if let Some(i) = last {
                    let j = (0..w).rev().find(|&j| above(i, j)).unwrap_or(0);
                    let (v, f) = (upper.values[i], facets[i * w + j] as usize);
                    let fv = lower.values[f];
                    return Err(invalid(format!(
                        "the complex is not monotone: simplex {} {} has the value {v}, below the \
                         value {fv} of its face {} (simplex {}); a face must enter no later than \
                         its cofaces",
                        inputs[d][i],
                        input_ids(vertices, offsets, inputs[d][i] as usize),
                        input_ids(vertices, offsets, inputs[d - 1][f] as usize),
                        inputs[d - 1][f]
                    )));
                }
            }
            upper.facets = facets;
        }
        // Dimensions with no simplex in the middle cannot happen in a closed
        // complex; trailing empty ones cannot either (max_width is attained).
        Ok(Complex::from_blocks(Ids::Table(ids), None, blocks))
    }
}

#[cfg(test)]
#[test]
fn width_contracts() {
    let width = MAX_DIMENSION + 2;
    let vertices: Vec<_> = (0..width as i32).collect();
    assert_eq!(
        Complex::from_flat(&vertices, &[0, width as u32], &[0.])
            .err()
            .unwrap(),
        invalid("simplex 0 has 256 vertices; at most 255 are supported".into())
    );
}

#[cfg(test)]
#[test]
fn count_contracts() {
    // Only the endpoint offsets can be inspected before the size refusal.
    let n = MAX_SIMPLICES + 1;
    let values = vec![0.; n];
    let offsets = vec![0; n + 1];
    assert_eq!(
        Complex::from_flat(&[], &offsets, &values).err().unwrap(),
        too_many("the complex", n)
    );
}
