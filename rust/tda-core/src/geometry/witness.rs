//! The Euclidean relaxed weak witness complex. Recorded outputs are in
//! `tests/fixtures/geometry_witness/`; bindings are in
//! `rust/tda-wasm/src/api/geometry.rs`.
//!
//! Definitions (squared distances `d(w, l)`; landmarks `L`, witnesses the
//! whole cloud): `s` is a-witnessed by `w` when `d(w, l) <= d(w, l') + a` for
//! every `l` in `s` and `l'` not in `s` ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004), relaxed as in [6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)). The complex at `a` holds every
//! a-witnessed simplex whose faces all are; a simplex's value is the
//! smallest such `a`: `max(min over w of rel_w(s), max over facets)`, with
//! `rel_w(s) = D - m` for `D > m` (`D` the farthest landmark of `s` from `w`,
//! `m` the nearest outside), 0 otherwise, over the witnesses whose relaxation
//! allows `s` at all (`D - a <= m`, tested in that form: a NaN `a` allows
//! nothing).
//!
//! Enumeration: per witness, the landmarks in ascending (distance, landmark
//! id) order; the simplices it a-witnesses with `k + 1` landmarks are the
//! first `k + 1` positions, and for each first skipped position `g <= k` the
//! positions `0 .. g - 1` with any `k + 1 - g` later positions within the
//! relaxation of `d(g)`; a set is extended only while it is in the complex.
//! Dimension by dimension; a witness that a-witnesses no simplex with all its
//! faces present is dropped for the later dimensions. Records per dimension
//! in the order first witnessed; a later witness offering a strictly smaller
//! value lowers it. Landmarks: farthest-point sampling from index 0
//! ([`super::sampling`]); rows through the kd-tree ([`super::kdtree`]) in
//! dimension 2 and 3 with more than 64 landmarks, a scan otherwise, read
//! lazily (eight entries per row first, doubled on demand).

use super::kdtree::{compare_key, KdTree, Neighbor};
use super::sampling::choose_n_farthest_points;
use super::{cpp_to_string, dist2};
use crate::complex::{too_many, Complex, Monotonicity, MAX_SIMPLICES};
use crate::Error;

/// The complex by dimension: `vertices[k]` holds `k + 1` ascending landmark
/// ids per k-simplex, `values[k]` their values, in the order first witnessed.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WitnessComplex {
    /// Landmark ids, `k + 1` per simplex of dimension `k`.
    pub vertices: Vec<Vec<u32>>,
    /// Values per dimension.
    pub values: Vec<Vec<f64>>,
}

impl WitnessComplex {
    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.values.iter().map(Vec::len).sum()
    }
    /// Whether there is none.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// The kd-tree pays off once a row is a small part of the landmark set
/// (measured in wasm on uniform clouds, k = 8: between 30 and 100).
const TREE_THRESHOLD: usize = 64;

type Entry = (u32, f64);

/// Per witness, the landmarks in ascending (distance, id) order,
/// materialized as far as read (`NearestLandmarkRows`).
struct Rows<'a> {
    pts: &'a [f64],
    dim: usize,
    num_landmarks: usize,
    landmark_coords: Vec<f64>,
    tree: Option<KdTree>,
    knn: Vec<Neighbor>,
    all: Vec<Entry>,
    width: usize,
    base: Vec<Entry>,
    size: Vec<u32>,
    overflow_of: Vec<i32>,
    overflow: Vec<Vec<Entry>>,
}

impl<'a> Rows<'a> {
    fn new(
        pts: &'a [f64],
        dim: usize,
        landmarks: &[u32],
        initial_width: usize,
    ) -> Result<Self, Error> {
        let n = pts.len() / dim;
        let num_landmarks = landmarks.len();
        let mut landmark_coords =
            memory_phase::capacity_vec!(num_landmarks * dim, (num_landmarks) as u64 * (dim) as u64);
        for &lm in landmarks {
            landmark_coords.extend_from_slice(&pts[lm as usize * dim..(lm as usize + 1) * dim]);
        }
        let tree = if (dim == 2 || dim == 3) && num_landmarks > TREE_THRESHOLD {
            Some(KdTree::new(&landmark_coords, num_landmarks, dim)?)
        } else {
            None
        };
        let width = initial_width.max(1).min(num_landmarks);
        let mut rows = Rows {
            pts,
            dim,
            num_landmarks,
            landmark_coords,
            tree,
            knn: Vec::new(),
            all: Vec::new(),
            width,
            base: memory_phase::capacity_repeat!((0, 0.0), n * width, (n) as u64 * (width) as u64),
            size: memory_phase::capacity_repeat!(width as u32, n, (n) as u64),
            overflow_of: memory_phase::capacity_repeat!(-1, n, (n) as u64),
            overflow: Vec::new(),
        };
        let mut out = memory_phase::capacity_repeat!((0, 0.0), width, (width) as u64);
        for w in 0..n {
            rows.fill(w, width, &mut out)?;
            rows.base[w * width..(w + 1) * width].copy_from_slice(&out);
        }
        Ok(rows)
    }

    #[inline(always)]
    fn row(&self, w: usize) -> &[Entry] {
        let o = self.overflow_of[w];
        if o < 0 {
            &self.base[w * self.width..(w + 1) * self.width]
        } else {
            &self.overflow[o as usize]
        }
    }

    /// Whether witness `w`'s row has an entry `i`; materializes it.
    #[inline(always)]
    fn has(&mut self, w: usize, i: usize) -> bool {
        if i >= self.num_landmarks {
            return false;
        }
        if i >= self.size[w] as usize {
            self.grow(w, i + 1);
        }
        true
    }

    #[inline(always)]
    fn id(&self, w: usize, i: usize) -> u32 {
        self.row(w)[i].0
    }

    #[inline(always)]
    fn dist2(&self, w: usize, i: usize) -> f64 {
        self.row(w)[i].1
    }

    fn grow(&mut self, w: usize, need: usize) {
        let count = need.max(2 * self.size[w] as usize).min(self.num_landmarks);
        let mut out = memory_phase::capacity_repeat!((0, 0.0), count, (count) as u64);
        self.fill(w, count, &mut out)
            .expect("the same query was validated on the initial fill");
        let o = self.overflow_of[w];
        if o < 0 {
            self.overflow_of[w] = self.overflow.len() as i32;
            self.overflow.push(out);
        } else {
            self.overflow[o as usize] = out;
        }
        self.size[w] = count as u32;
    }

    /// The `count` nearest landmarks of witness `w`, ascending (dist2, id).
    fn fill(&mut self, w: usize, count: usize, out: &mut [Entry]) -> Result<(), Error> {
        let dim = self.dim;
        let q = &self.pts[w * dim..(w + 1) * dim];
        if let Some(tree) = &self.tree {
            tree.knn_into(q, count, &mut self.knn)?;
            for (o, h) in out.iter_mut().zip(&self.knn) {
                *o = (h.index as u32, h.dist2);
            }
            return Ok(());
        }
        if 2 * count >= self.num_landmarks {
            // A long row: sort them all, by (distance, id), a strict total
            // order on these entries (finite or +inf distances).
            self.all.clear();
            for k in 0..self.num_landmarks {
                let l = &self.landmark_coords[k * dim..(k + 1) * dim];
                self.all.push((k as u32, dist2(q, l)));
            }
            self.all
                .sort_unstable_by(|a, b| compare_key(a.1, a.0 as usize, b.1, b.0 as usize));
            out.copy_from_slice(&self.all[..count]);
            return Ok(());
        }
        // A short row: the `count` best so far, sorted; landmarks come in
        // ascending id, so a later one at an equal distance goes after.
        let mut kept = 0usize;
        for k in 0..self.num_landmarks {
            let l = &self.landmark_coords[k * dim..(k + 1) * dim];
            let d = dist2(q, l);
            let mut at;
            if kept < count {
                at = kept;
                kept += 1;
            } else if d < out[count - 1].1 {
                at = count - 1;
            } else {
                continue;
            }
            while at > 0 && d < out[at - 1].1 {
                out[at] = out[at - 1];
                at -= 1;
            }
            out[at] = (k as u32, d);
        }
        Ok(())
    }
}

/// The complex under construction (`SimplexStore`): records appended in
/// first-witnessed order per dimension, found through an open-addressing
/// table keyed by the sorted landmark ids (the table decides nothing about
/// the output).
struct Store {
    vertex_present: Vec<bool>,
    vertex_index: Vec<u32>,
    tables: Vec<(Vec<u32>, usize)>,
    out: WitnessComplex,
    total: usize,
    max_simplices: usize,
}

impl Store {
    fn new(num_landmarks: usize, max_simplices: usize) -> Self {
        Store {
            vertex_present: memory_phase::capacity_repeat!(
                false,
                num_landmarks,
                (num_landmarks) as u64
            ),
            vertex_index: memory_phase::capacity_repeat!(0, num_landmarks, (num_landmarks) as u64),
            tables: Vec::new(),
            out: WitnessComplex {
                vertices: vec![Vec::new()],
                values: vec![Vec::new()],
            },
            total: 0,
            max_simplices,
        }
    }

    #[inline(always)]
    fn hash(v: &[u32]) -> usize {
        let mut h: u64 = 0x9e37_79b9_7f4a_7c15u64 ^ v.len() as u64;
        for &x in v {
            h ^= u64::from(x);
            h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9u64);
            h ^= h >> 31;
        }
        (h ^ (h >> 29)) as usize
    }

    fn find(&self, v: &[u32]) -> Option<usize> {
        let m = v.len();
        if m == 1 {
            let x = v[0] as usize;
            return self.vertex_present[x].then(|| self.vertex_index[x] as usize);
        }
        if m >= self.tables.len() || self.tables[m].1 == 0 {
            return None;
        }
        let (slots, mask) = (&self.tables[m].0, self.tables[m].1);
        let keys = &self.out.vertices[m - 1];
        let mut s = Self::hash(v) & mask;
        loop {
            let r = slots[s];
            if r == 0 {
                return None;
            }
            let at = (r - 1) as usize;
            if crate::slices::same(&keys[at * m..(at + 1) * m], v) {
                return Some(at);
            }
            s = (s + 1) & mask;
        }
    }

    #[inline(always)]
    fn value(&self, m: usize, record: usize) -> f64 {
        self.out.values[m - 1][record]
    }

    /// Adds the simplex, or lowers its value when `f` is strictly smaller.
    fn insert(&mut self, v: &[u32], f: f64) -> Result<(), Error> {
        let m = v.len();
        if m == 1 {
            let x = v[0] as usize;
            if !self.vertex_present[x] {
                self.counted()?;
                self.vertex_present[x] = true;
                self.vertex_index[x] = self.out.values[0].len() as u32;
                self.out.vertices[0].push(v[0]);
                self.out.values[0].push(f);
            } else {
                let g = &mut self.out.values[0][self.vertex_index[x] as usize];
                if *g > f {
                    *g = f;
                }
            }
            return Ok(());
        }
        if m >= self.tables.len() {
            memory_phase::capacity_resize!(self.tables, m + 1, (m) as u64 + 1u64, (Vec::new(), 0));
        }
        if self.out.values.len() < m {
            memory_phase::capacity_resize!(self.out.vertices, m, (m) as u64, Vec::new());
            memory_phase::capacity_resize!(self.out.values, m, (m) as u64, Vec::new());
        }
        if 2 * (self.out.values[m - 1].len() + 1) > self.tables[m].0.len() {
            let cap = (2 * self.tables[m].0.len()).max(16);
            self.rehash(m, cap);
        }
        let mask = self.tables[m].1;
        let mut s = Self::hash(v) & mask;
        loop {
            let r = self.tables[m].0[s];
            if r == 0 {
                self.counted()?;
                self.out.vertices[m - 1].extend_from_slice(v);
                self.out.values[m - 1].push(f);
                self.tables[m].0[s] = self.out.values[m - 1].len() as u32;
                return Ok(());
            }
            let at = (r - 1) as usize;
            if crate::slices::same(&self.out.vertices[m - 1][at * m..(at + 1) * m], v) {
                let g = &mut self.out.values[m - 1][at];
                if *g > f {
                    *g = f;
                }
                return Ok(());
            }
            s = (s + 1) & mask;
        }
    }

    /// One more record, within the budget.
    fn counted(&mut self) -> Result<(), Error> {
        self.total += 1;
        if self.total > self.max_simplices {
            return Err(too_many("the witness complex", self.total));
        }
        Ok(())
    }

    fn rehash(&mut self, m: usize, cap: usize) {
        let mut slots = memory_phase::capacity_repeat!(0u32, cap, (cap) as u64);
        let mask = cap - 1;
        let keys = &self.out.vertices[m - 1];
        for r in 0..self.out.values[m - 1].len() {
            let mut s = Self::hash(&keys[r * m..(r + 1) * m]) & mask;
            while slots[s] != 0 {
                s = (s + 1) & mask;
            }
            slots[s] = (r + 1) as u32;
        }
        self.tables[m] = (slots, mask);
    }

    fn take(mut self) -> WitnessComplex {
        while self.out.values.len() > 1 && self.out.values.last().is_some_and(Vec::is_empty) {
            self.out.values.pop();
            self.out.vertices.pop();
        }
        if self.out.values.len() == 1 && self.out.values[0].is_empty() {
            self.out.values.clear();
            self.out.vertices.clear();
        }
        self.out
    }
}

/// The simplex being grown, kept sorted (`WorkingSimplex`).
#[derive(Default)]
struct Working {
    sorted: Vec<u32>,
}

impl Working {
    fn push(&mut self, id: u32) {
        let mut at = self.sorted.len();
        self.sorted.push(id);
        while at > 0 && self.sorted[at - 1] > id {
            self.sorted[at] = self.sorted[at - 1];
            at -= 1;
        }
        self.sorted[at] = id;
    }

    fn pop(&mut self, id: u32) {
        if let Some(at) = self.sorted.iter().position(|&x| x == id) {
            self.sorted.remove(at);
        }
    }
}

/// Whether every facet of `s` is in the complex; if so `value` is raised to
/// the largest facet value (`facets_present`).
fn facets_present(s: &[u32], value: &mut f64, store: &Store, facet: &mut Vec<u32>) -> bool {
    let m = s.len();
    if m == 1 {
        return true;
    }
    for omit in 0..m {
        facet.clear();
        facet.extend(
            s.iter()
                .enumerate()
                .filter(|&(i, _)| i != omit)
                .map(|(_, &x)| x),
        );
        match store.find(facet) {
            None => return false,
            Some(r) => {
                let f = store.value(m - 1, r);
                if f > *value {
                    *value = f;
                }
            }
        }
    }
    true
}

struct Round<'r, 'a> {
    rows: &'r mut Rows<'a>,
    store: Store,
    alpha2: f64,
    simplex: Working,
    facet: Vec<u32>,
    w: usize,
    witnessed: bool,
}

impl Round<'_, '_> {
    /// The k-simplices witness `w` a-witnesses, each entered at
    /// max(rel_w, its facets' values) or lowered to that. Whether `w`
    /// a-witnessed at least one with all its facets present.
    fn run(&mut self, w: usize, k: usize) -> Result<bool, Error> {
        self.w = w;
        self.witnessed = false;
        let size = k + 1;
        // First skipped position g = 0, 1, ..., size - 1: positions 0 .. g - 1
        // (grown one at a time), then size - g positions after g. A prefix
        // not in the complex rules out every larger g and the full prefix.
        let mut taken = 0usize;
        let mut prefix_present = true;
        for g in 0..size {
            if !self.rows.has(w, g) {
                break;
            }
            if g > 0 {
                let id = self.rows.id(w, g - 1);
                self.simplex.push(id);
                taken += 1;
                if self.store.find(&self.simplex.sorted).is_none() {
                    prefix_present = false;
                    break;
                }
            }
            let m = self.rows.dist2(w, g);
            self.extend(g + 1, size - g, m)?;
        }
        // The first `size` positions: nothing skipped, rel 0 (allowed unless
        // a is NaN: D - NaN <= +inf is false).
        if prefix_present
            && taken + 1 == size
            && self.rows.has(w, size - 1)
            && self.rows.dist2(w, size - 1) - self.alpha2 <= f64::INFINITY
        {
            let last = self.rows.id(w, size - 1);
            self.simplex.push(last);
            self.offer(0.0)?;
            self.simplex.pop(last);
        }
        for p in (0..taken).rev() {
            let id = self.rows.id(w, p);
            self.simplex.pop(id);
        }
        Ok(self.witnessed)
    }

    /// Adds `remaining` positions from `start` on, each within the
    /// relaxation of `m` (the distance at the first skipped position).
    fn extend(&mut self, start: usize, remaining: usize, m: f64) -> Result<(), Error> {
        let mut p = start;
        while self.rows.has(self.w, p) {
            let d = self.rows.dist2(self.w, p);
            if !(d - self.alpha2 <= m) {
                break; // and so is every later position
            }
            let landmark = self.rows.id(self.w, p);
            self.simplex.push(landmark);
            if remaining == 1 {
                self.offer(if d > m { d - m } else { 0.0 })?;
            } else if self.store.find(&self.simplex.sorted).is_some() {
                self.extend(p + 1, remaining - 1, m)?;
            }
            self.simplex.pop(landmark);
            p += 1;
        }
        Ok(())
    }

    fn offer(&mut self, rel: f64) -> Result<(), Error> {
        let mut value = rel;
        if !facets_present(
            &self.simplex.sorted,
            &mut value,
            &self.store,
            &mut self.facet,
        ) {
            return Ok(());
        }
        self.witnessed = true;
        self.store.insert(&self.simplex.sorted, value)
    }
}

/// The number of simplices of the complex when a relaxation of
/// `max_alpha_square` witnesses every set of landmarks: when it is at least
/// twice the squared diagonal of the points' bounding box (every squared
/// distance is at most that diagonal, with room for its rounding), every
/// witness a-witnesses every set, and the complex is the skeleton of the
/// simplex on the landmarks up to `max_simplex_dimension`: the sum of
/// `C(landmarks, k + 1)`, saturating. `None` when the relaxation is smaller
/// or the diagonal overflows.
fn full_skeleton_size(
    points: &[f64],
    dim: usize,
    landmarks: usize,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> Option<u64> {
    let mut diagonal = 0.0f64;
    for c in 0..dim {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in points.chunks_exact(dim) {
            lo = lo.min(p[c]);
            hi = hi.max(p[c]);
        }
        let extent = hi - lo;
        diagonal += extent * extent;
    }
    // An infinite diagonal (squared distances that may overflow) decides
    // nothing: the enumeration's comparisons are then those of infinities.
    if !diagonal.is_finite() || !(max_alpha_square >= 2.0 * diagonal) {
        return None;
    }
    let top = (max_simplex_dimension as u64).min(landmarks as u64);
    let (mut total, mut choose) = (0u64, 1u64);
    for k in 1..=top + 1 {
        if k > landmarks as u64 {
            break;
        }
        // C(L, k) = C(L, k - 1) * (L - k + 1) / k, exact in 128 bits.
        let next = u128::from(choose) * u128::from(landmarks as u64 - k + 1) / u128::from(k);
        choose = u64::try_from(next).unwrap_or(u64::MAX);
        total = total.saturating_add(choose);
    }
    Some(total)
}

/// Landmarks by farthest-point sampling from index 0, then witness
/// enumeration at `a = max_alpha_square`, up to `max_simplex_dimension`.
/// More than `max_simplices` simplices is refused while they are found.
pub fn witness_complex(
    points: &[f64],
    dim: usize,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
    max_simplices: usize,
) -> Result<WitnessComplex, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(17);
    let invalid = |m: &str| Err(Error::InvalidInput(m.to_string()));
    if dim == 0 {
        return invalid("euclidean_weak_witness_complex: dim must be positive");
    }
    if points.len() % dim != 0 {
        return invalid("euclidean_weak_witness_complex: points length must be a multiple of dim");
    }
    if num_landmarks < 1 {
        return invalid("euclidean_weak_witness_complex: num_landmarks must be at least 1");
    }
    let n = points.len() / dim;
    if n < 1 {
        return invalid("euclidean_weak_witness_complex: need at least 1 point");
    }
    if max_alpha_square < 0.0 {
        return invalid("weak_witness_complex: squared relaxation parameter must be non-negative");
    }
    if max_simplex_dimension < 0 {
        return invalid("weak_witness_complex: max_simplex_dimension must be non-negative");
    }
    if points.iter().any(|x| !x.is_finite()) {
        return invalid("euclidean_weak_witness_complex: coordinates must be finite");
    }
    let landmarks = choose_n_farthest_points(points, dim, num_landmarks as usize, 0)
        .expect("validated point array contains point zero");
    if let Some(count) = full_skeleton_size(
        points,
        dim,
        landmarks.len(),
        max_alpha_square,
        max_simplex_dimension,
    ) {
        // Every set of landmarks is witnessed: the complex is the whole
        // skeleton, refused now rather than after every witness has
        // enumerated its simplices up to the budget.
        if count > max_simplices as u64 {
            return Err(too_many(
                "the witness complex",
                count.min(usize::MAX as u64) as usize,
            ));
        }
    }
    // Eight entries per row cover what the enumeration reads up to dimension
    // 3 on typical clouds; rows that need more grow on demand.
    let mut rows = Rows::new(points, dim, &landmarks, 8)
        .expect("landmarks and queries come from the validated finite points");
    let mut round = Round {
        rows: &mut rows,
        store: Store::new(landmarks.len(), max_simplices),
        alpha2: max_alpha_square,
        simplex: Working::default(),
        facet: Vec::new(),
        w: 0,
        witnessed: false,
    };
    // Witnesses still witnessing, in input order.
    let mut active: Vec<usize> = memory_phase::capacity_collect!(0..n);
    let mut k = 0usize;
    while !active.is_empty() && k <= max_simplex_dimension as usize {
        let mut kept = 0;
        for i in 0..active.len() {
            let w = active[i];
            if round.run(w, k)? {
                active[kept] = w;
                kept += 1;
            }
        }
        active.truncate(kept);
        k += 1;
    }
    Ok(round.store.take())
}

/// The witness complex as the module's `witnessComplex` builds it:
/// argument checks, then [`witness_complex`]
/// with the explicit complex's limit ([`MAX_SIMPLICES`]), then the explicit
/// complex in the documented order (records by dimension in the order first
/// witnessed, [`Monotonicity::Keep`]). The explicit complex's own refusals
/// (none can occur on the builder's output) carry `invalid input: ` in
/// front.
pub fn witness_complex_checked(
    points: &[f64],
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> Result<Complex, Error> {
    if dimension <= 0 {
        return Err(Error::InvalidInput(format!(
            "Dimension must be positive, got {dimension}"
        )));
    }
    let dim = dimension as usize;
    if points.len() % dim != 0 {
        return Err(Error::InvalidInput(format!(
            "Points length must be multiple of dimension, got {} points with dimension {dimension}",
            points.len()
        )));
    }
    let n = points.len() / dim;
    if n < 1 {
        return Err(Error::InvalidInput(format!(
            "Need at least 1 point for Euclidean witness complex, got {n}"
        )));
    }
    if num_landmarks < 1 {
        return Err(Error::InvalidInput(format!(
            "num_landmarks must be at least 1, got {num_landmarks}"
        )));
    }
    if max_alpha_square < 0.0 {
        return Err(Error::InvalidInput(format!(
            "max_alpha_square must be non-negative, got {}",
            cpp_to_string(max_alpha_square)
        )));
    }
    if max_simplex_dimension < 0 {
        return Err(Error::InvalidInput(format!(
            "max_simplex_dimension must be non-negative, got {max_simplex_dimension}"
        )));
    }
    let complex = witness_complex(
        points,
        dim,
        num_landmarks,
        max_alpha_square,
        max_simplex_dimension,
        MAX_SIMPLICES,
    )?;
    let count = complex.len();
    let total: usize = complex.vertices.iter().map(Vec::len).sum();
    let mut vertices = memory_phase::capacity_vec!(total, (total) as u64);
    let mut offsets = memory_phase::capacity_vec!(count + 1, (count) as u64 + 1u64);
    let mut values = memory_phase::capacity_vec!(count, (count) as u64);
    offsets.push(0u32);
    for (k, (rows, vals)) in complex.vertices.iter().zip(&complex.values).enumerate() {
        for (row, &value) in rows.chunks_exact(k + 1).zip(vals) {
            vertices.extend(row.iter().map(|&x| x as i32));
            offsets.push(vertices.len() as u32);
            values.push(value);
        }
    }
    Complex::from_flat_with(&vertices, &offsets, &values, Monotonicity::Keep)
        .map_err(super::explicit_error)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn xorshift(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / 9007199254740992.0
        }
    }

    /// The definition by brute force over every landmark subset: the
    /// smallest relaxation at which a witness a-witnesses it, raised to its
    /// faces, kept if within `a` and every face is kept.
    fn reference(
        pts: &[f64],
        dim: usize,
        landmarks: usize,
        a: f64,
        cap: usize,
    ) -> std::collections::BTreeMap<Vec<u32>, f64> {
        let lm = choose_n_farthest_points(pts, dim, landmarks, 0).unwrap();
        let n = pts.len() / dim;
        let l = lm.len();
        let d = |w: usize, k: usize| {
            dist2(
                &pts[w * dim..(w + 1) * dim],
                &pts[lm[k] as usize * dim..(lm[k] as usize + 1) * dim],
            )
        };
        let mut out = std::collections::BTreeMap::new();
        for size in 1..=(cap + 1).min(l) {
            for mask in 1u32..(1 << l) {
                if mask.count_ones() as usize != size {
                    continue;
                }
                let s: Vec<u32> = (0..l as u32).filter(|i| mask & (1 << i) != 0).collect();
                let mut best = f64::INFINITY;
                for w in 0..n {
                    let big = s
                        .iter()
                        .map(|&k| d(w, k as usize))
                        .fold(f64::NEG_INFINITY, f64::max);
                    let small = (0..l as u32)
                        .filter(|k| !s.contains(k))
                        .map(|k| d(w, k as usize))
                        .fold(f64::INFINITY, f64::min);
                    if big - a <= small {
                        best = best.min(if big > small { big - small } else { 0.0 });
                    }
                }
                if best == f64::INFINITY {
                    continue;
                }
                let mut value = best;
                let mut closed = true;
                if size > 1 {
                    for omit in 0..size {
                        let f: Vec<u32> = s
                            .iter()
                            .enumerate()
                            .filter(|&(i, _)| i != omit)
                            .map(|(_, &x)| x)
                            .collect();
                        match out.get(&f) {
                            Some(&fv) => value = f64::max(value, fv),
                            None => closed = false,
                        }
                    }
                }
                if closed {
                    out.insert(s, value);
                }
            }
        }
        out
    }

    #[test]
    fn matches_the_definition_by_brute_force() {
        let mut u = xorshift(9);
        for dim in 1..=4usize {
            for &(n, l, a) in &[
                (30usize, 6usize, 0.0f64),
                (40, 8, 0.02),
                (25, 7, 0.3),
                (20, 5, f64::INFINITY),
            ] {
                let pts: Vec<f64> = (0..n * dim).map(|_| u()).collect();
                let c = witness_complex(&pts, dim, l as i32, a, 3, usize::MAX).unwrap();
                let want = reference(&pts, dim, l, a, 3);
                let mut got = std::collections::BTreeMap::new();
                for (k, (rows, vals)) in c.vertices.iter().zip(&c.values).enumerate() {
                    for (row, &v) in rows.chunks_exact(k + 1).zip(vals) {
                        got.insert(row.to_vec(), v);
                    }
                }
                assert_eq!(got.len(), want.len(), "dim {dim} n {n} l {l} a {a}");
                for (s, v) in &want {
                    assert_eq!(got.get(s).map(|x| x.to_bits()), Some(v.to_bits()), "{s:?}");
                }
            }
        }
    }

    #[test]
    fn refusals_have_the_cpp_texts_in_the_cpp_order() {
        let msg = |r: Result<Complex, Error>| match r {
            Err(Error::InvalidInput(m)) => m,
            Err(e) => e.to_string(),
            Ok(_) => "ok".into(),
        };
        let p = [0.0, 1.0, 2.0, 3.0];
        assert_eq!(msg(witness_complex_checked(&p, 1, 1, 0., 0)), "ok");
        assert_eq!(
            msg(witness_complex_checked(&[0.; 26], 1, 26, 0., 25)),
            too_many("the witness complex", (1 << 26) - 1).to_string()
        );
        assert_eq!(
            msg(witness_complex_checked(&p, 0, 1, 0.0, 1)),
            "Dimension must be positive, got 0"
        );
        assert_eq!(
            msg(witness_complex_checked(&p[..3], 2, 1, 0.0, 1)),
            "Points length must be multiple of dimension, got 3 points with dimension 2"
        );
        assert_eq!(
            msg(witness_complex_checked(&[], 2, 1, 0.0, 1)),
            "Need at least 1 point for Euclidean witness complex, got 0"
        );
        assert_eq!(
            msg(witness_complex_checked(&p, 2, 0, -1.0, -1)),
            "num_landmarks must be at least 1, got 0"
        );
        assert_eq!(
            msg(witness_complex_checked(&p, 2, 1, -0.5, -1)),
            "max_alpha_square must be non-negative, got -0.500000"
        );
        assert_eq!(
            msg(witness_complex_checked(&p, 2, 1, 0.5, -1)),
            "max_simplex_dimension must be non-negative, got -1"
        );
        assert_eq!(
            msg(witness_complex_checked(&[0.0, f64::NAN], 2, 1, 0.5, 1)),
            "euclidean_weak_witness_complex: coordinates must be finite"
        );
        // A NaN relaxation allows nothing, not even a vertex.
        assert!(witness_complex(&p, 2, 2, f64::NAN, 2, usize::MAX)
            .unwrap()
            .is_empty());
    }

    #[test]
    fn a_relaxation_that_witnesses_everything_is_refused_up_front_past_the_budget() {
        let mut u = xorshift(9);
        let pts: Vec<f64> = (0..60).map(|_| u()).collect();
        // 20 landmarks to dimension 3: C(20, 1) + ... + C(20, 4) = 6195.
        let full = 20 + 190 + 1140 + 4845;
        for a in [f64::INFINITY, 4.0] {
            let all = witness_complex(&pts, 2, 20, a, 3, usize::MAX).unwrap();
            assert_eq!(all.len(), full);
            assert_eq!(witness_complex(&pts, 2, 20, a, 3, full).unwrap(), all);
            let e = witness_complex(&pts, 2, 20, a, 3, full - 1).unwrap_err();
            assert_eq!(
                e,
                too_many("the witness complex", full),
                "refused before the enumeration, with the whole count"
            );
        }
        assert_eq!(full_skeleton_size(&pts, 2, 20, 1.0, 3), None);
        // Squared distances that overflow: no up-front decision, even at an
        // infinite relaxation.
        assert_eq!(
            full_skeleton_size(&[0.0, 1e155], 1, 2, f64::INFINITY, 1),
            None
        );
        assert_eq!(full_skeleton_size(&pts, 2, 3, f64::INFINITY, 9), Some(7));
    }

    #[test]
    fn the_budget_stops_the_build() {
        let mut u = xorshift(4);
        let pts: Vec<f64> = (0..60).map(|_| u()).collect();
        let all = witness_complex(&pts, 2, 8, f64::INFINITY, 3, usize::MAX).unwrap();
        let e = witness_complex(&pts, 2, 8, f64::INFINITY, 3, all.len() - 1).unwrap_err();
        assert_eq!(e, too_many("the witness complex", all.len()));
        assert_eq!(
            witness_complex(&pts, 2, 8, f64::INFINITY, 3, all.len()).unwrap(),
            all
        );
    }

    /// The lazy rows against the full nearest-landmark table:
    /// read out of order and past the end, every entry has the table's id and
    /// distance bits. The clouds include uniform samples in
    /// dimensions 1, 2, 3 and 5, grids, doubled points, all points equal, tiny
    /// and huge scales, drawn here from xorshift, plus one with more than
    /// `TREE_THRESHOLD` landmarks so the kd-tree path is read too.
    #[test]
    fn rows_are_prefixes_of_the_full_table() {
        use super::super::sampling::nearest_landmark_table;
        let cloud = |n: usize, dim: usize, seed: u64, scale: f64| -> Vec<f64> {
            let mut r = xorshift(seed);
            (0..n * dim).map(|_| r() * scale).collect()
        };
        let grid = |side: usize, dim: usize| -> Vec<f64> {
            let mut out = Vec::new();
            for i in 0..side.pow(dim as u32) {
                let mut k = i;
                for _ in 0..dim {
                    out.push((k % side) as f64);
                    k /= side;
                }
            }
            out
        };
        let mut doubled = cloud(60, 3, 15, 1.0);
        doubled.extend_from_within(..);
        let clouds: Vec<(Vec<f64>, usize, usize)> = vec![
            (cloud(400, 3, 11, 1.0), 3, 40),
            (cloud(400, 2, 12, 1.0), 2, 37),
            (cloud(100, 1, 13, 1.0), 1, 9),
            (cloud(150, 5, 14, 1.0), 5, 20),
            (grid(8, 2), 2, 16),
            (grid(5, 3), 3, 30),
            (doubled, 3, 50),
            (vec![0.0; 30], 3, 4),
            (cloud(300, 3, 16, 1e-6), 3, 25),
            (cloud(300, 3, 17, 1e6), 3, 25),
            (cloud(600, 3, 18, 1.0), 3, 150),
            (cloud(600, 2, 19, 1.0), 2, 100),
        ];
        for (pts, dim, k) in &clouds {
            let landmarks = choose_n_farthest_points(pts, *dim, *k, 0).unwrap();
            let table = nearest_landmark_table(pts, *dim, &landmarks).unwrap();
            let mut rows = Rows::new(pts, *dim, &landmarks, 1).unwrap();
            for (w, want) in table.iter().enumerate() {
                assert!(!rows.has(w, want.len() + 3));
                for i in (0..want.len()).rev() {
                    assert!(rows.has(w, i));
                    assert_eq!(rows.id(w, i), want[i].0, "witness {w} entry {i}");
                    assert_eq!(rows.dist2(w, i).to_bits(), want[i].1.to_bits());
                }
            }
        }
    }
}

#[cfg(test)]
mod store_contracts {
    use super::*;

    #[test]
    fn removing_an_absent_id_keeps_the_sorted_simplex() {
        let mut work = Working::default();
        work.push(4);
        work.push(2);
        work.pop(3);
        assert_eq!(work.sorted, [2, 4]);
    }

    #[test]
    fn a_refused_insert_does_not_leave_a_partial_simplex() {
        let mut store = Store::new(2, 2);
        assert_eq!(store.find(&[0, 1]), None);
        store.insert(&[0], 0.).unwrap();
        store.insert(&[1], 0.).unwrap();
        assert_eq!(
            store.insert(&[0, 1], 1.),
            Err(too_many("the witness complex", 3))
        );
        assert_eq!(store.find(&[0, 1]), None);
        let out = store.take();
        assert_eq!(out.vertices, [vec![0, 1]]);
        assert_eq!(out.values, [vec![0., 0.]]);
        let mut empty = Store::new(1, 0);
        assert_eq!(
            empty.insert(&[0], 0.),
            Err(too_many("the witness complex", 1))
        );
        assert!(empty.take().values.is_empty());
    }

    #[test]
    fn refusal_while_enumerating_the_neighbours() {
        // With squared diameter one and relaxation one every nonempty subset qualifies.
        let pts = [0., 0.25, 0.75, 1.];
        for budget in 0..15 {
            assert_eq!(
                witness_complex(&pts, 1, 4, 1., 3, budget),
                Err(too_many("the witness complex", budget + 1))
            );
        }
        assert_eq!(witness_complex(&pts, 1, 4, 1., 3, 15).unwrap().len(), 15);
    }

    #[test]
    fn the_tree_rejects_a_nonfinite_landmark_or_query() {
        let ids: Vec<u32> = (0..65).collect();
        let mut pts = [0.; 132];
        pts[131] = f64::NAN;
        assert!(
            matches!(Rows::new(&pts,2,&ids,1),Err(Error::InvalidInput(m)) if m.contains("KDTree"))
        );
        pts[0] = f64::NAN;
        assert!(
            matches!(Rows::new(&pts,2,&ids,1),Err(Error::InvalidInput(m)) if m.contains("KDTree"))
        );
    }
}
