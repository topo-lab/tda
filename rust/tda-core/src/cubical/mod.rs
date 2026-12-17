//! Sublevel-set persistence of images and volumes.
//!
//! * 2D, **T-construction** (values on pixels, lower cells take the minimum
//!   of their cofaces; GUDHI's `Bitmap_cubical_complex` with top-dimensional
//!   cells): the sublevel set at `t` is the union of the closed pixels with
//!   value `<= t`. H0 is union-find over pixels in increasing order with
//!   8-connectivity (closed squares sharing a corner touch). H1 is computed
//!   by Alexander duality: the complement is the union of the open pixels
//!   above `t` plus the exterior, connected through shared edges
//!   (4-connectivity), so a union-find in *decreasing* order with an exterior
//!   node gives, at each merge of a younger component (smaller top value) at
//!   pixel `p`, the H1 pair `(f(p), top)`.
//! * 2D, **V-construction** (values on vertices, cells take the maximum of
//!   their vertices, i.e. the lower-star filtration): the same with the
//!   connectivities swapped, 4 for H0 and 8 for the dual.
//! * 3D, T-construction: H0 by union-find over the cells, H2 by duality
//!   with 6-connectivity and an exterior node, H1 by persistent cohomology
//!   over Z/p on the cubical cells (`cells3d.rs`).
//!
//! Union-find and duality do not depend on the coefficient field, so the 2D
//! diagrams and H0, H2 of volumes hold for every field; H1 of a volume can
//! depend on it and takes a modulus.
//!
//! Pixels are totally ordered by (value, index), which refines the
//! filtration; the elder rule uses that order. The diagram does not depend
//! on the refinement, so it equals GUDHI's exactly, values included (they
//! are the input doubles).
//!
//! The grids are padded by one cell on every side so that neighbour
//! offsets need no bounds checks: padding never joins H0 sweeps and is the
//! exterior in the dual sweeps.
//!
//! Grids with any other number of axes (1, or 4 to [`MAX_AXES`]):
//! [`cubical_nd`], every cell of the T-construction
//! ([`crate::complex::cubical_cells`]) reduced by
//! [`crate::persistence::persistence_diagram_auto`].
//! [`cubical_persistence`] takes a grid with any number of axes, as the npm
//! package's `cubicalPersistence`.

mod cells3d;

use crate::complex::cubical_cells;
use crate::persistence::{
    persistence_diagram_auto, validate_coefficient_field, CubicalView, Diagram,
};
use crate::sort::radix_sort;
use crate::{Error, Pair};

/// Which cells carry the input values in 2D.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Construction {
    /// Values on top-dimensional cells (pixels); GUDHI's default.
    #[default]
    T,
    /// Values on vertices (lower-star filtration).
    V,
}

/// IEEE total order key (`-0.0 < +0.0`), exactly invertible.
#[inline(always)]
fn total_key(v: f64) -> u64 {
    let b = v.to_bits();
    if b >> 63 == 1 {
        !b
    } else {
        b | (1 << 63)
    }
}

#[inline(always)]
fn from_total_key(k: u64) -> f64 {
    f64::from_bits(if k >> 63 == 1 { k & !(1 << 63) } else { !k })
}

const OUTSIDE: u32 = u32::MAX;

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

/// Sorted values and padded cell indices, plus the rank of each padded cell
/// (`OUTSIDE` on the padding).
pub(super) struct Sorted {
    pub(super) vals: Vec<f64>,
    pub(super) order: Vec<u32>,
    pub(super) rank: Vec<u32>,
}

fn validate(values: &[f64], dims: &[usize]) -> Result<usize, Error> {
    let mut n = 1usize;
    let mut padded = 1usize;
    for &d in dims {
        if d == 0 {
            return Err(Error::InvalidInput("every extent must be positive".into()));
        }
        n = n.checked_mul(d).ok_or_else(|| {
            Error::TooLarge(
                "the grid has more cells than a size can count; use a smaller image or volume"
                    .into(),
            )
        })?;
        padded = d
            .checked_add(2)
            .and_then(|extent| padded.checked_mul(extent))
            .ok_or_else(|| {
                Error::TooLarge(
                    "the grid has more cells than a size can count; use a smaller image or volume"
                        .into(),
                )
            })?;
    }
    if padded >= u32::MAX as usize {
        return Err(Error::TooLarge(format!("{n} cells")));
    }
    if values.len() != n {
        return Err(Error::InvalidInput(format!(
            "expected {n} values for extents {dims:?}, got {}",
            values.len()
        )));
    }
    if let Some(i) = values.iter().position(|v| v.is_nan()) {
        return Err(Error::InvalidInput(format!("value {i} is NaN")));
    }
    Ok(padded)
}

/// Sorts cells of a `dims` grid (x fastest) and lays the ranks out on the
/// padded grid.
fn sort_padded(values: &[f64], dims: &[usize], padded: usize) -> Sorted {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let n = values.len();
    let mut keys = memory_phase::capacity_vec!(n, (n) as u64);
    let mut order = memory_phase::capacity_vec!(n, (n) as u64);
    let (w, h) = (dims[0], dims.get(1).copied().unwrap_or(1));
    let depth = dims.get(2).copied().unwrap_or(1);
    let (w2, h2) = (w + 2, h + 2);
    let mut i = 0usize;
    for z in 0..depth {
        let zoff = if dims.len() == 3 {
            (z + 1) * w2 * h2
        } else {
            0
        };
        for y in 0..h {
            let row = zoff + (y + 1) * w2 + 1;
            for x in 0..w {
                keys.push(total_key(values[i]));
                order.push((row + x) as u32);
                i += 1;
            }
        }
    }
    radix_sort(&mut keys, &mut order);
    let mut rank = memory_phase::capacity_repeat!(OUTSIDE, padded, (padded) as u64);
    for (r, &p) in order.iter().enumerate() {
        rank[p as usize] = r as u32;
    }
    let vals = memory_phase::capacity_collect!(keys.into_iter().map(from_total_key));
    Sorted { vals, order, rank }
}

#[cfg(test)]
pub(super) fn sort_padded_for_tests(values: &[f64], dims: &[usize]) -> Sorted {
    let padded = validate(values, dims).expect("valid");
    sort_padded(values, dims, padded)
}

/// Union-find in decreasing order over the complement, with the padding as
/// one exterior component: the top-dimensional pairs by duality.
fn sweep_down(s: &Sorted, offsets: &[isize], dim: u32, out: &mut Vec<Pair>) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    // Every padding cell points at padding cell 0, the exterior root.
    let mut parent = memory_phase::capacity_repeat!(0u32, s.rank.len(), (s.rank.len()) as u64);
    for (r, &p) in s.order.iter().enumerate().rev() {
        let r = r as u32;
        parent[p as usize] = p;
        for &off in offsets {
            let q = (p as isize + off) as u32;
            if s.rank[q as usize] <= r {
                continue; // not yet in the complement
            }
            let a = find(&mut parent, p);
            let b = find(&mut parent, q);
            if a == b {
                continue;
            }
            // Roots are the first (highest) cell of their component; the
            // exterior has rank OUTSIDE and is never the younger.
            let (young, old) = if s.rank[a as usize] < s.rank[b as usize] {
                (a, b)
            } else {
                (b, a)
            };
            let top = s.vals[s.rank[young as usize] as usize];
            let birth = s.vals[r as usize];
            if top > birth {
                out.push(Pair {
                    dim,
                    birth,
                    death: top,
                });
            }
            parent[young as usize] = old;
        }
    }
}

/// The 8 neighbours of a pixel in ring order (N, NE, E, SE, S, SW, W, NW).
/// Consecutive ring cells share an edge, so two consecutive cells that are
/// both already in the sublevel set (or both in the complement) are already
/// in one component: per pixel, one union per *run* of present neighbours
/// suffices (at most 4 instead of 8).
fn ring_2d(w2: isize) -> [isize; 8] {
    [-w2, -w2 + 1, 1, w2 + 1, w2, w2 - 1, -1, -w2 - 1]
}

/// For each 8-bit mask of present ring cells, the ring positions to union
/// with: one per run of consecutive present cells (8-connectivity), or one
/// edge neighbour per run that contains one (4-connectivity; diagonal cells
/// only relay).
struct RingTable {
    reps: [[u8; 4]; 256],
    len: [u8; 256],
}

impl RingTable {
    fn new(eight: bool) -> Self {
        let mut t = RingTable {
            reps: [[0; 4]; 256],
            len: [0; 256],
        };
        for mask in 0..256usize {
            let on = |i: usize| mask >> (i % 8) & 1 == 1;
            if mask == 0xFF {
                t.reps[mask][0] = 0;
                t.len[mask] = 1;
                continue;
            }
            // Start just after an absent cell so runs do not wrap.
            let start = (0..8).find(|&i| !on(i)).map_or(0, |i| i + 1);
            let mut k = 0usize;
            let mut i = 0;
            while i < 8 {
                let p = (start + i) % 8;
                if !on(p) {
                    i += 1;
                    continue;
                }
                // A run from p.
                let mut rep: Option<usize> = None;
                while i < 8 && on((start + i) % 8) {
                    let q = (start + i) % 8;
                    if eight || q % 2 == 0 {
                        rep.get_or_insert(q);
                    }
                    i += 1;
                }
                if let Some(r) = rep {
                    t.reps[mask][k] = r as u8;
                    k += 1;
                }
            }
            t.len[mask] = k as u8;
        }
        t
    }
}

/// Union-find in increasing order (H0), 8- or 4-connectivity, with the ring
/// shortcut. Roots are the oldest cell of their component (elder rule).
fn sweep_up_2d(s: &Sorted, w2: isize, eight: bool, out: &mut Vec<Pair>) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    let ring = ring_2d(w2);
    let table = RingTable::new(eight);
    let mut parent = memory_phase::capacity_repeat!(0u32, s.rank.len(), (s.rank.len()) as u64);
    for (r, &p) in s.order.iter().enumerate() {
        let r = r as u32;
        let mut mask = 0usize;
        for (j, &off) in ring.iter().enumerate() {
            mask |= ((s.rank[(p as isize + off) as usize] < r) as usize) << j;
        }
        let n = table.len[mask] as usize;
        if n == 0 {
            parent[p as usize] = p;
            continue;
        }
        // The new pixel is the youngest cell: it joins its first neighbour's
        // component without a pair.
        let reps = &table.reps[mask];
        let mut root = find(&mut parent, (p as isize + ring[reps[0] as usize]) as u32);
        parent[p as usize] = root;
        for &j in &reps[1..n] {
            let b = find(&mut parent, (p as isize + ring[j as usize]) as u32);
            if b == root {
                continue;
            }
            let (young, old) = if s.rank[root as usize] > s.rank[b as usize] {
                (root, b)
            } else {
                (b, root)
            };
            let birth = s.vals[s.rank[young as usize] as usize];
            let death = s.vals[r as usize];
            if death > birth {
                out.push(Pair {
                    dim: 0,
                    birth,
                    death,
                });
            }
            parent[young as usize] = old;
            root = old;
        }
    }
    out.push(Pair {
        dim: 0,
        birth: s.vals[0],
        death: f64::INFINITY,
    });
}

/// Union-find in decreasing order over the complement (H1 by duality), with
/// the padding as the exterior and the ring shortcut.
fn sweep_down_2d(s: &Sorted, w2: isize, eight: bool, out: &mut Vec<Pair>) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    let ring = ring_2d(w2);
    let table = RingTable::new(eight);
    let mut parent = memory_phase::capacity_repeat!(0u32, s.rank.len(), (s.rank.len()) as u64);
    for (r, &p) in s.order.iter().enumerate().rev() {
        let r = r as u32;
        let mut mask = 0usize;
        for (j, &off) in ring.iter().enumerate() {
            mask |= ((s.rank[(p as isize + off) as usize] > r) as usize) << j;
        }
        let n = table.len[mask] as usize;
        if n == 0 {
            parent[p as usize] = p;
            continue;
        }
        let reps = &table.reps[mask];
        let mut root = find(&mut parent, (p as isize + ring[reps[0] as usize]) as u32);
        parent[p as usize] = root;
        for &j in &reps[1..n] {
            let b = find(&mut parent, (p as isize + ring[j as usize]) as u32);
            if b == root {
                continue;
            }
            // Elder = larger rank (the exterior has rank OUTSIDE).
            let (young, old) = if s.rank[root as usize] < s.rank[b as usize] {
                (root, b)
            } else {
                (b, root)
            };
            let top = s.vals[s.rank[young as usize] as usize];
            let birth = s.vals[r as usize];
            if top > birth {
                out.push(Pair {
                    dim: 1,
                    birth,
                    death: top,
                });
            }
            parent[young as usize] = old;
            root = old;
        }
    }
}

/// Persistence of a 2D image (`values` row-major, x fastest). Returns the
/// off-diagonal H0 and H1 pairs; the one essential class is H0.
pub fn cubical_2d(
    values: &[f64],
    width: usize,
    height: usize,
    construction: Construction,
) -> Result<Vec<Pair>, Error> {
    let padded = validate(values, &[width, height])?;
    let s = sort_padded(values, &[width, height], padded);
    let w2 = (width + 2) as isize;
    let t = construction == Construction::T;
    let mut out = Vec::new();
    sweep_up_2d(&s, w2, t, &mut out);
    sweep_down_2d(&s, w2, !t, &mut out);
    Ok(out)
}

fn offsets_3d(w2: isize, h2: isize, all: bool) -> Vec<isize> {
    let mut v = Vec::new();
    for dz in -1isize..=1 {
        for dy in -1isize..=1 {
            for dx in -1isize..=1 {
                let nz = (dx != 0) as u32 + (dy != 0) as u32 + (dz != 0) as u32;
                if nz == 0 || (!all && nz != 1) {
                    continue;
                }
                v.push(dz * w2 * h2 + dy * w2 + dx);
            }
        }
    }
    v
}

/// Persistence of a 3D volume, T-construction (values on voxels, x
/// fastest, then y, then z), with coefficients in Z/`modulus` (a prime up to
/// 2^31 - 1, [`crate::MAX_MODULUS`]; only H1 can depend on it). Returns the off-diagonal H0, H1 and H2
/// pairs.
pub fn cubical_3d(
    values: &[f64],
    width: usize,
    height: usize,
    depth: usize,
    modulus: u32,
) -> Result<Vec<Pair>, Error> {
    crate::field::check_modulus(modulus)?;
    let padded = validate(values, &[width, height, depth])?;
    let s = sort_padded(values, &[width, height, depth], padded);
    let (w2, h2) = ((width + 2) as isize, (height + 2) as isize);
    let mut out = Vec::new();
    cells3d::h0_h1(
        &s.vals,
        &s.order,
        &s.rank,
        [width, height, depth],
        modulus,
        &mut out,
    );
    sweep_down(&s, &offsets_3d(w2, h2, false), 2, &mut out);
    Ok(out)
}

/// Most axes of a grid [`cubical_nd`] takes: a cell has `3^d` faces and
/// cofaces to visit, `3^16` (about 43 million) at 16 axes.
pub const MAX_AXES: usize = 16;

/// Persistence of a grid with any number of axes, T-construction, over
/// Z/`coeff_field` (a prime up to 2^31 - 1): every cell of the cubical
/// complex ([`cubical_cells`]: extents `shape`, axis 0 fastest in `values`)
/// read by [`CubicalView`] and reduced by [`persistence_diagram_auto`].
/// Homology in every dimension up to the number of axes; the pairs in the
/// reducer's order. What the npm package's `cubicalPersistence` computes
/// for grids that are neither 2D nor 3D.
///
/// # Errors
///
/// In this order: [`Error::InvalidInput`] "A cubical grid can have at most
/// 16 axes, got {d}" and "coefficient field must be a prime, got {p}"; then
/// the refusals of [`cubical_cells`] (no axis, an extent of 0, a length
/// other than the product of the extents, a NaN value, more than 2^32 - 1
/// cells).
pub fn cubical_nd(shape: &[usize], values: &[f64], coeff_field: i32) -> Result<Diagram, Error> {
    if shape.len() > MAX_AXES {
        return Err(Error::InvalidInput(format!(
            "A cubical grid can have at most {MAX_AXES} axes, got {}",
            shape.len()
        )));
    }
    validate_coefficient_field(coeff_field)?;
    let cells = cubical_cells(shape, values)?;
    let view = CubicalView::new(shape, &cells)?;
    persistence_diagram_auto(&view, coeff_field)
}

/// Sublevel-set persistence of a grid with any number of axes, as the npm
/// package's `cubicalPersistence(image, { construction, coeff })`: `shape`
/// the extents with axis 0 fastest in `values` (npm's `image.shape`
/// reversed), over Z/`coeff_field` (npm's `coeff`, default 2), with
/// `construction` (npm's default [`Construction::T`]; [`Construction::V`]
/// takes two axes only).
///
/// The field is checked first. Then two axes: [`cubical_2d`] (the field does
/// not change the diagram); three: [`cubical_3d`]; any other number up to
/// [`MAX_AXES`]: [`cubical_nd`]. npm's `minPersistence` (default 0) is
/// [`crate::min_persistence::keeps_pair`] applied to the pairs.
///
/// ```
/// use topolab_tda::cubical::{cubical_persistence, Construction};
///
/// // A 3 x 3 image whose centre is higher than its ring: the ring encloses a
/// // loop from 0 until the centre fills it at 5.
/// let image = [0.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0];
/// let pairs = cubical_persistence(&[3, 3], &image, Construction::T, 2)?;
/// assert!(pairs.iter().any(|p| p.dim == 1 && p.birth == 0.0 && p.death == 5.0));
///
/// // The same image with a fourth axis of extent 1 has the same diagram.
/// let mut four = cubical_persistence(&[3, 3, 1, 1], &image, Construction::T, 2)?;
/// let mut two = pairs.clone();
/// for d in [&mut four, &mut two] {
///     d.sort_by(|a, b| (a.dim, a.birth, a.death).partial_cmp(&(b.dim, b.birth, b.death)).unwrap());
/// }
/// assert_eq!(four, two);
/// # Ok::<(), topolab_tda::Error>(())
/// ```
///
/// # Errors
///
/// "coefficient field must be a prime, got {p}"; "construction V takes a 2D
/// image (two axes), got {d} axes"; then the refusals of the function
/// called.
pub fn cubical_persistence(
    shape: &[usize],
    values: &[f64],
    construction: Construction,
    coeff_field: i32,
) -> Result<Vec<Pair>, Error> {
    validate_coefficient_field(coeff_field)?;
    match (construction, shape) {
        (_, &[width, height]) => cubical_2d(values, width, height, construction),
        (Construction::V, _) => Err(Error::InvalidInput(format!(
            "construction V takes a 2D image (two axes), got {} axes",
            shape.len()
        ))),
        (Construction::T, &[width, height, depth]) => {
            cubical_3d(values, width, height, depth, coeff_field as u32)
        }
        (Construction::T, _) => Ok(cubical_nd(shape, values, coeff_field)?.to_pairs()),
    }
}

#[test]
fn shape_contracts() {
    let row = |values: &[f64]| cubical_persistence(&[3], values, Construction::T, 3);
    assert_eq!(
        row(&[0., 2.]).unwrap_err(),
        Error::InvalidInput("2 values for a grid of 3 cells".into())
    );
    let mut intervals = row(&[0., 2., 1.]).unwrap();
    intervals.sort_by(|a, b| a.birth.total_cmp(&b.birth));
    assert_eq!(
        intervals
            .iter()
            .map(|p| (p.dim, p.birth, p.death))
            .collect::<Vec<_>>(),
        [(0, 0., f64::INFINITY), (0, 1., 2.)]
    );
    // Count the padding in wider arithmetic. Depending on the
    // pointer width the same shape can exceed usize or only u32.
    for [w, h] in [
        [2, usize::MAX],
        [1, usize::MAX],
        [2, usize::MAX / 2],
        [u32::MAX as usize / 2, 2],
        [1, u32::MAX as usize / 3 - 2],
    ] {
        let padded = (w as u128 + 2) * (h as u128 + 2);
        assert!(padded >= u128::from(u32::MAX));
        let message = if padded > usize::MAX as u128 {
            "the grid has more cells than a size can count; use a smaller image or volume"
                .to_owned()
        } else {
            format!("{} cells", w as u128 * h as u128)
        };
        assert_eq!(validate(&[], &[w, h]), Err(Error::TooLarge(message)));
    }
    assert_eq!(
        cubical_nd(&[1], &[0.], 4).err(),
        Some(Error::InvalidInput(
            "coefficient field must be a prime, got 4".into()
        ))
    );
    assert!(
        matches!(cubical_3d(&[],1,1,1,3),Err(Error::InvalidInput(m)) if m.contains("expected 1"))
    );
    assert!(
        matches!(cubical_nd(&[1;MAX_AXES+1],&[0.],3),Err(Error::InvalidInput(m)) if m.contains("axes"))
    );
    assert!(
        matches!(cubical_persistence(&[1],&[0.],Construction::V,2),Err(Error::InvalidInput(m)) if m.contains("2D"))
    );
    assert!(
        matches!(cubical_persistence(&[1],&[0.],Construction::V,4),Err(Error::InvalidInput(m)) if m.contains("prime"))
    );
}
