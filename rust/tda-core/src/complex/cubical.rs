//! Every cell of a T-construction cubical complex, in GUDHI's bitmap order.
//!
//! The grid has extents `shape[0], ..., shape[D - 1]`, `shape[0]` the
//! fastest-varying axis of `values` (one value per top-dimensional cell). The
//! cells are numbered as GUDHI's `Bitmap_cubical_complex` numbers them: the
//! bitmap has `2 * shape[i] + 1` positions along axis `i`, axis 0 fastest; a
//! cell's dimension is the number of its odd coordinates, and the top cell of
//! pixel `(p_0, ..., p_(D-1))` sits at `(2 p_0 + 1, ..., 2 p_(D-1) + 1)`.
//!
//! Values: a top cell carries its pixel's value; every other cell the
//! smallest value of the top cells containing it (GUDHI's
//! `impose_lower_star_filtration`). Order: by value, then dimension, then
//! bitmap position (GUDHI's `is_before_in_filtration` for this complex), a
//! filtration order since a face's value is never above its cofaces'.
//!
//! Method: pixels are sorted by (value, index); walking them in that order,
//! each pixel claims the cells of its closure (`3^D` of them) not claimed
//! yet, so every cell is claimed by a pixel of smallest value, the first such
//! pixel in index order. The cells claimed by one run of equal values are
//! then sorted by (dimension, position). Cost: one sort of the pixels plus
//! `3^D` lookups per pixel; no comparison sort of the cells.
//!
//! Signed zeros: `-0` and `+0` are equal values, so they order alike, but a
//! cell whose smallest cofaces carry both signs gets the sign GUDHI's
//! `impose_lower_star_filtration` leaves on it: the first smallest coface in
//! that function's breadth-first visiting order. When the grid holds both
//! signs of zero the values are taken from a transcription of that function
//! (`gudhi_lower_star`), cell for cell; otherwise they cannot differ.

use super::{alloc, radix_sort_fallible, with_capacity};
use crate::sort::f64_key;
use crate::Error;

/// The cells of a cubical complex, in GUDHI's bitmap order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CubicalCells {
    /// Bitmap position of each cell.
    pub cells: Vec<u32>,
    /// Dimension of each cell.
    pub dims: Vec<u8>,
    /// Value of each cell (non-decreasing).
    pub values: Vec<f64>,
}

/// All cells of the T-construction complex of `values` on a grid of extents
/// `shape` (axis 0 fastest), in GUDHI's bitmap order (see the module
/// documentation). Values must not be NaN.
pub fn cubical_cells(shape: &[usize], values: &[f64]) -> Result<CubicalCells, Error> {
    if shape.is_empty() {
        return Err(Error::InvalidInput(
            "the grid needs at least one axis".into(),
        ));
    }
    let mut pixels = 1usize;
    let mut total = 1u64;
    let mut mult = Vec::with_capacity(shape.len());
    for (i, &s) in shape.iter().enumerate() {
        if s == 0 {
            return Err(Error::InvalidInput(format!("extent {i} is 0")));
        }
        pixels = pixels
            .checked_mul(s)
            .ok_or_else(|| Error::TooLarge("grid size overflows".into()))?;
        mult.push(total);
        total = total
            .checked_mul(2 * s as u64 + 1)
            .ok_or_else(|| Error::TooLarge("cell count overflows".into()))?;
    }
    if pixels != values.len() {
        return Err(Error::InvalidInput(format!(
            "{} values for a grid of {pixels} cells",
            values.len()
        )));
    }
    if total > u64::from(u32::MAX) {
        return Err(Error::TooLarge(format!(
            "the complex has {total} cells; cell positions are 32-bit"
        )));
    }
    if let Some(i) = values.iter().position(|v| v.is_nan()) {
        return Err(Error::InvalidInput(format!("value {i} is NaN")));
    }
    let total = total as usize;
    let d = shape.len();

    // Closure offsets: every vector in {-1, 0, 1}^D, with the dimension of
    // the cell it reaches (the number of zero entries).
    let mut count = 1usize;
    for _ in 0..d {
        count = count
            .checked_mul(3)
            .ok_or_else(|| Error::TooLarge("too many axes".into()))?;
    }
    let mut deltas: Vec<i64> = with_capacity(count)?;
    let mut delta_dims: Vec<u8> = with_capacity(count)?;
    let mut digit = vec![0u8; d];
    for _ in 0..count {
        let mut delta = 0i64;
        let mut dim = 0u8;
        for a in 0..d {
            match digit[a] {
                0 => dim += 1,
                1 => delta -= mult[a] as i64,
                _ => delta += mult[a] as i64,
            }
        }
        deltas.push(delta);
        delta_dims.push(dim);
        for x in digit.iter_mut() {
            *x += 1;
            if *x < 3 {
                break;
            }
            *x = 0;
        }
    }

    // Pixels by (value, index).
    let mut keys: Vec<u64> = with_capacity(pixels)?;
    let mut order: Vec<u32> = with_capacity(pixels)?;
    for (i, &v) in values.iter().enumerate() {
        keys.push(f64_key(v));
        order.push(i as u32);
    }
    radix_sort_fallible(&mut keys, &mut order)?;

    let mut claimed = alloc(total.div_ceil(64), 0u64)?;
    let mut out = CubicalCells {
        cells: with_capacity(total)?,
        dims: with_capacity(total)?,
        values: with_capacity(total)?,
    };
    let mut group: Vec<(u64, f64)> = Vec::new();
    let mut coord = vec![0usize; d];
    let mut at = 0usize;
    while at < pixels {
        let key = keys[at];
        let mut end = at;
        group.clear();
        while end < pixels && keys[end] == key {
            let p = order[end] as usize;
            let v = values[p];
            // Bitmap position of the pixel's top cell.
            let mut rest = p;
            for (a, c) in coord.iter_mut().enumerate() {
                *c = rest % shape[a];
                rest /= shape[a];
            }
            let mut top = 0i64;
            for a in 0..d {
                top += (2 * coord[a] as i64 + 1) * mult[a] as i64;
            }
            for (k, &delta) in deltas.iter().enumerate() {
                let cell = (top + delta) as usize;
                let (word, bit) = (cell / 64, 1u64 << (cell % 64));
                if claimed[word] & bit == 0 {
                    claimed[word] |= bit;
                    group.push(((u64::from(delta_dims[k]) << 32) | cell as u64, v));
                }
            }
            end += 1;
        }
        group.sort_unstable_by_key(|&(k, _)| k);
        for &(k, v) in &group {
            out.cells.push(k as u32);
            out.dims.push((k >> 32) as u8);
            out.values.push(v);
        }
        at = end;
    }
    debug_assert_eq!(out.cells.len(), total);
    let (mut neg_zero, mut pos_zero) = (false, false);
    for &v in values {
        if v == 0.0 {
            if v.is_sign_negative() {
                neg_zero = true;
            } else {
                pos_zero = true;
            }
        }
    }
    if neg_zero && pos_zero {
        let data = gudhi_lower_star(shape, &mult, values, total)?;
        for (i, &c) in out.cells.iter().enumerate() {
            out.values[i] = data[c as usize];
        }
    }
    Ok(out)
}

/// Every cell's value as GUDHI 3.11's
/// `Bitmap_cubical_complex_base::impose_lower_star_filtration` assigns it
/// (include/gudhi/Bitmap_cubical_complex_base.h, MIT): the top cells hold the
/// values, every other cell starts at `+inf`; level by level from the top
/// cells (in pixel order), each cell lowers each facet, in
/// `get_boundary_of_a_cell` order, to its own value when that is strictly
/// smaller, and the facets not seen before form the next level in the order
/// first seen. Only the sign of a zero can come out differently from the
/// claiming walk above.
fn gudhi_lower_star(
    shape: &[usize],
    mult: &[u64],
    values: &[f64],
    total: usize,
) -> Result<Vec<f64>, Error> {
    let d = shape.len();
    let mut data = alloc(total, f64::INFINITY)?;
    let mut seen = alloc(total, false)?;
    let mut level: Vec<usize> = with_capacity(values.len())?;
    let mut coord = vec![0usize; d];
    for (p, &v) in values.iter().enumerate() {
        let mut rest = p;
        let mut top = 0usize;
        for (a, c) in coord.iter_mut().enumerate() {
            *c = rest % shape[a];
            rest /= shape[a];
            top += (2 * *c + 1) * mult[a] as usize;
        }
        data[top] = v;
        level.push(top);
    }
    let mut next: Vec<usize> = Vec::new();
    while !level.is_empty() {
        next.clear();
        for &cell in &level {
            // get_boundary_of_a_cell: axes from the last to the first; along
            // an odd axis the pair (-m, +m), or (+m, -m) after an odd number
            // of odd axes.
            let mut odd_so_far = 0usize;
            let mut rest = cell;
            let mut facets = [0usize; 2 * 64];
            let mut nf = 0usize;
            for a in (0..d).rev() {
                let m = mult[a] as usize;
                let position = rest / m;
                rest %= m;
                if position % 2 == 1 {
                    let (first, second) = if odd_so_far % 2 == 1 {
                        (cell + m, cell - m)
                    } else {
                        (cell - m, cell + m)
                    };
                    facets[nf] = first;
                    facets[nf + 1] = second;
                    nf += 2;
                    odd_so_far += 1;
                }
            }
            let value = data[cell];
            for &b in &facets[..nf] {
                if data[b] > value {
                    data[b] = value;
                }
                if !seen[b] {
                    seen[b] = true;
                    next.push(b);
                }
            }
        }
        core::mem::swap(&mut level, &mut next);
    }
    Ok(data)
}
