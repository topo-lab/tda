//! Every cell of a T-construction cubical complex, in bitmap order.
//!
//! The grid has extents `shape[0], ..., shape[D - 1]`, `shape[0]` the
//! fastest-varying axis of `values` (one value per top-dimensional cell). The
//! cells are numbered by their bitmap position (the numbering GUDHI's
//! `Bitmap_cubical_complex` uses too): the bitmap has `2 * shape[i] + 1`
//! positions along axis `i`, axis 0 fastest; a cell's dimension is the
//! number of its odd coordinates, and the top cell of pixel
//! `(p_0, ..., p_(D-1))` sits at `(2 p_0 + 1, ..., 2 p_(D-1) + 1)`.
//!
//! Values (the T-construction): a top cell carries its pixel's value; every
//! other cell the smallest value of the top cells containing it, smallest in
//! the IEEE total order, so a cell whose smallest cofaces carry both signs of
//! zero is at `-0` (the order the 2D and 3D engines of `crate::cubical` sort
//! pixels by). Order: by value (`-0` and `+0` equal), then dimension, then
//! bitmap position, a filtration order since a face's value is never above
//! its cofaces'.
//!
//! Method: pixels are sorted by (value in the total order, index); walking
//! them in that order, each pixel claims the cells of its closure (`3^D` of
//! them) not claimed yet, so every cell is claimed by a pixel of smallest
//! value. The cells claimed by one run of equal values (`-0` and `+0` in one
//! run) are then sorted by (dimension, position). Cost: one sort of the
//! pixels plus `3^D` lookups per pixel; no comparison sort of the cells.

use super::{alloc, radix_sort_fallible, with_capacity};
use crate::sort::f64_total_key;
use crate::Error;

/// The cells of a cubical complex, in bitmap order.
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
/// `shape` (axis 0 fastest), in bitmap order (see the module documentation).
/// Values must not be NaN.
pub fn cubical_cells(shape: &[usize], values: &[f64]) -> Result<CubicalCells, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(8);
    if shape.is_empty() {
        return Err(Error::InvalidInput(
            "the grid needs at least one axis".into(),
        ));
    }
    let mut pixels = 1usize;
    let mut total = 1u64;
    let mut mult = memory_phase::capacity_vec!(shape.len(), (shape.len()) as u64);
    for (i, &s) in shape.iter().enumerate() {
        if s == 0 {
            return Err(Error::InvalidInput(format!("extent {i} is 0")));
        }
        pixels = pixels.checked_mul(s).ok_or_else(|| {
            Error::TooLarge(
                "the grid has more cells than a size can count; use a smaller image or volume"
                    .into(),
            )
        })?;
        mult.push(total);
        // Each axis contributes two faces per pixel and an end face.
        total = (s as u64).checked_mul(2)
            .and_then(|twice| total.checked_mul(twice + 1))
            .ok_or_else(|| Error::TooLarge("the cubical complex has more cells than a size can count; use a smaller image or volume".into()))?;
    }
    if pixels != values.len() {
        return Err(Error::InvalidInput(format!(
            "{} values for a grid of {pixels} cells",
            values.len()
        )));
    }
    if total > u64::from(u32::MAX) {
        return Err(Error::TooLarge(format!(
            "the cubical complex has {total} cells, and cell positions are 32-bit; use a smaller image or volume"
        )));
    }
    if let Some(i) = values.iter().position(|v| v.is_nan()) {
        return Err(Error::InvalidInput(format!("value {i} is NaN")));
    }
    let total = total as usize;
    let d = shape.len();

    // Closure offsets: every vector in {-1, 0, 1}^D, with the dimension of
    // the cell it reaches (the number of zero entries).
    // Every extent is positive, so 3^d <= total <= u32::MAX.
    let count = 3usize.pow(d as u32);
    let mut deltas: Vec<i64> = with_capacity(count)?;
    let mut delta_dims: Vec<u8> = with_capacity(count)?;
    let mut digit = memory_phase::capacity_repeat!(0u8, d, (d) as u64);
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

    // Pixels by (value in the total order, index): the sort is stable.
    let mut keys: Vec<u64> = with_capacity(pixels)?;
    let mut order: Vec<u32> = with_capacity(pixels)?;
    for (i, &v) in values.iter().enumerate() {
        keys.push(f64_total_key(v));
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
    let mut coord = memory_phase::capacity_repeat!(0usize, d, (d) as u64);
    let mut at = 0usize;
    while at < pixels {
        // One run: the pixels of one value, -0 and +0 together (the -0
        // pixels first, so they claim first).
        let run_value = values[order[at] as usize];
        let mut end = at;
        group.clear();
        while end < pixels && values[order[end] as usize] == run_value {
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
    Ok(out)
}

#[test]
fn bitmap_size_contracts() {
    assert!(
        matches!(cubical_cells(&[2,usize::MAX],&[]), Err(Error::TooLarge(m)) if m.starts_with("the grid"))
    );
    assert!(
        matches!(cubical_cells(&[1;21],&[0.]), Err(Error::TooLarge(m)) if m.contains("32-bit"))
    );
    assert!(
        matches!(cubical_cells(&[1;41],&[0.]), Err(Error::TooLarge(m)) if m.contains("more cells"))
    );
    assert!(
        matches!(cubical_cells(&[1,1],&[f64::NAN]),Err(Error::InvalidInput(m)) if m.contains("NaN"))
    );
    #[cfg(target_pointer_width = "64")]
    assert!(
        matches!(cubical_cells(&[usize::MAX],&[]),Err(Error::TooLarge(m)) if m.contains("more cells"))
    );
}
