//! The vineyard of a sequence of images or volumes of one shape: the
//! T-construction cubical complex of the grid, valued by each frame.

use super::{check_rep_request, invalid, vineyard, RepresentativesRequest, Vineyard};
use crate::complex::cubical_cells;
use crate::persistence::{validate_coefficient_field, CubicalView};
use crate::Error;

/// [`vineyard`] of the T-construction cubical complex of a grid of extents
/// `shape` (axis 0 fastest, as [`cubical_cells`] takes it), with `frames[m]`
/// the values of its top-dimensional cells at time `m` (one per pixel, axis
/// 0 fastest), over `Z/coeff`. Every cell of the grid is valued at each frame
/// as [`cubical_cells`] values it there (a top cell by its pixel, every other
/// cell by the smallest value of the top cells containing it), and the
/// homotopy between two frames moves every cell's value on a straight line.
///
/// The cells of the result (`birth_cells`, `death_cells`, and
/// `representatives.cells` when requested) are bitmap positions. The order at
/// time 0 is that of [`cubical_cells`] on `frames[0]`, so the pairing at time
/// 0 is that of the cubical persistence of `frames[0]`.
///
/// Refused: a `coeff` that is not a prime in `[2, 2^31 - 1]` (checked first),
/// what [`cubical_cells`] refuses, no frame, a frame of another length, a
/// value that is not finite, a requested representative time outside
/// `[0, frames.len() - 1]`, a grid of 2^31 cells or more.
pub fn cubical_vineyard(
    shape: &[usize],
    frames: &[&[f64]],
    min_persistence: f64,
    coeff: i32,
    representatives: Option<RepresentativesRequest<'_>>,
) -> Result<Vineyard, Error> {
    validate_coefficient_field(coeff)?;
    let Some(first) = frames.first() else {
        return Err(invalid("at least one frame of values is required".into()));
    };
    check_rep_request(representatives, (frames.len() - 1) as f64)?;
    for (m, f) in frames.iter().enumerate() {
        if f.len() != first.len() {
            return Err(invalid(format!(
                "frame {m} has {} values, frame 0 has {}",
                f.len(),
                first.len()
            )));
        }
        if let Some(i) = f.iter().position(|v| !v.is_finite()) {
            return Err(invalid(format!(
                "frame {m}: the value of pixel {i} is {}; every value must be finite",
                f[i]
            )));
        }
    }
    // The bitmap has prod(2 * s + 1) cells (s >= 1); refuse it before
    // building it.
    let positions = shape.iter().try_fold(1u64, |acc, &s| {
        (s as u64)
            .checked_mul(2)
            .and_then(|e| e.checked_add(1))
            .and_then(|e| acc.checked_mul(e))
    });
    if positions.is_none_or(|p| p > i32::MAX as u64) {
        return Err(Error::TooLarge(format!(
            "the cubical complex of a grid of shape {shape:?} has 2^31 cells or more; a vineyard takes fewer: use smaller images"
        )));
    }
    let cells = cubical_cells(shape, first)?;
    let n = cells.cells.len();
    if n > i32::MAX as usize {
        return Err(Error::TooLarge(format!(
            "the cubical complex has {n} cells; a vineyard takes fewer than 2^31: use smaller images"
        )));
    }
    // Every later frame's values, cell by cell in the order of frame 0.
    let mut at_position = memory_phase::capacity_repeat!(0.0f64, n, (n) as u64);
    let mut later: Vec<Vec<f64>> = Vec::with_capacity(frames.len() - 1);
    for f in &frames[1..] {
        let c = cubical_cells(shape, f)?;
        for (&p, &v) in c.cells.iter().zip(&c.values) {
            at_position[p as usize] = v;
        }
        drop(c);
        later.push(memory_phase::capacity_collect!(cells
            .cells
            .iter()
            .map(|&p| at_position[p as usize])));
    }
    drop(at_position);
    let later: Vec<&[f64]> = later.iter().map(Vec::as_slice).collect();
    let view = CubicalView::new(shape, &cells)?;
    let mut out = vineyard(&view, &later, min_persistence, coeff, representatives)?;
    for c in out.birth_cells.iter_mut() {
        *c = cells.cells[*c as usize];
    }
    for c in out.death_cells.iter_mut() {
        if *c != u32::MAX {
            *c = cells.cells[*c as usize];
        }
    }
    if let Some(reps) = out.representatives.as_mut() {
        reps.remap_cells(&cells.cells);
    }
    Ok(out)
}
