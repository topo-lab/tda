//! The diagram-only view owns the incidence tables and values. The alpha
//! builder's lexicographic row order breaks ties after vertex storage is freed.

use super::{alpha_filtration_flat, flatten::Flattened, order, threshold, FiltrationOrder};
use crate::{persistence::FilteredCells, Error};

struct Boundary {
    base: [u32; 5],
    ids: Vec<u32>,
    dims: Vec<u8>,
    values: [Vec<f64>; 4],
    facets: [Vec<u32>; 4],
}

/// Build the filtered boundary for a diagram without retaining vertex tuples.
/// Uses the same flattening, cutoff and tie order as [`super::alpha_bulk_flat`].
pub fn alpha_boundary_flat(
    coords: &[f64],
    max_squared_radius: f64,
    flat_tolerance: Option<f64>,
) -> Result<(impl FilteredCells, Option<Flattened>), Error> {
    let (mut f, flattened) = alpha_filtration_flat(coords, flat_tolerance)?;
    let base = order::bases(&f)?;
    drop(f.simplices);
    let mut ids = memory_phase::capacity_vec!(base[4] as usize, u64::from(base[4]));
    let limit = threshold(max_squared_radius);
    let mut nan_count = 0;
    for (d, values) in f.values.iter().enumerate() {
        for (i, &value) in values.iter().enumerate() {
            if value.is_nan() {
                nan_count += 1;
            } else if value <= limit {
                ids.push(base[d] + i as u32);
            }
        }
    }
    if nan_count != 0 {
        return Err(order::nan_values(nan_count));
    }
    ids.sort_unstable_by_key(|&id| {
        let (d, i) = FiltrationOrder::locate_in(&base, id);
        (order::order_key(f.values[d][i]), id)
    });
    let rank = order::ranks(base[4] as usize, &ids);
    // Translate each incidence once while the inverse permutation exists.
    // Reversal gives the reducer its documented orientation and makes a
    // boundary lookup a borrowed slice in the original incidence allocation.
    for d in 1..=3 {
        let below = base[d - 1] as usize;
        for row in f.facets[d].chunks_exact_mut(d + 1) {
            for j in row.iter_mut() {
                *j = rank[below + *j as usize];
            }
            row.reverse();
        }
    }
    drop(rank);
    let dims = memory_phase::capacity_collect!(ids
        .iter()
        .map(|&id| FiltrationOrder::locate_in(&base, id).0 as u8));
    Ok((
        Boundary {
            base,
            ids,
            dims,
            values: f.values,
            facets: f.facets,
        },
        flattened,
    ))
}

impl FilteredCells for Boundary {
    fn num_cells(&self) -> u32 {
        self.ids.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        self.dims[k as usize] as u32
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        let (d, i) = FiltrationOrder::locate_in(&self.base, self.ids[k as usize]);
        self.values[d][i]
    }

    #[inline]
    fn facets<'a>(&'a self, k: u32, _: &'a mut Vec<u32>) -> &'a [u32] {
        let (d, i) = FiltrationOrder::locate_in(&self.base, self.ids[k as usize]);
        if d == 0 {
            return &[];
        }
        let width = d + 1;
        &self.facets[d][i * width..(i + 1) * width]
    }
}
