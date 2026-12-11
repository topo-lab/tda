//! The diagram-only view owns the incidence tables and values. The alpha
//! builder's lexicographic row order breaks ties after vertex storage is freed.

use super::{alpha_filtration_flat, flatten::Flattened, order, threshold, FiltrationOrder};
use crate::{persistence::FilteredCells, Error};

/// An owned filtered boundary for diagram-only weighted alpha persistence.
pub struct AlphaBoundary {
    base: [u32; 5],
    ids: Vec<u32>,
    dims: Vec<u8>,
    values: Vec<f64>,
    facets: [Vec<u32>; 4],
}

/// Build the filtered boundary for a diagram without retaining vertex tuples.
/// Uses the same flattening, cutoff and tie order as [`super::alpha_bulk_flat`].
pub fn alpha_boundary_flat(
    coords: &[f64],
    max_squared_radius: f64,
    flat_tolerance: Option<f64>,
) -> Result<(AlphaBoundary, Option<Flattened>), Error> {
    let (mut f, flattened) = alpha_filtration_flat(coords, flat_tolerance)?;
    let base = order::bases(&f)?;
    drop(f.simplices);
    let mut values = memory_phase::capacity_vec!(base[4] as usize, u64::from(base[4]));
    for chunk in f.values {
        values.extend_from_slice(&chunk);
    }
    let ids = value_order(&values, threshold(max_squared_radius))?;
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
        AlphaBoundary {
            base,
            ids,
            dims,
            values,
            facets: f.facets,
        },
        flattened,
    ))
}

impl AlphaBoundary {
    /// Consume the complex so its incidence tables are released before packing pairs.
    pub fn into_diagram(self, field: i32) -> Result<crate::persistence::Diagram, Error> {
        crate::persistence::cycle_diagram(&self, field)
    }
}

impl FilteredCells for AlphaBoundary {
    fn is_trusted(&self) -> bool {
        // The owned tables come from the builder. Each omitted vertex gives
        // a distinct facet in the dimension below; rank translation is injective.
        true
    }

    fn num_cells(&self) -> u32 {
        self.ids.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        self.dims[k as usize] as u32
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        self.values[self.ids[k as usize] as usize]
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

/// The id list starts in (dimension, vertex tuple) order. Sort only these
/// u32 ids; keys are read from the single value array used by the reducer.
pub(super) fn value_order(values: &[f64], cutoff: f64) -> Result<Vec<u32>, Error> {
    let mut ids = memory_phase::capacity_vec!(values.len(), values.len() as u64);
    let mut nan = 0;
    for (i, &v) in values.iter().enumerate() {
        if v.is_nan() {
            nan += 1;
        } else if v <= cutoff {
            ids.push(i as u32);
        }
    }
    if nan != 0 {
        return Err(order::nan_values(nan));
    }
    if ids.len() <= 4096 {
        ids.sort_unstable_by_key(|&id| (order::order_key(values[id as usize]), id));
        return Ok(ids);
    }
    // Six 11-bit digits cover a binary64 key. Count them in one pass.
    const RADIX: usize = 2048;
    const PASSES: usize = 6;
    let mut counts = memory_phase::capacity_repeat!(0u32, RADIX * PASSES, (RADIX * PASSES) as u64);
    for &id in &ids {
        let mut key = order::order_key(values[id as usize]);
        for buckets in counts.chunks_exact_mut(RADIX) {
            buckets[(key as usize) & (RADIX - 1)] += 1;
            key >>= 11;
        }
    }
    let mut scratch = memory_phase::capacity_repeat!(0u32, ids.len(), ids.len() as u64);
    for (pass, buckets) in counts.chunks_exact_mut(RADIX).enumerate() {
        if buckets.contains(&(ids.len() as u32)) {
            continue;
        }
        let mut sum = 0;
        for n in buckets.iter_mut() {
            let count = *n;
            *n = sum;
            sum += count;
        }
        for &id in &ids {
            let key = order::order_key(values[id as usize]);
            let slot = &mut buckets[((key >> (pass * 11)) as usize) & (RADIX - 1)];
            scratch[*slot as usize] = id;
            *slot += 1;
        }
        core::mem::swap(&mut ids, &mut scratch);
    }
    Ok(ids)
}
