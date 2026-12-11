//! The diagram-only view owns the incidence tables and values. The alpha
//! builder's lexicographic row order breaks ties after vertex storage is freed.

use super::{alpha_filtration_flat, flatten::Flattened, order, threshold, FiltrationOrder};
use crate::{persistence::FilteredCells, Error};

struct Boundary {
    order: FiltrationOrder,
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
    let (f, flattened) = alpha_filtration_flat(coords, flat_tolerance)?;
    let base = order::bases(&f)?;
    drop(f.simplices);
    let (_, ids) = order::sorted_ids(
        &f.values,
        f.dimension,
        &base,
        threshold(max_squared_radius),
        3,
    )?;
    let rank = order::ranks(base[4] as usize, &ids);
    let dims = memory_phase::capacity_collect!(ids
        .iter()
        .map(|&id| FiltrationOrder::locate_in(&base, id).0 as u8));
    let order = FiltrationOrder {
        base,
        rank,
        order: ids,
    };
    Ok((
        Boundary {
            order,
            dims,
            values: f.values,
            facets: f.facets,
        },
        flattened,
    ))
}

impl FilteredCells for Boundary {
    fn num_cells(&self) -> u32 {
        self.order.order.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        self.dims[k as usize] as u32
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        let (d, i) = self.order.locate(self.order.order[k as usize]);
        self.values[d][i]
    }

    #[inline]
    fn facets<'a>(&'a self, k: u32, buf: &'a mut Vec<u32>) -> &'a [u32] {
        let (d, i) = self.order.locate(self.order.order[k as usize]);
        buf.clear();
        if d > 0 {
            let width = d + 1;
            let row = &self.facets[d][i * width..(i + 1) * width];
            let below = self.order.base[d - 1] as usize;
            buf.extend(
                row.iter()
                    .rev()
                    .map(|&j| self.order.rank[below + j as usize]),
            );
        }
        buf
    }
}
