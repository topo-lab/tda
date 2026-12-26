//! The diagram-only view owns the incidence tables and values. The alpha
//! builder's lexicographic row order breaks ties after vertex storage is freed.

use super::{alpha_filtration_flat, flatten::ProjectionInfo, order, threshold, FiltrationOrder};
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
    relative_projection_tolerance: Option<f64>,
) -> Result<(AlphaBoundary, Option<ProjectionInfo>), Error> {
    build(
        coords,
        max_squared_radius,
        relative_projection_tolerance,
        false,
    )
}

/// The fused diagram and flat complex in the documented filtration order.
pub struct AlphaDiagramAndComplex {
    /// Persistence of the reported simplices.
    pub diagram: crate::persistence::Diagram,
    base: [u32; 5],
    order: Vec<u32>,
    labels: [Vec<u32>; 4],
    values: Vec<f64>,
    vertex_entries: u32,
    /// Flattening applied to the input, if requested and applicable.
    pub projection_info: Option<ProjectionInfo>,
}

impl AlphaDiagramAndComplex {
    /// The concatenated length of the vertex tuples in the returned complex.
    pub fn vertex_entries(&self) -> u32 {
        self.vertex_entries
    }

    /// Vertex tuples and binary64 filtration values in the same order as the diagram input.
    pub fn rows(&self) -> impl ExactSizeIterator<Item = (&[u32], f64)> {
        self.order.iter().map(|&id| {
            let (d, i) = FiltrationOrder::locate_in(&self.base, id);
            let w = d + 1;
            (
                &self.labels[d][i * w..(i + 1) * w],
                self.values[id as usize],
            )
        })
    }
}

/// Return the diagram and the same flat complex as [`super::Bulk::flat`].
/// Retain only the original vertex labels during reduction. Higher simplex
/// tuples can be recovered from their already emitted facets in filtration order.
pub fn alpha_diagram_and_complex(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
    field: i32,
) -> Result<AlphaDiagramAndComplex, Error> {
    let (view, projection_info) = build(
        coords,
        max_squared_radius,
        relative_projection_tolerance,
        true,
    )?;
    assemble(view, projection_info, field)
}

fn assemble(
    mut view: AlphaBoundary,
    projection_info: Option<ProjectionInfo>,
    field: i32,
) -> Result<AlphaDiagramAndComplex, Error> {
    // A site of maximal weight survives every positive cutoff.
    let diagram = crate::persistence::cycle_diagram(&view, field)?;
    let vertex_entries = csr_vertex_count(view.dims.iter().map(|&d| u64::from(d) + 1).sum());
    // Reuse the incidence allocation for sorted vertex tuples, one kept simplex
    // at a time. Its facets precede it in filtration order, so their slots
    // already hold vertex labels. Unkept rows are never visited or referenced.
    for &id in &view.ids {
        let (d, i) = FiltrationOrder::locate_in(&view.base, id);
        if d == 0 {
            continue;
        }
        let (below, above) = view.facets.split_at_mut(d);
        let row = &mut above[0][i * (d + 1)..(i + 1) * (d + 1)];
        let first = (view.ids[row[0] as usize] - view.base[d - 1]) as usize;
        let last = (view.ids[row[d] as usize] - view.base[d - 1]) as usize;
        // The first facet omits the greatest vertex; the last contains it.
        row[..d].copy_from_slice(&below[d - 1][first * d..(first + 1) * d]);
        row[d] = below[d - 1][(last + 1) * d - 1];
    }
    vertex_entries.map(|vertex_entries| AlphaDiagramAndComplex {
        diagram,
        base: view.base,
        order: view.ids,
        labels: view.facets,
        values: view.values,
        vertex_entries,
        projection_info,
    })
}

fn build(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
    keep_vertex_labels: bool,
) -> Result<(AlphaBoundary, Option<ProjectionInfo>), Error> {
    let (f, projection_info) = alpha_filtration_flat(coords, relative_projection_tolerance)?;
    ordered_boundary(f, threshold(max_squared_radius), keep_vertex_labels)
        .map(|view| (view, projection_info))
}

fn ordered_boundary(
    mut f: super::Filtration,
    cutoff: f64,
    keep_vertex_labels: bool,
) -> Result<AlphaBoundary, Error> {
    let base = order::bases(std::array::from_fn(|d| f.count(d)))?;
    if keep_vertex_labels {
        f.facets[0] = core::mem::take(&mut f.simplices[0]);
    }
    drop(f.simplices);
    let mut values = memory_phase::capacity_vec!(base[4] as usize, u64::from(base[4]));
    for chunk in f.values {
        values.extend_from_slice(&chunk);
    }
    let ids = value_order(&values, cutoff)?;
    let rank = order::ranks(base[4] as usize, &ids);
    // Translate each incidence once while the inverse permutation exists.
    // Reversal gives the reducer its documented orientation and makes a
    // boundary lookup a borrowed slice in the original incidence allocation.
    for d in 1..=3 {
        let below = base[d - 1] as usize;
        for (i, row) in f.facets[d].chunks_exact_mut(d + 1).enumerate() {
            for j in row.iter_mut() {
                *j = rank[below + *j as usize];
                // value_order must place even equal-valued facets before their coface.
                debug_assert!(
                    rank[base[d] as usize + i] == FiltrationOrder::ABSENT
                        || *j < rank[base[d] as usize + i]
                );
            }
            row.reverse();
        }
    }
    drop(rank);
    let dims = memory_phase::capacity_collect!(ids
        .iter()
        .map(|&id| FiltrationOrder::locate_in(&base, id).0 as u8));
    Ok(AlphaBoundary {
        base,
        ids,
        dims,
        values,
        facets: f.facets,
    })
}

/// Offsets in a published flat complex are u32 on both hosts.
fn csr_vertex_count(total: u64) -> Result<u32, Error> {
    u32::try_from(total)
        .map_err(|_| Error::TooLarge("alpha complex vertex offsets exceed u32".into()))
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
        let mut keys: Vec<u64> = memory_phase::capacity_collect!(ids
            .iter()
            .map(|&id| order::order_key(values[id as usize])));
        crate::sort::radix_sort_by_key(&mut keys, &mut ids);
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
    // IDs increase by dimension, so a stable run puts faces before cofaces.
    debug_assert!(ids
        .windows(2)
        .all(|pair| { values[pair[0] as usize] != values[pair[1] as usize] || pair[0] < pair[1] }));
    Ok(ids)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn flat_vertex_offsets_cover_the_full_u32_range() {
        assert_eq!(csr_vertex_count(u64::from(u32::MAX)).unwrap(), u32::MAX);
        assert_eq!(
            csr_vertex_count(u64::from(u32::MAX) + 1),
            Err(Error::TooLarge(
                "alpha complex vertex offsets exceed u32".into()
            ))
        );
    }
}

#[test]
fn invalid_and_empty_filtrations() {
    let mut f = super::Filtration {
        dimension: 0,
        ..Default::default()
    };
    f.simplices[0] = vec![0];
    f.values[0] = vec![f64::NAN];
    assert_eq!(
        ordered_boundary(f, 1., false).err(),
        Some(order::nan_values(1))
    );
    let empty = ordered_boundary(super::Filtration::default(), 1., true).unwrap();
    let result = assemble(empty, None, 2).unwrap();
    assert!(result.diagram.is_empty());
    assert_eq!((result.vertex_entries(), result.rows().len()), (0, 0));
    #[cfg(target_pointer_width = "64")]
    {
        let mut over = super::Filtration {
            dimension: 0,
            ..Default::default()
        };
        over.simplices[0] = vec![0; u32::MAX as usize];
        assert_eq!(
            ordered_boundary(over, 1., false).err(),
            Some(order::too_many())
        );
    }
}

#[test]
fn both_output_modes_preserve_validation_and_projection() {
    let p = [
        0.,
        0.,
        0.,
        0.,
        1.,
        0.,
        0.,
        0.,
        0.,
        1.,
        0.,
        0.,
        1.,
        1.,
        1. / 1024.,
        0.,
    ];
    let (view, report) = alpha_boundary_flat(&p, 0., Some(0.01)).unwrap();
    assert_eq!(report.unwrap().rank, 2);
    let both = alpha_diagram_and_complex(&p, 0., Some(0.01), 3).unwrap();
    assert_eq!(both.diagram, view.into_diagram(3).unwrap());
    for (bad, tol) in [(&p[..1], None), (&p[..], Some(-1.)), (&p[..3], Some(0.))] {
        let expected = super::alpha_bulk_flat(bad, 0., tol).unwrap_err();
        assert_eq!(
            alpha_diagram_and_complex(bad, 0., tol, 2).err(),
            Some(expected.clone())
        );
        assert_eq!(alpha_boundary_flat(bad, 0., tol).err(), Some(expected));
    }
    assert_eq!(
        alpha_diagram_and_complex(&p, 0., None, 4).err(),
        Some(Error::InvalidInput(
            "coefficient field must be a prime, got 4".into()
        ))
    );
}
