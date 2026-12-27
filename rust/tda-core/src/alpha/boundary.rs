//! What the alpha calls return beside or without a diagram: the simplices as
//! rows ([`AlphaRows`]) and the ordered boundary ([`AlphaBoundary`]).
//!
//! The boundary owns the incidence tables and values. The alpha builder's
//! lexicographic row order breaks ties after vertex storage is freed.

use super::{
    alpha_filtration_flat, flatten::ProjectionInfo, order, threshold, values, Bulk, Filtration,
    FiltrationOrder, FlatSimplices, Values,
};
use crate::persistence::{validate_coefficient_field, Diagram, FilteredCells};
use crate::Error;

/// An owned filtered boundary for diagram-only weighted alpha persistence.
pub struct AlphaBoundary {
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
    relative_projection_tolerance: Option<f64>,
) -> Result<(AlphaBoundary, Option<ProjectionInfo>), Error> {
    let (f, projection_info) = alpha_filtration_flat(coords, relative_projection_tolerance)?;
    ordered_boundary(f, threshold(max_squared_radius), false).map(|view| (view, projection_info))
}

/// The simplices of an alpha complex up to its cutoff, as rows in the
/// documented filtration order.
pub struct AlphaRows {
    /// Row `i` of dimension `d` has the id `base[d] + i`.
    base: [u32; 5],
    /// The ids in the filtration order.
    order: Vec<u32>,
    /// By dimension the vertex tuples and the values.
    labels: [Vec<u32>; 4],
    values: [Vec<f64>; 4],
    vertex_entries: u32,
}

impl AlphaRows {
    /// Those of value `cutoff` and less among the simplices that have in
    /// dimension `d` the vertex tuples `labels[d]`, each ascending, in any
    /// order, and the values `values[d]`.
    pub(super) fn new(
        labels: [Vec<u32>; 4],
        values: [Vec<f64>; 4],
        cutoff: f64,
    ) -> Result<AlphaRows, Error> {
        let base = order::bases(std::array::from_fn(|d| values[d].len()));
        let order = base.and_then(|base| {
            let tuple = |d: usize, i: u32| {
                let row = labels[d][i as usize * (d + 1)..].iter().take(d + 1);
                row.fold(0, |tuple, &v| tuple << 32 | u128::from(v))
            };
            let ties = |d: usize, list: &mut [u32]| {
                order::sort_ties(list, |i| values[d][i as usize], |i| tuple(d, i));
            };
            ids_in_order(&base, &values, cutoff, &ties).map(|order| (base, order))
        });
        order.and_then(|(base, order)| {
            let width = |&id: &u32| FiltrationOrder::locate_in(&base, id).0 as u64 + 1;
            let entries = csr_vertex_count(order.iter().map(width).sum());
            entries.map(|vertex_entries| AlphaRows {
                base,
                order,
                labels,
                values,
                vertex_entries,
            })
        })
    }

    /// The concatenated length of the vertex tuples.
    pub fn vertex_entries(&self) -> u32 {
        self.vertex_entries
    }

    /// Vertex tuples, each ascending, and binary64 filtration values.
    pub fn rows(&self) -> impl ExactSizeIterator<Item = (&[u32], f64)> {
        self.order.iter().map(|&id| {
            let (d, i) = FiltrationOrder::locate_in(&self.base, id);
            let w = d + 1;
            (&self.labels[d][i * w..(i + 1) * w], self.values[d][i])
        })
    }

    /// By dimension and number the place in the filtration order (for the
    /// simplices up to the cutoff).
    pub(super) fn ranks(&self) -> [Vec<u32>; 4] {
        let mut ranks = self
            .values
            .each_ref()
            .map(|values| memory_phase::capacity_repeat!(0u32, values.len(), values.len() as u64));
        for (&id, rank) in self.order.iter().zip(0..) {
            let (d, i) = FiltrationOrder::locate_in(&self.base, id);
            ranks[d][i] = rank;
        }
        ranks
    }

    /// The rows as flat arrays.
    pub fn flat(&self) -> FlatSimplices {
        FlatSimplices::of(self.rows(), self.vertex_entries as usize)
    }

    /// The highest dimension of a row.
    pub(super) fn dimension(&self) -> usize {
        // (Ids ascend with the dimension.)
        let last = self.order.iter().max();
        last.map_or(0, |&id| FiltrationOrder::locate_in(&self.base, id).0)
    }
}

/// The alpha complex up to the cutoff, as [`super::Bulk::flat`] of
/// [`super::alpha_bulk_flat`] gives it, without the tables of faces: the call
/// for the simplices alone. For points that span space they are read off the
/// triangulation (`diagram.rs`).
///
/// # Errors
///
/// Those of [`super::alpha_bulk_flat`].
pub fn alpha_complex(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
) -> Result<(AlphaRows, Option<ProjectionInfo>), Error> {
    let limit = threshold(max_squared_radius);
    let (values, projection_info) = values(coords, relative_projection_tolerance)?;
    let rows = match values {
        Values::OnCells(complex) => complex.rows(limit),
        Values::InTables(f) => AlphaRows::new(f.simplices, f.values, limit),
    };
    rows.map(|rows| (rows, projection_info))
}

/// The fused diagram and flat complex in the documented filtration order.
pub struct AlphaDiagramAndComplex {
    /// Persistence of the reported simplices.
    pub diagram: Diagram,
    /// The simplices, in the same order as the diagram input.
    pub complex: AlphaRows,
    /// Flattening applied to the input, if requested and applicable.
    pub projection_info: Option<ProjectionInfo>,
}

impl AlphaDiagramAndComplex {
    /// The concatenated length of the vertex tuples in the returned complex.
    pub fn vertex_entries(&self) -> u32 {
        self.complex.vertex_entries()
    }

    /// Vertex tuples and binary64 filtration values in the same order as the diagram input.
    pub fn rows(&self) -> impl ExactSizeIterator<Item = (&[u32], f64)> {
        self.complex.rows()
    }
}

/// Return the diagram and the same flat complex as [`super::Bulk::flat`]. For
/// points that span space both are read off the triangulation (`diagram.rs`).
pub fn alpha_diagram_and_complex(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
    field: i32,
) -> Result<AlphaDiagramAndComplex, Error> {
    let limit = threshold(max_squared_radius);
    let (values, projection_info) = values(coords, relative_projection_tolerance)?;
    let both = match values {
        Values::OnCells(complex) => {
            validate_coefficient_field(field)?;
            complex.diagram_and_rows(field as u32, limit)
        }
        Values::InTables(filtration) => {
            ordered_boundary(filtration, limit, true).and_then(|view| assemble(view, field))
        }
    };
    both.map(|(diagram, complex)| AlphaDiagramAndComplex {
        diagram,
        complex,
        projection_info,
    })
}

/// The diagram of a boundary that keeps the vertex labels, and its simplices.
/// Only the original vertex labels are retained during reduction. Higher
/// simplex tuples can be recovered from their already emitted facets in
/// filtration order.
fn assemble(mut view: AlphaBoundary, field: i32) -> Result<(Diagram, AlphaRows), Error> {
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
    vertex_entries.map(|vertex_entries| {
        let complex = AlphaRows {
            base: view.base,
            order: view.ids,
            labels: view.facets,
            values: view.values,
            vertex_entries,
        };
        (diagram, complex)
    })
}

pub(super) fn ordered_boundary(
    mut f: Filtration,
    cutoff: f64,
    keep_vertex_labels: bool,
) -> Result<AlphaBoundary, Error> {
    let base = order::bases(std::array::from_fn(|d| f.count(d)))?;
    free_labels(&mut f, keep_vertex_labels);
    // (Its rows are in lexicographic order.)
    let order = ids_in_order(&base, &f.values, cutoff, &|_, _| ())?;
    let rank = order::ranks(base[4] as usize, &order);
    Ok(in_place(f, FiltrationOrder { base, order, rank }))
}

/// Frees the vertex tuples; those of the vertices may stay, as `facets[0]`.
fn free_labels(f: &mut Filtration, keep_vertex_labels: bool) {
    let [vertices, ..] = core::mem::take(&mut f.simplices);
    if keep_vertex_labels {
        f.facets[0] = vertices;
    }
}

/// The boundary in the arrays of the filtration.
fn in_place(mut f: Filtration, order: FiltrationOrder) -> AlphaBoundary {
    let FiltrationOrder { base, order, rank } = order;
    // Translate each incidence once while the inverse permutation exists.
    // Reversal gives the reducer its documented orientation and makes a
    // boundary lookup a borrowed slice in the original incidence allocation.
    for d in 1..=3 {
        let below = base[d - 1] as usize;
        for (i, row) in f.facets[d].chunks_exact_mut(d + 1).enumerate() {
            for j in row.iter_mut() {
                *j = rank[below + *j as usize];
                // The order must place even equal-valued facets before their coface.
                debug_assert!(
                    rank[base[d] as usize + i] == FiltrationOrder::ABSENT
                        || *j < rank[base[d] as usize + i]
                );
            }
            row.reverse();
        }
    }
    drop(rank);
    let dims = memory_phase::capacity_collect!(order
        .iter()
        .map(|&id| FiltrationOrder::locate_in(&base, id).0 as u8));
    AlphaBoundary {
        base,
        ids: order,
        dims,
        values: f.values,
        facets: f.facets,
    }
}

impl Bulk {
    /// The diagram of [`Self::persistence`] and, if they are to be kept, the
    /// simplices, for a complex that is not needed afterwards: reduced in its
    /// own arrays, over Z/2 with shorter columns.
    ///
    /// # Errors
    ///
    /// Those of [`Self::persistence`].
    pub fn into_persistence(
        mut self,
        field: i32,
        keep_simplices: bool,
    ) -> Result<(Diagram, Option<AlphaRows>), Error> {
        free_labels(&mut self.filtration, keep_simplices);
        let view = in_place(self.filtration, self.order);
        if keep_simplices {
            assemble(view, field).map(|(diagram, rows)| (diagram, Some(rows)))
        } else {
            view.into_diagram(field).map(|diagram| (diagram, None))
        }
    }
}

/// Offsets in a published flat complex are u32 on both hosts.
fn csr_vertex_count(total: u64) -> Result<u32, Error> {
    u32::try_from(total)
        .map_err(|_| Error::TooLarge("alpha complex vertex offsets exceed u32".into()))
}

impl AlphaBoundary {
    /// Consume the complex so its incidence tables are released before packing pairs.
    pub fn into_diagram(self, field: i32) -> Result<Diagram, Error> {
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

/// The ids of the simplices of value `cutoff` and less by value and, where it
/// is equal, by dimension. In one dimension those of equal value stay in the
/// order of `values`; `ties` may give the sorted list another.
fn ids_in_order(
    base: &[u32; 5],
    values: &[Vec<f64>; 4],
    cutoff: f64,
    ties: &dyn Fn(usize, &mut [u32]),
) -> Result<Vec<u32>, Error> {
    let (mut nan, mut count) = (0, 0);
    for &v in values.iter().flatten() {
        nan += usize::from(v.is_nan());
        count += usize::from(v <= cutoff);
    }
    if nan != 0 {
        return Err(order::nan_values(nan));
    }
    // (Allocated first, as it stays: what is freed later is in one piece.)
    let mut ids = memory_phase::capacity_vec!(count, count as u64);
    let lists: [Vec<u32>; 4] = std::array::from_fn(|d| {
        let mut list = value_order(&values[d], cutoff);
        ties(d, &mut list);
        list
    });
    // The next of each list, with the key of its value.
    let key = |d: usize, at: usize| match lists[d].get(at) {
        Some(&i) => order::order_key(values[d][i as usize]),
        None => u64::MAX,
    };
    let mut next = [0; 4];
    let mut keys: [u64; 4] = std::array::from_fn(|d| key(d, 0));
    for _ in 0..count {
        let d = (1..4).fold(0, |least, d| if keys[d] < keys[least] { d } else { least });
        ids.push(base[d] + lists[d][next[d]]);
        next[d] += 1;
        keys[d] = key(d, next[d]);
    }
    Ok(ids)
}

/// The places of the values up to `cutoff`, in the order of the values, equal
/// ones as they come. Sorts only these u32 places; the keys are read from the
/// value array.
pub(super) fn value_order(values: &[f64], cutoff: f64) -> Vec<u32> {
    let places = 0..values.len() as u32;
    let mut ids = memory_phase::capacity_vec!(values.len(), values.len() as u64);
    ids.extend(places.filter(|&i| values[i as usize] <= cutoff));
    if ids.len() <= 4096 {
        let mut keys: Vec<u64> = memory_phase::capacity_collect!(ids
            .iter()
            .map(|&id| order::order_key(values[id as usize])));
        crate::sort::radix_sort_by_key(&mut keys, &mut ids);
        return ids;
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
    ids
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
    let mut f = Filtration {
        dimension: 0,
        ..Default::default()
    };
    f.simplices[0] = vec![0];
    f.values[0] = vec![f64::NAN];
    assert_eq!(
        ordered_boundary(f, 1., false).err(),
        Some(order::nan_values(1))
    );
    let empty = ordered_boundary(Filtration::default(), 1., true).unwrap();
    let (diagram, rows) = assemble(empty, 2).unwrap();
    assert!(diagram.is_empty());
    assert_eq!((rows.vertex_entries(), rows.rows().len()), (0, 0));
    #[cfg(target_pointer_width = "64")]
    {
        let mut over = Filtration {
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
