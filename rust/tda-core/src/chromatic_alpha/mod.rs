//! Chromatic Delaunay and alpha complexes in the plane and in space.
//! The vertices retain their input indices. The filtration parameter is
//! squared radius. See Cultrera di Montesano et al., arXiv:2212.03128, §3.
mod arithmetic;
mod mosaic;
mod output;
mod radius;

use crate::alpha::{
    weighted::{alpha_cells, filtration_from_cells},
    FlatSimplices,
};
use crate::geometry::exact_int::{low_exponent, Int};
use crate::Error;
use arithmetic::{cross, diff, dot, Ball};
use std::cmp::Ordering;
use std::collections::HashMap;

const END: u32 = u32::MAX;
type Key = [u32; 6];
struct Cloud {
    points: Vec<[f64; 3]>,
    colors: Vec<usize>,
    groups: Vec<Vec<u32>>,
    neighbors: Vec<Vec<u32>>,
    duplicates: Vec<(u32, u32)>,
    dim: usize,
    exponent: i64,
}

impl Cloud {
    fn approx(&self, i: u32) -> [Ball; 3] {
        self.points[i as usize].map(Ball::new)
    }
    fn exact(&self, i: u32) -> [Int; 3] {
        self.points[i as usize].map(|x| Int::from_f64_at(x, self.exponent))
    }
    fn neighbours(&self, a: u32) -> &[u32] {
        let adjacent = &self.neighbors[a as usize];
        if adjacent.is_empty() {
            // No certified Delaunay graph for this class. Every site is a
            // valid candidate for an exact bisector or an emptiness check.
            &self.groups[self.colors[a as usize]]
        } else {
            adjacent
        }
    }
    fn priority(&self, a: u32, b: u32) -> Ordering {
        let p = &self.points[a as usize];
        let q = &self.points[b as usize];
        q.partial_cmp(p)
            .unwrap()
            .then_with(|| self.colors[b as usize].cmp(&self.colors[a as usize]))
            .then_with(|| a.cmp(&b))
    }
    fn new(coords: &[f64], dim: usize, labels: &[u32]) -> Result<Self, Error> {
        validate_shape(coords, dim, labels)?;
        if coords.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("coordinates must be finite".into()));
        }
        if labels.len() > i32::MAX as usize {
            return Err(Error::TooLarge("vertex index exceeds i32".into()));
        }
        let mut palette = labels.to_vec();
        palette.sort_unstable();
        palette.dedup();
        if dim + palette.len() - 1 > 5 {
            return Err(Error::InvalidInput(format!(
                "{dim}D supports at most {} nonempty colours, got {}",
                6 - dim,
                palette.len()
            )));
        }
        let colors: Vec<_> = labels
            .iter()
            .map(|c| palette.binary_search(c).unwrap())
            .collect();
        let points: Vec<_> = coords
            .chunks_exact(dim)
            .map(|p| [p[0], p[1], *p.get(2).unwrap_or(&0.)])
            .collect();
        let mut groups = vec![Vec::new(); palette.len()];
        for (i, &c) in colors.iter().enumerate() {
            groups[c].push(i as u32);
        }
        let mut neighbors = vec![Vec::new(); labels.len()];
        let mut duplicates = Vec::new();
        for group in &mut groups {
            // Equal positions within one colour represent the same set of
            // the cover. Triangulate the first and attach the others at zero.
            group.sort_unstable_by(|&a, &b| {
                points[a as usize]
                    .partial_cmp(&points[b as usize])
                    .unwrap()
                    .then(a.cmp(&b))
            });
            group.dedup_by(|copy, representative| {
                let equal = points[*copy as usize] == points[*representative as usize];
                if equal {
                    duplicates.push((*representative, *copy));
                }
                equal
            });
            if group.len() < 2 {
                continue;
            }
            let sites: Vec<_> = group
                .iter()
                .flat_map(|&i| {
                    let [x, y, z] = points[i as usize];
                    [x, y, z, 0.]
                })
                .collect();
            let tri = match alpha_cells(&sites) {
                Ok(tri) => tri,
                // The accelerator has a narrower predicate range than the
                // integer-grid mosaic. Keep the exhaustive candidate list.
                Err(Error::InvalidInput(_)) => continue,
                Err(e) => return Err(e),
            };
            let width = tri.rank as usize + 1;
            let point = |i: u32| points[group[i as usize] as usize].map(Ball::new);
            // A flat boundary cell can have an edge which the alpha builder
            // removes. Use its full nerve filter when independence is uncertain.
            let independent = |cell: &[u32]| {
                if cell.len() < 3 {
                    return true;
                }
                let p = point(cell[0]);
                let normal = cross(&diff(&point(cell[1]), &p), &diff(&point(cell[2]), &p));
                if cell.len() == 3 {
                    normal.iter().any(|n| n.sign().is_some())
                } else {
                    dot(&normal, &diff(&point(cell[3]), &p)).sign().is_some()
                }
            };
            let mut edge = |a: u32, b: u32| {
                neighbors[group[a as usize] as usize].push(b);
                neighbors[group[b as usize] as usize].push(a);
            };
            if tri.cells.chunks_exact(width).all(independent) {
                for cell in tri.cells.chunks_exact(width) {
                    for (i, &a) in cell.iter().enumerate() {
                        for &b in &cell[..i] {
                            edge(a, b);
                        }
                    }
                }
            } else {
                let mono = filtration_from_cells(&sites, tri);
                for e in mono.simplices[1].chunks_exact(2) {
                    edge(e[0], e[1]);
                }
            }
            // Reproduce the lexicographic edge table's neighbour order in
            // local site ids, then translate them back to input indices.
            for &v in group.iter() {
                let adjacent = &mut neighbors[v as usize];
                adjacent.sort_unstable();
                adjacent.dedup();
                adjacent.shrink_to_fit();
                for b in adjacent {
                    *b = group[*b as usize];
                }
            }
        }
        let exponent = coords
            .iter()
            .map(|&x| low_exponent(x))
            .min()
            .unwrap()
            .min(0);
        Ok(Self {
            points,
            colors,
            dim,
            groups,
            neighbors,
            duplicates,
            exponent,
        })
    }
}

fn validate_shape(coords: &[f64], dim: usize, labels: &[u32]) -> Result<(), Error> {
    if !(2..=3).contains(&dim) {
        return Err(Error::InvalidInput("expected points in 2D or 3D".into()));
    }
    if coords.is_empty() {
        return Err(Error::InvalidInput(
            "expected a nonempty point cloud".into(),
        ));
    }
    if coords.len() % dim != 0 || coords.len() / dim != labels.len() {
        return Err(Error::InvalidInput("expected one colour per point".into()));
    }
    Ok(())
}

/// Construct the chromatic Delaunay triangulation with squared alpha births.
/// With an infinite cutoff and full dimension the result is its whole down-set.
/// A finite cutoff includes equality. A skeleton keeps the full-complex births.
pub fn chromatic_alpha_complex(
    coords: &[f64],
    dimension: usize,
    colors: &[u32],
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
) -> Result<FlatSimplices, Error> {
    if max_squared_radius.is_nan()
        || max_squared_radius < 0.
        || max_simplex_dim.is_some_and(|d| d > 5)
    {
        return Err(Error::InvalidInput(
            "expected nonnegative squared radius and dimension at most five".into(),
        ));
    }
    let cloud = Cloud::new(coords, dimension, colors)?;
    let mut cells = cloud.mosaic()?;
    let size = cells[0].iter().position(|&i| i == END).unwrap_or(6);
    // Consume a range of first vertices at a time. Its old buckets can be
    // released while the next dimension's buckets are still being filled.
    // A bounded number of larger maps also limits allocator fragmentation
    // when successive dimensions need very different table sizes.
    let bucket_width = colors.len().div_ceil(12).max(64);
    let bucket_count = colors.len().div_ceil(bucket_width);
    let mut level: Vec<HashMap<Key, f64>> = Vec::new();
    let mut kept = output::Rows::default();
    for n in (1..=size).rev() {
        let mut faces = vec![HashMap::<Key, f64>::new(); if n > 1 { bucket_count } else { 0 }];
        let mut visit = |k: Key, bound: f64| -> Result<(), Error> {
            let value = cloud.birth(&k[..n], bound, n == size);
            if n <= 1 + max_simplex_dim.unwrap_or(5) && value <= max_squared_radius {
                kept.push(&k[..n], value)?;
            }
            if n > 1 {
                for omitted in 0..n {
                    let mut f = k;
                    f.copy_within(omitted + 1..n, omitted);
                    f[n - 1] = END;
                    let slot = faces[f[0] as usize / bucket_width]
                        .entry(f)
                        .or_insert(value);
                    *slot = slot.min(value);
                }
            }
            Ok(())
        };
        if n == size {
            // The mosaic already emits distinct maximal cells.
            for k in std::mem::take(&mut cells) {
                visit(k, f64::INFINITY)?;
            }
        } else {
            for bucket in level {
                for (k, bound) in bucket {
                    visit(k, bound)?;
                }
            }
        }
        level = faces;
    }
    for &(representative, copy) in &cloud.duplicates {
        kept.push(&[copy], 0.)?;
        if max_simplex_dim != Some(0) {
            kept.push(&[representative, copy], 0.)?;
        }
    }
    drop(cloud);
    Ok(kept.into_flat())
}

/// Two-colour construction of Reani and Bobrowski, Definition 3.1.
/// Colour zero marks the survivors and one their complement.
pub fn coupled_alpha_complex(
    coords: &[f64],
    dimension: usize,
    colors: &[u32],
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
) -> Result<FlatSimplices, Error> {
    if max_simplex_dim.is_some_and(|d| d > dimension.saturating_add(1)) {
        return Err(Error::InvalidInput(
            "coupled skeleton exceeds the lift dimension".into(),
        ));
    }
    if colors.iter().any(|&c| c > 1) {
        return Err(Error::InvalidInput("coupled colours must be 0 or 1".into()));
    }
    chromatic_alpha_complex(
        coords,
        dimension,
        colors,
        max_squared_radius,
        max_simplex_dim,
    )
}

/// Literal ordered pair (S, A). Zero labels select S in the supplied cloud A.
/// Vertex order is S in input order followed by all of A in input order.
pub fn coupled_alpha_pair(
    coords: &[f64],
    dimension: usize,
    colors: &[u32],
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
) -> Result<FlatSimplices, Error> {
    validate_shape(coords, dimension, colors)?;
    if colors.iter().any(|&c| c > 1) {
        return Err(Error::InvalidInput("coupled colours must be 0 or 1".into()));
    }
    let survivors = colors.iter().filter(|&&c| c == 0).count();
    let count = colors
        .len()
        .checked_add(survivors)
        .filter(|&n| n <= i32::MAX as usize)
        .ok_or_else(|| Error::TooLarge("vertex index exceeds i32".into()))?;
    let length = count
        .checked_mul(dimension)
        .ok_or_else(|| Error::TooLarge("coordinate count exceeds address space".into()))?;
    let mut points = Vec::with_capacity(length);
    for (p, &c) in coords.chunks_exact(dimension).zip(colors) {
        if c == 0 {
            points.extend_from_slice(p);
        }
    }
    points.extend_from_slice(coords);
    let mut labels = vec![1; count];
    labels[..survivors].fill(0);
    coupled_alpha_complex(
        &points,
        dimension,
        &labels,
        max_squared_radius,
        max_simplex_dim,
    )
}

/// Global simplex indices of the induced subcomplex, in filtration order.
pub fn color_subcomplex(
    complex: &FlatSimplices,
    colors: &[u32],
    subset: &[u32],
) -> Result<Vec<u32>, Error> {
    let mut out = Vec::new();
    for (i, ids) in complex.offsets.windows(2).enumerate() {
        let vertices = complex
            .vertices
            .get(ids[0] as usize..ids[1] as usize)
            .ok_or_else(|| Error::InvalidInput("invalid simplex offsets".into()))?;
        let mut include = true;
        for &v in vertices {
            let c = colors
                .get(v as usize)
                .ok_or_else(|| Error::InvalidInput("missing vertex colour".into()))?;
            include &= subset.contains(c);
        }
        if include {
            out.push(i as u32);
        }
    }
    Ok(out)
}

/// Nested rows with shared global simplex indices. Inclusions preserve each index.
#[derive(Debug)]
pub struct NestedAlpha {
    /// The full complex, ordered by squared radius, dimension, then vertex ids.
    pub complex: FlatSimplices,
    /// Row j contains the simplices on vertices with first layer at most j.
    pub rows: Vec<Vec<u32>>,
}

/// Build all prefix subcomplexes of zero-based layer differences in one mosaic.
pub fn nested_alpha_complex(
    coords: &[f64],
    dimension: usize,
    layers: &[u32],
    layer_count: usize,
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
) -> Result<NestedAlpha, Error> {
    if layers.iter().any(|&c| c as usize >= layer_count) {
        return Err(Error::InvalidInput(
            "layer index outside layer count".into(),
        ));
    }
    let complex = chromatic_alpha_complex(
        coords,
        dimension,
        layers,
        max_squared_radius,
        max_simplex_dim,
    )?;
    let mut rows = vec![Vec::new(); layer_count];
    for (i, w) in complex.offsets.windows(2).enumerate() {
        let first = complex.vertices[w[0] as usize..w[1] as usize]
            .iter()
            .map(|&v| layers[v as usize])
            .max()
            .unwrap();
        for row in &mut rows[first as usize..] {
            row.push(i as u32);
        }
    }
    Ok(NestedAlpha { complex, rows })
}
