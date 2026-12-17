//! Chromatic Delaunay and alpha complexes in the plane and in space.
//! The vertices retain their input indices. The filtration parameter is
//! squared radius. See [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), §3.
mod arithmetic;
mod mosaic;
mod output;
mod radius;

use crate::alpha::{weighted::alpha_cells, FlatSimplices};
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
    fallback: Vec<Vec<SiteBlock>>,
    duplicates: Vec<(u32, u32)>,
    dim: usize,
    exponent: i64,
    // Original coordinates equal the predicate coordinates times 2^unit.
    unit: i32,
}

// Spatial blocks for colours outside the ordinary triangulator's predicate range.
// The interval box encloses every site in the block on all three axes.
struct SiteBlock {
    sites: Vec<u32>,
    bounds: [Ball; 3],
    // Nodes are in preorder. A rejected box skips this many nodes, including itself.
    subtree_len: usize,
}

impl SiteBlock {
    fn index(points: &[[f64; 3]], ids: &mut [u32], out: &mut Vec<Self>) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for &id in ids.iter() {
            for j in 0..3 {
                let x = points[id as usize][j];
                lo[j] = lo[j].min(x);
                hi[j] = hi[j].max(x);
            }
        }
        let bounds = std::array::from_fn(|j| {
            let v = lo[j] * 0.5 + hi[j] * 0.5;
            Ball {
                v,
                err: libm::nextafter((hi[j] - v).max(v - lo[j]), f64::INFINITY),
            }
        });
        let root = out.len();
        out.push(Self {
            sites: Vec::new(),
            bounds,
            subtree_len: 1,
        });
        if ids.len() <= 16 {
            out[root].sites = ids.to_vec();
        } else {
            let axis = (0..3)
                .max_by(|&a, &b| (hi[a] - lo[a]).total_cmp(&(hi[b] - lo[b])))
                .unwrap();
            let mid = ids.len() / 2;
            ids.select_nth_unstable_by(mid, |&a, &b| {
                points[a as usize][axis].total_cmp(&points[b as usize][axis])
            });
            let (left, right) = ids.split_at_mut(mid);
            Self::index(points, left, out);
            Self::index(points, right, out);
            out[root].subtree_len = out.len() - root;
        }
    }
}

struct Candidates<'a> {
    direct: &'a [u32],
    tree: &'a [SiteBlock],
}

impl<'a> Candidates<'a> {
    // Recheck the query at each node: the best pivot can change between leaves.
    fn next(&mut self, reject: impl FnMut([Ball; 3]) -> bool) -> Option<&'a [u32]> {
        if !self.direct.is_empty() {
            return Some(std::mem::take(&mut self.direct));
        }
        if self.tree.is_empty() {
            return None;
        }
        self.next_leaf(reject)
    }

    #[cold]
    fn next_leaf(&mut self, mut reject: impl FnMut([Ball; 3]) -> bool) -> Option<&'a [u32]> {
        while let Some(node) = self.tree.first() {
            if reject(node.bounds) {
                self.tree = &self.tree[node.subtree_len..];
            } else {
                self.tree = &self.tree[1..];
                if !node.sites.is_empty() {
                    return Some(&node.sites);
                }
            }
        }
        None
    }
}

impl Cloud {
    fn approx(&self, i: u32) -> [Ball; 3] {
        self.points[i as usize].map(Ball::new)
    }
    fn exact(&self, i: u32) -> [Int; 3] {
        self.points[i as usize].map(|x| Int::from_f64_at(x, self.exponent))
    }
    // A certified graph needs just one neighbour list. Otherwise visit the
    // spatial blocks whose bounds can intersect the query.
    fn candidates(&self, a: u32, seed: bool) -> Candidates<'_> {
        let color = self.colors[a as usize];
        let direct = if seed {
            &self.groups[color]
        } else {
            &self.neighbors[a as usize]
        };
        let tree = if direct.is_empty() {
            self.fallback[color].as_slice()
        } else {
            &[]
        };
        Candidates { direct, tree }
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
        // Move uniformly tiny or large inputs into the filter's normal range.
        // The least occupied bit limits downscaling so every coordinate is exact.
        let largest = coords.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let low = coords.iter().map(|&x| low_exponent(x)).min().unwrap();
        let high = crate::triangulation::exponent(largest).clamp(-1022, 1022);
        let unit = if largest == 0. || high.abs() <= 24 {
            0
        } else {
            i64::from(high).min(low + 1074) as i32
        };
        let scale = f64::from_bits(((1023 - unit) as u64) << 52);
        let points: Vec<_> = coords
            .chunks_exact(dim)
            .map(|p| {
                [
                    p[0] * scale,
                    p[1] * scale,
                    p.get(2).copied().unwrap_or(0.) * scale,
                ]
            })
            .collect();
        let mut groups = vec![Vec::new(); palette.len()];
        for (i, &c) in colors.iter().enumerate() {
            groups[c].push(i as u32);
        }
        let mut neighbors = vec![Vec::new(); labels.len()];
        let mut duplicates = Vec::new();
        let mut fallback: Vec<Vec<SiteBlock>> = (0..groups.len()).map(|_| Vec::new()).collect();
        for (color, group) in groups.iter_mut().enumerate() {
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
            // Only an independent triangulation certifies a complete
            // neighbour list. If a cell is flat, the alpha builder can
            // remove an edge. In that case query the sites themselves,
            // without computing radii in the temporary coordinate system.
            let point = |i: u32| points[group[i as usize] as usize].map(Ball::new);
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
            // Both accelerators accept more than i32::MAX sites.
            // An unavailable graph or an isolated site uses the box index.
            if let Ok(tri) = alpha_cells(&sites) {
                let width = tri.rank as usize + 1;
                if tri.cells.chunks_exact(width).all(independent) {
                    for cell in tri.cells.chunks_exact(width) {
                        for (i, &a) in cell.iter().enumerate() {
                            for &b in &cell[..i] {
                                neighbors[group[a as usize] as usize].push(b);
                                neighbors[group[b as usize] as usize].push(a);
                            }
                        }
                    }
                }
            }
            if group.iter().any(|&v| neighbors[v as usize].is_empty()) {
                SiteBlock::index(&points, &mut group.clone(), &mut fallback[color]);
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
        Ok(Self {
            points,
            colors,
            dim,
            groups,
            neighbors,
            fallback,
            duplicates,
            unit,
            exponent: if largest == 0. {
                0
            } else {
                (low - i64::from(unit)).min(0)
            },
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
    check_vertices(labels.len())
}

fn check_vertices(count: usize) -> Result<(), Error> {
    if count > i32::MAX as usize {
        return Err(Error::TooLarge("vertex index exceeds i32".into()));
    }
    Ok(())
}

/// Construct the chromatic Delaunay triangulation with squared alpha births.
/// Supply one colour per point. More than four nonempty colours in 2D or
/// three in 3D, or a mismatched label count, returns an error.
/// For initial-colour subcomplexes use [`chromatic_alpha_layers`].
/// With an infinite cutoff and full dimension the result is its whole down-set.
/// A nonzero squared radius that rounds to zero or overflows is an error
/// before filtering. Exact zero and representable subnormals are valid.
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
    build(
        cloud,
        max_squared_radius,
        max_simplex_dim,
        output::Rows::default(),
    )
}

fn build(
    cloud: Cloud,
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
    mut kept: output::Rows,
) -> Result<FlatSimplices, Error> {
    let mut cells = cloud.mosaic();
    let size = cells[0].iter().position(|&i| i == END).unwrap_or(6);
    // Consume a range of first vertices at a time. Its old buckets can be
    // released while the next dimension's buckets are still being filled.
    // A bounded number of larger maps also limits allocator fragmentation
    // when successive dimensions need very different table sizes.
    let bucket_width = cloud.colors.len().div_ceil(12).max(64);
    let bucket_count = cloud.colors.len().div_ceil(bucket_width);
    let mut level: Vec<HashMap<Key, f64>> = Vec::new();
    for n in (1..=size).rev() {
        let mut faces = vec![HashMap::<Key, f64>::new(); if n > 1 { bucket_count } else { 0 }];
        let mut visit = |k: Key, bound: f64| -> Result<(), Error> {
            let value = cloud.birth(&k[..n], bound, n == size);
            // Like ordinary alpha, validate the full filtration before
            // taking a skeleton or applying the inclusive cutoff. A zero
            // radius covers all vertices iff their positions coincide.
            if !value.is_finite() {
                return Err(Error::InvalidInput(crate::alpha::OVERFLOW.into()));
            }
            if value == 0.
                && k[1..n]
                    .iter()
                    .any(|&id| cloud.points[id as usize] != cloud.points[k[0] as usize])
            {
                return Err(Error::InvalidInput(crate::alpha::UNDERFLOW.into()));
            }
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

/// Two-colour construction of [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021), Definition 3.1.
/// Supply one label per point, zero for subset X and one for its complement.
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

/// Coupled alpha for subset X and all points A. Zero labels select X in the supplied cloud A.
/// Vertex order is X in input order followed by all of A in input order.
pub fn coupled_alpha_subset_x_and_all_points(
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
    let subset_x_len = colors.iter().filter(|&&c| c == 0).count();
    // Each summand is at most i32::MAX, even on wasm32.
    let count = colors.len() + subset_x_len;
    coordinate_count(count, dimension).and_then(|length| {
        let mut points = Vec::with_capacity(length);
        for (p, &c) in coords.chunks_exact(dimension).zip(colors) {
            if c == 0 {
                points.extend_from_slice(p);
            }
        }
        points.extend_from_slice(coords);
        let mut labels = vec![1; count];
        labels[..subset_x_len].fill(0);
        coupled_alpha_complex(
            &points,
            dimension,
            &labels,
            max_squared_radius,
            max_simplex_dim,
        )
    })
}

fn coordinate_count(count: usize, dimension: usize) -> Result<usize, Error> {
    check_vertices(count)?;
    count
        .checked_mul(dimension)
        .filter(|&n| n <= isize::MAX as usize / std::mem::size_of::<f64>())
        .ok_or_else(|| Error::TooLarge("coordinate count exceeds address space".into()))
}

/// Global simplex indices of the induced subcomplex, in filtration order.
/// Returns an error if any vertex lacks a colour.
/// Return global simplex indices of the chromatic subcomplex induced by the selected colours, in filtration order.
pub fn chromatic_subcomplex_indices(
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
pub struct ChromaticAlphaLayers {
    /// The full complex, ordered by squared radius, dimension, then vertex ids.
    pub complex: FlatSimplices,
    /// Row j contains the simplices on vertices with first layer at most j.
    pub rows: Vec<Vec<u32>>,
}

/// Build the initial-colour subcomplexes of [`chromatic_alpha_complex`].
/// Each point carries the first layer containing it. Returns an error if
/// a label is outside `0..layers` or the chromatic construction fails.
pub fn chromatic_alpha_layers(
    coords: &[f64],
    dimension: usize,
    colors: &[u32],
    layers: usize,
    max_squared_radius: f64,
    max_simplex_dim: Option<usize>,
) -> Result<ChromaticAlphaLayers, Error> {
    if colors.iter().any(|&c| c as usize >= layers) {
        return Err(Error::InvalidInput(
            "layer index outside layer count".into(),
        ));
    }
    let complex = chromatic_alpha_complex(
        coords,
        dimension,
        colors,
        max_squared_radius,
        max_simplex_dim,
    )?;
    let mut rows = vec![Vec::new(); layers];
    for (i, w) in complex.offsets.windows(2).enumerate() {
        let first = complex.vertices[w[0] as usize..w[1] as usize]
            .iter()
            .map(|&v| colors[v as usize])
            .max()
            .unwrap();
        for row in &mut rows[first as usize..] {
            row.push(i as u32);
        }
    }
    Ok(ChromaticAlphaLayers { complex, rows })
}

#[cfg(test)]
mod contracts {
    use super::*;

    #[test]
    fn vertex_and_coordinate_limits() {
        let max = i32::MAX as usize;
        assert_eq!(check_vertices(max), Ok(()));
        assert_eq!(
            coordinate_count(max + 1, 2),
            Err(Error::TooLarge("vertex index exceeds i32".into()))
        );
        let too_long = Err(Error::TooLarge(
            "coordinate count exceeds address space".into(),
        ));
        assert_eq!(coordinate_count(2, usize::MAX), too_long);
        assert_eq!(coordinate_count(1, isize::MAX as usize / 8 + 1), too_long);
        assert_eq!(coordinate_count(7, 3), Ok(21));
    }

    #[test]
    fn malformed_inclusions_and_pair_labels() {
        let pair = |p: &[f64], c: &[u32]| coupled_alpha_subset_x_and_all_points(p, 2, c, 1., None);
        assert!(pair(&[0.; 4], &[1]).is_err());
        assert!(pair(&[0.; 4], &[2, 0]).is_err());
        assert!(chromatic_alpha_layers(&[0.; 4], 2, &[0, 2], 2, 1., None).is_err());
        let mut k = chromatic_alpha_complex(&[0., 0., 2., 0.], 2, &[0, 1], 1., None).unwrap();
        assert_eq!(
            chromatic_subcomplex_indices(&k, &[0], &[0]),
            Err(Error::InvalidInput("missing vertex colour".into()))
        );
        k.offsets[1] = u32::MAX;
        assert_eq!(
            chromatic_subcomplex_indices(&k, &[0, 1], &[1]),
            Err(Error::InvalidInput("invalid simplex offsets".into()))
        );
    }

    #[test]
    fn a_nearly_collinear_cell_uses_the_spatial_index() {
        // The determinant of the two edges is a single ulp at two.
        let cloud = Cloud::new(
            &[0., 0., 1., 1., 2., f64::from_bits(2f64.to_bits() + 1)],
            2,
            &[0, 0, 0],
        )
        .unwrap();
        assert!(!cloud.fallback[0].is_empty());
        assert_eq!(cloud.mosaic().len(), 1);
        let k = build(cloud, f64::INFINITY, None, output::Rows::default()).unwrap();
        assert_eq!(k.values.len(), 7);
        assert_eq!(&k.values[..4], &[0., 0., 0., 0.5]);
    }

    #[test]
    fn mixed_exponents_keep_the_full_tetrahedron() {
        // Each axis has a bit at -1074. Both ordinary triangulations
        // reject the product, but the exact stack has radius squared 2.
        let t = f64::from_bits(1);
        let cloud = Cloud::new(&[t, t, 2., 0., 0., 2., 1., 1.], 2, &[0, 0, 0, 1]).unwrap();
        assert!(!cloud.fallback[0].is_empty());
        let k = build(cloud, f64::INFINITY, None, output::Rows::default()).unwrap();
        assert_eq!(k.values.len(), 15);
        assert_eq!(k.values.last(), Some(&2.));
    }
}
