//! The order-k Delaunay mosaic: the bindings `orderKDelaunayMosaicFlat` and
//! `orderKDelaunayMosaicPipeline`.

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, status, Out, Simplices};
use tda_core::complex::Complex;
use tda_core::kfold;

/// What the k-fold builders report beside the complex (`addExtras` of the
/// glue for `KFoldBuilt`), in the glue's key order.
#[derive(Debug, Clone, PartialEq)]
pub struct OrderKMosaicExtras {
    /// `mosaicVertices`: `mosaic_count` rows of `mosaic_width` input indices.
    pub mosaic_vertices: Vec<i32>,
    /// `mosaicWidth`: k, or 0 without mosaic vertices (an `int`).
    pub mosaic_width: i32,
    /// `mosaicCount`.
    pub mosaic_count: f64,
    /// `numMosaicCells`.
    pub num_mosaic_cells: f64,
    /// `numOctahedra`.
    pub num_octahedra: f64,
    /// `numTopRhomboids`.
    pub num_top_rhomboids: f64,
    /// `numCellsWithNonfiniteSquaredRadius`.
    pub num_cells_with_nonfinite_squared_radius: f64,
    /// `numExactSignFallbacks`.
    pub num_exact_sign_fallbacks: f64,
    /// `numIncompleteRhomboidIntervals`.
    pub num_incomplete_rhomboid_intervals: f64,
    /// `usedExactFallback`.
    pub used_exact_fallback: bool,
    /// `squaredRadiusReference`.
    pub squared_radius_reference: f64,
}

/// `buildKFold` (`tda_order_k_delaunay_mosaic`): the engine's refusals verbatim, without
/// a prefix (an invalid input a `RangeError`, a size limit a `RangeError`
/// with its prefix); a refusal of the explicit complex
/// ([`kfold::OrderKDelaunayMosaic::complex`]) with its prefixed text.
fn build(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Out<(Complex, OrderKMosaicExtras)> {
    let cover = kfold::order_k_delaunay_mosaic(points, k, max_squared_radius, max_simplex_dim)
        .map_err(super::builder_failure)?;
    unpack(cover)
}

fn unpack(cover: kfold::OrderKDelaunayMosaic) -> Out<(Complex, OrderKMosaicExtras)> {
    let complex = cover.complex().map_err(status)?;
    let d = &cover.diagnostics;
    let count = d.num_mosaic_vertices;
    let extras = OrderKMosaicExtras {
        mosaic_width: if count == 0 { 0 } else { d.k as i32 },
        mosaic_count: count as f64,
        num_mosaic_cells: d.num_mosaic_cells as f64,
        num_octahedra: d.num_octahedra as f64,
        num_top_rhomboids: d.num_top_rhomboids as f64,
        num_cells_with_nonfinite_squared_radius: d.cells_with_nonfinite_squared_radius as f64,
        num_exact_sign_fallbacks: d.exact_sign_fallbacks as f64,
        num_incomplete_rhomboid_intervals: d.incomplete_rhomboid_intervals as f64,
        used_exact_fallback: d.used_exact_fallback,
        squared_radius_reference: d.squared_radius_reference,
        mosaic_vertices: cover.mosaic_vertices,
    };
    Ok((complex, extras))
}

/// `orderKDelaunayMosaicFlat`: the complex, then the extras.
pub fn kfold_complex(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Out<(Simplices, OrderKMosaicExtras)> {
    let (c, extras) = build(points, k, max_squared_radius, max_simplex_dim)?;
    Ok((simplices_of(c)?, extras))
}

/// `orderKDelaunayMosaicPipeline`: the extras, then the fused result.
pub fn kfold_pipeline(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<(OrderKMosaicExtras, Pipeline)> {
    let (c, extras) = build(points, k, max_squared_radius, max_simplex_dim)?;
    Ok((extras, pipeline(c, coeff_field, with_simplices)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_and_the_extras() {
        let e = kfold_complex(&[0.0, 0.0], 2, 0.0, 3).unwrap_err();
        assert!(e.range && !e.message.starts_with("invalid input"), "{e:?}");
        let pts = [
            0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.1,
        ];
        let (s, x) = kfold_complex(&pts, 2, 0.0, 3).unwrap();
        assert_eq!(x.mosaic_width, 2);
        assert_eq!(x.mosaic_vertices.len() as f64, 2.0 * x.mosaic_count);
        let (y, p) = kfold_pipeline(&pts, 2, 0.0, 3, 2, true).unwrap();
        assert_eq!(x, y);
        assert_eq!(p.simplices, Some(s));
        // The crate's one call gives the binding's pairs.
        let one = kfold::order_k_delaunay_mosaic_persistence(&pts, 2, 0.0, 3, 2).unwrap();
        assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
    }
}

#[test]
fn empty_and_malformed_cover_contracts() {
    let cover = kfold::OrderKDelaunayMosaic {
        offsets: vec![0],
        ..Default::default()
    };
    let (c, e) = unpack(cover).unwrap();
    assert!(c.is_empty());
    assert_eq!(
        (e.mosaic_width, e.mosaic_count, e.mosaic_vertices),
        (0, 0., vec![])
    );
    let bad = kfold::OrderKDelaunayMosaic::default();
    let expected = status(bad.complex().err().unwrap());
    assert!(expected.range && expected.message.contains("offsets"));
    assert_eq!(unpack(bad).err().unwrap(), expected);
}
