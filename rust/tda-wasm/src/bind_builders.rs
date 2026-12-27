//! Adapters for the builders of [`crate::api::alpha`], [`crate::api::kfold`],
//! [`crate::api::ellipsoid`], [`crate::api::wing`], [`crate::api::boxes`] and
//! the [`crate::api::pairs`] test hook. Results keep the keys, their order
//! and the number types of the glue (`flatabi::flatResult`,
//! `pipelineResult`, `bulkPipelineResult`, `addExtras`).

use crate::api::{alpha, boxes, ellipsoid, kfold, pairs, wing};
use crate::{copy_f64, copy_i32, copy_u32, object, pipeline, simplices, throw};
use js_sys::Object;
use wasm_bindgen::prelude::*;

/// A complex followed by a builder's extras (`flatabi::flatResult`).
fn with_extras(complex: JsValue, extras: Vec<(&'static str, JsValue)>) -> Result<JsValue, JsValue> {
    let o: Object = complex.unchecked_into();
    for (key, value) in extras {
        crate::set(&o, key, &value);
    }
    Ok(o.into())
}

fn order_k_mosaic_extras(
    x: kfold::OrderKMosaicExtras,
) -> Result<Vec<(&'static str, JsValue)>, JsValue> {
    let mut out = Vec::with_capacity(11);
    out.extend([
        ("mosaicVertices", copy_i32(&x.mosaic_vertices[..])?),
        ("mosaicWidth", JsValue::from(x.mosaic_width)),
        ("mosaicCount", JsValue::from(x.mosaic_count)),
        ("numMosaicCells", JsValue::from(x.num_mosaic_cells)),
        ("numOctahedra", JsValue::from(x.num_octahedra)),
        ("numTopRhomboids", JsValue::from(x.num_top_rhomboids)),
        (
            "numCellsWithNonfiniteSquaredRadius",
            JsValue::from(x.num_cells_with_nonfinite_squared_radius),
        ),
        (
            "numExactSignFallbacks",
            JsValue::from(x.num_exact_sign_fallbacks),
        ),
        (
            "numIncompleteRhomboidIntervals",
            JsValue::from(x.num_incomplete_rhomboid_intervals),
        ),
        ("usedExactFallback", JsValue::from(x.used_exact_fallback)),
        (
            "squaredRadiusReference",
            JsValue::from(x.squared_radius_reference),
        ),
    ]);
    Ok(out)
}

fn box_extras(x: boxes::BoxExtras) -> Result<Vec<(&'static str, JsValue)>, JsValue> {
    let mut out = Vec::with_capacity(11);
    if let Some(e) = x.box_extents {
        out.push(("boxExtents", copy_f64(&e[..])?));
    }
    out.extend([
        ("dimension", JsValue::from(x.dimension)),
        ("numBoxes", JsValue::from(x.num_boxes)),
        ("numSteps", JsValue::from(x.num_steps)),
        ("stepSize", JsValue::from(x.step_size)),
        ("alpha", JsValue::from(x.alpha)),
        ("maxBirthStep", JsValue::from(x.max_birth_step)),
        ("numEdges", JsValue::from(x.num_edges)),
        ("numExpansions", JsValue::from(x.num_expansions)),
        ("numDescentSteps", JsValue::from(x.num_descent_steps)),
        (
            "numIterationCapHits",
            JsValue::from(x.num_iteration_cap_hits),
        ),
    ]);
    Ok(out)
}

/// `projectionInfoRank` and `projectionInfoMaxDistance` when the builder projected
/// the input (`relativeProjectionTolerance`), nothing otherwise.
fn projection_extras(
    f: Option<tda_core::alpha::flatten::ProjectionInfo>,
) -> Vec<(&'static str, JsValue)> {
    match f {
        Some(f) => {
            let mut out = Vec::with_capacity(2);
            out.extend([
                ("projectionInfoRank", JsValue::from(f.rank as u32)),
                ("projectionInfoMaxDistance", JsValue::from(f.max_distance)),
            ]);
            out
        }
        None => Vec::new(),
    }
}

/// `relative_projection_tolerance`: NaN (or an omitted argument) is off.
#[wasm_bindgen(js_name = weightedAlphaComplexFlat)]
pub fn weighted_alpha_complex_flat(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(26, 5);
    alpha::weighted_alpha_complex(coords, max_squared_radius, relative_projection_tolerance)
        .map_err(throw)
        .and_then(|(rows, f)| with_extras(alpha_rows(&rows)?, projection_extras(f)))
}

/// Transfer the requested complex to its final JS arrays in bounded batches.
fn alpha_rows(rows: &tda_core::alpha::AlphaRows) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    let n = rows.rows().len() as u32;
    let refusal = |bytes: usize| {
        move |error: JsValue| {
            if error.is_instance_of::<js_sys::RangeError>() {
                crate::capacity_failure("output-copy", bytes)
            } else {
                error
            }
        }
    };
    let vertices: js_sys::Int32Array = crate::CaughtI32::with_length(rows.vertex_entries())
        .map_err(refusal((rows.vertex_entries() as usize).saturating_mul(4)))?
        .unchecked_into();
    let offsets: js_sys::Uint32Array = crate::CaughtU32::with_length(n + 1)
        .map_err(refusal((n as usize + 1).saturating_mul(4)))?
        .unchecked_into();
    let values: js_sys::Float64Array = crate::CaughtF64::with_length(n)
        .map_err(refusal((n as usize).saturating_mul(8)))?
        .unchecked_into();
    const BATCH: usize = 1024;
    let mut vs = Vec::with_capacity(4 * BATCH);
    let mut ends = Vec::with_capacity(BATCH);
    let mut fs = Vec::with_capacity(BATCH);
    let mut vertex_start = 0u32;
    let mut start = 0u32;
    let mut rows = rows.rows();
    while rows.len() != 0 {
        for (row, value) in rows.by_ref().take(BATCH) {
            vs.extend(row.iter().map(|&v| v as i32));
            ends.push(vertex_start + vs.len() as u32);
            fs.push(value);
        }
        let vertex_end = vertex_start + vs.len() as u32;
        let end = start + fs.len() as u32;
        vertices.subarray(vertex_start, vertex_end).copy_from(&vs);
        offsets.subarray(start + 1, end + 1).copy_from(&ends);
        values.subarray(start, end).copy_from(&fs);
        vertex_start = vertex_end;
        start = end;
        vs.clear();
        ends.clear();
        fs.clear();
    }
    Ok(object(&[
        ("vertices", vertices.into()),
        ("offsets", offsets.into()),
        ("filtrations", values.into()),
    ]))
}

/// The pairs of one homology dimension among pairs in ascending order of
/// dimension.
fn of_dimension(pairs: &[tda_core::Pair], dimension: u32) -> &[tda_core::Pair] {
    let start = pairs.partition_point(|p| p.dim < dimension);
    let end = pairs.partition_point(|p| p.dim <= dimension);
    &pairs[start..end]
}

/// Alternating births and deaths of the pairs that last long enough.
fn alpha_endpoints<P>(
    pairs: &[P],
    birth_death: impl Fn(&P) -> [f64; 2],
    min_persistence: f64,
) -> Vec<f64> {
    let mut endpoints = memory_phase::capacity_vec!(2 * pairs.len(), 2 * pairs.len() as u64);
    for [birth, death] in pairs.iter().map(birth_death) {
        if tda_core::min_persistence::keeps_pair(birth, death, min_persistence) {
            endpoints.extend_from_slice(&[birth, death]);
        }
    }
    endpoints
}

#[test]
fn threshold_keeps_essential_classes_and_strictly_longer_intervals() {
    // Two sites at distance two give an H0 death at squared radius one.
    let points = [0., 0., 0., 0., 2., 0., 0., 0.];
    let (pairs, _) = alpha::alpha_diagram(&points, 0., 2, f64::NAN).unwrap();
    let ends = |d, min| alpha_endpoints(of_dimension(&pairs, d), |p| [p.birth, p.death], min);
    assert_eq!(ends(0, 0.), vec![0., 1., 0., f64::INFINITY]);
    assert_eq!(ends(0, 1.), vec![0., f64::INFINITY]);
    assert!(ends(1, 0.).is_empty());
}

#[wasm_bindgen(js_name = weightedAlphaPipeline)]
pub fn weighted_alpha_pipeline(
    coords: &[f64],
    max_squared_radius: f64,
    coeff_field: i32,
    with_simplices: JsValue,
    relative_projection_tolerance: f64,
    min_persistence: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(27, 5);
    if !min_persistence.is_finite() || min_persistence < 0.0 {
        return Err(
            js_sys::RangeError::new("minPersistence must be a finite non-negative number").into(),
        );
    }
    let grouped = js_sys::Array::new();
    let mut entries = if with_simplices.is_truthy() {
        let fused = alpha::alpha_with_complex(
            coords,
            max_squared_radius,
            coeff_field,
            relative_projection_tolerance,
        )
        .map_err(throw)?;
        let mut entries = projection_extras(fused.projection_info);
        entries.push(("simplices", alpha_rows(&fused.complex)?));
        drop(fused.complex);
        for d in 0..4 {
            let pairs = fused.diagram.dimension(d);
            let ends = alpha_endpoints(pairs, |p| [p.birth, p.death], min_persistence);
            grouped.push(&copy_f64(&ends)?);
        }
        entries
    } else {
        let (pairs, projection_info) = alpha::alpha_diagram(
            coords,
            max_squared_radius,
            coeff_field,
            relative_projection_tolerance,
        )
        .map_err(throw)?;
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(15);
        for d in 0..4 {
            let pairs = of_dimension(&pairs, d);
            let ends = alpha_endpoints(pairs, |p| [p.birth, p.death], min_persistence);
            grouped.push(&copy_f64(&ends)?);
        }
        projection_extras(projection_info)
    };
    entries.push(("groupedPairs", grouped.into()));
    Ok(object(&entries))
}

#[wasm_bindgen(js_name = delaunayCechComplexFlat)]
pub fn delaunay_cech_complex_flat(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    relative_projection_tolerance: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(28, 5);
    alpha::delaunay_cech_complex(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        relative_projection_tolerance,
    )
    .map_err(throw)
    .and_then(|(s, f)| with_extras(simplices(s)?, projection_extras(f)))
}

#[wasm_bindgen(js_name = orderKDelaunayMosaicFlat)]
pub fn order_k_delaunay_mosaic_flat(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(29, 5);
    kfold::kfold_complex(points, k, max_squared_radius, max_simplex_dim)
        .map_err(throw)
        .and_then(|(s, x)| with_extras(simplices(s)?, order_k_mosaic_extras(x)?))
}

#[wasm_bindgen(js_name = orderKDelaunayMosaicPipeline)]
pub fn order_k_delaunay_mosaic_pipeline(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(30, 5);
    kfold::kfold_pipeline(
        points,
        k,
        max_squared_radius,
        max_simplex_dim,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)
    .and_then(|(x, p)| pipeline(order_k_mosaic_extras(x)?, p))
}

#[wasm_bindgen(js_name = ripsTypeEllipsoidComplexFlat)]
pub fn rips_type_ellipsoid_complex_flat(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_filtration: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(31, 1);
    ellipsoid::rips_complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dimension,
        max_filtration,
    )
    .map_err(throw)
    .and_then(simplices)
}

#[wasm_bindgen(js_name = ripsTypeEllipsoidPipeline)]
pub fn rips_type_ellipsoid_pipeline(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_filtration: f64,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(32, 1);
    ellipsoid::rips_pipeline(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dimension,
        max_filtration,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)
    .and_then(|p| pipeline(Vec::new(), p))
}

#[wasm_bindgen(js_name = ellipsoidalCechComplexFlat)]
pub fn ellipsoidal_cech_complex_flat(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_radius: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(33, 5);
    ellipsoid::cech_complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dimension,
        max_radius,
    )
    .map_err(throw)
    .and_then(simplices)
}

#[wasm_bindgen(js_name = ellipsoidalCechPipeline)]
pub fn ellipsoidal_cech_pipeline(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_radius: f64,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(34, 5);
    ellipsoid::cech_pipeline(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dimension,
        max_radius,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)
    .and_then(|p| pipeline(Vec::new(), p))
}

#[wasm_bindgen(js_name = computeEllipsoidGeometry)]
pub fn compute_ellipsoid_geometry(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(35, 17);
    ellipsoid::geometry(points, dimension, neighborhood_size, axes_ratio).map_err(throw)
}

#[wasm_bindgen(js_name = wingComplexFlat)]
pub fn wing_complex_flat(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dimension: i32,
    max_eps: f64,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(36, 17);
    wing::wing_complex(
        points,
        q,
        theta,
        normals_or_k,
        max_simplex_dimension,
        max_eps,
    )
    .map_err(throw)
    .and_then(simplices)
}

#[wasm_bindgen(js_name = wingPipeline)]
pub fn wing_pipeline(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dimension: i32,
    max_eps: f64,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(37, 17);
    wing::wing_pipeline(
        points,
        q,
        theta,
        normals_or_k,
        max_simplex_dimension,
        max_eps,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)
    .and_then(|p| pipeline(Vec::new(), p))
}

#[wasm_bindgen(js_name = computeWingGeometry)]
pub fn compute_wing_geometry(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(38, 17);
    wing::wing_geometry(points, q, theta, normals_or_k).map_err(throw)
}

#[wasm_bindgen(js_name = boxFiltrationFlat)]
pub fn box_filtration_flat(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(39, 17);
    boxes::box_complex(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        include_box_extents.is_truthy(),
    )
    .map_err(throw)
    .and_then(|(s, x)| with_extras(simplices(s)?, box_extras(x)?))
}

#[wasm_bindgen(js_name = boxFiltrationPipeline)]
pub fn box_filtration_pipeline(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: JsValue,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(40, 17);
    boxes::box_pipeline(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        include_box_extents.is_truthy(),
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)
    .and_then(|(x, p)| pipeline(box_extras(x)?, p))
}

/// The test hook: `{ pairs, simplexOffsets, vertices }`.
#[wasm_bindgen(js_name = getPersistentPairs)]
pub fn get_persistent_pairs(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(41, 7);
    let r = pairs::persistent_pairs(vertices, offsets, filtrations, coeff_field).map_err(throw)?;
    Ok(object(&[
        ("pairs", copy_f64(&r.pairs[..])?),
        ("simplexOffsets", copy_u32(&r.simplex_offsets[..])?),
        ("vertices", copy_i32(&r.vertices[..])?),
    ]))
}
