//! Adapters for [`crate::api::two_parameter`].

use crate::api::two_parameter as t;
use crate::{copy_f64, copy_u32, copy_u8, object, throw};
use core::sync::atomic::{AtomicUsize, Ordering};
use wasm_bindgen::prelude::*;

/// `{ xs, ys, generators, relations, offsets, rows }`.
fn presentation(f: t::Flat) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("xs", copy_f64(&f.xs)?),
        ("ys", copy_f64(&f.ys)?),
        ("generators", copy_u32(&f.generators)?),
        ("relations", copy_u32(&f.relations)?),
        ("offsets", copy_u32(&f.offsets)?),
        ("rows", copy_u32(&f.rows)?),
    ]))
}

#[wasm_bindgen(js_name = functionRipsPresentationFlat)]
pub fn function_rips_presentation_flat(
    points: &[f64],
    dimension: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(46, 5);
    t::function_rips_points(points, dimension, function, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = functionRipsPresentationFromMatrixFlat)]
pub fn function_rips_presentation_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(47, 5);
    t::function_rips_matrix(matrix, num_points, function, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = bifiltrationPresentationFlat)]
pub fn bifiltration_presentation_flat(
    dims: &[u8],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(48, 5);
    t::bifiltration(dims, grades, offsets, facets, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = multicriticalPresentationFlat)]
pub fn multicritical_presentation_flat(
    dims: &[u8],
    grade_offsets: &[u32],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(51, 5);
    t::multicritical(dims, grade_offsets, grades, offsets, facets, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = degreeRipsPresentationFlat)]
pub fn degree_rips_presentation_flat(
    points: &[f64],
    dimension: i32,
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(52, 5);
    t::degree_rips_points(points, dimension, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = degreeRipsPresentationFromMatrixFlat)]
pub fn degree_rips_presentation_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(53, 5);
    t::degree_rips_matrix(matrix, num_points, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

/// `{ syzygies, hilbert }`.
#[wasm_bindgen(js_name = presentationInvariantsFlat)]
pub fn presentation_invariants_flat(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(49, 5);
    let i = t::invariants(xs, ys, generators, relations, offsets, rows).map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("syzygies", copy_u32(&i.syzygies)?),
        ("hilbert", copy_u32(&i.hilbert)?),
    ]))
}

/// `{ pairs, offsets, lines }`.
fn barcodes(b: t::Barcodes) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("pairs", copy_f64(&b.pairs)?),
        ("offsets", copy_u32(&b.offsets)?),
        ("lines", copy_f64(&b.lines)?),
    ]))
}

/// `{ pairs, offsets, lines }`: the barcodes along the lines end to end,
/// and the lines as Rust built them. `lines` holds `[point x, point y, a,
/// b]` per line and `angles` one flag per line: 0 for the direction `(a,
/// b)`, 1 for `a` degrees from the first axis (see `api::two_parameter`).
#[wasm_bindgen(js_name = presentationSliceFlat)]
#[allow(clippy::too_many_arguments)]
pub fn presentation_slice_flat(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    lines: &[f64],
    angles: &[u8],
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(50, 5);
    t::slices(xs, ys, generators, relations, offsets, rows, lines, angles)
        .map_err(throw)
        .and_then(barcodes)
}

/// The presentation coarsened onto RIVET's grids.
#[wasm_bindgen(js_name = presentationCoarsenFlat)]
#[allow(clippy::too_many_arguments)]
pub fn presentation_coarsen_flat(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    xbins: i32,
    ybins: i32,
    x_range: &[f64],
    y_range: &[f64],
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(54, 5);
    t::coarsen(
        xs, ys, generators, relations, offsets, rows, xbins, ybins, x_range, y_range,
    )
    .map_err(throw)
    .and_then(presentation)
}

/// Undeleted [`TwoParameterArrangement`] objects (`liveCount`, for tests).
static LIVE: AtomicUsize = AtomicUsize::new(0);

/// The native augmented arrangement behind `augmentedArrangement`
/// (src/arrangement.ts). `delete()` frees it, as for `PreparedComplex`;
/// wasm-bindgen's `free()` does too.
#[wasm_bindgen]
pub struct TwoParameterArrangement(t::ArrangementHandle);

#[wasm_bindgen]
impl TwoParameterArrangement {
    #[wasm_bindgen(constructor)]
    pub fn new(
        xs: &[f64],
        ys: &[f64],
        generators: &[u32],
        relations: &[u32],
        offsets: &[u32],
        rows: &[u32],
    ) -> Result<TwoParameterArrangement, JsValue> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(55, 5);
        let h = t::ArrangementHandle::new(xs, ys, generators, relations, offsets, rows)
            .map_err(throw)?;
        LIVE.fetch_add(1, Ordering::Relaxed);
        Ok(TwoParameterArrangement(h))
    }

    #[wasm_bindgen(js_name = liveCount)]
    pub fn live_count() -> usize {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(56, 15);
        LIVE.load(Ordering::Relaxed)
    }

    /// `[anchors, vertices, faces, templates, transpositions, reductions]`.
    pub fn stats(&self) -> Vec<f64> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(57, 15);
        self.0.stats()
    }

    /// The anchors as grades `[x, y, ...]`.
    pub fn anchors(&self) -> Vec<f64> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(58, 5);
        self.0.anchors()
    }

    /// `{ pairs, offsets, lines }`, as `presentationSliceFlat`.
    pub fn barcodes(&self, lines: &[f64], angles: &[u8]) -> Result<JsValue, JsValue> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(59, 5);
        self.0
            .barcodes(lines, angles)
            .map_err(throw)
            .and_then(barcodes)
    }

    /// Frees the object.
    pub fn delete(self) {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(60, 15);
    }
}

impl Drop for TwoParameterArrangement {
    fn drop(&mut self) {
        LIVE.fetch_sub(1, Ordering::Relaxed);
    }
}

/// The minimal presentation of a FIRep.
#[wasm_bindgen(js_name = firepPresentationFlat)]
#[allow(clippy::too_many_arguments)]
pub fn firep_presentation_flat(
    high_grades: &[f64],
    high_offsets: &[u32],
    high_rows: &[u32],
    low_grades: &[f64],
    low_offsets: &[u32],
    low_rows: &[u32],
    low_rank: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(61, 5);
    t::firep(
        high_grades,
        high_offsets,
        high_rows,
        low_grades,
        low_offsets,
        low_rows,
        low_rank,
    )
    .map_err(throw)
    .and_then(presentation)
}

/// A RIVET refusal: a `TypeError` for a value of the wrong kind, else as
/// every binding throws.
fn throw_rivet(f: t::RivetFailure) -> JsValue {
    match f {
        t::RivetFailure::Type(m) => js_sys::TypeError::new(&m).into(),
        t::RivetFailure::Other(f) => throw(f),
    }
}

/// A RIVET input file read (`text` its UTF-8 bytes): `{ datatype, flags,
/// maxDistance, ... }`, `flags` as `[[name, value], ...]` in the order of
/// their first lines (`value` `true` for a flag without one), and the data
/// of its kind as flat arrays: `coords` and `d` (`points`, `points_fn`),
/// `distances` (`metric`, `metric_fn`, the full matrix), `values` (`_fn`),
/// `dims`, `grades`, `offsets`, `facets` and, when a simplex has several
/// grades, `gradeOffsets` (`bifiltration`), `highGrades`, `highOffsets`,
/// `highRows`, `lowGrades`, `lowOffsets`, `lowRows` and `lowRank`
/// (`firep`). src/rivet_input.ts shapes it into a `RivetInput`.
#[wasm_bindgen(js_name = rivetInputFlat)]
pub fn rivet_input_flat(text: &[u8]) -> Result<JsValue, JsValue> {
    use tda_core::two_parameter::RivetData;
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(62, 5);
    let r = t::rivet_input(text).map_err(throw_rivet)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    let flags = js_sys::Array::new();
    for f in r.flags() {
        let value = match &f.value {
            Some(v) => JsValue::from_str(v),
            None => JsValue::TRUE,
        };
        flags.push(&js_sys::Array::of2(&JsValue::from_str(&f.name), &value));
    }
    let mut entries = vec![
        ("datatype", JsValue::from_str(r.datatype().name())),
        ("flags", flags.into()),
        ("maxDistance", JsValue::from_f64(r.max_distance())),
    ];
    match r.data() {
        RivetData::Points { coords, dim } => {
            entries.push(("coords", copy_f64(coords)?));
            entries.push(("d", JsValue::from_f64(*dim as f64)));
        }
        RivetData::PointsFn {
            values,
            coords,
            dim,
        } => {
            entries.push(("coords", copy_f64(coords)?));
            entries.push(("d", JsValue::from_f64(*dim as f64)));
            entries.push(("values", copy_f64(values)?));
        }
        RivetData::Metric { distances, .. } => entries.push(("distances", copy_f64(distances)?)),
        RivetData::MetricFn {
            values, distances, ..
        } => {
            entries.push(("distances", copy_f64(distances)?));
            entries.push(("values", copy_f64(values)?));
        }
        RivetData::Bifiltration(b) => {
            entries.push(("dims", copy_u8(&b.dims)?));
            entries.push(("grades", copy_f64(b.grades.as_flattened())?));
            entries.push(("offsets", copy_u32(&b.offsets)?));
            entries.push(("facets", copy_u32(&b.facets)?));
            if let Some(g) = &b.grade_offsets {
                entries.push(("gradeOffsets", copy_u32(g)?));
            }
        }
        RivetData::Firep(f) => {
            entries.push(("highGrades", copy_f64(f.high.grades.as_flattened())?));
            entries.push(("highOffsets", copy_u32(&f.high.offsets)?));
            entries.push(("highRows", copy_u32(&f.high.rows)?));
            entries.push(("lowGrades", copy_f64(f.low.grades.as_flattened())?));
            entries.push(("lowOffsets", copy_u32(&f.low.offsets)?));
            entries.push(("lowRows", copy_u32(&f.low.rows)?));
            entries.push(("lowRank", JsValue::from_f64(f.low_rank as f64)));
        }
    }
    Ok(object(&entries))
}

/// The minimal presentation of the module a RIVET input file describes (`text`
/// its UTF-8 bytes), in degree `degree`, or the file's `--homology` when
/// `degree` is `undefined` (0 without it): the six arrays and `degree`, the
/// degree used.
#[wasm_bindgen(js_name = rivetPresentationFlat)]
pub fn rivet_presentation_flat(text: &[u8], degree: Option<i32>) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(63, 5);
    let (f, degree) = t::rivet(text, degree).map_err(throw_rivet)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("xs", copy_f64(&f.xs)?),
        ("ys", copy_f64(&f.ys)?),
        ("generators", copy_u32(&f.generators)?),
        ("relations", copy_u32(&f.relations)?),
        ("offsets", copy_u32(&f.offsets)?),
        ("rows", copy_u32(&f.rows)?),
        ("degree", JsValue::from_f64(f64::from(degree))),
    ]))
}
