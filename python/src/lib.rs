//! `topolab_tda._native`: the compiled module of the `topolab-tda` Python
//! package, PyO3 over the binding logic the WebAssembly modules of
//! `@topolab/tda` run.
//!
//! The functions of `rust/tda-wasm/src/api.rs` and
//! `rust/tda-ladder-wasm/src/api.rs` (pure Rust over the engines, without
//! `JsValue`) are compiled into this crate from their files, so every
//! argument check, message and result of the npm package's module is the
//! same code here. This file only adapts types, one function per export of
//! those modules: NumPy arrays in (copied out while the GIL is held), the
//! engine called with the GIL released, NumPy arrays and tuples out. The
//! Python package (`python/python/topolab_tda`) holds the npm package's
//! TypeScript layer: its checks, its defaults and the shapes of its results.
//!
//! A refusal is a `ValueError` where the npm package throws a `RangeError`
//! and a `RuntimeError` where it throws an `Error`. A panic inside an engine
//! is caught: a capacity overflow (a size `Vec` cannot hold) is a
//! `MemoryError`, as the npm package reports it as `TOO_LARGE`; any other
//! panic is a `RuntimeError` naming it, and a bug.

#![deny(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::panic::{catch_unwind, AssertUnwindSafe};

use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::exceptions::{PyMemoryError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyDict, PyTuple};
use pyo3::BoundObject;

/// The binding logic of `@topolab/tda`'s module, from its own file.
#[path = "wasm"]
#[allow(dead_code, unreachable_pub)]
mod wasm {
    pub mod api;
}

/// The binding logic of `@topolab/tda/ladder`'s module, from its own file.
#[path = "ladder_wasm"]
#[allow(dead_code, unreachable_pub)]
mod ladder_wasm {
    pub mod api;
}

use wasm::api::{self, Failure};

// ---------------------------------------------------------------------------
// Errors and the engine call
// ---------------------------------------------------------------------------

fn failure(f: Failure) -> PyErr {
    if f.range {
        PyValueError::new_err(
            f.message
                .replace("diagramWasserstein", "diagram_wasserstein")
                .replace("diagramBottleneck", "diagram_bottleneck"),
        )
    } else {
        PyRuntimeError::new_err(f.message)
    }
}

/// A ladder refusal: "invalid input: …" is a `ValueError` (the npm
/// wrapper's `RangeError`), anything else a `RuntimeError` (its `Error`).
fn ladder_failure(e: tda_core::ladder::LadderError) -> PyErr {
    let message = e.to_string();
    if message.starts_with("invalid input:") {
        PyValueError::new_err(message)
    } else {
        PyRuntimeError::new_err(message)
    }
}

fn panic_message(payload: &(dyn std::any::Any + Send)) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "a panic without a message".to_string()
    }
}

fn panicked(payload: Box<dyn std::any::Any + Send>) -> PyErr {
    let message = panic_message(payload.as_ref());
    if message.contains("capacity overflow") {
        PyMemoryError::new_err(format!("allocation failed: {message}"))
    } else {
        PyRuntimeError::new_err(format!("internal error (a panic in the engine): {message}"))
    }
}

/// Runs `f` with the GIL released, a panic caught.
fn run<T: Send, E>(
    py: Python<'_>,
    err: fn(E) -> PyErr,
    f: impl FnOnce() -> Result<T, E> + Send,
) -> PyResult<T>
where
    E: Send,
{
    match py.detach(|| catch_unwind(AssertUnwindSafe(f))) {
        Ok(Ok(v)) => Ok(v),
        Ok(Err(e)) => Err(err(e)),
        Err(payload) => Err(panicked(payload)),
    }
}

/// An engine call of `api`.
fn call<T: Send>(py: Python<'_>, f: impl FnOnce() -> api::Out<T> + Send) -> PyResult<T> {
    run(py, failure, f)
}

/// An engine call of the ladder's `api`.
fn ladder_call<T: Send>(
    py: Python<'_>,
    f: impl FnOnce() -> Result<T, tda_core::ladder::LadderError> + Send,
) -> PyResult<T> {
    run(py, ladder_failure, f)
}

// ---------------------------------------------------------------------------
// Arrays
// ---------------------------------------------------------------------------

/// A copy of a contiguous one-dimensional array (the Python package passes
/// every array contiguous and of the right dtype).
fn owned<T: numpy::Element + Copy>(a: &PyReadonlyArray1<'_, T>) -> PyResult<Vec<T>> {
    Ok(a.as_slice()?.to_vec())
}

fn vec_out<'py, T: numpy::Element>(py: Python<'py>, v: Vec<T>) -> Bound<'py, PyAny> {
    PyArray1::from_vec(py, v).into_any()
}

fn slice_out<'py, T: numpy::Element + Copy>(py: Python<'py>, v: &[T]) -> Bound<'py, PyAny> {
    PyArray1::from_slice(py, v).into_any()
}

/// Only PyO3 conversions whose error type has no values.
fn scalar_out<'py, T>(py: Python<'py>, value: T) -> Bound<'py, PyAny>
where
    T: IntoPyObject<'py, Error = std::convert::Infallible>,
{
    let Ok(obj) = value.into_pyobject(py);
    obj.into_bound().into_any()
}

/// A complex as `(vertices, offsets, filtrations)`.
fn simplices_out<'py>(py: Python<'py>, s: &api::Simplices) -> PyResult<Bound<'py, PyAny>> {
    PyTuple::new(
        py,
        [
            slice_out(py, s.vertices()),
            slice_out(py, s.offsets()),
            slice_out(py, s.filtrations()),
        ],
    )
    .map(Bound::into_any)
}

fn projection_info_out<'py>(
    py: Python<'py>,
    f: Option<tda_core::alpha::flatten::ProjectionInfo>,
) -> PyResult<Bound<'py, PyAny>> {
    match f {
        Some(f) => (f.rank as u32, f.max_distance)
            .into_pyobject(py)
            .map(Bound::into_any),
        None => Ok(py.None().into_bound(py)),
    }
}

/// A pair whose slots may themselves be fallible nested records.
fn pair_out<'py>(
    py: Python<'py>,
    first: PyResult<Bound<'py, PyAny>>,
    second: PyResult<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    PyTuple::new(py, [first?, second?]).map(Bound::into_any)
}

/// A pipeline result as a dict: `pairs` (`None` for an empty complex),
/// `simplices` (`None` unless asked for), then `extras`.
fn pipeline_out<'py>(
    py: Python<'py>,
    p: api::geometry::Pipeline,
    extras: PyResult<Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyAny>> {
    let pairs = match p.pairs {
        Some(v) => vec_out(py, v),
        None => py.None().into_bound(py),
    };
    let simplices = match &p.simplices {
        Some(s) => simplices_out(py, s),
        None => Ok(py.None().into_bound(py)),
    };
    let base = simplices.and_then(|s| [("pairs", pairs), ("simplices", s)].into_py_dict(py));
    merge_extras(base, extras)
}

fn merge_extras<'py>(
    base: PyResult<Bound<'py, PyDict>>,
    extras: PyResult<Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyAny>> {
    let extras = extras?;
    let d = base?;
    d.update(extras.as_mapping())?;
    Ok(d.into_any())
}

// ---------------------------------------------------------------------------
// The functions of the root module, in the order of rust/tda-wasm/src/lib.rs
// ---------------------------------------------------------------------------

/// The version of this module (`python/Cargo.toml`'s, the package's).
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[pyfunction]
fn filter_pairs<'py>(
    py: Python<'py>,
    flat: PyReadonlyArray1<'py, f64>,
    min_persistence: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let flat = owned(&flat)?;
    call(py, || Ok(api::filter_pairs(&flat, min_persistence))).map(|out| vec_out(py, out))
}

#[pyfunction]
fn rips_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let s = call(py, || {
        api::rips_complex(&points, dimension, max_edge_length, max_simplex_dimension)
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn rips_complex_from_matrix<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray1<'py, f64>,
    num_points: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let matrix = owned(&matrix)?;
    let s = call(py, || {
        api::rips_complex_from_matrix(&matrix, num_points, max_edge_length, max_simplex_dimension)
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn cubical_complex<'py>(
    py: Python<'py>,
    dimensions: PyReadonlyArray1<'py, u32>,
    values: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let dimensions = owned(&dimensions)?;
    let values = owned(&values)?;
    let c = call(py, || api::cubical_complex(&dimensions, &values))?;
    PyTuple::new(
        py,
        [
            vec_out(py, c.cells),
            vec_out(py, c.dimensions),
            vec_out(py, c.filtrations),
        ],
    )
    .map(Bound::into_any)
}

#[pyfunction]
fn persistence<'py>(
    py: Python<'py>,
    vertices: PyReadonlyArray1<'py, i32>,
    offsets: PyReadonlyArray1<'py, u32>,
    filtrations: PyReadonlyArray1<'py, f64>,
    coeff_field: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (vertices, offsets, filtrations) =
        (owned(&vertices)?, owned(&offsets)?, owned(&filtrations)?);
    let out = call(py, || {
        api::persistence(&vertices, &offsets, &filtrations, coeff_field)
    })?;
    Ok(vec_out(py, out))
}

fn vines_out<'py>(
    py: Python<'py>,
    v: api::Vines,
    extra: impl IntoIterator<Item = (&'static str, Bound<'py, PyAny>)>,
) -> PyResult<Bound<'py, PyAny>> {
    let representatives = match v.representatives {
        Some(r) => [
            ("times", vec_out(py, r.times)),
            ("vines", vec_out(py, r.vines)),
            ("dims", vec_out(py, r.dims)),
            ("births", vec_out(py, r.births)),
            ("deaths", vec_out(py, r.deaths)),
            ("offsets", vec_out(py, r.offsets)),
            ("cells", vec_out(py, r.cells)),
            ("coefficients", vec_out(py, r.coefficients)),
        ]
        .into_py_dict(py)
        .map(Bound::into_any),
        None => Ok(py.None().into_bound(py)),
    };
    representatives.and_then(|representatives| {
        extra
            .into_iter()
            .chain([
                ("dims", vec_out(py, v.dims)),
                ("offsets", vec_out(py, v.offsets)),
                ("times", vec_out(py, v.times)),
                ("births", vec_out(py, v.births)),
                ("deaths", vec_out(py, v.deaths)),
                ("birth_simplices", vec_out(py, v.birth_simplices)),
                ("death_simplices", vec_out(py, v.death_simplices)),
                ("transpositions", scalar_out(py, v.transpositions)),
                ("switches", scalar_out(py, v.switches)),
                ("representatives", representatives),
            ])
            .into_py_dict(py)
            .map(Bound::into_any)
    })
}

#[pyfunction]
fn vineyard<'py>(
    py: Python<'py>,
    vertices: PyReadonlyArray1<'py, i32>,
    offsets: PyReadonlyArray1<'py, u32>,
    frames: PyReadonlyArray1<'py, f64>,
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: PyReadonlyArray1<'py, f64>,
    with_reps: bool,
    rep_dims: PyReadonlyArray1<'py, u32>,
    filter_dims: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let (vertices, offsets, frames) = (owned(&vertices)?, owned(&offsets)?, owned(&frames)?);
    let (rep_times, rep_dims) = (owned(&rep_times)?, owned(&rep_dims)?);
    let v = call(py, || {
        api::vineyard(
            &vertices,
            &offsets,
            &frames,
            frame_count,
            min_persistence,
            coeff_field,
            &rep_times,
            with_reps,
            &rep_dims,
            filter_dims,
        )
    })?;
    vines_out(py, v, [])
}

#[pyfunction]
fn cubical_vineyard<'py>(
    py: Python<'py>,
    dimensions: PyReadonlyArray1<'py, u32>,
    frames: PyReadonlyArray1<'py, f64>,
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: PyReadonlyArray1<'py, f64>,
    with_reps: bool,
    rep_dims: PyReadonlyArray1<'py, u32>,
    filter_dims: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let (dimensions, frames) = (owned(&dimensions)?, owned(&frames)?);
    let (rep_times, rep_dims) = (owned(&rep_times)?, owned(&rep_dims)?);
    let v = call(py, || {
        api::cubical_vineyard(
            &dimensions,
            &frames,
            frame_count,
            min_persistence,
            coeff_field,
            &rep_times,
            with_reps,
            &rep_dims,
            filter_dims,
        )
    })?;
    vines_out(py, v, [])
}

#[pyfunction]
fn rips_vineyard<'py>(
    py: Python<'py>,
    clouds: PyReadonlyArray1<'py, f64>,
    dimension: u32,
    frame_count: u32,
    max_edge_length: f64,
    max_dim: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: PyReadonlyArray1<'py, f64>,
    with_reps: bool,
    rep_dims: PyReadonlyArray1<'py, u32>,
    filter_dims: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let clouds = owned(&clouds)?;
    let (rep_times, rep_dims) = (owned(&rep_times)?, owned(&rep_dims)?);
    let r = call(py, || {
        api::rips_vineyard(
            &clouds,
            dimension,
            frame_count,
            max_edge_length,
            max_dim,
            min_persistence,
            coeff_field,
            &rep_times,
            with_reps,
            &rep_dims,
            filter_dims,
        )
    })?;
    vines_out(
        py,
        r.vines,
        [
            ("vertices", vec_out(py, r.vertices)),
            ("complex_offsets", vec_out(py, r.offsets)),
            ("filtrations", vec_out(py, r.filtrations)),
        ],
    )
}

/// Check pending Python signals before waiting on a handle or consuming
/// its snapshot. A Python signal handler can itself use the handle, so
/// this check must precede taking the mutex.
struct HandleAccess<'a, T> {
    handle: &'a T,
}

impl<'a, T> TryFrom<&'a Bound<'_, T>> for HandleAccess<'a, T>
where
    T: pyo3::PyClass<Frozen = pyo3::pyclass::boolean_struct::True> + Sync,
{
    type Error = PyErr;

    fn try_from(handle: &'a Bound<'_, T>) -> PyResult<Self> {
        handle.py().check_signals()?;
        Ok(Self {
            handle: handle.get(),
        })
    }
}

/// The native snapshot behind `topolab_tda.experimental.prepare_complex`.
#[pyclass(module = "topolab_tda._native", frozen)]
struct PreparedComplex(std::sync::Mutex<Option<api::Prepared>>);

#[pymethods]
impl PreparedComplex {
    #[new]
    fn new(
        py: Python<'_>,
        vertices: PyReadonlyArray1<'_, i32>,
        offsets: PyReadonlyArray1<'_, u32>,
        filtrations: PyReadonlyArray1<'_, f64>,
    ) -> PyResult<Self> {
        let (vertices, offsets, filtrations) =
            (owned(&vertices)?, owned(&offsets)?, owned(&filtrations)?);
        let p = call(py, || api::Prepared::new(&vertices, &offsets, &filtrations))?;
        Ok(PreparedComplex(std::sync::Mutex::new(Some(p))))
    }

    /// The diagram over Z/`coeff_field`, `[dimension, birth, death] * m`.
    fn persistence<'py>(
        slf: HandleAccess<'_, Self>,
        py: Python<'py>,
        coeff_field: i32,
    ) -> PyResult<Bound<'py, PyAny>> {
        let out = call(py, || {
            let mut guard = slf.handle.0.lock().unwrap_or_else(|e| e.into_inner());
            match guard.as_mut() {
                Some(p) => p.persistence(coeff_field),
                None => Err(Failure::error("prepared complex has been disposed")),
            }
        })?;
        Ok(vec_out(py, out))
    }

    /// Frees the snapshot; idempotent.
    fn dispose(slf: HandleAccess<'_, Self>, py: Python<'_>) {
        let taken = {
            let mut guard = slf.handle.0.lock().unwrap_or_else(|e| e.into_inner());
            guard.take()
        };
        py.detach(move || drop(taken));
    }

    /// Whether [`Self::dispose`] has run.
    #[getter]
    fn disposed(slf: HandleAccess<'_, Self>) -> bool {
        slf.handle
            .0
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_none()
    }
}

#[pyfunction]
fn cubical_persistence<'py>(
    py: Python<'py>,
    dimensions: PyReadonlyArray1<'py, u32>,
    values: PyReadonlyArray1<'py, f64>,
    coeff_field: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (dimensions, values) = (owned(&dimensions)?, owned(&values)?);
    let out = call(py, || {
        api::cubical_persistence(&dimensions, &values, coeff_field)
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn cubical_vertex_persistence<'py>(
    py: Python<'py>,
    values: PyReadonlyArray1<'py, f64>,
    width: u32,
    height: u32,
) -> PyResult<Bound<'py, PyAny>> {
    let values = owned(&values)?;
    let out = call(py, || {
        api::cubical_vertex_persistence(&values, width, height)
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn rips_persistence<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let out = call(py, || {
        api::rips_persistence(&points, dimension, max_dim, threshold, modulus)
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn rips_persistence_from_matrix<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray1<'py, f64>,
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let matrix = owned(&matrix)?;
    let out = call(py, || {
        api::rips_persistence_from_matrix(&matrix, num_points, max_dim, threshold, modulus)
    })?;
    Ok(vec_out(py, out))
}

fn representatives_out<'py>(
    py: Python<'py>,
    r: api::Representatives,
) -> PyResult<Bound<'py, PyAny>> {
    [
        ("pairs", vec_out(py, r.pairs)),
        ("pair_index", vec_out(py, r.pair_index)),
        ("simplex_offsets", vec_out(py, r.simplex_offsets)),
        ("vertex_offsets", vec_out(py, r.vertex_offsets)),
        ("vertices", vec_out(py, r.vertices)),
        ("coefficients", vec_out(py, r.coefficients)),
    ]
    .into_py_dict(py)
    .map(Bound::into_any)
}

#[pyfunction]
fn rips_representatives<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let r = call(py, || {
        api::rips_representatives(
            &points,
            dimension,
            max_dim,
            threshold,
            modulus,
            kind,
            dims_mask,
            min_persistence,
        )
    })?;
    representatives_out(py, r)
}

#[pyfunction]
fn rips_representatives_from_matrix<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray1<'py, f64>,
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let matrix = owned(&matrix)?;
    let r = call(py, || {
        api::rips_representatives_from_matrix(
            &matrix,
            num_points,
            max_dim,
            threshold,
            modulus,
            kind,
            dims_mask,
            min_persistence,
        )
    })?;
    representatives_out(py, r)
}

/// `(indices, values)`, `values` `None` unless asked for.
#[pyfunction]
fn zigzag_persistence<'py>(
    py: Python<'py>,
    records: PyReadonlyArray1<'py, f64>,
    with_values: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let records = owned(&records)?;
    let z = call(py, || api::zigzag(&records, with_values))?;
    let values = match z.values {
        Some(v) => vec_out(py, v),
        None => py.None().into_bound(py),
    };
    PyTuple::new(py, [vec_out(py, z.indices), values]).map(Bound::into_any)
}

#[pyfunction]
fn volume_optimal_cycles<'py>(
    py: Python<'py>,
    vertices: PyReadonlyArray1<'py, i32>,
    offsets: PyReadonlyArray1<'py, u32>,
    filtrations: PyReadonlyArray1<'py, f64>,
    ambient_dim: i32,
    single: bool,
    birth: f64,
    death: f64,
    min_persistence: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let (vertices, offsets, filtrations) =
        (owned(&vertices)?, owned(&offsets)?, owned(&filtrations)?);
    let out = call(py, || {
        api::volume_optimal_cycles(
            &vertices,
            &offsets,
            &filtrations,
            ambient_dim,
            single,
            birth,
            death,
            min_persistence,
        )
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn diagram_bottleneck<'py>(
    py: Python<'py>,
    d: PyReadonlyArray1<'py, f64>,
    e: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let (d, e) = (owned(&d)?, owned(&e)?);
    let out = call(py, || api::diagram_bottleneck(&d, &e))?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn diagram_wasserstein<'py>(
    py: Python<'py>,
    d: PyReadonlyArray1<'py, f64>,
    e: PyReadonlyArray1<'py, f64>,
    order: f64,
    internal_p: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let (d, e) = (owned(&d)?, owned(&e)?);
    let out = call(py, || api::diagram_wasserstein(&d, &e, order, internal_p))?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn persistence_landscape<'py>(
    py: Python<'py>,
    pairs: PyReadonlyArray1<'py, f64>,
    first: i32,
    last: i32,
    grid: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let (pairs, grid) = (owned(&pairs)?, owned(&grid)?);
    let out = call(py, || {
        api::persistence_landscape(&pairs, first, last, &grid)
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn persistence_image<'py>(
    py: Python<'py>,
    pairs: PyReadonlyArray1<'py, f64>,
    rows: i32,
    cols: i32,
    auto_bounds: bool,
    birth_min: f64,
    birth_max: f64,
    pers_min: f64,
    pers_max: f64,
    sigma: f64,
    weight_power: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let pairs = owned(&pairs)?;
    let out = call(py, || {
        api::persistence_image(
            &pairs,
            rows,
            cols,
            auto_bounds,
            birth_min,
            birth_max,
            pers_min,
            pers_max,
            sigma,
            weight_power,
        )
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn betti_curve<'py>(
    py: Python<'py>,
    diagram: PyReadonlyArray1<'py, f64>,
    grid: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let (diagram, grid) = (owned(&diagram)?, owned(&grid)?);
    let out = call(py, || api::betti_curve(&diagram, &grid))?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn betti_numbers<'py>(
    py: Python<'py>,
    diagram: PyReadonlyArray1<'py, f64>,
    t: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let diagram = owned(&diagram)?;
    let out = call(py, || api::betti_numbers(&diagram, t))?;
    Ok(vec_out(py, out))
}

// ---------------------------------------------------------------------------
// The builders of rust/tda-wasm/src/bind_builders.rs and bind_geometry.rs
// ---------------------------------------------------------------------------

/// A complex with a builder's `projection_info` (`(rank, max_distance)` or `None`).
fn flattenable_out<'py>(
    py: Python<'py>,
    s: &api::Simplices,
    f: Option<tda_core::alpha::flatten::ProjectionInfo>,
) -> PyResult<Bound<'py, PyAny>> {
    pair_out(py, simplices_out(py, s), projection_info_out(py, f))
}

#[pyfunction]
fn weighted_alpha_complex<'py>(
    py: Python<'py>,
    coords: PyReadonlyArray1<'py, f64>,
    max_squared_radius: f64,
    relative_projection_tolerance: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let coords = owned(&coords)?;
    let (rows, f) = call(py, || {
        let (complex, f) = api::alpha::weighted_alpha_complex(
            &coords,
            max_squared_radius,
            relative_projection_tolerance,
        )?;
        Ok((alpha_rows(&complex), f))
    })?;
    pair_out(py, alpha_rows_out(py, rows), projection_info_out(py, f))
}

/// The simplices of an alpha complex as flat arrays: the vertex ids end to
/// end, the offsets and the values.
type FlatRows = (Vec<i32>, Vec<u32>, Vec<f64>);

fn alpha_rows(complex: &tda_core::alpha::AlphaRows) -> FlatRows {
    let n = complex.rows().len();
    let mut vertices = Vec::with_capacity(complex.vertex_entries() as usize);
    let mut offsets = Vec::with_capacity(n + 1);
    let mut values = Vec::with_capacity(n);
    offsets.push(0u32);
    for (row, value) in complex.rows() {
        vertices.extend(row.iter().map(|&v| v as i32));
        offsets.push(vertices.len() as u32);
        values.push(value);
    }
    (vertices, offsets, values)
}

fn alpha_rows_out<'py>(py: Python<'py>, (v, o, f): FlatRows) -> PyResult<Bound<'py, PyAny>> {
    PyTuple::new(py, [vec_out(py, v), vec_out(py, o), vec_out(py, f)]).map(Bound::into_any)
}

#[pyfunction]
fn weighted_alpha_pipeline<'py>(
    py: Python<'py>,
    coords: PyReadonlyArray1<'py, f64>,
    max_squared_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
    relative_projection_tolerance: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let coords = owned(&coords)?;
    let (pairs, simplices, projection_info) = call(py, || {
        if !with_simplices {
            let (pairs, projection_info) = api::alpha::alpha_diagram(
                &coords,
                max_squared_radius,
                coeff_field,
                relative_projection_tolerance,
            )?;
            return Ok((tda_core::flatten_pairs(&pairs), None, projection_info));
        }
        let fused = api::alpha::alpha_with_complex(
            &coords,
            max_squared_radius,
            coeff_field,
            relative_projection_tolerance,
        )?;
        Ok((
            api::diagram_values(&fused.diagram),
            Some(alpha_rows(&fused.complex)),
            fused.projection_info,
        ))
    })?;
    let pairs = vec_out(py, pairs);
    let simplices = match simplices {
        Some(rows) => alpha_rows_out(py, rows),
        None => Ok(py.None().into_bound(py)),
    };
    let base = simplices.and_then(|s| [("pairs", pairs), ("simplices", s)].into_py_dict(py));
    let extras = projection_info_out(py, projection_info)
        .and_then(|f| [("projection_info", f)].into_py_dict(py));
    merge_extras(base, extras)
}

#[pyfunction]
fn delaunay_cech_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    relative_projection_tolerance: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let (s, f) = call(py, || {
        api::alpha::delaunay_cech_complex(
            &points,
            dimension,
            max_radius,
            max_simplex_dimension,
            relative_projection_tolerance,
        )
    })?;
    flattenable_out(py, &s, f)
}

fn order_k_mosaic_extras<'py>(
    py: Python<'py>,
    x: api::kfold::OrderKMosaicExtras,
) -> PyResult<Bound<'py, PyDict>> {
    [
        ("mosaic_vertices", vec_out(py, x.mosaic_vertices)),
        ("mosaic_width", scalar_out(py, x.mosaic_width)),
        ("mosaic_count", scalar_out(py, x.mosaic_count)),
        ("num_mosaic_cells", scalar_out(py, x.num_mosaic_cells)),
        ("num_octahedra", scalar_out(py, x.num_octahedra)),
        ("num_top_rhomboids", scalar_out(py, x.num_top_rhomboids)),
        (
            "num_cells_with_nonfinite_squared_radius",
            scalar_out(py, x.num_cells_with_nonfinite_squared_radius),
        ),
        (
            "num_exact_sign_fallbacks",
            scalar_out(py, x.num_exact_sign_fallbacks),
        ),
        (
            "num_incomplete_rhomboid_intervals",
            scalar_out(py, x.num_incomplete_rhomboid_intervals),
        ),
        ("used_exact_fallback", scalar_out(py, x.used_exact_fallback)),
        (
            "squared_radius_reference",
            scalar_out(py, x.squared_radius_reference),
        ),
    ]
    .into_py_dict(py)
}

/// `(complex, extras)`.
#[pyfunction]
fn order_k_delaunay_mosaic<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let (s, x) = call(py, || {
        api::kfold::kfold_complex(&points, k, max_squared_radius, max_simplex_dim)
    })?;
    pair_out(
        py,
        simplices_out(py, &s),
        order_k_mosaic_extras(py, x).map(Bound::into_any),
    )
}

#[pyfunction]
fn order_k_delaunay_mosaic_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let (x, p) = call(py, || {
        api::kfold::kfold_pipeline(
            &points,
            k,
            max_squared_radius,
            max_simplex_dim,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, order_k_mosaic_extras(py, x))
}

#[pyfunction]
fn rips_type_ellipsoid_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_filtration: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let s = call(py, || {
        api::ellipsoid::rips_complex(
            &points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dimension,
            max_filtration,
        )
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn rips_type_ellipsoid_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_filtration: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let p = call(py, || {
        api::ellipsoid::rips_pipeline(
            &points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dimension,
            max_filtration,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, Ok(PyDict::new(py)))
}

#[pyfunction]
fn ellipsoidal_cech_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_radius: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let s = call(py, || {
        api::ellipsoid::cech_complex(
            &points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dimension,
            max_radius,
        )
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn ellipsoidal_cech_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dimension: i32,
    max_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let p = call(py, || {
        api::ellipsoid::cech_pipeline(
            &points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dimension,
            max_radius,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, Ok(PyDict::new(py)))
}

#[pyfunction]
fn ellipsoid_geometry<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let out = call(py, || {
        api::ellipsoid::geometry(&points, dimension, neighborhood_size, axes_ratio)
    })?;
    Ok(vec_out(py, out))
}

#[pyfunction]
fn wing_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    q: f64,
    theta: f64,
    normals_or_k: PyReadonlyArray1<'py, f64>,
    max_simplex_dimension: i32,
    max_eps: f64,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, normals_or_k) = (owned(&points)?, owned(&normals_or_k)?);
    let s = call(py, || {
        api::wing::wing_complex(
            &points,
            q,
            theta,
            &normals_or_k,
            max_simplex_dimension,
            max_eps,
        )
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn wing_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    q: f64,
    theta: f64,
    normals_or_k: PyReadonlyArray1<'py, f64>,
    max_simplex_dimension: i32,
    max_eps: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, normals_or_k) = (owned(&points)?, owned(&normals_or_k)?);
    let p = call(py, || {
        api::wing::wing_pipeline(
            &points,
            q,
            theta,
            &normals_or_k,
            max_simplex_dimension,
            max_eps,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, Ok(PyDict::new(py)))
}

#[pyfunction]
fn wing_geometry<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    q: f64,
    theta: f64,
    normals_or_k: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, normals_or_k) = (owned(&points)?, owned(&normals_or_k)?);
    let out = call(py, || {
        api::wing::wing_geometry(&points, q, theta, &normals_or_k)
    })?;
    Ok(vec_out(py, out))
}

fn box_extras<'py>(py: Python<'py>, x: api::boxes::BoxExtras) -> PyResult<Bound<'py, PyDict>> {
    [
        (
            "box_extents",
            match x.box_extents {
                Some(e) => vec_out(py, e),
                None => py.None().into_bound(py),
            },
        ),
        ("dimension", scalar_out(py, x.dimension)),
        ("num_boxes", scalar_out(py, x.num_boxes)),
        ("num_steps", scalar_out(py, x.num_steps)),
        ("step_size", scalar_out(py, x.step_size)),
        ("alpha", scalar_out(py, x.alpha)),
        ("max_birth_step", scalar_out(py, x.max_birth_step)),
        ("num_edges", scalar_out(py, x.num_edges)),
        ("num_expansions", scalar_out(py, x.num_expansions)),
        ("num_descent_steps", scalar_out(py, x.num_descent_steps)),
        (
            "num_iteration_cap_hits",
            scalar_out(py, x.num_iteration_cap_hits),
        ),
    ]
    .into_py_dict(py)
}

/// `(complex, extras)`.
#[pyfunction]
fn box_filtration<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let (s, x) = call(py, || {
        api::boxes::box_complex(
            &points,
            dimension,
            step_size,
            alpha,
            max_steps,
            max_simplex_dim,
            include_box_extents,
        )
    })?;
    pair_out(
        py,
        simplices_out(py, &s),
        box_extras(py, x).map(Bound::into_any),
    )
}

#[pyfunction]
fn box_filtration_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: bool,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let (x, p) = call(py, || {
        api::boxes::box_pipeline(
            &points,
            dimension,
            step_size,
            alpha,
            max_steps,
            max_simplex_dim,
            include_box_extents,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, box_extras(py, x))
}

#[pyfunction]
fn cech_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let s = call(py, || {
        api::geometry::cech_complex(&points, dimension, max_radius, max_simplex_dimension)
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn cech_pipeline<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let p = call(py, || {
        api::geometry::cech_pipeline(
            &points,
            dimension,
            max_radius,
            max_simplex_dimension,
            coeff_field,
            with_simplices,
        )
    })?;
    pipeline_out(py, p, Ok(PyDict::new(py)))
}

#[pyfunction]
fn witness_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let s = call(py, || {
        api::geometry::witness_complex(
            &points,
            dimension,
            num_landmarks,
            max_alpha_square,
            max_simplex_dimension,
        )
    })?;
    simplices_out(py, &s)
}

#[pyfunction]
fn chromatic_alpha_complex<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: u32,
    colors: PyReadonlyArray1<'py, f64>,
    max_squared_radius: f64,
    max_simplex_dimension: i32,
    subset_x_and_all_points: bool,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, colors) = (owned(&points)?, owned(&colors)?);
    let s = call(py, || {
        api::chromatic_alpha::chromatic_alpha_flat(
            &points,
            dimension,
            &colors,
            max_squared_radius,
            max_simplex_dimension,
            subset_x_and_all_points,
        )
    })?;
    PyTuple::new(
        py,
        [
            vec_out(py, s.vertices),
            vec_out(py, s.offsets),
            vec_out(py, s.values),
        ],
    )
    .map(Bound::into_any)
}

// ---------------------------------------------------------------------------
// Two-parameter persistence (rust/tda-wasm/src/bind_two_parameter.rs)
// ---------------------------------------------------------------------------

use api::two_parameter as two;

/// A presentation as `(xs, ys, generators, relations, offsets, rows)`.
fn presentation_out(py: Python<'_>, f: two::Flat) -> PyResult<Bound<'_, PyAny>> {
    PyTuple::new(
        py,
        [
            vec_out(py, f.xs),
            vec_out(py, f.ys),
            vec_out(py, f.generators),
            vec_out(py, f.relations),
            vec_out(py, f.offsets),
            vec_out(py, f.rows),
        ],
    )
    .map(Bound::into_any)
}

/// Barcodes along lines as `(pairs, offsets, lines)`, `offsets` in pairs,
/// `lines` the lines as the engine built them (`[px, py, dx, dy]` each).
fn barcodes_out(py: Python<'_>, b: two::Barcodes) -> PyResult<Bound<'_, PyAny>> {
    PyTuple::new(
        py,
        [
            vec_out(py, b.pairs),
            vec_out(py, b.offsets),
            vec_out(py, b.lines),
        ],
    )
    .map(Bound::into_any)
}

/// The six arrays of a presentation, copied.
type Arrays = (Vec<f64>, Vec<f64>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>);

fn presentation_in(
    xs: &PyReadonlyArray1<'_, f64>,
    ys: &PyReadonlyArray1<'_, f64>,
    generators: &PyReadonlyArray1<'_, u32>,
    relations: &PyReadonlyArray1<'_, u32>,
    offsets: &PyReadonlyArray1<'_, u32>,
    rows: &PyReadonlyArray1<'_, u32>,
) -> PyResult<Arrays> {
    Ok((
        owned(xs)?,
        owned(ys)?,
        owned(generators)?,
        owned(relations)?,
        owned(offsets)?,
        owned(rows)?,
    ))
}

#[pyfunction]
fn function_rips_presentation<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    values: PyReadonlyArray1<'py, f64>,
    threshold: f64,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, values) = (owned(&points)?, owned(&values)?);
    let f = call(py, || {
        two::function_rips_points(&points, dimension, &values, threshold, degree)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn function_rips_presentation_from_matrix<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray1<'py, f64>,
    num_points: i32,
    values: PyReadonlyArray1<'py, f64>,
    threshold: f64,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (matrix, values) = (owned(&matrix)?, owned(&values)?);
    let f = call(py, || {
        two::function_rips_matrix(&matrix, num_points, &values, threshold, degree)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn degree_rips_presentation<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dimension: i32,
    threshold: f64,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let points = owned(&points)?;
    let f = call(py, || {
        two::degree_rips_points(&points, dimension, threshold, degree)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn degree_rips_presentation_from_matrix<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray1<'py, f64>,
    num_points: i32,
    threshold: f64,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let matrix = owned(&matrix)?;
    let f = call(py, || {
        two::degree_rips_matrix(&matrix, num_points, threshold, degree)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn bifiltration_presentation<'py>(
    py: Python<'py>,
    dims: PyReadonlyArray1<'py, u8>,
    grades: PyReadonlyArray1<'py, f64>,
    offsets: PyReadonlyArray1<'py, u32>,
    facets: PyReadonlyArray1<'py, u32>,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (dims, grades) = (owned(&dims)?, owned(&grades)?);
    let (offsets, facets) = (owned(&offsets)?, owned(&facets)?);
    let f = call(py, || {
        two::bifiltration(&dims, &grades, &offsets, &facets, degree)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn multicritical_presentation<'py>(
    py: Python<'py>,
    dims: PyReadonlyArray1<'py, u8>,
    grade_offsets: PyReadonlyArray1<'py, u32>,
    grades: PyReadonlyArray1<'py, f64>,
    offsets: PyReadonlyArray1<'py, u32>,
    facets: PyReadonlyArray1<'py, u32>,
    degree: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (dims, grade_offsets, grades) = (owned(&dims)?, owned(&grade_offsets)?, owned(&grades)?);
    let (offsets, facets) = (owned(&offsets)?, owned(&facets)?);
    let f = call(py, || {
        two::multicritical(&dims, &grade_offsets, &grades, &offsets, &facets, degree)
    })?;
    presentation_out(py, f)
}

/// `(syzygies, hilbert)`.
#[pyfunction]
fn presentation_invariants<'py>(
    py: Python<'py>,
    xs: PyReadonlyArray1<'py, f64>,
    ys: PyReadonlyArray1<'py, f64>,
    generators: PyReadonlyArray1<'py, u32>,
    relations: PyReadonlyArray1<'py, u32>,
    offsets: PyReadonlyArray1<'py, u32>,
    rows: PyReadonlyArray1<'py, u32>,
) -> PyResult<Bound<'py, PyAny>> {
    let (xs, ys, g, r, o, w) = presentation_in(&xs, &ys, &generators, &relations, &offsets, &rows)?;
    let i = call(py, || two::invariants(&xs, &ys, &g, &r, &o, &w))?;
    PyTuple::new(py, [vec_out(py, i.syzygies), vec_out(py, i.hilbert)]).map(Bound::into_any)
}

/// `(pairs, offsets, lines)`: the barcodes along the lines end to end, and
/// the lines as the engine built them. `lines` holds `[px, py, a, b]` per
/// line and `angles` one flag per line: 0 for the direction `(a, b)`, 1 for
/// `a` degrees from the first axis.
#[pyfunction]
fn presentation_slices<'py>(
    py: Python<'py>,
    xs: PyReadonlyArray1<'py, f64>,
    ys: PyReadonlyArray1<'py, f64>,
    generators: PyReadonlyArray1<'py, u32>,
    relations: PyReadonlyArray1<'py, u32>,
    offsets: PyReadonlyArray1<'py, u32>,
    rows: PyReadonlyArray1<'py, u32>,
    lines: PyReadonlyArray1<'py, f64>,
    angles: PyReadonlyArray1<'py, u8>,
) -> PyResult<Bound<'py, PyAny>> {
    let (xs, ys, g, r, o, w) = presentation_in(&xs, &ys, &generators, &relations, &offsets, &rows)?;
    let (lines, angles) = (owned(&lines)?, owned(&angles)?);
    let b = call(py, || {
        two::slices(&xs, &ys, &g, &r, &o, &w, &lines, &angles)
    })?;
    barcodes_out(py, b)
}

#[pyfunction]
fn presentation_coarsen<'py>(
    py: Python<'py>,
    xs: PyReadonlyArray1<'py, f64>,
    ys: PyReadonlyArray1<'py, f64>,
    generators: PyReadonlyArray1<'py, u32>,
    relations: PyReadonlyArray1<'py, u32>,
    offsets: PyReadonlyArray1<'py, u32>,
    rows: PyReadonlyArray1<'py, u32>,
    xbins: i32,
    ybins: i32,
    x_range: PyReadonlyArray1<'py, f64>,
    y_range: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let (xs, ys, g, r, o, w) = presentation_in(&xs, &ys, &generators, &relations, &offsets, &rows)?;
    let (x_range, y_range) = (owned(&x_range)?, owned(&y_range)?);
    let f = call(py, || {
        two::coarsen(&xs, &ys, &g, &r, &o, &w, xbins, ybins, &x_range, &y_range)
    })?;
    presentation_out(py, f)
}

#[pyfunction]
fn firep_presentation<'py>(
    py: Python<'py>,
    high_grades: PyReadonlyArray1<'py, f64>,
    high_offsets: PyReadonlyArray1<'py, u32>,
    high_rows: PyReadonlyArray1<'py, u32>,
    low_grades: PyReadonlyArray1<'py, f64>,
    low_offsets: PyReadonlyArray1<'py, u32>,
    low_rows: PyReadonlyArray1<'py, u32>,
    low_rank: i32,
) -> PyResult<Bound<'py, PyAny>> {
    let (hg, ho, hr) = (
        owned(&high_grades)?,
        owned(&high_offsets)?,
        owned(&high_rows)?,
    );
    let (lg, lo, lr) = (owned(&low_grades)?, owned(&low_offsets)?, owned(&low_rows)?);
    let f = call(py, || two::firep(&hg, &ho, &hr, &lg, &lo, &lr, low_rank))?;
    presentation_out(py, f)
}

/// A RIVET refusal: a `TypeError` for a value of the wrong kind (the npm
/// package's `TypeError`), else as every engine call.
fn rivet_failure(f: two::RivetFailure) -> PyErr {
    match f {
        two::RivetFailure::Type(m) => PyTypeError::new_err(m),
        two::RivetFailure::Other(f) => failure(f),
    }
}

/// A RIVET input file read (`text` its UTF-8 bytes), as a dict: `datatype`,
/// `flags` (a list of `(name, value or None)` in the order of their first
/// lines), `max_distance`, and the data of its kind as flat arrays: `coords`
/// and `d` (`points`, `points_fn`), `distances` and `n` (`metric`,
/// `metric_fn`, the full matrix), `values` (`_fn`), `dims`, `grades`,
/// `offsets`, `facets` and, when a simplex has several grades,
/// `grade_offsets` (`bifiltration`), `high_grades`, `high_offsets`,
/// `high_rows`, `low_grades`, `low_offsets`, `low_rows` and `low_rank`
/// (`firep`).
#[pyfunction]
fn rivet_input<'py>(py: Python<'py>, text: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    use tda_core::two_parameter::RivetData;
    let text = text.to_vec();
    let r = run(py, rivet_failure, || two::rivet_input(&text))?;
    let flags: Vec<(String, Option<String>)> = r
        .flags()
        .iter()
        .map(|f| (f.name.clone(), f.value.clone()))
        .collect();
    flags.into_pyobject(py).and_then(|flags| {
        let mut fields = vec![
            ("datatype", scalar_out(py, r.datatype().name())),
            ("flags", flags.into_any()),
        ];
        fields.push(("max_distance", scalar_out(py, r.max_distance())));
        match r.data() {
            RivetData::Points { coords, dim } => {
                fields.push(("coords", slice_out(py, coords)));
                fields.push(("d", scalar_out(py, dim)));
            }
            RivetData::PointsFn {
                values,
                coords,
                dim,
            } => {
                fields.push(("coords", slice_out(py, coords)));
                fields.push(("d", scalar_out(py, dim)));
                fields.push(("values", slice_out(py, values)));
            }
            RivetData::Metric { distances, n } => {
                fields.push(("distances", slice_out(py, distances)));
                fields.push(("n", scalar_out(py, n)));
            }
            RivetData::MetricFn {
                values,
                distances,
                n,
            } => {
                fields.push(("distances", slice_out(py, distances)));
                fields.push(("n", scalar_out(py, n)));
                fields.push(("values", slice_out(py, values)));
            }
            RivetData::Bifiltration(b) => {
                fields.push(("dims", slice_out(py, &b.dims)));
                fields.push(("grades", slice_out(py, b.grades.as_flattened())));
                fields.push(("offsets", slice_out(py, &b.offsets)));
                fields.push(("facets", slice_out(py, &b.facets)));
                if let Some(g) = &b.grade_offsets {
                    fields.push(("grade_offsets", slice_out(py, g)));
                }
            }
            RivetData::Firep(f) => {
                fields.push(("high_grades", slice_out(py, f.high.grades.as_flattened())));
                fields.push(("high_offsets", slice_out(py, &f.high.offsets)));
                fields.push(("high_rows", slice_out(py, &f.high.rows)));
                fields.push(("low_grades", slice_out(py, f.low.grades.as_flattened())));
                fields.push(("low_offsets", slice_out(py, &f.low.offsets)));
                fields.push(("low_rows", slice_out(py, &f.low.rows)));
                fields.push(("low_rank", scalar_out(py, f.low_rank)));
            }
        }
        fields.into_py_dict(py).map(Bound::into_any)
    })
}

/// The minimal presentation of the module a RIVET input file describes
/// (`text` its UTF-8 bytes), in degree `degree`, or the file's
/// `--homology` when `degree` is `None` (0 without it), as `(arrays,
/// degree)`: the six arrays of the presentation and the degree used.
#[pyfunction]
#[pyo3(signature = (text, degree))]
fn rivet_presentation<'py>(
    py: Python<'py>,
    text: &[u8],
    degree: Option<i32>,
) -> PyResult<Bound<'py, PyAny>> {
    let text = text.to_vec();
    let (f, degree) = run(py, rivet_failure, || two::rivet(&text, degree))?;
    pair_out(py, presentation_out(py, f), Ok(scalar_out(py, degree)))
}

/// The native augmented arrangement behind
/// `topolab_tda.experimental.augmented_arrangement`.
#[pyclass(module = "topolab_tda._native", frozen)]
struct TwoParameterArrangement(std::sync::Mutex<Option<two::ArrangementHandle>>);

impl TwoParameterArrangement {
    /// `f` on the arrangement, or the `RuntimeError` of a disposed one.
    fn with<T>(&self, f: impl FnOnce(&two::ArrangementHandle) -> api::Out<T>) -> api::Out<T> {
        let guard = self.0.lock().unwrap_or_else(|e| e.into_inner());
        match guard.as_ref() {
            Some(a) => f(a),
            None => Err(Failure::error("augmented arrangement has been disposed")),
        }
    }
}

#[pymethods]
impl TwoParameterArrangement {
    #[new]
    fn new(
        py: Python<'_>,
        xs: PyReadonlyArray1<'_, f64>,
        ys: PyReadonlyArray1<'_, f64>,
        generators: PyReadonlyArray1<'_, u32>,
        relations: PyReadonlyArray1<'_, u32>,
        offsets: PyReadonlyArray1<'_, u32>,
        rows: PyReadonlyArray1<'_, u32>,
    ) -> PyResult<Self> {
        let (xs, ys, g, r, o, w) =
            presentation_in(&xs, &ys, &generators, &relations, &offsets, &rows)?;
        let a = call(py, || two::ArrangementHandle::new(&xs, &ys, &g, &r, &o, &w))?;
        Ok(TwoParameterArrangement(std::sync::Mutex::new(Some(a))))
    }

    /// `[anchors, vertices, faces, templates, transpositions, reductions]`.
    fn stats<'py>(slf: HandleAccess<'_, Self>, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let out = call(py, || slf.handle.with(|a| Ok(a.stats())))?;
        Ok(vec_out(py, out))
    }

    /// The anchors as grades `[x, y, ...]`.
    fn anchors<'py>(slf: HandleAccess<'_, Self>, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let out = call(py, || slf.handle.with(|a| Ok(a.anchors())))?;
        Ok(vec_out(py, out))
    }

    /// `(pairs, offsets, lines)` along `lines`, as `presentation_slices`.
    fn barcodes<'py>(
        slf: HandleAccess<'_, Self>,
        py: Python<'py>,
        lines: PyReadonlyArray1<'py, f64>,
        angles: PyReadonlyArray1<'py, u8>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let (lines, angles) = (owned(&lines)?, owned(&angles)?);
        let b = call(py, || slf.handle.with(|a| a.barcodes(&lines, &angles)))?;
        barcodes_out(py, b)
    }

    /// Frees the arrangement; idempotent.
    fn dispose(slf: HandleAccess<'_, Self>, py: Python<'_>) {
        let taken = {
            let mut guard = slf.handle.0.lock().unwrap_or_else(|e| e.into_inner());
            guard.take()
        };
        py.detach(move || drop(taken));
    }

    /// Whether [`Self::dispose`] has run.
    #[getter]
    fn disposed(slf: HandleAccess<'_, Self>) -> bool {
        slf.handle
            .0
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_none()
    }
}

// ---------------------------------------------------------------------------
// The ladder (rust/tda-ladder-wasm/src/lib.rs)
// ---------------------------------------------------------------------------

use ladder_wasm::api as ladder;

/// `(intervals, compressed, delta, delta_tilde)`.
#[pyfunction]
fn ladder_interval_approximation<'py>(
    py: Python<'py>,
    n: u32,
    offsets: PyReadonlyArray1<'py, u32>,
    vertices: PyReadonlyArray1<'py, u32>,
    lower: PyReadonlyArray1<'py, u32>,
    upper: PyReadonlyArray1<'py, u32>,
    q: u32,
    p: u32,
) -> PyResult<Bound<'py, PyAny>> {
    let (offsets, vertices) = (owned(&offsets)?, owned(&vertices)?);
    let (lower, upper) = (owned(&lower)?, owned(&upper)?);
    let a = ladder_call(py, || {
        ladder::interval_approximation(n, &offsets, &vertices, &lower, &upper, q, p)
    })?;
    PyTuple::new(
        py,
        [
            vec_out(py, a.intervals),
            vec_out(py, a.compressed),
            vec_out(py, a.delta),
            vec_out(py, a.delta_tilde),
        ],
    )
    .map(Bound::into_any)
}

/// `(course_ranks, multiplicities)`.
#[pyfunction]
fn ladder_decompose_cl4<'py>(
    py: Python<'py>,
    n: u32,
    offsets: PyReadonlyArray1<'py, u32>,
    vertices: PyReadonlyArray1<'py, u32>,
    lower: PyReadonlyArray1<'py, u32>,
    upper: PyReadonlyArray1<'py, u32>,
    q: u32,
    p: u32,
) -> PyResult<Bound<'py, PyAny>> {
    let (offsets, vertices) = (owned(&offsets)?, owned(&vertices)?);
    let (lower, upper) = (owned(&lower)?, owned(&upper)?);
    let (ranks, multiplicities) = ladder_call(py, || {
        ladder::cl4_decompose(n, &offsets, &vertices, &lower, &upper, q, p)
    })?;
    PyTuple::new(py, [vec_out(py, ranks), vec_out(py, multiplicities)]).map(Bound::into_any)
}

#[pyfunction]
fn ladder_course_rank<'py>(
    py: Python<'py>,
    n: u32,
    offsets: PyReadonlyArray1<'py, u32>,
    vertices: PyReadonlyArray1<'py, u32>,
    lower: PyReadonlyArray1<'py, u32>,
    upper: PyReadonlyArray1<'py, u32>,
    labels: PyReadonlyArray1<'py, u32>,
    q: u32,
    p: u32,
) -> PyResult<u32> {
    let (offsets, vertices) = (owned(&offsets)?, owned(&vertices)?);
    let (lower, upper, labels) = (owned(&lower)?, owned(&upper)?, owned(&labels)?);
    ladder_call(py, || {
        ladder::course_function(n, &offsets, &vertices, &lower, &upper, &labels, q, p)
    })
}

/// `(names, dimension_vectors, course_offsets, course_labels, course_ids,
/// course_remarks)`, the strings newline-separated.
#[pyfunction]
fn ladder_cl4_catalogue(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
    ladder_call(py, || Ok(ladder::cl4_catalogue())).and_then(|c| {
        PyTuple::new(
            py,
            [
                scalar_out(py, c.names),
                vec_out(py, c.dimension_vectors),
                vec_out(py, c.course_offsets),
                vec_out(py, c.course_labels),
                scalar_out(py, c.course_ids),
                scalar_out(py, c.course_remarks),
            ],
        )
        .map(Bound::into_any)
    })
}

/// `(cl4_indices, names, dimension_vectors)`.
#[pyfunction]
fn ladder_cln_catalogue(py: Python<'_>, n: u32) -> PyResult<Bound<'_, PyAny>> {
    let c = ladder_call(py, || ladder::cln_catalogue(n))?;
    PyTuple::new(
        py,
        [
            vec_out(py, c.cl4_indices),
            scalar_out(py, c.names),
            vec_out(py, c.dimension_vectors),
        ],
    )
    .map(Bound::into_any)
}

/// `(n, offsets, vertices, lower, upper)`.
#[pyfunction]
fn ladder_rips_thinning<'py>(
    py: Python<'py>,
    points: PyReadonlyArray1<'py, f64>,
    dim: u32,
    in_lower: PyReadonlyArray1<'py, u8>,
    thresholds: PyReadonlyArray1<'py, f64>,
    max_dim: u32,
) -> PyResult<Bound<'py, PyAny>> {
    let (points, in_lower, thresholds) = (owned(&points)?, owned(&in_lower)?, owned(&thresholds)?);
    let f = ladder_call(py, || {
        ladder::rips_thinning_model(&points, dim, &in_lower, &thresholds, max_dim)
    })?;
    PyTuple::new(
        py,
        [
            scalar_out(py, f.n),
            vec_out(py, f.offsets),
            vec_out(py, f.vertices),
            vec_out(py, f.lower),
            vec_out(py, f.upper),
        ],
    )
    .map(Bound::into_any)
}

type Export<'py> =
    &'py dyn Fn(&Bound<'py, PyModule>) -> PyResult<Bound<'py, pyo3::types::PyCFunction>>;

fn register<'py>(m: &Bound<'py, PyModule>, exports: &[Export<'py>]) -> PyResult<()> {
    for wrap in exports {
        m.add_function(wrap(m)?)?;
    }
    Ok(())
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PreparedComplex>()?;
    register(
        m,
        &[
            wrap_pyfunction!(version),
            wrap_pyfunction!(filter_pairs),
            wrap_pyfunction!(rips_complex),
            wrap_pyfunction!(rips_complex_from_matrix),
            wrap_pyfunction!(cubical_complex),
            wrap_pyfunction!(persistence),
            wrap_pyfunction!(vineyard),
            wrap_pyfunction!(cubical_vineyard),
            wrap_pyfunction!(rips_vineyard),
            wrap_pyfunction!(cubical_persistence),
            wrap_pyfunction!(cubical_vertex_persistence),
            wrap_pyfunction!(rips_persistence),
            wrap_pyfunction!(rips_persistence_from_matrix),
            wrap_pyfunction!(rips_representatives),
            wrap_pyfunction!(rips_representatives_from_matrix),
            wrap_pyfunction!(zigzag_persistence),
            wrap_pyfunction!(volume_optimal_cycles),
            wrap_pyfunction!(diagram_bottleneck),
            wrap_pyfunction!(diagram_wasserstein),
            wrap_pyfunction!(persistence_landscape),
            wrap_pyfunction!(persistence_image),
            wrap_pyfunction!(betti_curve),
            wrap_pyfunction!(betti_numbers),
            wrap_pyfunction!(weighted_alpha_complex),
            wrap_pyfunction!(weighted_alpha_pipeline),
            wrap_pyfunction!(delaunay_cech_complex),
            wrap_pyfunction!(order_k_delaunay_mosaic),
            wrap_pyfunction!(order_k_delaunay_mosaic_pipeline),
            wrap_pyfunction!(rips_type_ellipsoid_complex),
            wrap_pyfunction!(rips_type_ellipsoid_pipeline),
            wrap_pyfunction!(ellipsoidal_cech_complex),
            wrap_pyfunction!(ellipsoidal_cech_pipeline),
            wrap_pyfunction!(ellipsoid_geometry),
            wrap_pyfunction!(wing_complex),
            wrap_pyfunction!(wing_pipeline),
            wrap_pyfunction!(wing_geometry),
            wrap_pyfunction!(box_filtration),
            wrap_pyfunction!(box_filtration_pipeline),
            wrap_pyfunction!(cech_complex),
            wrap_pyfunction!(cech_pipeline),
            wrap_pyfunction!(witness_complex),
            wrap_pyfunction!(chromatic_alpha_complex),
        ],
    )?;
    m.add_class::<TwoParameterArrangement>()?;
    register(
        m,
        &[
            wrap_pyfunction!(function_rips_presentation),
            wrap_pyfunction!(function_rips_presentation_from_matrix),
            wrap_pyfunction!(degree_rips_presentation),
            wrap_pyfunction!(degree_rips_presentation_from_matrix),
            wrap_pyfunction!(bifiltration_presentation),
            wrap_pyfunction!(multicritical_presentation),
            wrap_pyfunction!(presentation_invariants),
            wrap_pyfunction!(presentation_slices),
            wrap_pyfunction!(presentation_coarsen),
            wrap_pyfunction!(firep_presentation),
            wrap_pyfunction!(rivet_input),
            wrap_pyfunction!(rivet_presentation),
            wrap_pyfunction!(ladder_interval_approximation),
            wrap_pyfunction!(ladder_decompose_cl4),
            wrap_pyfunction!(ladder_course_rank),
            wrap_pyfunction!(ladder_cl4_catalogue),
            wrap_pyfunction!(ladder_cln_catalogue),
            wrap_pyfunction!(ladder_rips_thinning),
        ],
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::panic::panic_any;
    use tda_core::ladder::LadderError;

    #[test]
    fn module_initialization_stops_at_the_first_registration_error() {
        Python::initialize();
        Python::attach(|py| {
            let fixture = PyModule::from_code(
                py,
                c"
from types import ModuleType
class Reject(ModuleType):
    def __setattr__(self, key, value):
        if key == getattr(self, 'reject', None):
            raise RuntimeError('cannot register ' + key)
        super().__setattr__(key, value)
",
                c"module_fixture.py",
                c"module_fixture",
            )
            .unwrap();
            let class = fixture.getattr("Reject").unwrap();
            for (name, next) in [
                ("PreparedComplex", "version"),
                ("filter_pairs", "rips_complex"),
                ("TwoParameterArrangement", "function_rips_presentation"),
                ("ladder_course_rank", "ladder_cl4_catalogue"),
            ] {
                let m = class
                    .call1(("denied",))
                    .unwrap()
                    .cast_into::<PyModule>()
                    .unwrap();
                m.setattr("reject", name).unwrap();
                let err = _native(&m).unwrap_err();
                assert!(err.is_instance_of::<PyRuntimeError>(py));
                assert!(err.to_string().contains(&format!("cannot register {name}")));
                assert!(!m.hasattr(name).unwrap() && !m.hasattr(next).unwrap());
            }
            // PyCFunction creation requires a string module name.
            let m = PyModule::new(py, "invalid").unwrap();
            m.delattr("__name__").unwrap();
            let err = register(&m, &[wrap_pyfunction!(version)]).unwrap_err();
            assert!(!m.hasattr("version").unwrap());
            assert!(err.to_string().contains("name"), "{err}");
        });
    }

    #[test]
    fn nested_output_errors_retain_the_python_exception() {
        Python::initialize();
        Python::attach(|py| {
            // Lists are unhashable. Use the actual dictionary error as a
            // nested result and verify that it survives both positions.
            let fail = || {
                PyDict::new(py)
                    .set_item(pyo3::types::PyList::empty(py), 0)
                    .unwrap_err()
            };
            for err in [
                pair_out(py, Err(fail()), Ok(py.None().into_bound(py))).unwrap_err(),
                pair_out(py, Ok(py.None().into_bound(py)), Err(fail())).unwrap_err(),
                merge_extras(Err(fail()), Ok(PyDict::new(py))).unwrap_err(),
                merge_extras(Ok(PyDict::new(py)), Err(fail())).unwrap_err(),
            ] {
                assert!(err.is_instance_of::<PyTypeError>(py));
                assert!(err.to_string().contains("unhashable"));
            }
            // A collision with a key that cannot be compared forces
            // PyDict_Update to raise while combining valid dictionaries.
            let fixture = PyModule::from_code(
                py,
                c"
class Key:
    def __hash__(self):
        return hash('pairs')
    def __eq__(self, other):
        raise ValueError('cannot compare keys')
",
                c"collision.py",
                c"collision",
            )
            .unwrap();
            let extras = PyDict::new(py);
            extras
                .set_item(fixture.getattr("Key").unwrap().call0().unwrap(), 42)
                .unwrap();
            let p = api::geometry::Pipeline {
                simplices: None,
                pairs: None,
            };
            let e = pipeline_out(py, p, Ok(extras)).unwrap_err();
            assert!(e.is_instance_of::<PyValueError>(py));
            assert_eq!(e.to_string(), "ValueError: cannot compare keys");
        });
    }

    #[test]
    fn python_descriptors_dispatch_to_the_handle_methods() {
        Python::initialize();
        Python::attach(|py| {
            let data = api::Prepared::new(&[0], &[0, 1], &[2.]).unwrap();
            let p = Bound::new(py, PreparedComplex(std::sync::Mutex::new(Some(data)))).unwrap();
            let h = two::ArrangementHandle::new(&[0.], &[0.], &[0, 0], &[], &[0], &[]).unwrap();
            let anchors = h.anchors();
            let stats = h.stats();
            let a =
                Bound::new(py, TwoParameterArrangement(std::sync::Mutex::new(Some(h)))).unwrap();
            assert_eq!(
                a.call_method0("anchors")
                    .unwrap()
                    .extract::<Vec<f64>>()
                    .unwrap(),
                anchors
            );
            assert_eq!(
                a.call_method0("stats")
                    .unwrap()
                    .extract::<Vec<f64>>()
                    .unwrap(),
                stats
            );
            for obj in [a.into_any(), p.into_any()] {
                assert!(!obj.getattr("disposed").unwrap().is_truthy().unwrap());
                assert!(obj.call_method0("dispose").unwrap().is_none());
                assert!(obj.getattr("disposed").unwrap().is_truthy().unwrap());
            }
        });
    }

    fn poison<T>(lock: &std::sync::Mutex<T>) {
        let failure = catch_unwind(AssertUnwindSafe(|| {
            let _guard = lock.lock().unwrap();
            panic_any("interrupted while holding a handle");
        }));
        assert!(failure.is_err());
        assert!(lock.is_poisoned());
    }

    #[test]
    fn poisoned_handles_keep_the_snapshot_and_dispose_once() {
        Python::initialize();
        Python::attach(|py| {
            // One isolated vertex has a single essential H0 interval.
            let data = api::Prepared::new(&[0], &[0, 1], &[2.]).unwrap();
            let prepared = PreparedComplex(std::sync::Mutex::new(Some(data)));
            poison(&prepared.0);
            let prepared = Bound::new(py, prepared).unwrap();
            assert!(!prepared
                .getattr("disposed")
                .unwrap()
                .extract::<bool>()
                .unwrap());
            for field in [2, 5] {
                let pairs = prepared.call_method1("persistence", (field,)).unwrap();
                assert_eq!(
                    pairs.extract::<Vec<f64>>().unwrap(),
                    [0., 2., f64::INFINITY]
                );
            }
            prepared.call_method0("dispose").unwrap();
            prepared.call_method0("dispose").unwrap();
            assert!(prepared
                .getattr("disposed")
                .unwrap()
                .extract::<bool>()
                .unwrap());
            let err = prepared.call_method1("persistence", (2,)).unwrap_err();
            assert!(err.is_instance_of::<pyo3::exceptions::PyRuntimeError>(py));
            assert_eq!(
                err.value(py).str().unwrap().to_str().unwrap(),
                "prepared complex has been disposed"
            );

            // One generator born at (0,0), no relations.
            let handle =
                two::ArrangementHandle::new(&[0.], &[0.], &[0, 0], &[], &[0], &[]).unwrap();
            let anchors = handle.anchors();
            let arrangement = TwoParameterArrangement(std::sync::Mutex::new(Some(handle)));
            poison(&arrangement.0);
            let arrangement = Bound::new(py, arrangement).unwrap();
            assert!(!arrangement
                .getattr("disposed")
                .unwrap()
                .extract::<bool>()
                .unwrap());
            assert_eq!(
                arrangement.get().with(|a| Ok(a.anchors())).unwrap(),
                anchors
            );
            arrangement.call_method0("dispose").unwrap();
            arrangement.call_method0("dispose").unwrap();
            assert!(arrangement
                .getattr("disposed")
                .unwrap()
                .extract::<bool>()
                .unwrap());
            for err in [
                arrangement.call_method0("anchors").unwrap_err(),
                arrangement.call_method0("stats").unwrap_err(),
            ] {
                assert!(err.is_instance_of::<pyo3::exceptions::PyRuntimeError>(py));
                assert_eq!(
                    err.value(py).str().unwrap().to_str().unwrap(),
                    "augmented arrangement has been disposed"
                );
            }
        });
    }

    #[test]
    fn engine_failures_recover_after_reattaching_to_python() {
        Python::initialize();
        Python::attach(|py| {
            let check = |err: PyErr, class: &str, text: &str| {
                assert_eq!(err.get_type(py).name().unwrap().to_str().unwrap(), class);
                assert_eq!(err.value(py).str().unwrap().to_str().unwrap(), text);
                let result = call(py, || api::rips_complex(&[0., 3.], 1, 3., 1)).unwrap();
                assert_eq!(result.filtrations(), &[0., 0., 3.]);
            };
            check(
                call::<()>(py, || panic_any("borrowed")).unwrap_err(),
                "RuntimeError",
                "internal error (a panic in the engine): borrowed",
            );
            check(
                call::<()>(py, || panic_any(String::from("owned"))).unwrap_err(),
                "RuntimeError",
                "internal error (a panic in the engine): owned",
            );
            check(
                call::<()>(py, || panic_any(42_u32)).unwrap_err(),
                "RuntimeError",
                "internal error (a panic in the engine): a panic without a message",
            );
            check(
                call::<()>(py, || panic_any("capacity overflow")).unwrap_err(),
                "MemoryError",
                "allocation failed: capacity overflow",
            );
            check(
                ladder_call::<()>(py, || Err(LadderError::Inconsistent("rank".into())))
                    .unwrap_err(),
                "RuntimeError",
                "inconsistent result: rank",
            );
            check(
                ladder_call::<()>(py, || Err(LadderError::InvalidInput("grade".into())))
                    .unwrap_err(),
                "ValueError",
                "invalid input: grade",
            );
        });
    }
}
