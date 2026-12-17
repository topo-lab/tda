//! The bindings' logic, without `JsValue` (natively testable).
//!
//! A refusal is a [`Failure`] that says which error to throw; `lib.rs`
//! throws it. Invalid input and an input over a size limit map to a
//! `RangeError`, failed computations to an `Error`.
//!
//! Integer arguments arrive as `i32` (JavaScript's ToInt32); unsigned
//! arguments as `u32`. Typed-array arguments arrive as slices, converted by
//! `TypedArray.prototype.set`.

use tda_core::complex::{Complex, Monotonicity};
use tda_core::distances::{DiagramMatching, DistanceError as OtError};
use tda_core::persistence::{validate_coefficient_field, Diagram};
use tda_core::{Error, Pair};

/// The weighted alpha and Delaunay–Čech complexes (`rust/tda-core/src/alpha`).
pub mod alpha;
/// The box filtration (`rust/tda-core/src/boxes.rs`).
pub mod boxes;
/// Chromatic and coupled alpha complexes in 2D and 3D.
pub mod chromatic_alpha;
/// The ellipsoids and both ellipsoid complexes (`rust/tda-core/src/ellipsoid`).
pub mod ellipsoid;
/// The full Čech and witness complexes (`rust/tda-core/src/geometry`).
pub mod geometry;
/// The order-k Delaunay mosaic (`rust/tda-core/src/kfold`).
pub mod kfold;
/// The `getPersistentPairs` test hook.
pub mod pairs;
/// Two-parameter persistence (`rust/tda-core/src/two_parameter`).
pub mod two_parameter;
/// The wing complex and the wings (`rust/tda-core/src/wing`).
pub mod wing;

// ---------------------------------------------------------------------------
// Refusals
// ---------------------------------------------------------------------------

/// A refusal: the message, and whether JavaScript sees a `RangeError` (an
/// argument or a size the engine refused) or an `Error` (an engine
/// failure).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Failure {
    /// `true` for a `RangeError`, `false` for an `Error`.
    pub range: bool,
    /// The error message.
    pub message: String,
}

impl Failure {
    /// A `RangeError`.
    pub fn range(message: impl Into<String>) -> Self {
        Failure {
            range: true,
            message: message.into(),
        }
    }

    /// An `Error` (`std::length_error`, `std::runtime_error`, `std::logic_error`).
    pub fn error(message: impl Into<String>) -> Self {
        Failure {
            range: false,
            message: message.into(),
        }
    }
}

/// What every binding returns.
pub type Out<T> = Result<T, Failure>;

/// The message with its prefix ("invalid input: ", "input too large: "), as a
/// `RangeError`: an input the engine refuses and an input over one of its
/// size limits are both a `RangeError`.
pub fn status(e: Error) -> Failure {
    Failure::range(e.to_string())
}

/// A size limit: a `RangeError` whose message starts with "input too large: ".
pub fn too_large(message: impl Into<String>) -> Failure {
    let m = message.into();
    if m.starts_with("input too large: ") {
        Failure::range(m)
    } else {
        Failure::range(format!("input too large: {m}"))
    }
}

/// Invalid input without its prefix; a size limit with its prefix.
pub fn payload(e: Error) -> Failure {
    e.map_message(Failure::range, |m| status(Error::TooLarge(m)))
}

/// Builder refusals have the same classes, but their size-limit text
/// may already include the prefix.
fn builder_failure(e: Error) -> Failure {
    e.map_message(Failure::range, too_large)
}

/// `rustcore::u32(value, name)`: a non-negative `int` argument.
pub fn non_negative(value: i32, name: &str) -> Out<u32> {
    u32::try_from(value).map_err(|_| Failure::range(format!("{name} must be non-negative")))
}

/// `rustcore::validateField`: a prime from 2 to 2^31 - 1, refused with the
/// reducer's text (no prefix).
pub fn field(coeff_field: i32) -> Out<()> {
    validate_coefficient_field(coeff_field).map_err(payload)
}

/// A number as JavaScript's `String(x)` spells it (`Infinity`, `NaN`,
/// `1e-7`, `0.5`, `1e+21`), as tda-core-c's `js_number` spelled the numbers
/// of the diagram distances' messages (ot-wasm's spelling): the shortest
/// digits that round-trip, laid out by ECMAScript's `Number::toString`.
/// Where two 17-digit strings are equally close to `v` this one need not take
/// ECMAScript's (the even digit): 4 of the 20,018 inputs of the tests below.
pub fn js_number(v: f64) -> String {
    if v.is_nan() {
        return "NaN".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "Infinity" } else { "-Infinity" }.into();
    }
    if v == 0.0 {
        return "0".into();
    }
    let sci = format!("{:e}", v.abs());
    let (mantissa, exp) = sci.split_once('e').expect("{:e} has an exponent");
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    let k = digits.len() as i64;
    // v = 0.d1 d2 ... dk x 10^n
    let n = exp.parse::<i64>().expect("{:e} exponent is an integer") + 1;
    let body = if k <= n && n <= 21 {
        format!("{digits}{}", "0".repeat((n - k) as usize))
    } else if 0 < n && n <= 21 {
        format!("{}.{}", &digits[..n as usize], &digits[n as usize..])
    } else if -6 < n && n <= 0 {
        format!("0.{}{digits}", "0".repeat((-n) as usize))
    } else {
        let e = n - 1;
        let sign = if e < 0 { '-' } else { '+' };
        if k == 1 {
            format!("{digits}e{sign}{}", e.abs())
        } else {
            format!("{}.{}e{sign}{}", &digits[..1], &digits[1..], e.abs())
        }
    };
    if v < 0.0 {
        format!("-{body}")
    } else {
        body
    }
}

/// `std::to_string(double)`, i.e. `printf("%f")` with musl: six decimals, every integer digit, `inf`, `nan` (`-nan` with the
/// sign bit set).
pub fn cpp_to_string(v: f64) -> String {
    if v.is_nan() {
        return if v.is_sign_negative() { "-nan" } else { "nan" }.into();
    }
    format!("{v:.6}")
}

// ---------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------

/// A simplicial complex in the documented order: vertex ids (increasing
/// within each simplex), CSR offsets (simplices + 1) and one value per
/// simplex. It holds the complex itself (or a bulk builder's flat arrays) and
/// lends their arrays, so the binding copies them into JavaScript straight
/// from the complex, with no second copy in wasm memory.
pub struct Simplices(SimplicesOf);

enum SimplicesOf {
    /// A prepared complex (its vertex lists computed).
    Complex(Complex),
    /// A bulk complex's flat arrays (`Bulk::flat`).
    Flat(tda_core::alpha::FlatSimplices),
}

impl Simplices {
    /// `flatabi::simplicesOf(rustcore::Complex&)`: the complex prepared with
    /// vertex lists.
    pub(crate) fn of_complex(mut c: Complex) -> Out<Self> {
        c.prepare(true, false).map_err(status)?;
        Ok(Simplices(SimplicesOf::Complex(c)))
    }

    /// A bulk complex's flat arrays.
    pub(crate) fn of_flat(f: tda_core::alpha::FlatSimplices) -> Self {
        Simplices(SimplicesOf::Flat(f))
    }

    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.filtrations().len()
    }

    /// Whether there is no simplex.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Vertex ids, increasing within each simplex.
    pub fn vertices(&self) -> &[i32] {
        match &self.0 {
            SimplicesOf::Complex(c) => {
                let total = if c.is_empty() {
                    0
                } else {
                    c.offsets()[c.len()] as usize
                };
                &c.vertices()[..total]
            }
            SimplicesOf::Flat(f) => &f.vertices,
        }
    }

    /// CSR offsets into [`Self::vertices`] (simplices + 1).
    pub fn offsets(&self) -> &[u32] {
        match &self.0 {
            SimplicesOf::Complex(c) => &c.offsets()[..c.len() + 1],
            SimplicesOf::Flat(f) => &f.offsets,
        }
    }

    /// One value per simplex.
    pub fn filtrations(&self) -> &[f64] {
        match &self.0 {
            SimplicesOf::Complex(c) => &c.values()[..c.len()],
            SimplicesOf::Flat(f) => &f.values,
        }
    }
}

impl PartialEq for Simplices {
    fn eq(&self, other: &Self) -> bool {
        self.vertices() == other.vertices()
            && self.offsets() == other.offsets()
            && self.filtrations().len() == other.filtrations().len()
            && self
                .filtrations()
                .iter()
                .zip(other.filtrations())
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }
}

impl core::fmt::Debug for Simplices {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Simplices")
            .field("vertices", &self.vertices())
            .field("offsets", &self.offsets())
            .field("filtrations", &self.filtrations())
            .finish()
    }
}

/// The cells of a cubical complex (`cubicalComplexFlat`).
#[derive(Debug, Clone, PartialEq)]
pub struct Cells {
    /// Bitmap position per cell.
    pub cells: Vec<u32>,
    /// Dimension per cell.
    pub dimensions: Vec<u8>,
    /// Value per cell.
    pub filtrations: Vec<f64>,
}

/// Rips persistence with representatives (`RepsResult::toVal` of the glue).
#[derive(Debug, Clone, PartialEq)]
pub struct Representatives {
    /// `[dimension, birth, death] * m`.
    pub pairs: Vec<f64>,
    /// The pair of each representative.
    pub pair_index: Vec<u32>,
    /// Offsets into `coefficients` (count + 1).
    pub simplex_offsets: Vec<u32>,
    /// Offsets into `vertices` (count + 1).
    pub vertex_offsets: Vec<u32>,
    /// Point indices (below 2^31), read as int32 like every vertex array.
    pub vertices: Vec<i32>,
    /// One coefficient per simplex.
    pub coefficients: Vec<i32>,
}

/// Zigzag bars (`zigzagPersistenceFlat`).
#[derive(Debug, Clone, PartialEq)]
pub struct Zigzag {
    /// `[dimension, birth index, death index] * m`.
    pub indices: Vec<f64>,
    /// `[dimension, birth, death] * m'` when values were asked for.
    pub values: Option<Vec<f64>>,
}

fn pairs(r: Result<Vec<Pair>, Error>) -> Out<Vec<f64>> {
    r.map(|p| tda_core::flatten_pairs(&p)).map_err(status)
}

/// `diagram_values(dg, false)` of the archived C ABI.
pub(crate) fn diagram_values(dg: &Diagram) -> Vec<f64> {
    let mut out = Vec::with_capacity(dg.len() * 3);
    for p in dg.pairs() {
        out.extend_from_slice(&[f64::from(p.dimension), p.birth, p.death]);
    }
    out
}

/// [`Complex::persistence`] packed: the reducer's refusals without a prefix
/// (the lowering's, the order's and the facets' are size limits, whose
/// prefix both mappings keep).
pub(crate) fn complex_persistence(c: &mut Complex, coeff_field: i32) -> Out<Vec<f64>> {
    Ok(diagram_values(
        &c.persistence(coeff_field).map_err(payload)?,
    ))
}

/// `flatabi::simplicesOf(rustcore::Complex&)`: prepared with vertex lists.
pub(crate) fn simplices_of(c: Complex) -> Out<Simplices> {
    Simplices::of_complex(c)
}

/// A caller's complex (`explicitComplex` of the glue): validated (closed,
/// monotone) and ordered.
pub(crate) fn explicit_complex(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
) -> Out<Complex> {
    Complex::from_flat_with(vertices, offsets, filtrations, Monotonicity::Require).map_err(status)
}

fn rips_options(max_dim: u32, threshold: f64, modulus: u32) -> tda_core::rips::RipsOptions {
    tda_core::rips::RipsOptions {
        threshold,
        max_dim: max_dim as usize,
        modulus,
        collapse: tda_core::rips::Collapse::Auto,
    }
}

// ---------------------------------------------------------------------------
// Bindings, in the order of EMSCRIPTEN_BINDINGS
// ---------------------------------------------------------------------------

/// `longPairsFlat`: the pairs with `death - birth > min_persistence` or
/// `death = +inf`.
pub fn filter_pairs(flat: &[f64], min_persistence: f64) -> Vec<f64> {
    tda_core::min_persistence::filter_pairs(flat, min_persistence)
}

/// `ripsComplexFlat`.
pub fn rips_complex(
    points: &[f64],
    dimension: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let dimension = non_negative(dimension, "dimension")?;
    let max_dim = non_negative(max_simplex_dimension, "maxSimplexDim")?;
    let c = Complex::flag_from_points(
        points,
        dimension as usize,
        max_edge_length,
        max_dim as usize,
    )
    .map_err(status)?;
    simplices_of(c)
}

/// `ripsComplexFromMatrixFlat`.
pub fn rips_complex_from_matrix(
    matrix: &[f64],
    num_points: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let n = non_negative(num_points, "numPoints")?;
    let max_dim = non_negative(max_simplex_dimension, "maxSimplexDim")?;
    let c = Complex::flag_from_matrix(matrix, n as usize, max_edge_length, max_dim as usize)
        .map_err(status)?;
    simplices_of(c)
}

/// `cubicalComplexFlat`: every cell of the T-construction, in the order
/// (value, dimension, bitmap position).
pub fn cubical_complex(dimensions: &[u32], values: &[f64]) -> Out<Cells> {
    let shape: Vec<usize> = dimensions.iter().map(|&s| s as usize).collect();
    let c = tda_core::complex::cubical_cells(&shape, values).map_err(status)?;
    Ok(Cells {
        cells: c.cells,
        dimensions: c.dims,
        filtrations: c.values,
    })
}

/// `persistenceFlat`: the diagram of a caller's complex over Z/`coeff_field`
/// (`tda_core::persistence::complex_persistence` step by step, each step's
/// refusal with its own prefix).
pub fn persistence(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Out<Vec<f64>> {
    field(coeff_field)?;
    let mut c = explicit_complex(vertices, offsets, filtrations)?;
    if c.is_empty() {
        return Err(Failure::range(
            "Cannot compute persistence from empty complex",
        ));
    }
    c.prepare(false, true).map_err(status)?;
    complex_persistence(&mut c, coeff_field)
}

/// Representative cycles of a vineyard (`vineyardFlat`, `cubicalVineyardFlat`,
/// `ripsVineyardFlat` when requested).
#[derive(Debug, Clone, PartialEq)]
pub struct VineyardReps {
    /// Requested time per representative.
    pub times: Vec<f64>,
    /// Vine index per representative.
    pub vines: Vec<u32>,
    /// Homology dimension per representative.
    pub dims: Vec<u8>,
    /// Birth at `times[r]`.
    pub births: Vec<f64>,
    /// Death at `times[r]`, `+inf` for an essential class.
    pub deaths: Vec<f64>,
    /// CSR offsets into `cells` and `coefficients` (length count + 1).
    pub offsets: Vec<u32>,
    /// Cell indices of each cycle.
    pub cells: Vec<u32>,
    /// Coefficients in `(-p/2, p/2]`; all 1 over Z/2.
    pub coefficients: Vec<i32>,
}

/// Vines (`vineyardFlat`): the arrays of `tda_core::vineyard::Vineyard` as
/// the binding hands them over.
#[derive(Debug, Clone, PartialEq)]
pub struct Vines {
    /// Homology dimension per vine.
    pub dims: Vec<u8>,
    /// Breakpoint offsets (vines + 1).
    pub offsets: Vec<u32>,
    /// Time per breakpoint.
    pub times: Vec<f64>,
    /// Birth per breakpoint.
    pub births: Vec<f64>,
    /// Death per breakpoint (`+inf` for an essential class).
    pub deaths: Vec<f64>,
    /// The birth simplex from each breakpoint on, an index into the input.
    pub birth_simplices: Vec<u32>,
    /// The death simplex from each breakpoint on, -1 for an essential class.
    pub death_simplices: Vec<i32>,
    /// Transpositions made.
    pub transpositions: f64,
    /// Transpositions that switched the pairing.
    pub switches: f64,
    /// Representative cycles when requested.
    pub representatives: Option<VineyardReps>,
}

fn check_rep_times(rep_times: &[f64], max_time: f64) -> Out<()> {
    for (i, &t) in rep_times.iter().enumerate() {
        if !t.is_finite() || !(0.0..=max_time).contains(&t) {
            return Err(Failure::range(format!(
                "representatives.times[{i}] must be between 0 and {max_time}, got {t}"
            )));
        }
    }
    Ok(())
}

/// `vineyardFlat`: the vines of the homotopy through `frame_count` frames of
/// values on a caller's complex (`frames` is the frames end to end, one
/// value per simplex each, the first at time 0), over Z/`coeff_field`.
#[allow(clippy::too_many_arguments)]
pub fn vineyard(
    vertices: &[i32],
    offsets: &[u32],
    frames: &[f64],
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: bool,
    rep_dims: &[u32],
    filter_dims: bool,
) -> Out<Vines> {
    field(coeff_field)?;
    let n = offsets.len().saturating_sub(1);
    let count = frame_count as usize;
    if count == 0 {
        return Err(Failure::range("at least one frame of values is required"));
    }
    if with_reps {
        check_rep_times(rep_times, (count - 1) as f64)?;
    }
    if n.checked_mul(count) != Some(frames.len()) {
        return Err(Failure::range(format!(
            "frames must hold {count} frames of {n} values (one per simplex), got {} values",
            frames.len()
        )));
    }
    let split: Vec<&[f64]> = if n == 0 {
        vec![&[][..]; count]
    } else {
        frames.chunks_exact(n).collect()
    };
    let reps = with_reps.then_some(tda_core::vineyard::RepresentativesRequest {
        times: rep_times,
        dims: filter_dims.then_some(rep_dims),
    });
    let v = tda_core::vineyard::simplicial_vineyard(
        vertices,
        offsets,
        &split,
        min_persistence,
        coeff_field,
        reps,
    )
    .map_err(status)?;
    Ok(vines_of(v))
}

fn vines_of(v: tda_core::vineyard::Vineyard) -> Vines {
    Vines {
        dims: v.dims.iter().map(|&d| d as u8).collect(),
        offsets: v.offsets,
        times: v.times,
        births: v.births,
        deaths: v.deaths,
        birth_simplices: v.birth_cells,
        death_simplices: v
            .death_cells
            .iter()
            .map(|&c| if c == u32::MAX { -1 } else { c as i32 })
            .collect(),
        transpositions: v.transpositions as f64,
        switches: v.switches as f64,
        representatives: v.representatives.map(|r| VineyardReps {
            times: r.times,
            vines: r.vines,
            dims: r.dims.iter().map(|&d| d as u8).collect(),
            births: r.births,
            deaths: r.deaths,
            offsets: r.offsets,
            cells: r.cells,
            coefficients: r.coefficients,
        }),
    }
}

/// `cubicalVineyardFlat`: the vines of the T-construction cubical complex
/// of a grid of extents `dimensions` (the core's order, axis 0 fastest)
/// through `frame_count` images (`frames` end to end, one value per pixel
/// each), over Z/`coeff_field`. The cells of the result are bitmap positions.
#[allow(clippy::too_many_arguments)]
pub fn cubical_vineyard(
    dimensions: &[u32],
    frames: &[f64],
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: bool,
    rep_dims: &[u32],
    filter_dims: bool,
) -> Out<Vines> {
    field(coeff_field)?;
    let shape: Vec<usize> = dimensions.iter().map(|&d| d as usize).collect();
    let count = frame_count as usize;
    if count == 0 {
        return Err(Failure::range("at least one image is required"));
    }
    if with_reps {
        check_rep_times(rep_times, (count - 1) as f64)?;
    }
    if frames.is_empty() || frames.len() % count != 0 {
        return Err(Failure::range(format!(
            "frames must hold {count} images of one positive size, got {} values",
            frames.len()
        )));
    }
    let split: Vec<&[f64]> = frames.chunks_exact(frames.len() / count).collect();
    let reps = with_reps.then_some(tda_core::vineyard::RepresentativesRequest {
        times: rep_times,
        dims: filter_dims.then_some(rep_dims),
    });
    let v =
        tda_core::vineyard::cubical_vineyard(&shape, &split, min_persistence, coeff_field, reps)
            .map_err(status)?;
    Ok(vines_of(v))
}

/// Rips vines (`ripsVineyardFlat`): the complex and the vines of
/// `tda_core::vineyard::rips_vineyard`.
#[derive(Debug, Clone, PartialEq)]
pub struct RipsVines {
    /// Vertex ids per simplex, increasing within each.
    pub vertices: Vec<i32>,
    /// CSR offsets of the simplices.
    pub offsets: Vec<u32>,
    /// The value of each simplex at time 0.
    pub filtrations: Vec<f64>,
    /// The vines; their simplices index the complex above.
    pub vines: Vines,
}

/// `ripsVineyardFlat`: the vines of the Rips filtrations of `frame_count`
/// clouds of one size (`clouds` end to end, `dimension` coordinates per
/// point), homology up to `max_dim`, over Z/`coeff_field`.
#[allow(clippy::too_many_arguments)]
pub fn rips_vineyard(
    clouds: &[f64],
    dimension: u32,
    frame_count: u32,
    max_edge_length: f64,
    max_dim: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: bool,
    rep_dims: &[u32],
    filter_dims: bool,
) -> Out<RipsVines> {
    field(coeff_field)?;
    let count = frame_count as usize;
    if count == 0 {
        return Err(Failure::range("at least one point cloud is required"));
    }
    if with_reps {
        check_rep_times(rep_times, (count - 1) as f64)?;
    }
    if clouds.len() % count != 0 {
        return Err(Failure::range(format!(
            "clouds must hold {count} clouds of one size, got {} coordinates",
            clouds.len()
        )));
    }
    let size = clouds.len() / count;
    let split: Vec<&[f64]> = if size == 0 {
        vec![&[][..]; count]
    } else {
        clouds.chunks_exact(size).collect()
    };
    let reps = with_reps.then_some(tda_core::vineyard::RepresentativesRequest {
        times: rep_times,
        dims: filter_dims.then_some(rep_dims),
    });
    let r = tda_core::vineyard::rips_vineyard(
        &split,
        dimension as usize,
        max_edge_length,
        max_dim as usize,
        min_persistence,
        coeff_field,
        reps,
    )
    .map_err(status)?;
    Ok(RipsVines {
        vertices: r.vertices,
        offsets: r.offsets,
        filtrations: r.values,
        vines: vines_of(r.vines),
    })
}

/// The native snapshot behind `prepareComplex` (the `PreparedComplex` class
/// of `lib.rs`): a caller's complex validated and prepared once.
pub struct Prepared(Complex);

impl Prepared {
    /// The constructor: validated, ordered, facets computed.
    pub fn new(vertices: &[i32], offsets: &[u32], filtrations: &[f64]) -> Out<Self> {
        let mut c = explicit_complex(vertices, offsets, filtrations)?;
        c.prepare(false, true).map_err(status)?;
        Ok(Prepared(c))
    }

    /// `persistence(coeff_field)`.
    pub fn persistence(&mut self, coeff_field: i32) -> Out<Vec<f64>> {
        field(coeff_field)?;
        complex_persistence(&mut self.0, coeff_field)
    }
}

/// `cubicalPersistenceAnyDimension` of the glue (grids that are neither 2D
/// nor 3D): its checks and messages (the size product in 32 bits, as the
/// glue's `std::size_t`), the field, then `tda_core::cubical::cubical_nd`
/// with the core's prefix on its refusals.
fn cubical_any_dimension(dims: &[u32], values: &[f64], coeff_field: i32) -> Out<Vec<f64>> {
    if dims.is_empty() {
        return Err(Failure::range("Dimensions vector cannot be empty"));
    }
    if values.is_empty() {
        return Err(Failure::range("Filtration values cannot be empty"));
    }
    // std::size_t arithmetic: wraps modulo 2^32 in wasm32, as here.
    let mut expected: u32 = 1;
    for &d in dims {
        if d == 0 {
            return Err(Failure::range("Each dimension must be positive"));
        }
        expected = expected.wrapping_mul(d);
    }
    if values.len() != expected as usize {
        return Err(Failure::range(format!(
            "Filtration values size ({}) does not match dimensions (expected {})",
            values.len(),
            expected
        )));
    }
    if dims.len() > 16 {
        return Err(Failure::range(format!(
            "A cubical grid can have at most 16 axes, got {}",
            dims.len()
        )));
    }
    field(coeff_field)?;
    let shape: Vec<usize> = dims.iter().map(|&s| s as usize).collect();
    let dg = tda_core::cubical::cubical_nd(&shape, values, coeff_field).map_err(status)?;
    Ok(diagram_values(&dg))
}

/// `cubicalPersistenceFlat`: 2D and 3D grids by the Rust cubical engines,
/// any other number of axes by the reducer.
pub fn cubical_persistence(dimensions: &[u32], values: &[f64], coeff_field: i32) -> Out<Vec<f64>> {
    match dimensions.len() {
        2 => pairs(tda_core::cubical::cubical_2d(
            values,
            dimensions[0] as usize,
            dimensions[1] as usize,
            tda_core::cubical::Construction::T,
        )),
        3 => {
            let modulus = non_negative(coeff_field, "coeff")?;
            pairs(tda_core::cubical::cubical_3d(
                values,
                dimensions[0] as usize,
                dimensions[1] as usize,
                dimensions[2] as usize,
                modulus,
            ))
        }
        _ => cubical_any_dimension(dimensions, values, coeff_field),
    }
}

/// `cubicalVertexPersistenceFlat`: the V-construction of a 2D image.
pub fn cubical_vertex_persistence(values: &[f64], width: u32, height: u32) -> Out<Vec<f64>> {
    pairs(tda_core::cubical::cubical_2d(
        values,
        width as usize,
        height as usize,
        tda_core::cubical::Construction::V,
    ))
}

/// `ripsPersistenceFlat`.
pub fn rips_persistence(
    points: &[f64],
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> Out<Vec<f64>> {
    let dimension = non_negative(dimension, "dimension")?;
    let max_dim = non_negative(max_dim, "maxDim")?;
    let modulus = non_negative(modulus, "modulus")?;
    pairs(tda_core::rips::rips_from_points(
        points,
        dimension as usize,
        &rips_options(max_dim, threshold, modulus),
    ))
}

/// `ripsPersistenceFromDistanceMatrixFlat`.
pub fn rips_persistence_from_matrix(
    matrix: &[f64],
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> Out<Vec<f64>> {
    let n = non_negative(num_points, "numPoints")?;
    let max_dim = non_negative(max_dim, "maxDim")?;
    let modulus = non_negative(modulus, "modulus")?;
    pairs(tda_core::rips::rips_from_distance_matrix(
        matrix,
        n as usize,
        &rips_options(max_dim, threshold, modulus),
    ))
}

/// The integer arguments of the representative bindings after the
/// glue's checks: `(max_dim, modulus, kind, dims)`.
fn reps_args(max_dim: i32, modulus: i32, kind: i32, dims: i32) -> Out<(u32, u32, u32, u32)> {
    Ok((
        non_negative(max_dim, "maxDim")?,
        non_negative(modulus, "modulus")?,
        non_negative(kind, "kind")?,
        non_negative(dims, "dims")?,
    ))
}

/// `reps_request` of the archived C ABI: `kind` 0 = cycles, 1 = cocycles; bit
/// `d` of `dims` asks for dimension `d`.
fn reps_request(
    kind: u32,
    dims: u32,
) -> Result<(tda_core::rips::RepresentativeKind, Vec<usize>), Error> {
    let kind = match kind {
        0 => tda_core::rips::RepresentativeKind::Cycles,
        1 => tda_core::rips::RepresentativeKind::Cocycles,
        _ => {
            return Err(Error::InvalidInput(format!(
                "representative kind must be 0 (cycles) or 1 (cocycles), got {kind}"
            )))
        }
    };
    Ok((kind, (0..32).filter(|d| dims >> d & 1 == 1).collect()))
}

/// `reps` of the archived C ABI then `RepsResult::toVal` of the glue: the
/// minPersistence filter, then the engine's arrays handed over as they are
/// (the glue cut them out of one packed index buffer; its guard, "malformed
/// representative output", is the check that each offset array has one entry
/// more than there are representatives).
fn reps_result(
    r: Result<tda_core::rips::RipsRepresentatives, Error>,
    min_persistence: f64,
) -> Out<Representatives> {
    let out =
        tda_core::min_persistence::filter_representatives(r.map_err(status)?, min_persistence);
    pack_representatives(out)
}

/// Validate the packed CSR offsets at the engine boundary.
fn pack_representatives(out: tda_core::rips::RipsRepresentatives) -> Out<Representatives> {
    let reps = out.representatives;
    let count = reps.pair.len();
    if reps.simplex_start.len() != count + 1 || reps.vertex_start.len() != count + 1 {
        return Err(Failure::error("malformed representative output"));
    }
    Ok(Representatives {
        pairs: tda_core::flatten_pairs(&out.pairs),
        pair_index: reps.pair,
        simplex_offsets: reps.simplex_start,
        vertex_offsets: reps.vertex_start,
        // Point indices below 2^31, read as int32 (an in-place collect: the
        // same allocation, u32 and i32 having one layout).
        vertices: reps.vertices.into_iter().map(|v| v as i32).collect(),
        coefficients: reps.coefficients,
    })
}

/// `ripsRepresentativesFlat`.
#[allow(clippy::too_many_arguments)]
pub fn rips_representatives(
    points: &[f64],
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> Out<Representatives> {
    let dimension = non_negative(dimension, "dimension")?;
    let (max_dim, modulus, kind, dims) = reps_args(max_dim, modulus, kind, dims_mask)?;
    reps_result(
        reps_request(kind, dims).and_then(|(kind, dims)| {
            tda_core::rips::rips_representatives_from_points(
                points,
                dimension as usize,
                &rips_options(max_dim, threshold, modulus),
                kind,
                &dims,
            )
        }),
        min_persistence,
    )
}

/// `ripsRepresentativesFromDistanceMatrixFlat`.
#[allow(clippy::too_many_arguments)]
pub fn rips_representatives_from_matrix(
    matrix: &[f64],
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> Out<Representatives> {
    let n = non_negative(num_points, "numPoints")?;
    let (max_dim, modulus, kind, dims) = reps_args(max_dim, modulus, kind, dims_mask)?;
    reps_result(
        reps_request(kind, dims).and_then(|(kind, dims)| {
            tda_core::rips::rips_representatives_from_distance_matrix(
                matrix,
                n as usize,
                &rips_options(max_dim, threshold, modulus),
                kind,
                &dims,
            )
        }),
        min_persistence,
    )
}

/// `zigzagPersistenceFlat`.
pub fn zigzag(records: &[f64], with_values: bool) -> Out<Zigzag> {
    let out = tda_core::zigzag::zigzag_persistence(records, with_values).map_err(payload)?;
    Ok(Zigzag {
        indices: out.indices,
        values: with_values.then(|| out.values.unwrap_or_default()),
    })
}

/// `volumeOptimalCyclesFlat`: every finite (ambient_dim - 1) pair longer
/// than `min_persistence` with its cycle, or with `single` the cycle of the
/// pair (birth, death); packed as `tda_volume_optimal_cycles` packs it.
#[allow(clippy::too_many_arguments)]
pub fn volume_optimal_cycles(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    ambient_dim: i32,
    single: bool,
    birth: f64,
    death: f64,
    min_persistence: f64,
) -> Out<Vec<f64>> {
    use tda_core::voc::{self, Simplices};
    let c = Simplices::new(vertices, offsets, filtrations)
        .and_then(|complex| {
            if single {
                voc::volume_optimal_cycle(complex, ambient_dim, birth, death, voc::DEFAULT_TIME_TOL)
            } else {
                voc::volume_optimal_cycles(complex, ambient_dim, min_persistence)
            }
        })
        .map_err(payload)?;
    let count = c.len();
    let mut out = Vec::with_capacity(
        4 + 6 * count
            + 3
            + c.volume_vertices.len()
            + c.boundary_vertices.len()
            + c.cycle_vertices.len(),
    );
    let rows = |offsets: &[u32]| f64::from(offsets[offsets.len() - 1]);
    out.extend_from_slice(&[
        count as f64,
        rows(&c.volume_offsets),
        rows(&c.boundary_offsets),
        c.cycle_vertices.len() as f64,
    ]);
    out.extend_from_slice(&c.birth);
    out.extend_from_slice(&c.death);
    out.extend(c.found.iter().map(|&x| f64::from(x)));
    for (offsets, vertices) in [
        (&c.volume_offsets, &c.volume_vertices),
        (&c.boundary_offsets, &c.boundary_vertices),
        (&c.cycle_vertex_offsets, &c.cycle_vertices),
    ] {
        out.extend(offsets.iter().map(|&x| f64::from(x)));
        out.extend(vertices.iter().map(|&x| f64::from(x)));
    }
    Ok(out)
}

/// ot-core's parameter names as the TypeScript API calls them.
fn diagram_name(name: &'static str) -> &'static str {
    match name {
        "dgm1" => "D",
        "dgm2" => "E",
        "internal_p" => "internalP",
        other => other,
    }
}

/// ot-core's error with the API's names and JavaScript's spelling of
/// numbers; a `RangeError` (an unrepresentable result included) unless the
/// exact solver itself failed. A size limit (the dense cost matrix of
/// `diagramWasserstein` over its entry limit) is the package's size-limit
/// refusal: ot-core's message after `input too large: `.
fn diagram_failure(e: OtError) -> Failure {
    if let OtError::TooLarge {
        needed,
        unit,
        limit,
        ..
    } = e
    {
        return too_large(
            OtError::TooLarge {
                what: "diagramWasserstein",
                needed,
                unit,
                limit,
                hint: "(about 4096 finite points per side); use fewer points or diagramBottleneck",
            }
            .message_with(js_number),
        );
    }
    let range = !matches!(e, OtError::IterationLimit | OtError::Infeasible);
    let renamed = match e {
        OtError::Shape {
            expected,
            got,
            what,
        } => OtError::Shape {
            expected,
            got,
            what: diagram_name(what),
        },
        OtError::Empty(w) => OtError::Empty(diagram_name(w)),
        OtError::InvalidWeights(w) => OtError::InvalidWeights(diagram_name(w)),
        OtError::InvalidParameter { name, value, valid } => OtError::InvalidParameter {
            name: diagram_name(name),
            value,
            valid,
        },
        OtError::InvalidEntry {
            what,
            index,
            value,
            valid,
        } => OtError::InvalidEntry {
            what: diagram_name(what),
            index,
            value,
            valid,
        },
        OtError::InvalidDiagram(w) => OtError::InvalidDiagram(diagram_name(w)),
        other => other,
    };
    Failure {
        range,
        message: renamed.message_with(js_number),
    }
}

/// `[distance, i0, j0, i1, j1, ...]`, `-1` for the diagonal.
fn matching(r: Result<DiagramMatching, OtError>) -> Out<Vec<f64>> {
    let m = r.map_err(diagram_failure)?;
    let idx = |k: Option<usize>| k.map_or(-1.0, |k| k as f64);
    let mut out = Vec::with_capacity(1 + 2 * m.matching.len());
    out.push(m.distance);
    for (i, j) in m.matching {
        out.push(idx(i));
        out.push(idx(j));
    }
    Ok(out)
}

/// `diagramBottleneckFlat`.
pub fn diagram_bottleneck(d: &[f64], e: &[f64]) -> Out<Vec<f64>> {
    matching(tda_core::distances::bottleneck(d, e))
}

/// `diagramWassersteinFlat`.
pub fn diagram_wasserstein(d: &[f64], e: &[f64], order: f64, internal_p: f64) -> Out<Vec<f64>> {
    matching(tda_core::distances::wasserstein(d, e, order, internal_p))
}

/// `persistenceLandscapeFlat`: levels `first..=last` at the grid's points.
pub fn persistence_landscape(pairs: &[f64], first: i32, last: i32, grid: &[f64]) -> Out<Vec<f64>> {
    let first = non_negative(first, "first")?;
    let last = non_negative(last, "last")?;
    tda_core::representations::landscape::landscape(pairs, first as usize, last as usize, grid)
        .map_err(status)
}

/// `persistenceImageFlat`: the four bounds used, then the pixels row-major.
#[allow(clippy::too_many_arguments)]
pub fn persistence_image(
    pairs: &[f64],
    rows: i32,
    cols: i32,
    auto_bounds: bool,
    birth_min: f64,
    birth_max: f64,
    pers_min: f64,
    pers_max: f64,
    sigma: f64,
    weight_power: f64,
) -> Out<Vec<f64>> {
    use tda_core::representations::image;
    let rows = non_negative(rows, "rows")?;
    let cols = non_negative(cols, "cols")?;
    let bounds = if auto_bounds {
        image::auto_bounds(pairs).map_err(status)?
    } else {
        image::Bounds {
            birth_min,
            birth_max,
            pers_min,
            pers_max,
        }
    };
    let pixels = image::image(
        pairs,
        rows as usize,
        cols as usize,
        bounds,
        sigma,
        weight_power,
    )
    .map_err(status)?;
    let mut out = Vec::with_capacity(4 + pixels.len());
    out.extend([
        bounds.birth_min,
        bounds.birth_max,
        bounds.pers_min,
        bounds.pers_max,
    ]);
    out.extend_from_slice(&pixels);
    Ok(out)
}

/// `tda_betti_curves`: the Betti curves of a packed diagram (`[m, n_0 ..
/// n_{m-1}, the pairs of each dimension]`) at the grid's points.
fn betti_curves(diagram: &[f64], grid: &[f64]) -> Out<Vec<f64>> {
    let len = diagram.len();
    let count =
        |x: f64| (x >= 0.0 && x.fract() == 0.0 && x <= u32::MAX as f64).then_some(x as usize);
    let Some(m) = diagram
        .first()
        .copied()
        .and_then(count)
        .filter(|&m| m < len)
    else {
        return Err(status(Error::InvalidInput(format!(
            "a packed diagram starts with its number of dimensions and their lengths, got {len} values"
        ))));
    };
    let Some(sizes) = diagram[1..=m]
        .iter()
        .map(|&x| count(x))
        .collect::<Option<Vec<usize>>>()
    else {
        return Err(status(Error::InvalidInput(
            "a dimension's length must be a whole number".into(),
        )));
    };
    tda_core::representations::betti::betti_curves(&diagram[1 + m..], &sizes, grid)
        .map(|counts| counts.into_iter().map(f64::from).collect())
        .map_err(status)
}

/// `bettiCurveFlat`.
pub fn betti_curve(diagram: &[f64], grid: &[f64]) -> Out<Vec<f64>> {
    betti_curves(diagram, grid)
}

/// `bettiNumbersFlat`: the curves at the one point `t`.
pub fn betti_numbers(diagram: &[f64], t: f64) -> Out<Vec<f64>> {
    betti_curves(diagram, &[t])
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn binding_error_contracts() {
        assert_eq!(
            payload(Error::TooLarge("matrix".into())),
            Failure::range("input too large: matrix")
        );
        assert_eq!(
            payload(Error::TooLarge("input too large: matrix".into())),
            Failure::range("input too large: input too large: matrix")
        );
        for m in ["matrix", "input too large: matrix"] {
            assert_eq!(
                builder_failure(Error::TooLarge(m.into())),
                Failure::range("input too large: matrix")
            );
        }
        for (e, text) in [
            (OtError::Empty("dgm1"), "D is empty"),
            (
                OtError::InvalidWeights("dgm2"),
                "E: weights must be finite and non-negative",
            ),
            (
                OtError::InvalidEntry {
                    what: "dgm1",
                    index: 3,
                    value: f64::NAN,
                    valid: "finite",
                },
                "D[3] must be finite, got NaN",
            ),
        ] {
            assert_eq!(diagram_failure(e), Failure::range(text));
        }
        assert_eq!(
            diagram_failure(OtError::Infeasible),
            Failure::error("problem is infeasible")
        );
        assert_eq!(
            diagram_failure(OtError::IterationLimit),
            Failure::error("iteration limit reached before optimality")
        );
        assert_eq!(
            format!("{:?}", rips_complex(&[0.], 1, 1., 1).unwrap()),
            "Simplices { vertices: [0], offsets: [0, 1], filtrations: [0.0] }"
        );
        for (i, name) in ["maxDim", "modulus", "kind", "dims"]
            .into_iter()
            .enumerate()
        {
            let mut args = [1, 2, 0, 0];
            args[i] = -1;
            let [a, b, c, d] = args;
            assert_eq!(
                reps_args(a, b, c, d).unwrap_err(),
                Failure::range(format!("{name} must be non-negative"))
            );
        }
    }

    #[test]
    fn binding_representative_contracts() {
        let empty = tda_core::rips::RipsRepresentatives {
            pairs: vec![],
            representatives: tda_core::rips::Representatives {
                pair: vec![],
                simplex_start: vec![0],
                vertex_start: vec![0],
                vertices: vec![],
                coefficients: vec![],
            },
        };
        let ok = pack_representatives(empty.clone()).unwrap();
        assert!(ok.pairs.is_empty());
        assert_eq!(ok.simplex_offsets, [0]);
        assert_eq!(ok.vertex_offsets, [0]);
        for missing in [true, false] {
            let mut bad = empty.clone();
            if missing {
                bad.representatives.simplex_start.clear();
            } else {
                bad.representatives.vertex_start.push(0);
            }
            assert_eq!(
                pack_representatives(bad).unwrap_err(),
                Failure::error("malformed representative output")
            );
        }
    }

    /// `order` and `internalP` out of range say what they must be; the dense
    /// cost limit is the package's size-limit refusal.
    #[test]
    fn diagram_parameters_and_the_cost_limit() {
        let ok = [0.0, 1.0];
        for (order, got) in [
            (0.5, "0.5"),
            (0.0, "0"),
            (f64::NAN, "NaN"),
            (f64::INFINITY, "Infinity"),
        ] {
            assert_eq!(
                diagram_wasserstein(&ok, &ok, order, f64::INFINITY).unwrap_err(),
                Failure::range(format!("order must be finite and ≥ 1, got {got}"))
            );
        }
        assert_eq!(
            diagram_wasserstein(&ok, &ok, 2.0, 0.5).unwrap_err(),
            Failure::range("internalP must be ≥ 1 or Infinity, got 0.5")
        );
        // The diagrams are checked first.
        assert_eq!(
            diagram_wasserstein(&[1.0, 0.0], &ok, 0.5, 0.5)
                .unwrap_err()
                .message,
            "D: diagram points need birth <= death, no NaN, birth < +inf and death > -inf"
        );
        let d: Vec<f64> = (0..4100).flat_map(|i| [i as f64, i as f64 + 1.0]).collect();
        assert_eq!(
            diagram_wasserstein(&d, &d, 2.0, f64::INFINITY).unwrap_err(),
            Failure::range(
                "input too large: diagramWasserstein needs 16818201 cost entries, above the limit of \
                 16777216 (about 4096 finite points per side); use fewer points or diagramBottleneck"
            )
        );
    }

    /// A diagram distance whose powers a double cannot hold is a RangeError
    /// with ot-core's text, as every other refusal of the distances.
    #[test]
    fn unrepresentable_distances_are_range_errors() {
        let under =
            diagram_wasserstein(&[0.0, 1e-300], &[0.0, 2e-300], 2.0, f64::INFINITY).unwrap_err();
        assert_eq!(
            under,
            Failure::range(
                "the distances to the power order underflow: scale the diagrams up or lower order"
            )
        );
        let over = diagram_wasserstein(&[0.0, 2.4e154, 0.0, 2.4e154], &[], 2.0, f64::INFINITY)
            .unwrap_err();
        assert_eq!(
            over,
            Failure::range(
                "a distance to the power order overflows: scale the diagrams down or lower order"
            )
        );
        let d = diagram_wasserstein(&[0.0, 2e200], &[1e200, 3e200], 1.0, 2.0).unwrap();
        assert_eq!(d[0], 2f64.sqrt() * 1e200);
    }

    /// Empty flat inputs are refused, never split into chunks of size 0.
    #[test]
    fn vineyards_refuse_empty_frames() {
        assert!(cubical_vineyard(&[2], &[], 1, 0.0, 2, &[], false, &[], false).is_err());
        assert!(cubical_vineyard(&[2], &[], 3, 0.0, 2, &[], false, &[], false).is_err());
        assert!(
            rips_vineyard(&[], 2, 1, f64::INFINITY, 1, 0.0, 2, &[], false, &[], false).is_err()
        );
        assert_eq!(
            vineyard(&[], &[0], &[], 1, 0.0, 4, &[], false, &[], false),
            Err(Failure::range("coefficient field must be a prime, got 4"))
        );
        assert_eq!(
            cubical_vineyard(&[2], &[0.0, 1.0], 1, 0.0, 4, &[], false, &[], false),
            Err(Failure::range("coefficient field must be a prime, got 4"))
        );
        assert_eq!(
            rips_vineyard(
                &[0.0, 0.0],
                2,
                1,
                f64::INFINITY,
                1,
                0.0,
                4,
                &[],
                false,
                &[],
                false
            ),
            Err(Failure::range("coefficient field must be a prime, got 4"))
        );
        assert_eq!(
            vineyard(&[], &[0], &[], 1, 0.0, 2, &[0.5], true, &[], false),
            Err(Failure::range(
                "representatives.times[0] must be between 0 and 0, got 0.5"
            ))
        );
    }

    /// The inputs of the js_number tests: 18 named values, then 20,000
    /// xorshift64 draws read as IEEE bits.
    fn js_number_inputs() -> Vec<f64> {
        let mut values = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            0.5,
            1e-7,
            1e-6,
            123456789.0,
            1e21,
            1e20,
            1.5e300,
            f64::MIN_POSITIVE,
            5e-324,
            f64::MAX,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            0.1 + 0.2,
        ];
        let mut x = 0x2545_f491_4f6c_dd1d_u64;
        for _ in 0..20_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            values.push(f64::from_bits(x));
        }
        values
    }

    /// Recorded `js_number` results on these inputs (`tests/fixtures/js_number.txt`).
    #[test]
    fn js_number_is_the_recorded_tda_core_c_s() {
        let expected: Vec<&str> =
            include_str!("../../../rust/tda-wasm/tests/fixtures/js_number.txt")
                .lines()
                .collect();
        let values = js_number_inputs();
        assert_eq!(values.len(), expected.len());
        for (v, want) in values.into_iter().zip(expected) {
            assert_eq!(js_number(v), want, "{v:e}");
        }
    }

    /// The inputs (0-based) where `js_number` and JavaScript's `String(x)`
    /// differ: each a tie at the 17th significant digit, where ECMAScript
    /// takes the even digit and this spelling the other (both strings read
    /// back as `x`). ot-wasm spells them the same way.
    const JS_NUMBER_TIES: [usize; 4] = [171, 2368, 9150, 19486];

    /// The same inputs against JavaScript's own `String(x)` (Node 24.4.0,
    /// `tests/fixtures/js_number_javascript.txt`): equal except at
    /// [`JS_NUMBER_TIES`], where both strings must read back as `x`.
    #[test]
    fn js_number_is_javascript_s_but_for_ties() {
        let expected: Vec<&str> =
            include_str!("../../../rust/tda-wasm/tests/fixtures/js_number_javascript.txt")
                .lines()
                .collect();
        let values = js_number_inputs();
        assert_eq!(values.len(), expected.len());
        for (i, (v, want)) in values.into_iter().zip(expected).enumerate() {
            let got = js_number(v);
            if JS_NUMBER_TIES.contains(&i) {
                assert_ne!(got, want, "{i}: {v:e} is no longer a listed difference");
                assert_eq!(got.parse::<f64>().unwrap().to_bits(), v.to_bits(), "{i}");
                assert_eq!(want.parse::<f64>().unwrap().to_bits(), v.to_bits(), "{i}");
            } else {
                assert_eq!(got, want, "{i}: {v:e}");
            }
        }
    }

    #[test]
    fn cpp_to_string_is_printf_f() {
        assert_eq!(cpp_to_string(0.0), "0.000000");
        assert_eq!(cpp_to_string(-0.5), "-0.500000");
        assert_eq!(cpp_to_string(4294967296.0), "4294967296.000000");
        assert_eq!(cpp_to_string(f64::INFINITY), "inf");
        assert_eq!(cpp_to_string(f64::NEG_INFINITY), "-inf");
        assert_eq!(cpp_to_string(f64::NAN), "nan");
        assert_eq!(cpp_to_string(-f64::NAN), "-nan");
        assert_eq!(cpp_to_string(1e-7), "0.000000");
        assert_eq!(cpp_to_string(2.5e-6), "0.000003");
        assert_eq!(cpp_to_string(1e22), "10000000000000000000000.000000");
    }

    #[test]
    fn refusals_keep_the_glue_s_classes_and_texts() {
        assert_eq!(
            rips_persistence(&[0.0, 0.0], -1, 1, f64::INFINITY, 2),
            Err(Failure::range("dimension must be non-negative"))
        );
        assert_eq!(
            persistence(&[], &[0], &[], 2),
            Err(Failure::range(
                "Cannot compute persistence from empty complex"
            ))
        );
        assert_eq!(
            persistence(&[], &[0], &[], 4),
            Err(Failure::range("coefficient field must be a prime, got 4"))
        );
        assert_eq!(
            cubical_persistence(&[3, 3, 1], &[0.0; 9], -1),
            Err(Failure::range("coeff must be non-negative"))
        );
        let e = diagram_wasserstein(&[0.0, 1.0], &[0.0, 1.0], -1.0, 2.0).unwrap_err();
        assert!(e.range);
        assert!(e.message.contains("-1"), "{}", e.message);
    }

    /// The crate's one-call functions give the bindings' pairs.
    #[test]
    fn the_crate_s_one_calls_are_the_bindings() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.4, 0.6];
        let s = rips_complex(&pts, 2, 1.5, 2).unwrap();
        let one = tda_core::persistence::complex_persistence(
            s.vertices(),
            s.offsets(),
            s.filtrations(),
            3,
        )
        .unwrap();
        assert_eq!(
            persistence(s.vertices(), s.offsets(), s.filtrations(), 3).unwrap(),
            tda_core::flatten_pairs(&one)
        );
        let mut p = Prepared::new(s.vertices(), s.offsets(), s.filtrations()).unwrap();
        assert_eq!(p.persistence(3).unwrap(), tda_core::flatten_pairs(&one));
        let pixels: Vec<f64> = (0..60).map(|i| ((i * 37) % 23) as f64).collect();
        for shape in [
            &[60][..],
            &[6, 10],
            &[3, 4, 5],
            &[3, 2, 5, 2],
            &[2, 3, 1, 2, 5],
        ] {
            let dims: Vec<u32> = shape.iter().map(|&s| s as u32).collect();
            let one = tda_core::cubical::cubical_persistence(
                shape,
                &pixels,
                tda_core::cubical::Construction::T,
                5,
            )
            .unwrap();
            assert_eq!(
                cubical_persistence(&dims, &pixels, 5).unwrap(),
                tda_core::flatten_pairs(&one),
                "{shape:?}"
            );
        }
        let one = tda_core::cubical::cubical_persistence(
            &[6, 10],
            &pixels,
            tda_core::cubical::Construction::V,
            2,
        )
        .unwrap();
        assert_eq!(
            cubical_vertex_persistence(&pixels, 6, 10).unwrap(),
            tda_core::flatten_pairs(&one)
        );
    }

    #[test]
    fn results_match_the_c_abi() {
        // The square: one loop.
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let flat = rips_persistence(&pts, 2, 1, f64::INFINITY, 2).unwrap();
        let h1: Vec<_> = flat.chunks(3).filter(|p| p[0] == 1.0).collect();
        assert_eq!(h1, vec![&[1.0, 1.0, 2f64.sqrt()][..]]);
        let s = rips_complex(&pts, 2, 1.5, 2).unwrap();
        assert_eq!(s.offsets().len(), s.filtrations().len() + 1);
        assert_eq!(s.vertices().len(), *s.offsets().last().unwrap() as usize);
        let r = rips_representatives(&pts, 2, 1, f64::INFINITY, 2, 0, 2, 0.0).unwrap();
        assert_eq!(r.pair_index.len() + 1, r.simplex_offsets.len());
        let mut p = Prepared::new(s.vertices(), s.offsets(), s.filtrations()).unwrap();
        assert_eq!(
            p.persistence(2).unwrap(),
            persistence(s.vertices(), s.offsets(), s.filtrations(), 2).unwrap()
        );
    }
}

#[cfg(test)]
mod argument_contracts {
    use super::*;

    fn reason<T>(out: Out<T>) -> String {
        let error = out.err().expect("expected refusal");
        assert!(error.range, "{}", error.message);
        error.message
    }

    #[test]
    fn coordinate_and_matrix_parameter_names() {
        for (dim, top, p, point_name, matrix_name) in [
            (-1, 1, 2, "dimension", "numPoints"),
            (1, -1, 2, "maxDim", "maxDim"),
            (1, 1, -1, "modulus", "modulus"),
        ] {
            let pts = format!("{point_name} must be non-negative");
            let mat = format!("{matrix_name} must be non-negative");
            assert_eq!(reason(rips_persistence(&[], dim, top, 1., p)), pts);
            assert_eq!(
                reason(rips_persistence_from_matrix(&[], dim, top, 1., p)),
                mat
            );
            assert_eq!(
                reason(rips_representatives(&[], dim, top, 1., p, 0, 1, 0.)),
                pts
            );
            assert_eq!(
                reason(rips_representatives_from_matrix(
                    &[],
                    dim,
                    top,
                    1.,
                    p,
                    0,
                    1,
                    0.
                )),
                mat
            );
            if p == 2 {
                assert_eq!(
                    reason(rips_complex(&[], dim, 1., top)),
                    pts.replace("maxDim", "maxSimplexDim")
                );
                assert_eq!(
                    reason(rips_complex_from_matrix(&[], dim, 1., top)),
                    mat.replace("maxDim", "maxSimplexDim")
                );
            }
        }
        assert!(reason(rips_complex(&[0.], 1, -1., 1)).contains("threshold"));
        assert!(reason(rips_complex_from_matrix(&[], 2, 1., 1)).contains("matrix"));
    }

    #[test]
    fn a_pixel_and_an_empty_vineyard() {
        let c = cubical_complex(&[1], &[3.]).unwrap();
        assert_eq!(c.cells, [0, 2, 1]);
        assert_eq!(c.dimensions, [0, 0, 1]);
        assert_eq!(c.filtrations, [3.; 3]);
        assert!(reason(cubical_complex(&[0], &[])).contains("extent"));
        assert!(reason(cubical_any_dimension(&[1], &[0.], 4)).contains("prime"));
        assert!(reason(cubical_any_dimension(&[1], &[], 2)).contains("values"));
        let v = vineyard(&[], &[0], &[], 2, 0., 2, &[], false, &[], false).unwrap();
        assert!(v.dims.is_empty());
        assert_eq!(v.offsets, [0]);
        assert!(reason(vineyard(
            &[0],
            &[0, 1],
            &[f64::NAN],
            1,
            0.,
            2,
            &[],
            false,
            &[],
            false
        ))
        .contains("NaN"));
        let time = "representatives.times[0] must be between 0 and 0, got 1";
        assert_eq!(
            reason(cubical_vineyard(
                &[1],
                &[0.],
                1,
                0.,
                2,
                &[1.],
                true,
                &[],
                false
            )),
            time
        );
        assert_eq!(
            reason(rips_vineyard(
                &[0.],
                1,
                1,
                1.,
                1,
                0.,
                2,
                &[1.],
                true,
                &[],
                false
            )),
            time
        );
        assert!(reason(cubical_vineyard(
            &[1],
            &[f64::NAN],
            1,
            0.,
            2,
            &[],
            false,
            &[],
            false
        ))
        .contains("NaN"));
    }

    #[test]
    fn diagrams_frames_and_flat_records() {
        assert_eq!(
            diagram_failure(OtError::Shape {
                expected: 6,
                got: 5,
                what: "dgm1"
            }),
            Failure::range("D: expected length 6, got 5")
        );
        for (first, last, name) in [(-1, 1, "first"), (1, -1, "last")] {
            assert_eq!(
                reason(persistence_landscape(&[], first, last, &[])),
                format!("{name} must be non-negative")
            );
        }
        let image =
            |r, c, auto| persistence_image(&[f64::NAN, 1.], r, c, auto, 0., 1., 0., 1., 1., 1.);
        assert_eq!(reason(image(-1, 1, true)), "rows must be non-negative");
        assert_eq!(reason(image(1, -1, true)), "cols must be non-negative");
        for auto in [false, true] {
            assert!(!reason(image(1, 1, auto)).is_empty());
        }
        assert!(reason(zigzag(&[0.], false)).contains("cut short"));
        assert!(
            reason(volume_optimal_cycles(&[], &[], &[], 1, false, 0., 0., 0.)).contains("offsets")
        );
        assert!(reason(persistence(&[], &[], &[], 2)).contains("offsets"));
        assert!(reason(Prepared::new(&[], &[], &[])).contains("offsets"));
        let mut c = Prepared::new(&[0], &[0, 1], &[0.]).unwrap();
        assert!(reason(c.persistence(4)).contains("prime"));
    }
}
