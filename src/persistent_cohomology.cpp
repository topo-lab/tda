/**
 * The tda-wasm WebAssembly module: embind entry points over this package's
 * own engines. Builders and the persistence reducer live in src/geom (over
 * the vendored Geogram Delaunay PSM), the Rust core (rust/, linked in as a
 * static library) builds flag, explicit and cubical complexes and computes
 * Rips and 2D/3D cubical persistence, representatives and diagram distances.
 * No GUDHI, Boost, Eigen or CGAL header is compiled (scripts/build_ph.sh
 * checks the headers the preprocessor reaches); THIRD_PARTY_LICENSES.md lists
 * the code derived from GUDHI and CGAL (src/geom/sampling.hpp, two pieces of
 * the Geogram PSM).
 *
 * Compiled with Emscripten to run in browsers and Node.js. Internal: the
 * package's API is the TypeScript of src/ (src/index.ts), which validates
 * every argument before it reaches these functions. A std::invalid_argument
 * or std::domain_error thrown here (or by the Rust core's input checks)
 * reaches JavaScript as a RangeError, any other exception as an Error.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <utility>

// Permissive geometry module (no CGAL): weighted alpha, Čech, Delaunay–Čech,
// bottleneck, Rips-type ellipsoid, Euclidean weak witness complex, the 2D wing
// complex (flag / Rips-type), the k-fold cover (order-k Delaunay mosaic), the
// box filtration (a nerve, by the Helly property of boxes), and the planar
// coupled alpha complex of a two-colour cloud.
#include "geom/alpha_complex.hpp"
#include "geom/box_filtration.hpp"
#include "geom/cech_complex.hpp"
#include "geom/coupled_alpha_2d.hpp"
#include "geom/delaunay_cech.hpp"
#include "geom/ellipsoid_cech.hpp"
#include "geom/ellipsoid_complex.hpp"
#include "geom/kfold_cover.hpp"
#include "geom/landscape.hpp"
#include "geom/twist_persistence.hpp"
#include "geom/witness_complex.hpp"
#include "geom/wing_complex.hpp"
#include "geom/volume_optimal_cycle.hpp"
#include "geom/zigzag_fast.hpp"

#include <emscripten/bind.h>
#include <emscripten/val.h>

//=============================================================================
// RUST CORE (rust/tda-core through rust/tda-core-c, linked by build_ph.sh)
//=============================================================================
// The C ABI of rust/tda-core-c/src/lib.rs. Every call returns a TdaResult that
// owns one Rust allocation (the output, or the error message) and must go back
// to tda_result_free exactly once; rustcore::Result below does that.
extern "C" {
struct TdaResult {
  double* data;
  std::size_t len;
  std::size_t cap;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
void tda_result_free(TdaResult* result);
TdaResult tda_rips_points(const double* points, std::size_t len, std::uint32_t dim,
                          std::uint32_t max_dim, double threshold, std::uint32_t modulus);
TdaResult tda_rips_matrix(const double* matrix, std::size_t len, std::uint32_t n,
                          std::uint32_t max_dim, double threshold, std::uint32_t modulus);
TdaResult tda_cubical_2d(const double* values, std::size_t len, std::uint32_t width,
                         std::uint32_t height, std::uint32_t construction);
TdaResult tda_cubical_3d(const double* values, std::size_t len, std::uint32_t width,
                         std::uint32_t height, std::uint32_t depth, std::uint32_t modulus);
TdaResult tda_bottleneck(const double* a, std::size_t a_len, const double* b, std::size_t b_len);
TdaResult tda_wasserstein(const double* a, std::size_t a_len, const double* b, std::size_t b_len,
                          double order, double internal_p);

// Complexes (rust/tda-core/src/complex): opaque objects read through views.
struct TdaComplex;
struct TdaComplexResult {
  TdaComplex* complex;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
struct TdaComplexView {
  std::size_t len;
  const std::uint8_t* dims;
  const double* values;
  const std::uint32_t* offsets;
  const std::int32_t* vertices;
  const std::uint32_t* facets;
};
void tda_error_free(char* error, std::size_t error_len);
TdaComplexResult tda_complex_flag_points(const double* points, std::size_t len, std::uint32_t dim,
                                         double threshold, std::uint32_t max_dim);
TdaComplexResult tda_complex_flag_matrix(const double* matrix, std::size_t len, std::uint32_t n,
                                         double threshold, std::uint32_t max_dim);
TdaComplexResult tda_complex_flag_edges(std::uint32_t n, const std::uint32_t* u, const std::uint32_t* v,
                                        const double* w, std::size_t m, std::uint32_t max_dim);
TdaComplexResult tda_complex_from_flat(const std::int32_t* vertices, std::size_t vertices_len,
                                       const std::uint32_t* offsets, std::size_t offsets_len,
                                       const double* values, std::size_t values_len,
                                       std::uint32_t keep_inversions);
TdaComplexResult tda_complex_lowered(TdaComplex* complex);
TdaResult tda_complex_prepare(TdaComplex* complex, std::uint32_t vertices, std::uint32_t facets);
TdaComplexView tda_complex_view(const TdaComplex* complex);
std::size_t tda_complex_len(const TdaComplex* complex);
void tda_complex_free(TdaComplex* complex);

struct TdaCubical;
struct TdaCubicalResult {
  TdaCubical* cells;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
struct TdaCubicalView {
  std::size_t len;
  const std::uint32_t* cells;
  const std::uint8_t* dims;
  const double* values;
};
TdaCubicalResult tda_cubical_cells(const std::uint32_t* shape, std::size_t ndim, const double* values,
                                   std::size_t len);
TdaCubicalView tda_cubical_view(const TdaCubical* cells);
void tda_cubical_free(TdaCubical* cells);

// Rips representatives (rust/tda-core/src/rips/reps.rs).
struct TdaRepsResult {
  double* pairs;
  std::size_t pairs_len;
  std::size_t pairs_cap;
  std::uint32_t* index;
  std::size_t index_len;
  std::size_t index_cap;
  std::int32_t* coefficients;
  std::size_t coefficients_len;
  std::size_t coefficients_cap;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
void tda_reps_result_free(TdaRepsResult* result);
TdaRepsResult tda_rips_reps_points(const double* points, std::size_t len, std::uint32_t dim,
                                   std::uint32_t max_dim, double threshold, std::uint32_t modulus,
                                   std::uint32_t kind, std::uint32_t dims);
TdaRepsResult tda_rips_reps_matrix(const double* matrix, std::size_t len, std::uint32_t n,
                                   std::uint32_t max_dim, double threshold, std::uint32_t modulus,
                                   std::uint32_t kind, std::uint32_t dims);
}

namespace rustcore {

/// Throws the exception a Rust status stands for (rust/tda-core-c, STATUS_*):
/// 1 (invalid input) std::invalid_argument, 2 (too large) std::length_error,
/// anything else std::runtime_error.
[[noreturn]] inline void throwStatus(std::uint32_t status, std::string message) {
  if (status == 1) throw std::invalid_argument(message);
  if (status == 2) throw std::length_error(message);
  throw std::runtime_error(message);
}

/// Owns a TdaResult; throws (throwStatus) with the Rust message on failure.
class Result {
 public:
  explicit Result(TdaResult r) : r_(r) {
    if (r_.status != 0) {
      std::string message(r_.error, r_.error_len);
      const std::uint32_t status = r_.status;
      tda_result_free(&r_);
      throwStatus(status, std::move(message));
    }
  }
  ~Result() { tda_result_free(&r_); }
  Result(const Result&) = delete;
  Result& operator=(const Result&) = delete;
  const double* data() const { return r_.data; }
  std::size_t size() const { return r_.len; }
  /// The output copied into a fresh JS Float64Array.
  emscripten::val toFloat64Array() const {
    if (r_.len == 0) return emscripten::val::global("Float64Array").new_(0);
    return emscripten::val(emscripten::typed_memory_view(r_.len, r_.data)).call<emscripten::val>("slice");
  }

 private:
  TdaResult r_;
};

/// Owns a TdaRepsResult; throws (throwStatus) with the Rust message on
/// failure. toVal() copies it out as one JS object of typed arrays:
///   pairs: Float64Array [dimension, birth, death] * m
///   pairIndex: Uint32Array, simplexOffsets / vertexOffsets: Uint32Array
///   (count + 1 each), vertices: Int32Array (point indices, below 2^31, the
///   Rust u32 ids read as int32 like every vertex array of the API),
///   coefficients: Int32Array
class RepsResult {
 public:
  explicit RepsResult(TdaRepsResult r) : r_(r) {
    if (r_.status != 0) {
      std::string message(r_.error, r_.error_len);
      const std::uint32_t status = r_.status;
      tda_reps_result_free(&r_);
      throwStatus(status, std::move(message));
    }
  }
  ~RepsResult() { tda_reps_result_free(&r_); }
  RepsResult(const RepsResult&) = delete;
  RepsResult& operator=(const RepsResult&) = delete;

  emscripten::val toVal() const {
    using emscripten::val;
    const std::size_t count = r_.index_len == 0 ? 0 : r_.index[0];
    if (r_.index_len < 3 + 3 * count) throw std::logic_error("malformed representative output");
    const std::uint32_t* pair = r_.index + 1;
    const std::uint32_t* simplex_offsets = pair + count;
    const std::uint32_t* vertex_offsets = simplex_offsets + count + 1;
    const std::uint32_t* vertices = vertex_offsets + count + 1;
    const std::size_t num_vertices = r_.index_len - (3 + 3 * count);
    val out = val::object();
    out.set("pairs", copy("Float64Array", r_.pairs, r_.pairs_len));
    out.set("pairIndex", copy("Uint32Array", pair, count));
    out.set("simplexOffsets", copy("Uint32Array", simplex_offsets, count + 1));
    out.set("vertexOffsets", copy("Uint32Array", vertex_offsets, count + 1));
    out.set("vertices", copy("Int32Array", reinterpret_cast<const std::int32_t*>(vertices), num_vertices));
    out.set("coefficients", copy("Int32Array", r_.coefficients, r_.coefficients_len));
    return out;
  }

 private:
  template <typename T>
  static emscripten::val copy(const char* type, const T* data, std::size_t len) {
    if (len == 0) return emscripten::val::global(type).new_(0);
    return emscripten::val(emscripten::typed_memory_view(len, data)).call<emscripten::val>("slice");
  }
  TdaRepsResult r_;
};

/// A JS array or typed array of numbers as doubles (one bulk copy).
inline std::vector<double> doubles(const emscripten::val& array) {
  return emscripten::convertJSArrayToNumberVector<double>(array);
}

/// Non-negative integer arguments arrive as int from embind; the C ABI takes u32.
inline std::uint32_t u32(int value, const char* name) {
  if (value < 0) throw std::invalid_argument(std::string(name) + " must be non-negative");
  return static_cast<std::uint32_t>(value);
}

/// Throws (throwStatus) the Rust message of a failed constructor.
[[noreturn]] inline void throwRustError(std::uint32_t status, char* error, std::size_t error_len) {
  std::string message(error, error_len);
  tda_error_free(error, error_len);
  throwStatus(status, std::move(message));
}

/// Owns a TdaComplex (rust/tda-core/src/complex): a filtered simplicial
/// complex whose simplices, once prepared, are in the documented order
/// (value, dimension, colex), with their facets for persistence.
class Complex {
 public:
  explicit Complex(TdaComplexResult r) {
    if (r.status != 0) throwRustError(r.status, r.error, r.error_len);
    c_ = r.complex;
  }
  ~Complex() { tda_complex_free(c_); }
  Complex(Complex&& other) noexcept : c_(std::exchange(other.c_, nullptr)) {}
  Complex& operator=(Complex&& other) noexcept {
    if (this != &other) {
      tda_complex_free(c_);
      c_ = std::exchange(other.c_, nullptr);
    }
    return *this;
  }
  Complex(const Complex&) = delete;
  Complex& operator=(const Complex&) = delete;

  std::size_t size() const { return tda_complex_len(c_); }
  /// Computes the order and, on request, the vertex lists and the facets.
  void prepare(bool vertices, bool facets) {
    const Result r(tda_complex_prepare(c_, vertices ? 1 : 0, facets ? 1 : 0));
  }
  TdaComplexView view() const { return tda_complex_view(c_); }

  /// The copy with every face lowered to the smallest value of its cofaces
  /// (rust/tda-core/src/complex/mod.rs, Complex::lowered), or nothing when no
  /// face is valued above a coface: persistence then reads this complex.
  std::optional<Complex> lowered();

 private:
  TdaComplex* c_ = nullptr;
};

inline std::optional<Complex> Complex::lowered() {
  const TdaComplexResult r = tda_complex_lowered(c_);
  if (r.status != 0) throwRustError(r.status, r.error, r.error_len);
  if (r.complex == nullptr) return std::nullopt;
  return Complex(r);
}

/// A builder's simplices as CSR arrays (vertex ids in any order within a
/// simplex, simplices in any order), for the Rust core's explicit complex.
struct SimplexList {
  std::vector<std::int32_t> vertices;
  std::vector<std::uint32_t> offsets{0};
  std::vector<double> values;

  void reserve(std::size_t simplices, std::size_t total_vertices) {
    vertices.reserve(total_vertices);
    offsets.reserve(simplices + 1);
    values.reserve(simplices);
  }
  template <class It>
  void add(It first, It last, double value) {
    for (; first != last; ++first) vertices.push_back(static_cast<std::int32_t>(*first));
    if (vertices.size() >= std::numeric_limits<std::uint32_t>::max()) {
      throw std::length_error("the complex has more than 2^32 - 1 vertex entries");
    }
    offsets.push_back(static_cast<std::uint32_t>(vertices.size()));
    values.push_back(value);
  }
  std::size_t size() const { return values.size(); }
};

/// A builder's complex in the documented order (closed by construction;
/// facet/coface inversions, which only the full Čech builder's rounding can
/// produce, are kept as built: Complex::lowered gives the copy to reduce).
inline Complex builderComplex(const SimplexList& list) {
  return Complex(tda_complex_from_flat(list.vertices.data(), list.vertices.size(), list.offsets.data(),
                                       list.offsets.size(), list.values.data(), list.values.size(), 1));
}

/// The flag complex of `n` vertices at 0 and the edges (u[k], v[k]) at w[k]
/// (a repeated edge at its smallest value), up to dimension max_dim: every
/// clique a simplex at the largest value of its edges.
inline Complex flagComplex(std::uint32_t n, const std::vector<std::uint32_t>& u,
                           const std::vector<std::uint32_t>& v, const std::vector<double>& w,
                           std::uint32_t max_dim) {
  return Complex(tda_complex_flag_edges(n, u.data(), v.data(), w.data(), w.size(), max_dim));
}

/// The simplices `0 .. size - 1` of a prepared complex (a prefix in the
/// documented order is a subcomplex), as twist_persistence.hpp reads a
/// filtered complex.
struct ComplexPrefix {
  TdaComplexView view;
  std::uint32_t count;
  std::uint32_t size() const { return count; }
  int dimension(std::uint32_t k) const { return view.dims[k]; }
  double value(std::uint32_t k) const { return view.values[k]; }
  int boundary(std::uint32_t k, std::uint32_t* out) const {
    const int d = view.dims[k];
    if (d == 0) return 0;
    const std::uint32_t* f = view.facets + view.offsets[k];
    std::copy(f, f + d + 1, out);
    return d + 1;
  }
};

/// Owns the cells of a cubical complex (rust/tda-core/src/complex/cubical.rs).
class Cubical {
 public:
  explicit Cubical(TdaCubicalResult r) {
    if (r.status != 0) throwRustError(r.status, r.error, r.error_len);
    c_ = r.cells;
  }
  ~Cubical() { tda_cubical_free(c_); }
  Cubical(const Cubical&) = delete;
  Cubical& operator=(const Cubical&) = delete;
  TdaCubicalView view() const { return tda_cubical_view(c_); }

 private:
  TdaCubical* c_ = nullptr;
};

}  // namespace rustcore

namespace tda_wasm {

#ifdef TDA_WASM_COVERAGE
extern "C" std::uint64_t __llvm_profile_get_size_for_buffer(void);
extern "C" int __llvm_profile_write_buffer(char*);
#endif

//=============================================================================
// COMMON DATA STRUCTURES
//=============================================================================

/// Simplex with vertices and filtration value
struct SimplexData {
  std::vector<int> vertices;
  double filtration;

  SimplexData() noexcept = default;
  SimplexData(std::vector<int>&& verts, double filt) noexcept
      : vertices(std::move(verts)), filtration(filt) {}

  SimplexData(const SimplexData&) = default;
  SimplexData(SimplexData&&) noexcept = default;
  SimplexData& operator=(const SimplexData&) = default;
  SimplexData& operator=(SimplexData&&) noexcept = default;
  ~SimplexData() = default;
};

/// Persistence pair (dimension, birth, death)
struct PersistencePair {
  int dimension;    // 0=components, 1=loops, 2=voids, etc.
  double birth;     // When feature appears
  double death;     // When feature disappears (Inf for essential features)

  PersistencePair() noexcept : dimension(0), birth(0.0), death(0.0) {}
  PersistencePair(int dim, double b, double d) noexcept
      : dimension(dim), birth(b), death(d) {}

  PersistencePair(const PersistencePair&) = default;
  PersistencePair(PersistencePair&&) noexcept = default;
  PersistencePair& operator=(const PersistencePair&) = default;
  PersistencePair& operator=(PersistencePair&&) noexcept = default;
  ~PersistencePair() = default;

  // Lifetime (persistence) of the feature
  double lifetime() const {
    return std::isinf(death) ? std::numeric_limits<double>::infinity() : (death - birth);
  }

  bool is_essential() const {
    return std::isinf(death);
  }
};

#ifdef TDA_WASM_COVERAGE
std::vector<unsigned char> getCoverageProfile() {
  const auto profile_size = __llvm_profile_get_size_for_buffer();
  std::vector<unsigned char> profile(profile_size);
  if (__llvm_profile_write_buffer(
          reinterpret_cast<char*>(profile.data())) != 0) {
    throw std::runtime_error("LLVM coverage profile serialization failed");
  }
  return profile;
}
#endif

//=============================================================================
// ALPHA COMPLEX
//=============================================================================

namespace {

/// The simplices of a builder's own list ({vertices, filtration} records),
/// for the Rust core's explicit complex.
template <typename SimplexRange>
rustcore::SimplexList simplexListOf(const SimplexRange& simplices) {
  std::size_t total = 0;
  for (const auto& s : simplices) total += s.vertices.size();
  rustcore::SimplexList list;
  list.reserve(simplices.size(), total);
  for (const auto& s : simplices) list.add(s.vertices.begin(), s.vertices.end(), s.filtration);
  return list;
}

}  // namespace

namespace {
  constexpr std::size_t kCoordsPerPoint3D = 4;  // x, y, z, weight
  constexpr std::size_t kSpatialDim3D = 3;
  constexpr std::size_t kMinPoints = 1;
}

/// A complex in the bulk layout of src/geom/alpha_complex.hpp: the builder's
/// arrays and, over the simplices kept (at or below the cutoff, up to the
/// dimension cap), the documented order (value, then dimension, then
/// lexicographic on the decreasing vertex lists; alpha_complex.hpp,
/// filtration_order). The weighted alpha complex and the Delaunay–Čech
/// complex (src/geom/delaunay_cech.hpp) are held this way: their flat and
/// fused forms read it, and persistence runs the reducer of
/// src/geom/twist_persistence.hpp in that order. Both builders emit exactly
/// monotone values (an ascending repair sweep), so the cutoff keeps the
/// complex closed.
struct BulkComplex {
  tdageom::AlphaFiltration filtration;
  tdageom::AlphaFiltrationOrder order;

  std::size_t size() const { return order.order.size(); }
  /// Simplex r: its dimension, and its vertices in decreasing order.
  int dimension(std::size_t r) const {
    int d = 0;
    std::size_t i = 0;
    order.locate(order.order[r], d, i);
    return d;
  }
  template <class Out>
  double vertices(std::size_t r, Out out) const {
    int d = 0;
    std::size_t i = 0;
    order.locate(order.order[r], d, i);
    const int* row = &filtration.simplices[d][i * (std::size_t(d) + 1)];
    for (int j = d; j >= 0; --j) *out++ = row[j];
    return filtration.values[d][i];
  }
};

/// @param coords Flat [x, y, z, weight] per point.
/// @param max_squared_radius Drop simplices born after this SQUARED radius
///        (alpha filtration values ARE squared radii). Non-positive is the
///        binding-level sentinel for "keep everything", the same convention
///        computeKFoldCoverComplex and computeEllipsoidRipsComplex use for
///        their cutoffs. A caller who wants a real cutoff of 0 (an empty
///        complex) is asking for nothing, so the TypeScript wrapper rejects a
///        non-positive cutoff outright and sends the sentinel only for an
///        omitted argument.
BulkComplex buildWeightedAlpha3D(
    const std::vector<double>& coords,
    double max_squared_radius) {

  if (coords.size() % kCoordsPerPoint3D != 0) {
    throw std::invalid_argument(
        "coords length must be a multiple of 4 (x,y,z,weight per point), got " +
        std::to_string(coords.size()));
  }

  const std::size_t num_points = coords.size() / kCoordsPerPoint3D;

  if (num_points < kMinPoints) {
    throw std::invalid_argument(
        "Need at least " + std::to_string(kMinPoints) + " point(s), got " +
        std::to_string(num_points));
  }

  // Validate weights up front (same messages as the historical CGAL path).
  for (std::size_t i = 0; i < num_points; ++i) {
    const double weight = coords[kCoordsPerPoint3D * i + kSpatialDim3D];
    if (weight < 0.0) {
      throw std::invalid_argument(
          "Weight at point " + std::to_string(i) + " must be non-negative, got " +
          std::to_string(weight));
    }
  }

  const double threshold = max_squared_radius > 0.0
                               ? max_squared_radius
                               : std::numeric_limits<double>::infinity();

  // Construct the weighted alpha complex (permissive geometry module). A NaN
  // value among the kept simplices throws here: the simplex tree this
  // replaces sorted such values with a comparator that is then not a strict
  // weak order (undefined behaviour).
  BulkComplex built;
  built.filtration = tdageom::weighted_alpha_filtration_3d(coords);
  built.order = tdageom::filtration_order(built.filtration, threshold);
  return built;
}

//=============================================================================
// K-FOLD COVER COMPLEX (order-k Delaunay mosaic + squared radius function)
//=============================================================================

/// Build the exact nerve of the k-fold cover of Euclidean balls in 3D: the
/// order-k Delaunay mosaic filtered by the squared radius function. The
/// persistence of this filtration equals the multicover persistence of
/// r -> {x : |B(x,r) ∩ X| >= k} exactly (Edelsbrunner-Osang, SoCG 2018,
/// Almost Nerve lemma) — this is not an approximation.
///
/// @param points Flat [x, y, z] per point. UNWEIGHTED only: the level-by-level
///        construction is proven for unweighted points (Edelsbrunner-Osang,
///        arXiv:2011.03617, Theorem 5).
/// @param k Cover multiplicity, k >= 1. k = 1 is the ordinary alpha complex.
/// @param max_squared_radius Drop simplices born after this SQUARED radius.
///        Non-positive is the binding-level sentinel for "keep everything",
///        the same convention computeEllipsoidRipsComplex uses for
///        max_filtration. A caller who wants a real cutoff of 0 (an empty
///        complex) is asking for nothing, so the TypeScript wrapper rejects a
///        non-positive cutoff outright and sends the sentinel only for an
///        omitted argument.
/// @param max_simplex_dim Cap the emitted simplex dimension (mosaic is 3D).
/// The k-fold complex (the Rust core's explicit complex, in the documented
/// order) plus the mosaic and the diagnostics. `info.simplices` is dropped
/// once the complex holds them.
struct KFoldBuilt {
  rustcore::Complex complex;
  tdageom::KFoldCoverComplex info;
};

KFoldBuilt buildKFold(
    const std::vector<double>& points,
    int k,
    double max_squared_radius,
    int max_simplex_dim) {

  if (points.size() % kSpatialDim3D != 0) {
    throw std::invalid_argument(
        "points length must be a multiple of 3 (x,y,z per point). The k-fold "
        "cover complex takes UNWEIGHTED points; weighted multicover slices are "
        "not implemented. Got " + std::to_string(points.size()));
  }
  if (max_simplex_dim < 0) {
    throw std::invalid_argument(
        "maxSimplexDimension must be non-negative, got " +
        std::to_string(max_simplex_dim));
  }

  const double threshold = max_squared_radius > 0.0
                               ? max_squared_radius
                               : std::numeric_limits<double>::infinity();

  tdageom::KFoldCoverComplex info =
      tdageom::kfold_cover_complex_3d(points, k, threshold, max_simplex_dim);
  rustcore::Complex complex = rustcore::builderComplex(simplexListOf(info.simplices));
  info.simplices.clear();
  info.simplices.shrink_to_fit();
  return {std::move(complex), std::move(info)};
}

//=============================================================================
// RIPS COMPLEX
//=============================================================================

// Built by the Rust core (rust/tda-core/src/complex/flag.rs): clique
// enumeration over a sorted neighbour graph, no simplex tree. See the FLAT
// TYPED-ARRAY ABI section for the entry points.

//=============================================================================
// ČECH COMPLEX
//=============================================================================

/// The checks of the Čech entry points on their points, in their order.
void validateCechPoints(const std::vector<double>& points, int dimension) {
  if (dimension <= 0) {
    throw std::invalid_argument("Dimension must be positive, got " + std::to_string(dimension));
  }

  if (points.size() % dimension != 0) {
    throw std::invalid_argument(
        "Points length must be multiple of dimension, got " +
        std::to_string(points.size()) + " points with dimension " +
        std::to_string(dimension));
  }

  const std::size_t num_points = points.size() / dimension;

  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for Čech complex, got " +
                                std::to_string(num_points));
  }
}

/// The full Čech complex of a point cloud (src/geom/cech_complex.hpp: every
/// vertex set whose smallest enclosing ball has radius <= max_radius, valued
/// by that radius), in the documented order. Points are flattened:
/// [x0, y0, z0, x1, y1, z1, ...]. Where the input's ties are not exact in
/// double precision a face can come out one ulp above a coface; it is kept
/// as built (the Pipeline lowers it before reducing).
rustcore::Complex buildCech(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension) {

  validateCechPoints(points, dimension);
  return rustcore::builderComplex(simplexListOf(
      tdageom::cech_complex(points, dimension, max_radius, max_simplex_dimension)));
}


//=============================================================================
// DELAUNAY–ČECH COMPLEX (points in dimension 1, 2 or 3)
//=============================================================================

/// The Delaunay–Čech complex (src/geom/delaunay_cech.hpp): every face of the
/// Delaunay triangulation valued by the radius of the smallest ball enclosing
/// its vertices (the value rule of computeCechComplex, so a simplex of both
/// complexes has the same value bit for bit), the simplices of dimension <=
/// max_simplex_dimension valued <= max_radius, in the documented order.
/// Its persistence is that of the Čech complex (Bauer and Edelsbrunner,
/// Trans. AMS 2017); cechPipeline uses it for points in dimension 1 to 3.
/// Repeated points keep their first copy.
BulkComplex buildDelaunayCech(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension) {
  if (dimension <= 0) {
    throw std::invalid_argument("Dimension must be positive, got " + std::to_string(dimension));
  }
  if (dimension > 3) {
    throw std::invalid_argument(
        "Delaunay–Čech complex needs points in dimension 1, 2 or 3, got " +
        std::to_string(dimension) + " (computeCechComplex takes any dimension)");
  }
  if (points.size() % std::size_t(dimension) != 0) {
    throw std::invalid_argument(
        "Points length must be multiple of dimension, got " +
        std::to_string(points.size()) + " points with dimension " +
        std::to_string(dimension));
  }
  if (points.empty()) {
    throw std::invalid_argument("Need at least 1 point for Delaunay–Čech complex, got 0");
  }
  if (!(max_radius > 0)) {
    throw std::invalid_argument("Max radius must be positive, got " + std::to_string(max_radius));
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument("max_simplex_dimension must be non-negative, got " +
                                std::to_string(max_simplex_dimension));
  }
  BulkComplex built;
  built.filtration = tdageom::delaunay_cech_filtration(points, dimension).filtration;
  built.order = tdageom::delaunay_cech_order(built.filtration, max_radius, max_simplex_dimension);
  return built;
}


/// The Čech persistence on points in dimension 1 to 3: the Čech checks and
/// messages first, then the Delaunay–Čech complex, whose persistence is the
/// Čech complex's.
BulkComplex buildCechAsDelaunayCech(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension) {
  validateCechPoints(points, dimension);
  if (max_radius <= 0) {
    throw std::invalid_argument("cech_complex: max_radius must be positive");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument("cech_complex: max_simplex_dimension must be non-negative");
  }
  return buildDelaunayCech(points, dimension, max_radius, max_simplex_dimension);
}

//=============================================================================
// RIPS-TYPE ELLIPSOID COMPLEX
//======================================================================// arXiv:2408.11450 (Canova, Kališnik, Moser, Rieck, Žegarac). Each point gets an
// anisotropic ellipsoid from a local PCA frame, an edge appears when two
// ellipsoids first touch, and higher simplices come from flag expansion. The
// paper states outright that this is a FLAG complex (Def. 2.2); it is not a
// nerve and no nerve lemma applies. §2.1 of the paper considers the Čech-like
// nerve variant and rejects it as too expensive — that construction is a
// separate future builder, not this one.
//
// Implemented in src/geom/ellipsoid_complex.hpp (the ellipsoids and the edge
// births); the flag expansion is the Rust core's clique enumeration
// (rust/tda-core/src/complex/flag.rs), as for the Rips complex.
//
// Filtration values are 2 * (birth radius), the Rips-comparable scale, so the
// isotropic limit axes_ratio = 1 reproduces the Rips edge length exactly. The
// reference implementation converts the same way.

namespace {

/// Shared validation and option marshalling for the ellipsoid entry points.
/// `axes_ratio` is the tangent-to-normal ratio q >= 1; a value <= 0 selects the
/// paper's alternative axes-from-singular-values mode (Appendix 8.1).
tdageom::EllipsoidOptions makeEllipsoidOptions(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    double max_filtration) {
  if (dimension != 2 && dimension != 3) {
    throw std::invalid_argument(
        "Ellipsoid complex supports dimension 2 and 3 only, got " +
        std::to_string(dimension));
  }

  if (points.size() % static_cast<std::size_t>(dimension) != 0) {
    throw std::invalid_argument(
        "Points length must be multiple of dimension, got " +
        std::to_string(points.size()) + " points with dimension " +
        std::to_string(dimension));
  }

  const std::size_t num_points =
      points.size() / static_cast<std::size_t>(dimension);

  if (num_points < 2) {
    throw std::invalid_argument(
        "Need at least 2 points for the ellipsoid complex, got " +
        std::to_string(num_points));
  }

  if (neighborhood_size < 2) {
    throw std::invalid_argument(
        "neighborhood_size must be at least 2, got " +
        std::to_string(neighborhood_size));
  }

  tdageom::EllipsoidOptions options;
  options.neighborhood_size = neighborhood_size;
  if (axes_ratio > 0.0) {
    options.axes_mode = tdageom::EllipsoidAxesMode::FixedRatio;
    options.axes_ratio = axes_ratio;
  } else {
    options.axes_mode = tdageom::EllipsoidAxesMode::PcaSingularValues;
  }
  if (max_filtration > 0.0) options.max_filtration = max_filtration;
  return options;
}

}  // namespace

/// Compute the Rips-type ellipsoid complex from a point cloud.
/// Points should be flattened: [x0, y0, x1, y1, ...] (or with z in 3D).
/// @param points Flattened point coordinates (row-major).
/// @param dimension Ambient dimension; 2 or 3 only.
/// @param neighborhood_size k, the local PCA neighbourhood. Counts the point
///        itself, and is clamped to the number of points.
/// @param axes_ratio Tangent-to-normal semi-axis ratio q >= 1 with tangent
///        dimension dimension - 1. Pass a value <= 0 to take the semi-axes from
///        the normalized local singular values instead (paper Appendix 8.1).
/// @param max_simplex_dimension Maximal dimension of simplices to construct.
/// @param max_filtration Cutoff on the emitted filtration value (the
///        Rips-comparable 2 * radius scale, same units as a Rips edge length).
///        Non-positive means no cutoff.
rustcore::Complex buildEllipsoidRips(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension,
    double max_filtration) {

  const tdageom::EllipsoidOptions options = makeEllipsoidOptions(
      points, dimension, neighborhood_size, axes_ratio, max_filtration);
  const auto num_points =
      static_cast<std::uint32_t>(points.size() / static_cast<std::size_t>(dimension));

  // The vertices at 0, the edges at their birth (2 * radius), and every
  // clique up to max_simplex_dimension at its largest edge. Nothing above
  // dimension 0 is requested when max_simplex_dimension is 0 or below.
  std::vector<std::uint32_t> u, v;
  std::vector<double> w;
  if (max_simplex_dimension >= 1) {
    const auto stream =
        tdageom::ellipsoid_rips_edges(points, dimension, options);
    u.reserve(stream.edges.size());
    v.reserve(stream.edges.size());
    w.reserve(stream.edges.size());
    for (const auto& edge : stream.edges) {
      u.push_back(static_cast<std::uint32_t>(edge.u));
      v.push_back(static_cast<std::uint32_t>(edge.v));
      w.push_back(edge.filtration);
    }
  }
  return rustcore::flagComplex(num_points, u, v, w,
                               static_cast<std::uint32_t>(std::max(max_simplex_dimension, 0)));
}

//=============================================================================
// ELLIPSOIDAL CECH COMPLEX (a true nerve)
//=============================================================================
// src/geom/ellipsoid_cech.hpp, implementing arXiv:2606.01548 (Giunti, Hill,
// Ye). Same ellipsoids as the Rips-type builder above -- same local-PCA fitting,
// same pairwise solver for the 1-skeleton -- but a simplex enters only when the
// ellipsoids of ALL its vertices share a common point. The geometry module
// values simplices at 2 * radius, the Rips-type builder's scale; this entry
// point reports the radius itself, the scale of every Čech-type complex of
// the package (the values halved and the cutoff doubled, both exact in
// binary floating point). Ellipsoids are convex, so every subfamily intersection is
// convex, the cover is good at every radius, and the nerve lemma applies: this
// output IS a nerve and may be labelled one.
//
// Unlike the flag path there is no flag expansion here: membership is decided
// per simplex by the minimal intersection radius, so the builder enumerates
// clique candidates itself (the nerve is a subcomplex of the flag complex);
// the Rust core's explicit complex puts the result in the documented order.

/// Compute the ellipsoidal Cech complex (the nerve) from a point cloud.
/// Points should be flattened: [x0, y0, x1, y1, ...] (or with z in 3D).
/// @param points Flattened point coordinates (row-major).
/// @param dimension Ambient dimension; 2 or 3 only.
/// @param neighborhood_size k, the local PCA neighbourhood. Counts the point
///        itself, and is clamped to the number of points.
/// @param axes_ratio Tangent-to-normal semi-axis ratio q >= 1 with tangent
///        dimension dimension - 1. Pass a value <= 0 to take the semi-axes from
///        the normalized local singular values instead (paper Appendix 8.1).
/// @param max_simplex_dimension Maximal dimension of simplices to construct.
/// @param max_radius Cutoff on the radius at which a simplex enters (the
///        scale of the Čech complex). Non-positive means no cutoff.
rustcore::Complex buildEllipsoidCech(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension,
    double max_radius) {

  tdageom::EllipsoidCechOptions options;
  options.fit = makeEllipsoidOptions(points, dimension, neighborhood_size,
                                     axes_ratio, max_radius > 0 ? 2 * max_radius : max_radius);
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "maxSimplexDimension must be non-negative, got " +
        std::to_string(max_simplex_dimension));
  }
  options.max_simplex_dimension = max_simplex_dimension;

  tdageom::EllipsoidCechResult complex =
      tdageom::ellipsoid_cech_complex(points, dimension, options);
  for (auto& simplex : complex.simplices) simplex.filtration /= 2;
  return rustcore::builderComplex(simplexListOf(complex.simplices));
}


/// Fitted ellipsoid geometry, for renderers that want to draw the ellipsoids
/// rather than the complex. Returns a flat array with one record per input
/// point, each of 2 * dimension + dimension * dimension doubles:
///   [0, dimension)                             centre
///   [dimension, dimension + dimension^2)       orthonormal frame, row-major,
///                                              row a = a-th principal axis,
///                                              rows in descending variance
///   [dimension + dimension^2, ...)             semi-axis profile, descending,
///                                              first entry 1
/// At filtration value f the ellipsoid has semi-axes (f / 2) * profile, since
/// the emitted filtration is twice the radius.
std::vector<double> computeEllipsoidGeometry(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio) {
  const tdageom::EllipsoidOptions options =
      makeEllipsoidOptions(points, dimension, neighborhood_size, axes_ratio, 0.0);
  const auto fits = tdageom::fit_ellipsoids(points, dimension, options);

  std::vector<double> out;
  out.reserve(fits.size() *
              static_cast<std::size_t>(2 * dimension + dimension * dimension));
  for (const auto& fit : fits) {
    out.insert(out.end(), fit.center.begin(), fit.center.end());
    out.insert(out.end(), fit.frame.begin(), fit.frame.end());
    out.insert(out.end(), fit.semi_axes.begin(), fit.semi_axes.end());
  }
  return out;
}


//=============================================================================
// WING COMPLEX (2D, flag / Rips-type)
//=============================================================================
// Pairwise analytic births from src/geom/wing_complex.hpp, then the Rust
// core's flag expansion, as for the Rips complex. 2D only; the complex is the
// flag complex of the edge-weight function (Eq. 3.5 / 3.8), not a nerve.

/// Compute the (q,θ)-wing complex of a 2D point cloud.
/// `points2d` is a flat [x0,y0,x1,y1,...] cloud.
/// `normals_or_k` is either a single integer k >= 2 (estimate normals by
/// osculating-circle fit on k nearest neighbours) or a flat 2n array of
/// supplied unit normals (exact-sampling / fixture mode).
rustcore::Complex buildWing(
    const std::vector<double>& points2d,
    double q,
    double theta,
    const std::vector<double>& normals_or_k,
    int max_simplex_dimension,
    double max_eps) {
  if (points2d.size() % 2 != 0) {
    throw std::invalid_argument(
        "Wing complex is 2D only: points2d length must be even, got " +
        std::to_string(points2d.size()));
  }
  for (double c : points2d) {
    if (!std::isfinite(c)) {
      throw std::invalid_argument(
          "Wing complex: points2d coordinates must be finite");
    }
  }
  const int num_points = static_cast<int>(points2d.size() / 2);
  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for wing complex, got " +
                                std::to_string(num_points));
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "max_simplex_dimension must be non-negative, got " +
        std::to_string(max_simplex_dimension));
  }

  if (!(max_eps > 0.0)) {
    throw std::invalid_argument("max_eps must be positive");
  }

  const auto verts =
      tdageom::resolve_wing_vertices(points2d, normals_or_k);
  const auto edges =
      tdageom::wing_edge_births(verts, q, theta, max_eps);

  std::vector<std::uint32_t> u, v;
  std::vector<double> w;
  if (max_simplex_dimension >= 1) {
    u.reserve(edges.size());
    v.reserve(edges.size());
    w.reserve(edges.size());
    for (const auto& e : edges) {
      u.push_back(static_cast<std::uint32_t>(e.i));
      v.push_back(static_cast<std::uint32_t>(e.j));
      w.push_back(e.birth);
    }
  }
  return rustcore::flagComplex(static_cast<std::uint32_t>(num_points), u, v, w,
                               static_cast<std::uint32_t>(max_simplex_dimension));
}

/// The wings the wing complex was built from, for renderers that want to draw
/// them rather than the complex. Same role as computeEllipsoidGeometry, and the
/// same rule: the normals come from `tdageom::resolve_wing_normals`, the call
/// the wing complex builder itself makes, so a renderer never re-estimates and the
/// drawing can never disagree with the barcode. Re-estimating from `points2d`
/// would produce a DIFFERENT wing than the one whose birth was recorded.
///
/// Arguments are the builder's own: pass the same `points2d`, `q`, `theta` and
/// `normals_or_k`. Both normal modes are covered — a supplied 2n array comes
/// back normalised, a scalar k comes back estimated.
///
/// Returns a flat array with one record of 19 doubles per input point:
///   [0, 2)    the sample point x (copied through unchanged)
///   [2, 4)    unit normal alpha (Eq. 3.1) exactly as the builder used it
///   [4]       normal provenance: 0 supplied, 1 osculating-circle fit,
///             2 |kappa|-clamp/singular-fit fallback to the PCA tangent,
///             3 isolated point (no neighbours; unreachable here, n >= 2)
///   [5]       fitted osculating radius 1/|kappa|, +inf when no usable fit
///             exists (supplied normals, or a singular fit)
///   [6]       mean distance to the k nearest neighbours, the length scale the
///             |kappa| clamp compares that radius against; +inf when supplied
///   [7, 19)   six unit-scale hexagon offsets in outline order A, B, C, D,
///             C', B'; at scale eps the vertex is x + eps * offset
/// So (this record, q, theta, eps) rebuilds the exact wing polygon with no
/// further estimation. The estimated-normal failure modes documented in
/// src/geom/wing_complex.hpp (inflection flips the normal, noise can reverse
/// the wing, k must sit between the noise and feature scales) apply to anything
/// drawn from these records: fields [5] and [6] are the two scales the clamp
/// compares, so their ratio shows how close a point came to the fallback.
std::vector<double> computeWingGeometry(
    const std::vector<double>& points2d,
    double q,
    double theta,
    const std::vector<double>& normals_or_k) {
  if (points2d.size() % 2 != 0) {
    throw std::invalid_argument(
        "Wing complex is 2D only: points2d length must be even, got " +
        std::to_string(points2d.size()));
  }
  for (double c : points2d) {
    if (!std::isfinite(c)) {
      throw std::invalid_argument(
          "Wing complex: points2d coordinates must be finite");
    }
  }
  const int num_points = static_cast<int>(points2d.size() / 2);
  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for wing complex, got " +
                                std::to_string(num_points));
  }

  const auto wings = tdageom::wing_geometry(points2d, q, theta, normals_or_k);

  std::vector<double> out;
  out.reserve(wings.size() * 19);
  for (const auto& wing : wings) {
    out.push_back(wing.normal.x);
    out.push_back(wing.normal.y);
    out.push_back(wing.normal.nx);
    out.push_back(wing.normal.ny);
    out.push_back(static_cast<double>(wing.normal.source));
    out.push_back(wing.normal.curvature_radius);
    out.push_back(wing.normal.neighborhood_scale);
    for (const auto& offset : wing.outline) {
      out.push_back(offset[0]);
      out.push_back(offset[1]);
    }
  }
  return out;
}

//=============================================================================
// BOX FILTRATION (2D/3D, a nerve by the Helly property of boxes)
//=============================================================================
// src/geom/box_filtration.hpp grows an axis-aligned box around every point and
// emits the flag complex of the box-intersection graph. Unlike the wing and
// ellipsoid complexes, that flag complex is not a Rips-type stand-in: boxes
// have the Helly property axiswise, so a pairwise-intersecting subfamily
// really does share a point and the flag complex IS the nerve.

/// Build the box filtration of a 2D or 3D point cover (Alvarado, Gupta and
/// Krishnamoorthy, "Any Dimension Polynomial Time Algorithm for Multiparameter
/// Persistent Homology"/"Box filtration", arXiv:2404.05859).
///
/// Every point is a degenerate pivot box that grows, step by step, inside the
/// l_infinity neighbourhood of radius j * step_size around its pivot, by the
/// paper's growth rule (Eq. 2a-2b). A simplex is born at j * step_size when
/// its boxes first pairwise intersect, which by Lemma 2.24 is exactly when
/// they first share a common point.
///
/// @param points Flat coordinates, `dimension` per point.
/// @param dimension 2 or 3.
/// @param step_size pi > 0: both the growth increment and the filtration grid.
/// @param alpha Growth aggressiveness in [0,1]. 0 never grows (the complex
///        stays discrete); 1 grows every box to its whole neighbourhood, which
///        makes the filtration the l_infinity Rips filtration sampled on the
///        grid.
/// @param max_steps Cap on m. Non-positive means "use the paper's m", the
///        smallest j whose neighbourhood already covers the cloud.
/// @param max_simplex_dim Cap the emitted simplex dimension.
/// @param include_box_extents Copy out the grown boxes at every step. Costs
///        (m + 1) * n * 2 * dimension doubles, so it is opt-in.
/// The box complex (the flag complex of the box-intersection graph, by the
/// Rust core's clique enumeration; by Helly it is the nerve) plus the grown
/// boxes and diagnostics. box_filtration() is asked for the 1-skeleton only;
/// `info.simplices` (vertices and edges) is dropped once the edges are read.
struct BoxBuilt {
  rustcore::Complex complex;
  tdageom::BoxFiltrationResult info;
};

BoxBuilt buildBox(
    const std::vector<double>& points,
    int dimension,
    double step_size,
    double alpha,
    int max_steps,
    int max_simplex_dim) {
  tdageom::BoxFiltrationResult info = tdageom::box_filtration(
      points, dimension, step_size, alpha, max_steps, std::min(max_simplex_dim, 1));
  std::vector<std::uint32_t> u, v;
  std::vector<double> w;
  for (const auto& s : info.simplices) {
    if (s.vertices.size() != 2) continue;
    u.push_back(static_cast<std::uint32_t>(s.vertices[0]));
    v.push_back(static_cast<std::uint32_t>(s.vertices[1]));
    w.push_back(s.filtration);
  }
  info.simplices.clear();
  info.simplices.shrink_to_fit();
  rustcore::Complex complex = rustcore::flagComplex(static_cast<std::uint32_t>(info.num_boxes), u, v, w,
                                                    static_cast<std::uint32_t>(max_simplex_dim));
  return {std::move(complex), std::move(info)};
}

//=============================================================================
// EUCLIDEAN WITNESS COMPLEX
//=============================================================================
// The relaxed weak witness complex (src/geom/witness_complex.hpp, written from
// the definitions) over landmarks chosen by farthest-point sampling
// (src/geom/sampling.hpp) with a fixed starting index, so it is deterministic
// for a given input rather than random. The strong witness complex is not
// implemented.

/// The Euclidean (weak) witness complex of a point cloud, in the documented order.
/// Points should be flattened: [x0, y0, z0, ..., x1, y1, z1, ...]
/// @param points Flattened witness point coordinates (row-major).
/// @param dimension Ambient dimension of each point.
/// @param num_landmarks Number of landmarks to sample from the witnesses via
///        deterministic farthest-point sampling. Clamped to the number of
///        witnesses if larger.
/// @param max_alpha_square Maximal squared relaxation (a squared length, not
///        a Euclidean radius).
/// @param max_simplex_dimension Maximal dimension of simplices to construct.
rustcore::Complex buildWitness(
    const std::vector<double>& points,
    int dimension,
    int num_landmarks,
    double max_alpha_square,
    int max_simplex_dimension) {

  if (dimension <= 0) {
    throw std::invalid_argument("Dimension must be positive, got " + std::to_string(dimension));
  }

  if (points.size() % dimension != 0) {
    throw std::invalid_argument(
        "Points length must be multiple of dimension, got " +
        std::to_string(points.size()) + " points with dimension " +
        std::to_string(dimension));
  }

  const std::size_t num_points = points.size() / dimension;

  if (num_points < 1) {
    throw std::invalid_argument(
        "Need at least 1 point for Euclidean witness complex, got " +
        std::to_string(num_points));
  }

  if (num_landmarks < 1) {
    throw std::invalid_argument(
        "num_landmarks must be at least 1, got " + std::to_string(num_landmarks));
  }

  if (max_alpha_square < 0.0) {
    throw std::invalid_argument(
        "max_alpha_square must be non-negative, got " + std::to_string(max_alpha_square));
  }

  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "max_simplex_dimension must be non-negative, got " +
        std::to_string(max_simplex_dimension));
  }

  // Deterministic farthest-point landmark selection plus the weak-witness
  // enumeration, both on flat coordinates (src/geom/witness_complex.hpp).
  const tdageom::WitnessComplex complex = tdageom::euclidean_weak_witness_complex_by_dimension(
      points, dimension, num_landmarks, max_alpha_square, max_simplex_dimension);

  rustcore::SimplexList list;
  {
    std::size_t count = 0, total = 0;
    for (std::size_t k = 0; k < complex.values.size(); ++k) {
      count += complex.values[k].size();
      total += complex.vertices[k].size();
    }
    list.reserve(count, total);
  }
  for (std::size_t k = 0; k < complex.values.size(); ++k) {
    const std::size_t width = k + 1;
    const int* vertices = complex.vertices[k].data();
    for (std::size_t r = 0; r < complex.values[k].size(); ++r) {
      list.add(vertices + r * width, vertices + (r + 1) * width, complex.values[k][r]);
    }
  }
  return rustcore::builderComplex(list);
}

//=============================================================================
// PLANAR COUPLED ALPHA COMPLEX (bounded nerve, squared-radius filtration)
//=============================================================================

/// The coupled alpha complex of a planar two-colour cloud
/// (src/geom/coupled_alpha_2d.hpp; Reani and Bobrowski, Definition 3.1): the
/// nerve of each point's closed ball cut by its own colour's Voronoi cell,
/// valued by squared radius, in the documented order. Colour 0 is the
/// survivor cloud; its full subcomplex has the ordinary alpha values of that
/// cloud. Vertex ids are input indices.
///
/// @param coords Flat [x, y] per point, at most 24 points.
/// @param colors One colour per point, each exactly 0 or 1 (read as doubles
///        and checked, so 0.5 is refused rather than truncated to 0).
/// @param max_squared_radius Inclusive cutoff on the SQUARED radius; 0 is a
///        real cutoff (vertices and coincident points only) and +Infinity
///        keeps everything. No non-positive "keep everything" sentinel.
/// @param max_simplex_dimension 0 to 3.
rustcore::Complex buildCoupledAlpha2D(
    const std::vector<double>& coords,
    const std::vector<double>& colors,
    double max_squared_radius,
    int max_simplex_dimension) {

  std::vector<int> labels;
  labels.reserve(colors.size());
  for (std::size_t i = 0; i < colors.size(); ++i) {
    if (colors[i] != 0.0 && colors[i] != 1.0) {
      throw std::invalid_argument(
          "coupled_alpha_complex_2d: colors must be 0 or 1, got " +
          std::to_string(colors[i]) + " at point " + std::to_string(i));
    }
    labels.push_back(static_cast<int>(colors[i]));
  }
  return rustcore::builderComplex(simplexListOf(tdageom::coupled_alpha_complex_2d(
      coords, labels, max_squared_radius, max_simplex_dimension)));
}

//=============================================================================
// CUBICAL COMPLEX
//=============================================================================

// The cells of a cubical complex come from the Rust core
// (rust/tda-core/src/complex/cubical.rs, cubicalComplexFlat below): every cell
// of the T-construction, valued by its smallest containing pixel, in the order
// (value, dimension, bitmap position). 2D and 3D grids have their own engines
// in the Rust core; every other number of axes is reduced here.

namespace {

/// The cells of a cubical complex as the reducer of
/// src/geom/twist_persistence.hpp reads a filtered cell complex. A cell's
/// facets are its two faces across each axis along which it is open (an odd
/// bitmap coordinate). The cubical boundary is
///   d(Q) = sum over the open axes a_0 < a_1 < ... of (-1)^i (Q_i^+ - Q_i^-),
/// Q_i^+ and Q_i^- the faces at the upper and the lower end of axis a_i
/// (Kaczynski, Mischaikow and Mrozek, "Computational Homology", Springer 2004,
/// section 2.2), so listing Q_i^+, Q_i^- for even i and Q_i^-, Q_i^+ for odd i
/// gives the reducer's alternating signs (facet j carries (-1)^j).
class CubicalCellsView {
 public:
  CubicalCellsView(const TdaCubicalView& v, const std::vector<unsigned>& extents)
      : v_(v), rank_(), mult_(extents.size()) {
    std::size_t total = 1;
    for (std::size_t a = 0; a < extents.size(); ++a) {
      mult_[a] = static_cast<std::uint32_t>(total);
      total *= 2 * std::size_t(extents[a]) + 1;
    }
    rank_.assign(total, 0);
    for (std::size_t k = 0; k < v_.len; ++k) rank_[v_.cells[k]] = static_cast<std::uint32_t>(k);
  }

  std::uint32_t size() const { return static_cast<std::uint32_t>(v_.len); }
  int dimension(std::uint32_t k) const { return v_.dims[k]; }
  double value(std::uint32_t k) const { return v_.values[k]; }
  int max_boundary_size() const { return 2 * static_cast<int>(mult_.size()); }

  int boundary(std::uint32_t k, std::uint32_t* out) const {
    const std::uint32_t cell = v_.cells[k];
    int m = 0;
    int open = 0;
    // Bitmap coordinates, axis 0 fastest: coordinate a is (cell / mult[a]) % (2 n_a + 1),
    // read here from the last axis down.
    std::uint32_t rest = cell;
    std::uint32_t coordinate_odd = 0;  // bit a set when axis a is open
    for (std::size_t a = mult_.size(); a-- > 0;) {
      const std::uint32_t c = rest / mult_[a];
      rest %= mult_[a];
      if (c % 2 == 1) coordinate_odd |= 1u << a;
    }
    for (std::size_t a = 0; a < mult_.size(); ++a) {
      if (!(coordinate_odd & (1u << a))) continue;
      const std::uint32_t upper = rank_[cell + mult_[a]];
      const std::uint32_t lower = rank_[cell - mult_[a]];
      if (open % 2 == 0) {
        out[m++] = upper;
        out[m++] = lower;
      } else {
        out[m++] = lower;
        out[m++] = upper;
      }
      ++open;
    }
    return m;
  }

 private:
  TdaCubicalView v_;
  std::vector<std::uint32_t> rank_;  // bitmap position -> position in the order
  std::vector<std::uint32_t> mult_;  // bitmap stride of each axis
};

}  // namespace

/// Persistence of a cubical complex of any dimension, T-construction (one
/// value per top-dimensional cell; dimensions[0] is the fastest-varying axis
/// of filtration_values, so a row-major image is {width, height}): the cells
/// of the Rust core, reduced over Z/coeff_field by src/geom/twist_persistence.hpp.
/// cubicalPersistenceFlat uses it for grids that are neither 2D nor 3D.
std::vector<PersistencePair> cubicalPersistenceAnyDimension(
    const std::vector<unsigned>& dimensions,
    const std::vector<double>& filtration_values,
    int coeff_field) {

  if (dimensions.empty()) {
    throw std::invalid_argument("Dimensions vector cannot be empty");
  }
  if (filtration_values.empty()) {
    throw std::invalid_argument("Filtration values cannot be empty");
  }

  std::size_t expected_size = 1;
  for (auto dim : dimensions) {
    if (dim == 0) {
      throw std::invalid_argument("Each dimension must be positive");
    }
    expected_size *= dim;
  }

  if (filtration_values.size() != expected_size) {
    throw std::invalid_argument(
        "Filtration values size (" + std::to_string(filtration_values.size()) +
        ") does not match dimensions (expected " + std::to_string(expected_size) + ")");
  }
  if (dimensions.size() > 16) {
    throw std::invalid_argument("A cubical grid can have at most 16 axes, got " +
                                std::to_string(dimensions.size()));
  }
  tdageom::validate_coefficient_field(coeff_field);

  const std::vector<std::uint32_t> shape(dimensions.begin(), dimensions.end());
  const rustcore::Cubical cubical(
      tda_cubical_cells(shape.data(), shape.size(), filtration_values.data(), filtration_values.size()));
  const CubicalCellsView view(cubical.view(), dimensions);
  const std::vector<tdageom::DiagramPair> pairs = tdageom::persistence_diagram_auto(view, coeff_field);
  std::vector<PersistencePair> result;
  result.reserve(pairs.size());
  for (const auto& pair : pairs) result.emplace_back(pair.dimension, pair.birth, pair.death);
  return result;
}

//=============================================================================
// PERSISTENT HOMOLOGY
//=============================================================================

namespace {

/// Hash of a vertex list (the closure below keys faces by them).
struct VertexListHash {
  std::size_t operator()(const std::vector<int>& ids) const {
    std::uint64_t h = 0x9e3779b97f4a7c15ull ^ ids.size();
    for (const int v : ids) {
      h ^= static_cast<std::uint32_t>(v);
      h *= 0xbf58476d1ce4e5b9ull;
      h ^= h >> 31;
    }
    return static_cast<std::size_t>(h);
  }
};

/// The complex a list of simplices spans when each listed simplex brings all
/// its faces: a face is valued at the smallest value among the listed
/// simplices that contain it (its own listing included; on equal values the
/// first listing's bits), a vertex listed twice in a simplex counts once,
/// and an empty simplex is ignored. Monotone and closed by construction, so
/// the Rust core accepts it as it is. This is how the raw export
/// getPersistentPairs (an internal test hook) has always read its input
/// (GUDHI's insert_simplex_and_subfaces did the same).
rustcore::SimplexList closeSimplexList(const std::vector<SimplexData>& simplices) {
  rustcore::SimplexList out;
  std::unordered_map<std::vector<int>, std::size_t, VertexListHash> index;
  std::vector<int> ids, face;
  for (std::size_t i = 0; i < simplices.size(); ++i) {
    const double value = simplices[i].filtration;
    ids = simplices[i].vertices;
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    if (ids.empty()) continue;
    if (std::isnan(value)) {
      throw std::invalid_argument("the value of simplex " + std::to_string(i) + " is NaN");
    }
    if (ids.size() > 24) {
      throw std::invalid_argument("simplex " + std::to_string(i) + " has " + std::to_string(ids.size()) +
                                  " vertices; its 2^" + std::to_string(ids.size()) +
                                  " - 1 faces are too many to list");
    }
    const std::uint32_t count = 1u << ids.size();
    for (std::uint32_t mask = 1; mask < count; ++mask) {
      face.clear();
      for (std::size_t j = 0; j < ids.size(); ++j) {
        if (mask & (1u << j)) face.push_back(ids[j]);
      }
      const auto [it, inserted] = index.try_emplace(face, out.size());
      if (inserted) {
        out.add(face.begin(), face.end(), value);
      } else if (value < out.values[it->second]) {
        out.values[it->second] = value;
      }
    }
  }
  return out;
}

/// The closed complex of a simplex list (closeSimplexList), in the documented
/// order with its vertex lists and facets, and its diagram over Z/coeff_field
/// with the cells of each pair.
struct ListDiagram {
  std::optional<rustcore::Complex> complex;
  std::vector<tdageom::DiagramPair> pairs;
  int top = -1;
};

ListDiagram diagramOfSimplexList(const std::vector<SimplexData>& simplices, int coeff_field) {
  ListDiagram out;
  const rustcore::SimplexList list = closeSimplexList(simplices);
  tdageom::validate_coefficient_field(coeff_field);
  if (list.size() == 0) return out;
  out.complex.emplace(tda_complex_from_flat(list.vertices.data(), list.vertices.size(), list.offsets.data(),
                                            list.offsets.size(), list.values.data(), list.values.size(), 0));
  out.complex->prepare(true, true);
  const TdaComplexView v = out.complex->view();
  for (std::size_t k = 0; k < v.len; ++k) out.top = std::max(out.top, static_cast<int>(v.dims[k]));
  out.pairs = tdageom::persistence_diagram_auto(rustcore::ComplexPrefix{v, static_cast<std::uint32_t>(v.len)},
                                                coeff_field);
  return out;
}

}  // namespace

/// Structure to hold simplex pair information (birth and death simplices)
struct SimplexPair {
  int dimension;
  std::vector<int> birth_simplex;  // Simplex that creates the feature
  std::vector<int> death_simplex;  // Simplex that destroys the feature (empty if essential)
  double birth_time;
  double death_time;

  SimplexPair() noexcept : dimension(0), birth_time(0.0), death_time(0.0) {}
  SimplexPair(int dim, std::vector<int>&& birth, std::vector<int>&& death, double b, double d) noexcept
      : dimension(dim), birth_simplex(std::move(birth)), death_simplex(std::move(death)),
        birth_time(b), death_time(d) {}

  SimplexPair(const SimplexPair&) = default;
  SimplexPair(SimplexPair&&) noexcept = default;
  SimplexPair& operator=(const SimplexPair&) = default;
  SimplexPair& operator=(SimplexPair&&) noexcept = default;
  ~SimplexPair() = default;
};

/// The persistence pairs of the complex a simplex list spans (each listed
/// simplex brings its faces; see closeSimplexList) with the simplices that
/// create and destroy each class: the pairing of the documented index
/// filtration (src/geom/twist_persistence.hpp; dimension 0 by the elder
/// rule), pairs of length zero left out. Vertex lists ascending; an
/// essential class has an empty death simplex and death +infinity. Grouped
/// by dimension; within a dimension the finite pairs by death simplex, then
/// the essential classes by birth simplex.
std::vector<SimplexPair> getPersistentPairs(
    const std::vector<SimplexData>& simplices,
    int coeff_field = 2) {

  if (simplices.empty()) {
    return std::vector<SimplexPair>();
  }
  const ListDiagram d = diagramOfSimplexList(simplices, coeff_field);
  std::vector<SimplexPair> result;
  if (!d.complex) return result;
  const TdaComplexView v = d.complex->view();
  const auto vertices_of = [&v](std::uint32_t k) {
    std::vector<int> ids(v.vertices + v.offsets[k], v.vertices + v.offsets[std::size_t(k) + 1]);
    std::sort(ids.begin(), ids.end());
    return ids;
  };
  result.reserve(d.pairs.size());
  for (const auto& pair : d.pairs) {
    std::vector<int> death_simplex;
    if (pair.death_simplex != tdageom::kNoSimplex) death_simplex = vertices_of(pair.death_simplex);
    result.emplace_back(pair.dimension, vertices_of(pair.birth_simplex), std::move(death_simplex), pair.birth,
                        pair.death);
  }
  return result;
}


//=============================================================================
// VOLUME-OPTIMAL CYCLES (experimental, merge-tree / Alexander duality)
// Clean-room from Obayashi 2018 (arXiv:1712.05103 §5). No HomCloud code.
//=============================================================================

// The complex crosses as three typed arrays (the flat simplices layout:
// vertices Int32Array, offsets Uint32Array, filtrations Float64Array) and the
// results come back as one object of typed arrays, all results in one batch:
//   dimension, ambientDim, count
//   births, deaths      Float64Array (count)
//   found               Uint8Array (count)
//   volumeOffsets       Uint32Array (count + 1, in simplices), volumeVertices
//                       Int32Array (ambientDim + 1 per simplex)
//   boundaryOffsets     Uint32Array (count + 1, in simplices), boundaryVertices
//                       Int32Array (ambientDim per simplex)
//   cycleVertexOffsets  Uint32Array (count + 1), cycleVertices Int32Array

namespace {

template <typename T>
emscripten::val vocTypedArray(const std::vector<T>& v) {
  return emscripten::val(emscripten::typed_memory_view(v.size(), v.data())).call<emscripten::val>("slice");
}

/// Copies of the three input arrays, checked like persistenceFlat's.
struct VocInput {
  std::vector<int> vertices;
  std::vector<std::uint32_t> offsets;
  std::vector<double> filtrations;

  VocInput(const emscripten::val& vertices_in, const emscripten::val& offsets_in,
           const emscripten::val& filtrations_in)
      : vertices(emscripten::convertJSArrayToNumberVector<int>(vertices_in)),
        offsets(emscripten::convertJSArrayToNumberVector<std::uint32_t>(offsets_in)),
        filtrations(emscripten::convertJSArrayToNumberVector<double>(filtrations_in)) {
    if (offsets.size() != filtrations.size() + 1 || offsets.front() != 0 ||
        offsets.back() != vertices.size()) {
      throw std::invalid_argument(
          "flat simplices: offsets must have length n + 1, start at 0 and end at "
          "vertices.length");
    }
    for (std::size_t i = 0; i < filtrations.size(); ++i) {
      if (offsets[i + 1] < offsets[i]) {
        throw std::invalid_argument("flat simplices: offsets must be non-decreasing");
      }
    }
  }

  tdageom::FlatComplexView view() const {
    return {vertices.data(), offsets.data(), filtrations.data(), filtrations.size()};
  }
};

emscripten::val vocBatchToVal(const tdageom::VolumeOptimalCycleBatch& batch) {
  emscripten::val out = emscripten::val::object();
  out.set("dimension", batch.dimension);
  out.set("ambientDim", batch.ambient_dim);
  out.set("count", static_cast<double>(batch.size()));
  out.set("births", vocTypedArray(batch.birth));
  out.set("deaths", vocTypedArray(batch.death));
  out.set("found", vocTypedArray(batch.found));
  out.set("volumeOffsets", vocTypedArray(batch.volume_offsets));
  out.set("volumeVertices", vocTypedArray(batch.volume_vertices));
  out.set("boundaryOffsets", vocTypedArray(batch.boundary_offsets));
  out.set("boundaryVertices", vocTypedArray(batch.boundary_vertices));
  out.set("cycleVertexOffsets", vocTypedArray(batch.cycle_vertex_offsets));
  out.set("cycleVertices", vocTypedArray(batch.cycle_vertices));
  return out;
}

}  // namespace

/// Experimental: volume-optimal cycle for one finite (ambient_dim-1) pair via
/// the merge-tree algorithm (Obayashi 2018 §5). Only meaningful for
/// triangulations of convex domains in R^n (e.g. alpha complexes). General-q
/// L1 LP and stable volumes are not implemented in this MVP. One result: the
/// match, or the target echoed with found = 0.
emscripten::val volumeOptimalCycleFlat(const emscripten::val& vertices,
                                       const emscripten::val& offsets,
                                       const emscripten::val& filtrations,
                                       int ambient_dim, double birth, double death) {
  const VocInput input(vertices, offsets, filtrations);
  if (input.filtrations.empty()) {
    throw std::invalid_argument("computeVolumeOptimalCycle: empty complex");
  }
  return vocBatchToVal(tdageom::volume_optimal_cycle_merge_tree_flat(
      input.view(), ambient_dim, birth, death));
}

/// Experimental: all finite (ambient_dim-1) volume-optimal cycles from the
/// merge-tree (Obayashi 2018 Algorithm 3 / Theorem 9).
emscripten::val volumeOptimalCyclesFlat(const emscripten::val& vertices,
                                        const emscripten::val& offsets,
                                        const emscripten::val& filtrations,
                                        int ambient_dim) {
  const VocInput input(vertices, offsets, filtrations);
  return vocBatchToVal(tdageom::volume_optimal_cycles_merge_tree_flat(input.view(), ambient_dim));
}

//=============================================================================
// DIAGRAM DISTANCES (rust/ot-diagram: ot-wasm's code, copied verbatim)
//=============================================================================
// One homology dimension's diagram per argument, as flat [birth, death, ...]
// arrays; the result is [distance, i0, j0, i1, j1, ...] with -1 for the
// diagonal, ot-wasm's packing. Arguments out of range are refused by the
// copied code with ot-wasm's messages (rust/tda-core-c, diagram_failure).

/// Exact bottleneck distance (L-infinity ground metric) with an optimal
/// matching. Essential points match only their own kind, by sorted finite
/// coordinate; different counts give +infinity and no matching.
emscripten::val diagramBottleneckFlat(const emscripten::val& d, const emscripten::val& e) {
  const std::vector<double> a = rustcore::doubles(d);
  const std::vector<double> b = rustcore::doubles(e);
  return rustcore::Result(tda_bottleneck(a.data(), a.size(), b.data(), b.size())).toFloat64Array();
}

/// Exact Wasserstein distance W_order with ground metric L_internal_p and an
/// optimal matching, by the network simplex on the diagonal-augmented
/// transport problem.
emscripten::val diagramWassersteinFlat(const emscripten::val& d, const emscripten::val& e,
                                       double order, double internal_p) {
  const std::vector<double> a = rustcore::doubles(d);
  const std::vector<double> b = rustcore::doubles(e);
  return rustcore::Result(tda_wasserstein(a.data(), a.size(), b.data(), b.size(), order, internal_p))
      .toFloat64Array();
}

//=============================================================================
// PERSISTENCE REPRESENTATIONS
//=============================================================================

/// Landscape values from typed arrays: `tent_pairs` is [birth, death] * n with
/// every pair finite and birth < death (the wrapper filters and validates),
/// `points` the evaluation points (finite, any order). Returns a Float64Array
/// of the level-th landscape at every point, in the points' order.
emscripten::val persistenceLandscapeFlat(const emscripten::val& tent_pairs, int level, const emscripten::val& points) {
  const std::vector<double> bd = emscripten::convertJSArrayToNumberVector<double>(tent_pairs);
  const std::vector<double> xs = emscripten::convertJSArrayToNumberVector<double>(points);
  if (level < 1 || bd.size() % 2 != 0) {
    throw std::invalid_argument("persistenceLandscapeFlat: level must be >= 1 and pairs [birth, death] * n");
  }
  const std::vector<double> out =
      tdageom::persistence_landscape(bd.data(), bd.size() / 2, static_cast<std::size_t>(level), xs.data(), xs.size());
  return emscripten::val(emscripten::typed_memory_view(out.size(), out.data())).call<emscripten::val>("slice");
}

/// The persistence image (Adams et al., JMLR 18, 2017) of one dimension's
/// pairs `bd` ([birth, death] * n): every finite pair with death > birth adds
/// (death - birth)^weight_power times a Gaussian of standard deviation sigma
/// centred at (birth, death - birth), evaluated at the pixel centres of a
/// rows x cols grid over [birth_min, birth_max] x [pers_min, pers_max].
/// Row-major, row r at persistence pers_min + (r + 1/2) (pers_max -
/// pers_min) / rows (row 0 the lowest), column c at birth birth_min + (c +
/// 1/2) (birth_max - birth_min) / cols. The wrapper validates every argument.
emscripten::val persistenceImageFlat(const emscripten::val& pairs, int rows, int cols,
                                     double birth_min, double birth_max, double pers_min,
                                     double pers_max, double sigma, double weight_power) {
  const std::vector<double> bd = emscripten::convertJSArrayToNumberVector<double>(pairs);
  if (rows <= 0 || cols <= 0 || bd.size() % 2 != 0) {
    throw std::invalid_argument("persistenceImageFlat: rows, cols must be positive and pairs [birth, death] * n");
  }
  const double dx = (birth_max - birth_min) / cols;
  const double dy = (pers_max - pers_min) / rows;
  std::vector<double> image(std::size_t(rows) * std::size_t(cols), 0.0);
  const double gaussian_factor = 1.0 / (2.0 * sigma * sigma);
  for (std::size_t k = 0; k + 1 < bd.size(); k += 2) {
    const double birth = bd[k];
    const double death = bd[k + 1];
    if (std::isinf(death)) continue;
    const double persistence = death - birth;
    if (persistence <= 0.0) continue;
    const double weight = std::pow(persistence, weight_power);
    for (int iy = 0; iy < rows; ++iy) {
      const double pixel_y = pers_min + (iy + 0.5) * dy;
      for (int ix = 0; ix < cols; ++ix) {
        const double pixel_x = birth_min + (ix + 0.5) * dx;
        const double dist_x = pixel_x - birth;
        const double dist_y = pixel_y - persistence;
        image[std::size_t(iy) * std::size_t(cols) + std::size_t(ix)] +=
            weight * std::exp(-(dist_x * dist_x + dist_y * dist_y) * gaussian_factor);
      }
    }
  }
  return emscripten::val(emscripten::typed_memory_view(image.size(), image.data())).call<emscripten::val>("slice");
}

//=============================================================================
// ZIGZAG PERSISTENCE
//=============================================================================

/// Zigzag operation types
enum class ZigzagOpType {
  INSERT = 0,
  REMOVE = 1
};

/// Zigzag operation descriptor
struct ZigzagOperation {
  int op_type;           // 0 = insert, 1 = remove
  int cell_id;           // Unique cell identifier
  std::vector<int> boundary;  // Boundary cell IDs (empty for vertices)
  int dimension;         // Cell dimension
  double filtration;     // Filtration value (for filtered zigzag)

  ZigzagOperation() noexcept : op_type(0), cell_id(0), dimension(0), filtration(0.0) {}
  ZigzagOperation(int type, int id, std::vector<int>&& bnd, int dim, double filt) noexcept
      : op_type(type), cell_id(id), boundary(std::move(bnd)), dimension(dim), filtration(filt) {}

  ZigzagOperation(const ZigzagOperation&) = default;
  ZigzagOperation(ZigzagOperation&&) noexcept = default;
  ZigzagOperation& operator=(const ZigzagOperation&) = default;
  ZigzagOperation& operator=(ZigzagOperation&&) noexcept = default;
  ~ZigzagOperation() = default;
};

//-----------------------------------------------------------------------------
// One zigzag engine: the FastZigzag conversion (src/geom/zigzag_fast.hpp)
//-----------------------------------------------------------------------------

namespace {

/// The filtration values of a filtered zigzag must be monotonenamespace {

/// The filtration values of a filtered zigzag must be monotone (all
/// non-decreasing or all non-increasing) and not NaN: a bar's endpoints are
/// the values of the operations that create and destroy it, which mean
/// nothing on a sequence that goes both ways.
void checkMonotoneFiltration(const std::vector<ZigzagOperation>& operations) {
  int direction = 0;  // +1 non-decreasing, -1 non-increasing, 0 not known yet
  for (std::size_t i = 0; i < operations.size(); ++i) {
    const double f = operations[i].filtration;
    if (std::isnan(f)) {
      throw std::invalid_argument("zigzag: operation " + std::to_string(i) + " has a NaN filtration value");
    }
    if (i == 0) continue;
    const double before = operations[i - 1].filtration;
    const int step = f > before ? 1 : f < before ? -1 : 0;
    if (step != 0 && direction != 0 && step != direction) {
      throw std::invalid_argument(
          "zigzag: filtration values must be monotone (all non-decreasing or all non-increasing); "
          "operation " + std::to_string(i) + " goes from " + std::to_string(before) + " to " +
          std::to_string(f) + " after the values went the other way");
    }
    if (step != 0) direction = step;
  }
}

}  // namespace

namespace {

/// Flat operation records [op_type, cell_id, dimension, filtration,namespace {

/// Flat operation records [op_type, cell_id, dimension, filtration,
/// boundary_size, boundary...] (a JS array or a Float64Array) as operations.
/// A record cut short, or a non-integer where an integer belongs, is refused.
std::vector<ZigzagOperation> zigzagOperationsOf(const emscripten::val& data_in) {
  const std::vector<double> data = emscripten::convertJSArrayToNumberVector<double>(data_in);
  std::vector<ZigzagOperation> operations;
  const auto integer = [](double x, std::size_t record, const char* what) {
    if (!(x == std::floor(x)) || x < double(std::numeric_limits<int>::min()) ||
        x > double(std::numeric_limits<int>::max())) {
      throw std::invalid_argument("zigzag: record " + std::to_string(record) + ": " + what +
                                  " must be a 32-bit integer, got " + std::to_string(x));
    }
    return static_cast<int>(x);
  };
  std::size_t i = 0;
  while (i < data.size()) {
    const std::size_t record = operations.size();
    if (i + 5 > data.size()) {
      throw std::invalid_argument("zigzag: record " + std::to_string(record) + " is cut short (" +
                                  std::to_string(data.size() - i) +
                                  " numbers left; a record has op_type, cell_id, dimension, filtration, "
                                  "boundary_size and the boundary)");
    }
    const int op_type = integer(data[i], record, "op_type");
    const int cell_id = integer(data[i + 1], record, "cell_id");
    const int dimension = integer(data[i + 2], record, "dimension");
    const double filtration = data[i + 3];
    const int boundary_size = integer(data[i + 4], record, "boundary_size");
    i += 5;
    if (op_type != 0 && op_type != 1) {
      throw std::invalid_argument("zigzag: record " + std::to_string(record) + ": op_type must be 0 (insert) or 1 (remove), got " +
                                  std::to_string(op_type));
    }
    if (boundary_size < 0 || static_cast<std::size_t>(boundary_size) > data.size() - i) {
      throw std::invalid_argument("zigzag: record " + std::to_string(record) + " is cut short (boundary_size " +
                                  std::to_string(boundary_size) + ", " + std::to_string(data.size() - i) +
                                  " numbers left)");
    }
    std::vector<int> boundary;
    boundary.reserve(static_cast<std::size_t>(boundary_size));
    for (int j = 0; j < boundary_size; ++j) boundary.push_back(integer(data[i++], record, "a boundary id"));
    operations.emplace_back(op_type, cell_id, std::move(boundary), op_type == 0 ? dimension : 0, filtration);
  }
  return operations;
}

/// A copy of `values` as a JS Float64Array.
emscripten::val float64ArrayOf(const std::vector<double>& values) {
  return emscripten::val(emscripten::typed_memory_view(values.size(), values.data()))
      .call<emscripten::val>("slice");
}

}  // namespace

/// Zigzag persistence of a sequence of insertions and removals given as flat
/// records (see zigzagOperationsOf), by the FastZigzag conversion of Dey and
/// Hou ("Fast Computation of Zigzag Persistence", ESA 2022,
/// arXiv:2204.11080): the zigzag becomes one ordinary filtration of the cone
/// over a non-repetitive copy of it, whose pairs (by the cohomology reduction
/// of src/geom/twist_persistence.hpp) are read back as zigzag intervals. Over
/// Z/2. Input that is not a zigzag of cell complexes is refused
/// (zigzag_fast.hpp names the operation).
///
/// Returns { indices: Float64Array [dimension, birth_index, death_index] * m }
/// (birth_index the operation after which the class exists, death_index the
/// operation after which it no longer does, -1 for a class alive after the
/// last operation) and, with `with_values`, values: Float64Array
/// [dimension, birth, death] * m' on the operations' filtration values: each
/// endpoint the value of the operation, copied through (never arithmetic on
/// it), +infinity for a class alive after the last operation, the two
/// swapped on non-increasing values so that birth <= death, and a bar of
/// length zero (between two operations of one value) left out. The values
/// must be monotone and not NaN (checkMonotoneFiltration).
emscripten::val zigzagPersistenceFlat(const emscripten::val& operations_data, bool with_values) {
  const std::vector<ZigzagOperation> operations = zigzagOperationsOf(operations_data);
  if (with_values) checkMonotoneFiltration(operations);
  const auto bars = tda_zigzag_fast::compute(operations);
  std::vector<double> indices;
  indices.reserve(3 * bars.size());
  for (const auto& b : bars) {
    indices.push_back(b.dimension);
    indices.push_back(b.birth_index);
    indices.push_back(b.death_index);
  }
  emscripten::val out = emscripten::val::object();
  out.set("indices", float64ArrayOf(indices));
  if (with_values) {
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> values;
    values.reserve(3 * bars.size());
    for (const auto& b : bars) {
      double birth = operations[static_cast<std::size_t>(b.birth_index)].filtration;
      double death = b.death_index < 0 ? inf : operations[static_cast<std::size_t>(b.death_index)].filtration;
      if (birth > death) std::swap(birth, death);
      if (!(death - birth > 0.0)) continue;
      values.push_back(b.dimension);
      values.push_back(birth);
      values.push_back(death);
    }
    out.set("values", float64ArrayOf(values));
  }
  return out;
}


//=============================================================================
// RIPS PERSISTENCE WITH REPRESENTATIVES (Rust core)
//=============================================================================
// The pairs of ripsPersistenceFlat (computed on the uncollapsed filtration,
// the same multiset) plus a representative per pair of the dimensions whose
// bit is set in `dims_mask`: kind 0 = cycles (homology, finite pairs),
// kind 1 = cocycles (cohomology, every pair). See rust/tda-core/src/rips/reps.rs
// for what they are; RepsResult::toVal for the layout.

emscripten::val ripsRepresentativesFlat(const emscripten::val& points, int dimension, int max_dim,
                                        double threshold, int modulus, int kind, int dims_mask) {
  const std::vector<double> p = rustcore::doubles(points);
  return rustcore::RepsResult(
             tda_rips_reps_points(p.data(), p.size(), rustcore::u32(dimension, "dimension"),
                                  rustcore::u32(max_dim, "maxDim"), threshold,
                                  rustcore::u32(modulus, "modulus"), rustcore::u32(kind, "kind"),
                                  rustcore::u32(dims_mask, "dims")))
      .toVal();
}

emscripten::val ripsRepresentativesFromDistanceMatrixFlat(const emscripten::val& matrix,
                                                          int num_points, int max_dim,
                                                          double threshold, int modulus, int kind,
                                                          int dims_mask) {
  const std::vector<double> m = rustcore::doubles(matrix);
  return rustcore::RepsResult(
             tda_rips_reps_matrix(m.data(), m.size(), rustcore::u32(num_points, "numPoints"),
                                  rustcore::u32(max_dim, "maxDim"), threshold,
                                  rustcore::u32(modulus, "modulus"), rustcore::u32(kind, "kind"),
                                  rustcore::u32(dims_mask, "dims")))
      .toVal();
}

//=============================================================================
// FLAT TYPED-ARRAY ABI
//=============================================================================
// Inputs: one JS array or Float64Array per argument, copied once into a
// std::vector by emscripten::convertJSArrayToNumberVector (a single bulk
// TypedArray.prototype.set; measured as fast as malloc + HEAPF64.set, with no
// manual free).
// Outputs: one plain JS object per call whose arrays are produced by
// typed_memory_view(...).slice(), i.e. one bulk copy out of the wasm heap:
//   simplices: { vertices: Int32Array (concatenated, decreasing within a
//                simplex), offsets: Uint32Array (n + 1, CSR),
//                filtrations: Float64Array (n) }
//   pairs:     Float64Array [dimension, birth, death] * m
//   cells:     { cells: Uint32Array, dimensions: Uint8Array,
//                filtrations: Float64Array } (cubical)
// Every simplicial complex is held without a simplex tree: the Rips, Rips-type
// ellipsoid, wing and box complexes by the Rust core's flag builder, the
// k-fold, full Čech, ellipsoidal Čech and witness complexes and the explicit
// ones by its explicit path (rust/tda-core/src/complex), weighted alpha and
// Delaunay–Čech by their bulk builders; all in the documented order (value,
// then dimension, then lexicographic on the decreasing vertex lists).
// Fused (*Pipeline): build + persistence in one call on the builder's own
// complex; the complex leaves wasm only when with_simplices is true.

namespace flatabi {

using emscripten::val;

template <typename T>
val copyOut(const std::vector<T>& v) {
  return val(emscripten::typed_memory_view(v.size(), v.data())).call<val>("slice");
}

std::vector<double> doublesIn(const val& array) {
  return emscripten::convertJSArrayToNumberVector<double>(array);
}

val pairsOf(const std::vector<PersistencePair>& pairs) {
  std::vector<double> flat;
  flat.reserve(pairs.size() * 3);
  for (const auto& pair : pairs) {
    flat.push_back(static_cast<double>(pair.dimension));
    flat.push_back(pair.birth);
    flat.push_back(pair.death);
  }
  return copyOut(flat);
}

/// A bulk complex (weighted alpha, Delaunay–Čech) in the documented order,
/// same layout as simplicesOf.
val simplicesOf(const BulkComplex& built) {
  const std::size_t n = built.size();
  std::vector<std::int32_t> vertices;
  std::vector<std::uint32_t> offsets;
  std::vector<double> filtrations;
  offsets.reserve(n + 1);
  filtrations.reserve(n);
  std::size_t total_vertices = 0;
  for (std::size_t r = 0; r < n; ++r) total_vertices += std::size_t(built.dimension(r)) + 1;
  vertices.reserve(total_vertices);
  offsets.push_back(0);
  for (std::size_t r = 0; r < n; ++r) {
    filtrations.push_back(built.vertices(r, std::back_inserter(vertices)));
    offsets.push_back(static_cast<std::uint32_t>(vertices.size()));
  }
  val out = val::object();
  out.set("vertices", copyOut(vertices));
  out.set("offsets", copyOut(offsets));
  out.set("filtrations", copyOut(filtrations));
  return out;
}

/// Persistence of a bulk complex by the direct reducer. No lowering step:
/// both builders' ascending repair sweeps already make every face's value <=
/// every coface's, exactly, so LowerToCofaceMinimum would change nothing
/// (pinned by values_are_exactly_monotone in test/native/test_alpha_fast.cpp
/// and output_is_a_filtration_and_general_position_needs_no_repair in
/// test/native/test_delaunay_cech.cpp).
val pairsOf(const BulkComplex& built, int coeff_field) {
  const tdageom::AlphaOrderedView view(built.filtration, built.order);
  const std::vector<tdageom::DiagramPair> pairs = tdageom::persistence_diagram(view, coeff_field);
  std::vector<double> flat;
  flat.reserve(pairs.size() * 3);
  for (const auto& pair : pairs) {
    flat.push_back(static_cast<double>(pair.dimension));
    flat.push_back(pair.birth);
    flat.push_back(pair.death);
  }
  return copyOut(flat);
}

/// A Rust complex as flat arrays, in the documented order.
val simplicesOf(rustcore::Complex& complex) {
  complex.prepare(true, false);
  const TdaComplexView v = complex.view();
  const std::size_t total = v.len == 0 ? 0 : v.offsets[v.len];
  val out = val::object();
  out.set("vertices", val(emscripten::typed_memory_view(total, v.vertices)).call<val>("slice"));
  out.set("offsets", val(emscripten::typed_memory_view(v.len + 1, v.offsets)).call<val>("slice"));
  out.set("filtrations", val(emscripten::typed_memory_view(v.len, v.values)).call<val>("slice"));
  return out;
}

/// Persistence of the first `count` simplices of a Rust complex (all of
/// them by default; a prefix in the documented order is a subcomplex), by
/// the reducers of src/geom/twist_persistence.hpp.
std::vector<tdageom::DiagramPair> diagramOf(rustcore::Complex& complex, int coeff_field,
                                            std::size_t count = std::numeric_limits<std::size_t>::max()) {
  complex.prepare(false, true);
  const TdaComplexView v = complex.view();
  const rustcore::ComplexPrefix prefix{v, static_cast<std::uint32_t>(std::min(count, v.len))};
  return tdageom::persistence_diagram_auto(prefix, coeff_field);
}

val pairsOf(rustcore::Complex& complex, int coeff_field) {
  const std::vector<tdageom::DiagramPair> pairs = diagramOf(complex, coeff_field);
  std::vector<double> flat;
  flat.reserve(pairs.size() * 3);
  for (const auto& pair : pairs) {
    flat.push_back(static_cast<double>(pair.dimension));
    flat.push_back(pair.birth);
    flat.push_back(pair.death);
  }
  return copyOut(flat);
}

/// Persistence of a builder's complex, after lowering every face valued above
/// one of its cofaces to the smallest such value (rustcore::Complex::lowered;
/// only the full Čech complex's rounding can produce such a face, where the
/// input's ties are not exact in double precision). The persistence of the
/// lowered complex is that of the smallest filtration keeping each simplex no
/// later than its cofaces, which is how the two-call path read such a list
/// before 2026-10-05 (insert_simplex_and_subfaces lowered the face). Flag and
/// validated explicit complexes have no such face and are reduced as they are.
val pairsOfBuilder(rustcore::Complex& complex, int coeff_field) {
  std::optional<rustcore::Complex> low = complex.lowered();
  return pairsOf(low ? *low : complex, coeff_field);
}

// ---- per-builder extras ---------------------------------------------------

rustcore::Complex& complexOf(rustcore::Complex& complex) { return complex; }
rustcore::Complex& complexOf(KFoldBuilt& built) { return built.complex; }
rustcore::Complex& complexOf(BoxBuilt& built) { return built.complex; }

void addExtras(val&, const rustcore::Complex&, bool) {}

void addExtras(val& out, const KFoldBuilt& built, bool) {
  const auto& subsets = built.info.mosaic_vertices;
  // Fixed width when every subset has the same size (always k in practice),
  // CSR offsets otherwise.
  const std::size_t width = subsets.empty() ? 0 : subsets.front().size();
  bool uniform = true;
  std::size_t total = 0;
  for (const auto& subset : subsets) {
    uniform = uniform && subset.size() == width;
    total += subset.size();
  }
  std::vector<std::int32_t> flat;
  flat.reserve(total);
  std::vector<std::uint32_t> offsets;
  if (!uniform) offsets.reserve(subsets.size() + 1);
  if (!uniform) offsets.push_back(0);
  for (const auto& subset : subsets) {
    flat.insert(flat.end(), subset.begin(), subset.end());
    if (!uniform) offsets.push_back(static_cast<std::uint32_t>(flat.size()));
  }
  out.set("mosaicVertices", copyOut(flat));
  out.set("mosaicWidth", uniform ? static_cast<int>(width) : 0);
  if (!uniform) out.set("mosaicOffsets", copyOut(offsets));
  out.set("mosaicCount", static_cast<double>(subsets.size()));
  const auto& d = built.info.diagnostics;
  out.set("numMosaicCells", static_cast<double>(d.num_mosaic_cells));
  out.set("numOctahedra", static_cast<double>(d.num_octahedra));
  out.set("numTopRhomboids", static_cast<double>(d.num_top_rhomboids));
  out.set("numClampedCells", static_cast<double>(d.clamped_cells));
  out.set("numExactSignFallbacks", static_cast<double>(d.exact_sign_fallbacks));
  out.set("numIntervalAnomalies", static_cast<double>(d.interval_anomalies));
  out.set("usedExactFallback", d.used_exact_fallback);
  out.set("squaredRadiusBound", d.squared_radius_bound);
}

void addExtras(val& out, const BoxBuilt& built, bool include_box_extents) {
  const auto& f = built.info;
  if (include_box_extents) out.set("boxExtents", copyOut(f.box_extents));
  out.set("dimension", f.dimension);
  out.set("numBoxes", f.num_boxes);
  out.set("numSteps", f.num_steps);
  out.set("stepSize", f.step_size);
  out.set("alpha", f.alpha);
  out.set("maxBirthStep", f.max_birth_step);
  out.set("numEdges", static_cast<double>(f.num_edges));
  out.set("numExpansions", static_cast<double>(f.num_expansions));
  out.set("numDescentSteps", static_cast<double>(f.num_descent_steps));
  out.set("numIterationCapHits", static_cast<double>(f.num_iteration_cap_hits));
}

// ---- the two result shapes ------------------------------------------------

template <typename Built>
val flatResult(Built built, bool extra_flag = false) {
  val out = simplicesOf(complexOf(built));
  addExtras(out, built, extra_flag);
  return out;
}

template <typename Built>
val pipelineResult(Built built, int coeff_field, bool with_simplices,
                   bool extra_flag = false) {
  val out = val::object();
  addExtras(out, built, extra_flag);
  rustcore::Complex& complex = complexOf(built);
  if (with_simplices) out.set("simplices", simplicesOf(complex));
  if (complex.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", pairsOfBuilder(complex, coeff_field));
  return out;
}

/// The fused result of a bulk complex: same shape as pipelineResult.
val bulkPipelineResult(const BulkComplex& built, int coeff_field, bool with_simplices) {
  val out = val::object();
  if (with_simplices) out.set("simplices", simplicesOf(built));
  if (built.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", pairsOf(built, coeff_field));
  return out;
}

}  // namespace flatabi

// ---- builders: flat / pipeline ---------------------------------------------
// The two forms of a builder share its build* function, so they validate the
// same way and hold the same complex; only the result shape differs.

namespace {

rustcore::Complex ripsFromPoints(const emscripten::val& points, int dimension,
                                 double max_edge_length, int max_simplex_dimension) {
  const std::vector<double> p = flatabi::doublesIn(points);
  return rustcore::Complex(tda_complex_flag_points(
      p.data(), p.size(), rustcore::u32(dimension, "dimension"), max_edge_length,
      rustcore::u32(max_simplex_dimension, "maxSimplexDimension")));
}

rustcore::Complex ripsFromMatrix(const emscripten::val& matrix, int num_points,
                                 double max_edge_length, int max_simplex_dimension) {
  const std::vector<double> m = flatabi::doublesIn(matrix);
  return rustcore::Complex(tda_complex_flag_matrix(
      m.data(), m.size(), rustcore::u32(num_points, "numPoints"), max_edge_length,
      rustcore::u32(max_simplex_dimension, "maxSimplexDimension")));
}

}  // namespace

/// The Vietoris-Rips complex of a point cloud (rust/tda-core/src/complex/flag.rs),
/// in the documented order.
emscripten::val ripsComplexFlat(const emscripten::val& points, int dimension,
                                double max_edge_length, int max_simplex_dimension) {
  rustcore::Complex complex = ripsFromPoints(points, dimension, max_edge_length, max_simplex_dimension);
  return flatabi::simplicesOf(complex);
}
/// The Vietoris-Rips complex of a dense distance matrix (strict lower triangle).
emscripten::val ripsComplexFromMatrixFlat(const emscripten::val& matrix, int num_points,
                                          double max_edge_length, int max_simplex_dimension) {
  rustcore::Complex complex = ripsFromMatrix(matrix, num_points, max_edge_length, max_simplex_dimension);
  return flatabi::simplicesOf(complex);
}
// Weighted alpha: one builder (buildWeightedAlpha3D) for the flat and fused
// forms.
emscripten::val weightedAlphaComplexFlat(const emscripten::val& coords,
                                         double max_squared_radius) {
  return flatabi::simplicesOf(
      buildWeightedAlpha3D(flatabi::doublesIn(coords), max_squared_radius));
}
emscripten::val weightedAlphaPipeline(const emscripten::val& coords,
                                      double max_squared_radius, int coeff_field,
                                      bool with_simplices) {
  return flatabi::bulkPipelineResult(
      buildWeightedAlpha3D(flatabi::doublesIn(coords), max_squared_radius), coeff_field,
      with_simplices);
}
emscripten::val kFoldCoverComplexFlat(const emscripten::val& points, int k,
                                      double max_squared_radius, int max_simplex_dim) {
  return flatabi::flatResult(buildKFold(flatabi::doublesIn(points), k,
                                        max_squared_radius, max_simplex_dim));
}
emscripten::val kFoldCoverPipeline(const emscripten::val& points, int k,
                                   double max_squared_radius, int max_simplex_dim,
                                   int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildKFold(flatabi::doublesIn(points), k, max_squared_radius, max_simplex_dim),
      coeff_field, with_simplices);
}
emscripten::val cechComplexFlat(const emscripten::val& points, int dimension,
                                double max_radius, int max_simplex_dimension) {
  return flatabi::flatResult(buildCech(flatabi::doublesIn(points), dimension,
                                       max_radius, max_simplex_dimension));
}
// The Čech Pipeline: the Delaunay–Čech complex for points in dimension 1 to 3
// (same diagram, a far smaller complex), the full Čech complex above.
emscripten::val cechPipeline(const emscripten::val& points, int dimension,
                             double max_radius, int max_simplex_dimension,
                             int coeff_field, bool with_simplices) {
  std::vector<double> pts = flatabi::doublesIn(points);
  if (dimension >= 1 && dimension <= 3) {
    return flatabi::bulkPipelineResult(
        buildCechAsDelaunayCech(pts, dimension, max_radius, max_simplex_dimension),
        coeff_field, with_simplices);
  }
  return flatabi::pipelineResult(
      buildCech(pts, dimension, max_radius, max_simplex_dimension), coeff_field,
      with_simplices);
}
emscripten::val delaunayCechComplexFlat(const emscripten::val& points, int dimension,
                                        double max_radius, int max_simplex_dimension) {
  return flatabi::simplicesOf(buildDelaunayCech(flatabi::doublesIn(points), dimension,
                                                max_radius, max_simplex_dimension));
}
emscripten::val ellipsoidRipsComplexFlat(const emscripten::val& points, int dimension,
                                         int neighborhood_size, double axes_ratio,
                                         int max_simplex_dimension, double max_filtration) {
  return flatabi::flatResult(buildEllipsoidRips(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}
emscripten::val ellipsoidRipsPipeline(const emscripten::val& points, int dimension,
                                      int neighborhood_size, double axes_ratio,
                                      int max_simplex_dimension, double max_filtration,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildEllipsoidRips(flatabi::doublesIn(points), dimension, neighborhood_size,
                             axes_ratio, max_simplex_dimension, max_filtration),
      coeff_field, with_simplices);
}
emscripten::val ellipsoidCechComplexFlat(const emscripten::val& points, int dimension,
                                         int neighborhood_size, double axes_ratio,
                                         int max_simplex_dimension, double max_filtration) {
  return flatabi::flatResult(buildEllipsoidCech(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}
emscripten::val ellipsoidCechPipeline(const emscripten::val& points, int dimension,
                                      int neighborhood_size, double axes_ratio,
                                      int max_simplex_dimension, double max_filtration,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildEllipsoidCech(flatabi::doublesIn(points), dimension, neighborhood_size,
                             axes_ratio, max_simplex_dimension, max_filtration),
      coeff_field, with_simplices);
}
emscripten::val wingComplexFlat(const emscripten::val& points2d, double q, double theta,
                                const emscripten::val& normals_or_k,
                                int max_simplex_dimension, double max_eps) {
  return flatabi::flatResult(buildWing(flatabi::doublesIn(points2d), q, theta,
                                       flatabi::doublesIn(normals_or_k),
                                       max_simplex_dimension, max_eps));
}
emscripten::val wingPipeline(const emscripten::val& points2d, double q, double theta,
                             const emscripten::val& normals_or_k,
                             int max_simplex_dimension, double max_eps,
                             int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildWing(flatabi::doublesIn(points2d), q, theta,
                flatabi::doublesIn(normals_or_k), max_simplex_dimension, max_eps),
      coeff_field, with_simplices);
}
emscripten::val boxFiltrationFlat(const emscripten::val& points, int dimension,
                                  double step_size, double alpha, int max_steps,
                                  int max_simplex_dim, bool include_box_extents) {
  return flatabi::flatResult(
      buildBox(flatabi::doublesIn(points), dimension, step_size, alpha, max_steps,
               max_simplex_dim),
      include_box_extents);
}
emscripten::val boxFiltrationPipeline(const emscripten::val& points, int dimension,
                                      double step_size, double alpha, int max_steps,
                                      int max_simplex_dim, bool include_box_extents,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildBox(flatabi::doublesIn(points), dimension, step_size, alpha, max_steps,
               max_simplex_dim),
      coeff_field, with_simplices, include_box_extents);
}
// Euclidean witness complex: the typed arrays are its only form.
emscripten::val euclideanWitnessComplexFlat(const emscripten::val& points, int dimension,
                                            int num_landmarks, double max_alpha_square,
                                            int max_simplex_dimension) {
  return flatabi::flatResult(buildWitness(flatabi::doublesIn(points), dimension,
                                          num_landmarks, max_alpha_square,
                                          max_simplex_dimension));
}

// Planar coupled alpha complex: the typed arrays are its only form.
emscripten::val coupledAlphaComplex2DFlat(const emscripten::val& points,
                                          const emscripten::val& colors,
                                          double max_squared_radius,
                                          int max_simplex_dimension) {
  return flatabi::flatResult(buildCoupledAlpha2D(flatabi::doublesIn(points),
                                                 flatabi::doublesIn(colors),
                                                 max_squared_radius, max_simplex_dimension));
}

// ---- persistence on flat input ---------------------------------------------

namespace {

/// A complex the caller holds as flat typed arrays, validated and ordered by
/// the Rust core (closed, monotone, no repeated simplex or vertex; see
/// rust/tda-core/src/complex/explicit.rs).
rustcore::Complex explicitComplex(const emscripten::val& vertices_in,
                                  const emscripten::val& offsets_in,
                                  const emscripten::val& filtrations_in) {
  const auto vertices = emscripten::convertJSArrayToNumberVector<std::int32_t>(vertices_in);
  const auto offsets = emscripten::convertJSArrayToNumberVector<std::uint32_t>(offsets_in);
  const auto filtrations = flatabi::doublesIn(filtrations_in);
  return rustcore::Complex(tda_complex_from_flat(vertices.data(), vertices.size(), offsets.data(),
                                                 offsets.size(), filtrations.data(),
                                                 filtrations.size(), 0));
}

}  // namespace

/// Persistence of a complex held as flat typed arrays: pairs as
/// Float64Array [dimension, birth, death] * m (per dimension, finite pairs
/// by death simplex, then the essential classes; see twist_persistence.hpp).
emscripten::val persistenceFlat(const emscripten::val& vertices_in,
                                const emscripten::val& offsets_in,
                                const emscripten::val& filtrations_in,
                                int coeff_field) {
  tdageom::validate_coefficient_field(coeff_field);
  rustcore::Complex complex = explicitComplex(vertices_in, offsets_in, filtrations_in);
  if (complex.size() == 0) throw std::invalid_argument("Cannot compute persistence from empty complex");
  return flatabi::pairsOf(complex, coeff_field);
}

/// Every cell of the T-construction cubical complex (values on the top
/// cells, dimensions[0] the fastest axis), by the Rust core, in the order
/// (value, dimension, bitmap position).
emscripten::val cubicalComplexFlat(const emscripten::val& dimensions_in,
                                   const emscripten::val& values_in) {
  const auto dims = emscripten::convertJSArrayToNumberVector<std::uint32_t>(dimensions_in);
  const auto values = flatabi::doublesIn(values_in);
  const rustcore::Cubical cubical(tda_cubical_cells(dims.data(), dims.size(), values.data(), values.size()));
  const TdaCubicalView v = cubical.view();
  emscripten::val out = emscripten::val::object();
  out.set("cells", emscripten::val(emscripten::typed_memory_view(v.len, v.cells)).call<emscripten::val>("slice"));
  out.set("dimensions", emscripten::val(emscripten::typed_memory_view(v.len, v.dims)).call<emscripten::val>("slice"));
  out.set("filtrations", emscripten::val(emscripten::typed_memory_view(v.len, v.values)).call<emscripten::val>("slice"));
  return out;
}

/// Sublevel-set persistence of a grid, T-construction (values on the
/// top-dimensional cells; dimensions[0] is the fastest-varying axis). 2D and
/// 3D grids go to the Rust core (union-find with Alexander duality; H1 of
/// volumes over Z/coeff_field), every other number of axes to the reducer of
/// src/geom/twist_persistence.hpp over the Rust core's cells.
emscripten::val cubicalPersistenceFlat(const emscripten::val& dimensions_in,
                                       const emscripten::val& values_in,
                                       int coeff_field) {
  const auto dims = emscripten::convertJSArrayToNumberVector<unsigned>(dimensions_in);
  const auto values = flatabi::doublesIn(values_in);
  if (dims.size() == 2) {
    return rustcore::Result(tda_cubical_2d(values.data(), values.size(), dims[0], dims[1], 0))
        .toFloat64Array();
  }
  if (dims.size() == 3) {
    return rustcore::Result(tda_cubical_3d(values.data(), values.size(), dims[0], dims[1], dims[2],
                                           rustcore::u32(coeff_field, "coeffField")))
        .toFloat64Array();
  }
  return flatabi::pairsOf(cubicalPersistenceAnyDimension(dims, values, coeff_field));
}

/// Sublevel-set persistence of a 2D vertex lower star (V-construction: the
/// width * height values sit on grid vertices, a cell enters at the largest
/// of its vertices), by the Rust core.
emscripten::val cubicalVertexPersistenceFlat(const emscripten::val& values_in,
                                             unsigned width, unsigned height) {
  const auto values = flatabi::doublesIn(values_in);
  return rustcore::Result(tda_cubical_2d(values.data(), values.size(), width, height, 1))
      .toFloat64Array();
}

// ---- Vietoris-Rips persistence (Rust core) ---------------------------------
// Pairs of H_0 .. H_max_dim as one Float64Array [dimension, birth, death] * m,
// in the engine's order. Simplices of diameter <= threshold; +infinity means
// the enclosing radius (no pair is lost). Distances are computed in double in
// GUDHI's order, so the values are GUDHI's, bit for bit. The Rust side
// validates its input again; its errors read "invalid input: ..." or "input
// too large: ...".

emscripten::val ripsPersistenceFlat(const emscripten::val& points, int dimension, int max_dim,
                                    double threshold, int modulus) {
  const std::vector<double> p = rustcore::doubles(points);
  return rustcore::Result(tda_rips_points(p.data(), p.size(), rustcore::u32(dimension, "dimension"),
                                          rustcore::u32(max_dim, "maxDim"), threshold,
                                          rustcore::u32(modulus, "modulus")))
      .toFloat64Array();
}

/// From a dense row-major distance matrix: the strict lower triangle is read
/// (as GUDHI's Rips_complex reads it), +infinity entries are absent edges.
emscripten::val ripsPersistenceFromDistanceMatrixFlat(const emscripten::val& matrix,
                                                      int num_points, int max_dim,
                                                      double threshold, int modulus) {
  const std::vector<double> m = rustcore::doubles(matrix);
  return rustcore::Result(tda_rips_matrix(m.data(), m.size(), rustcore::u32(num_points, "numPoints"),
                                          rustcore::u32(max_dim, "maxDim"), threshold,
                                          rustcore::u32(modulus, "modulus")))
      .toFloat64Array();
}

// ---- version ----------------------------------------------------------------

#ifndef TDA_WASM_VERSION
#error "TDA_WASM_VERSION (the package version) is set by scripts/build_ph.sh"
#endif

/// The package version this module was built as (package.json's, passed by
/// scripts/build_ph.sh), so a wrapper can tell which binary it loaded.
std::string version() { return TDA_WASM_VERSION; }

} // namespace tda_wasm

//=============================================================================
// EMSCRIPTEN BINDINGS
//=============================================================================


EMSCRIPTEN_BINDINGS(tda_wasm_module) {
  using namespace emscripten;
  using namespace tda_wasm;

  // getPersistentPairs (an internal test hook, not part of the package API)
  // takes and returns embind objects.
  class_<SimplexData>("SimplexData")
    .constructor<>()
    .property("vertices", &SimplexData::vertices)
    .property("filtration", &SimplexData::filtration);
  class_<SimplexPair>("SimplexPair")
    .constructor<>()
    .property("dimension", &SimplexPair::dimension)
    .property("birth_simplex", &SimplexPair::birth_simplex)
    .property("death_simplex", &SimplexPair::death_simplex)
    .property("birth_time", &SimplexPair::birth_time)
    .property("death_time", &SimplexPair::death_time);
  register_vector<int>("VectorInt");
  register_vector<double>("VectorDouble");
  register_vector<SimplexData>("VectorSimplexData");
  register_vector<SimplexPair>("VectorSimplexPair");

#ifdef TDA_WASM_COVERAGE
  register_vector<unsigned char>("VectorUnsignedChar");
  function("getCoverageProfile", &getCoverageProfile);
#endif

  function("version", &version);

  // Complexes as typed arrays, and build + persistence in one call
  function("ripsComplexFlat", &ripsComplexFlat);
  function("ripsComplexFromMatrixFlat", &ripsComplexFromMatrixFlat);
  function("weightedAlphaComplexFlat", &weightedAlphaComplexFlat);
  function("weightedAlphaPipeline", &weightedAlphaPipeline);
  function("kFoldCoverComplexFlat", &kFoldCoverComplexFlat);
  function("kFoldCoverPipeline", &kFoldCoverPipeline);
  function("cechComplexFlat", &cechComplexFlat);
  function("cechPipeline", &cechPipeline);
  function("delaunayCechComplexFlat", &delaunayCechComplexFlat);
  function("ellipsoidRipsComplexFlat", &ellipsoidRipsComplexFlat);
  function("ellipsoidRipsPipeline", &ellipsoidRipsPipeline);
  function("ellipsoidCechComplexFlat", &ellipsoidCechComplexFlat);
  function("ellipsoidCechPipeline", &ellipsoidCechPipeline);
  function("wingComplexFlat", &wingComplexFlat);
  function("wingPipeline", &wingPipeline);
  function("boxFiltrationFlat", &boxFiltrationFlat);
  function("boxFiltrationPipeline", &boxFiltrationPipeline);
  function("euclideanWitnessComplexFlat", &euclideanWitnessComplexFlat);
  function("coupledAlphaComplex2DFlat", &coupledAlphaComplex2DFlat);
  function("cubicalComplexFlat", &cubicalComplexFlat);

  // Drawing geometry
  function("computeEllipsoidGeometry", &computeEllipsoidGeometry);
  function("computeWingGeometry", &computeWingGeometry);

  // Persistence
  function("persistenceFlat", &persistenceFlat);
  function("cubicalPersistenceFlat", &cubicalPersistenceFlat);
  function("cubicalVertexPersistenceFlat", &cubicalVertexPersistenceFlat);
  function("ripsPersistenceFlat", &ripsPersistenceFlat);
  function("ripsPersistenceFromDistanceMatrixFlat", &ripsPersistenceFromDistanceMatrixFlat);
  function("ripsRepresentativesFlat", &ripsRepresentativesFlat);
  function("ripsRepresentativesFromDistanceMatrixFlat", &ripsRepresentativesFromDistanceMatrixFlat);
  function("zigzagPersistenceFlat", &zigzagPersistenceFlat);
  function("volumeOptimalCycleFlat", &volumeOptimalCycleFlat);
  function("volumeOptimalCyclesFlat", &volumeOptimalCyclesFlat);
  function("getPersistentPairs", &getPersistentPairs);

  // Diagrams: distances (rust/ot-diagram), landscape, image
  function("diagramBottleneckFlat", &diagramBottleneckFlat);
  function("diagramWassersteinFlat", &diagramWassersteinFlat);
  function("persistenceLandscapeFlat", &persistenceLandscapeFlat);
  function("persistenceImageFlat", &persistenceImageFlat);
}
