/**
 * Comprehensive GUDHI WebAssembly Module
 *
 * This file provides a complete TDA pipeline in WebAssembly:
 * - Alpha Complex (weighted/unweighted)
 * - Rips Complex
 * - Persistent Homology
 * - Bottleneck/Wasserstein Distance
 * - Persistence Representations
 * - Zigzag Persistence
 *
 * Compiled with Emscripten to run in browsers and Node.js
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <variant>
#include <vector>
#include <utility>

// Permissive geometry module (no CGAL): weighted alpha, Čech, Delaunay–Čech,
// bottleneck, Rips-type ellipsoid, Euclidean weak witness complex, the 2D wing
// complex (flag / Rips-type), the k-fold cover (order-k Delaunay mosaic), and
// the box filtration (a nerve, by the Helly property of boxes).
#include "geom/alpha_complex.hpp"
#include "geom/box_filtration.hpp"
#include "geom/cech_complex.hpp"
#include "geom/delaunay_cech.hpp"
#include "geom/ellipsoid_cech.hpp"
#include "geom/ellipsoid_complex.hpp"
#include "geom/kfold_cover.hpp"
#include "geom/simplex_tree_view.hpp"
#include "geom/twist_persistence.hpp"
#include "geom/witness_complex.hpp"
#include "geom/wing_complex.hpp"
#include "geom/volume_optimal_cycle.hpp"
#include "geom/zigzag_fast.hpp"

// GUDHI includes (MIT-licensed, CGAL-free subset)
#include <gudhi/Simplex_tree.h>
#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_base.h>


// Force std::unordered_map instead of boost::unordered_flat_map for Emscripten compatibility
// boost::unordered_flat_map has memory issues with Emscripten's memmove implementation
#ifdef BOOST_VERSION
#undef BOOST_VERSION
#endif
#define BOOST_VERSION 108000  // Pretend we have Boost < 1.81 to use std::unordered_map
#include <gudhi/filtered_zigzag_persistence.h>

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
TdaComplexResult tda_complex_from_flat(const std::int32_t* vertices, std::size_t vertices_len,
                                       const std::uint32_t* offsets, std::size_t offsets_len,
                                       const double* values, std::size_t values_len);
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

/// Owns a TdaResult; throws std::invalid_argument with the Rust message on failure.
class Result {
 public:
  explicit Result(TdaResult r) : r_(r) {
    if (r_.status != 0) {
      std::string message(r_.error, r_.error_len);
      tda_result_free(&r_);
      throw std::invalid_argument(message);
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

/// Owns a TdaRepsResult; throws std::invalid_argument with the Rust message
/// on failure. toVal() copies it out as one JS object of typed arrays:
///   pairs: Float64Array [dimension, birth, death] * m
///   pairIndex: Uint32Array, simplexOffsets / vertexOffsets: Uint32Array
///   (count + 1 each), vertices: Uint32Array, coefficients: Int32Array
class RepsResult {
 public:
  explicit RepsResult(TdaRepsResult r) : r_(r) {
    if (r_.status != 0) {
      std::string message(r_.error, r_.error_len);
      tda_reps_result_free(&r_);
      throw std::invalid_argument(message);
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
    out.set("vertices", copy("Uint32Array", vertices, num_vertices));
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

/// Throws std::invalid_argument with the Rust message of a failed constructor.
inline void throwRustError(char* error, std::size_t error_len) {
  std::string message(error, error_len);
  tda_error_free(error, error_len);
  throw std::invalid_argument(message);
}

/// Owns a TdaComplex (rust/tda-core/src/complex): a filtered simplicial
/// complex whose simplices, once prepared, are in the documented order
/// (value, dimension, colex), with their facets for persistence.
class Complex {
 public:
  explicit Complex(TdaComplexResult r) {
    if (r.status != 0) throwRustError(r.error, r.error_len);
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

 private:
  TdaComplex* c_ = nullptr;
};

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
    if (r.status != 0) throwRustError(r.error, r.error_len);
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

namespace gudhi_wasm {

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
// TYPE ALIASES
//=============================================================================

using SimplexTree = Gudhi::Simplex_tree<>;
using Persistence = Gudhi::persistent_cohomology::Persistent_cohomology<SimplexTree,
                     Gudhi::persistent_cohomology::Field_Zp>;

//=============================================================================
// ALPHA COMPLEX (already implemented, keeping for completeness)
//=============================================================================


namespace {

/// Insert tdageom simplices into a simplex tree (faces before cofaces) so the
/// extraction below yields GUDHI's canonical filtration order.
template <typename SimplexRange>
void fillSimplexTree(SimplexTree& simplex_tree, SimplexRange simplices) {
  std::sort(simplices.begin(), simplices.end(),
            [](const auto& a, const auto& b) {
              return a.vertices.size() < b.vertices.size();
            });
  for (const auto& s : simplices) {
    simplex_tree.insert_simplex(s.vertices, s.filtration);
  }
}

/// One extraction for every builder: build*Tree() constructs the simplex
/// tree, the object entry points are extractSimplexData(build*Tree(...)), and
/// the typed-array entry points read the same tree (see FLAT TYPED-ARRAY ABI).
std::vector<SimplexData> extractSimplexData(const SimplexTree& simplex_tree) {
  std::vector<SimplexData> result;
  result.reserve(simplex_tree.num_simplices());

  for (const auto& f_simplex : simplex_tree.filtration_simplex_range()) {
    std::vector<int> vertices;
    const auto vertex_range = simplex_tree.simplex_vertex_range(f_simplex);
    vertices.reserve(std::distance(vertex_range.begin(), vertex_range.end()));

    for (const auto vertex : vertex_range) {
      vertices.push_back(static_cast<int>(vertex));
    }

    result.emplace_back(std::move(vertices), simplex_tree.filtration(f_simplex));
  }

  return result;
}

}  // namespace

namespace {
  constexpr std::size_t kCoordsPerPoint3D = 4;  // x, y, z, weight
  constexpr std::size_t kSpatialDim3D = 3;
  constexpr std::size_t kMinPoints = 1;
}

/// A complex in the bulk layout of src/geom/alpha_complex.hpp: the builder's
/// arrays and, over the simplices kept (at or below the cutoff, up to the
/// dimension cap), the order GUDHI's simplex tree lists them in. The weighted
/// alpha complex and the Delaunay–Čech complex (src/geom/delaunay_cech.hpp)
/// are held this way: their object, flat, fused and handle forms all read
/// it; none builds a simplex tree, and persistence runs the reducer in
/// src/geom/twist_persistence.hpp, which lists the same pairs as GUDHI's
/// cohomology on that tree does. Both builders emit exactly monotone values
/// (an ascending repair sweep), so the cutoff keeps the complex closed.
struct BulkComplex {
  tdageom::AlphaFiltration filtration;
  tdageom::AlphaFiltrationOrder order;

  std::size_t size() const { return order.order.size(); }
  /// Simplex r: its dimension, and its vertices in the order GUDHI's
  /// simplex_vertex_range gives them (decreasing).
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
  built.order = tdageom::gudhi_filtration_order(built.filtration, threshold);
  return built;
}

/// A bulk complex as the object entry points return it: GUDHI's filtration
/// order, each simplex's vertices in decreasing order.
std::vector<SimplexData> simplexDataOf(const BulkComplex& built) {
  std::vector<SimplexData> result;
  result.reserve(built.size());
  for (std::size_t r = 0; r < built.size(); ++r) {
    std::vector<int> vertices;
    vertices.reserve(std::size_t(built.dimension(r)) + 1);
    const double value = built.vertices(r, std::back_inserter(vertices));
    result.emplace_back(std::move(vertices), value);
  }
  return result;
}

/// The weighted alpha complex as an embind vector of {vertices, filtration}:
/// the raw module export the bundled demos (alpha-complex-demo, demos/*.html,
/// examples/web) call directly. The class method returns typed arrays
/// (weightedAlphaComplexFlat).
std::vector<SimplexData> computeWeightedAlphaComplex3D(
    const std::vector<double>& coords,
    double max_squared_radius = 0.0) {
  return simplexDataOf(buildWeightedAlpha3D(coords, max_squared_radius));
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
/// The k-fold simplex tree plus the mosaic and the diagnostics.
/// `complex.simplices` is dropped once the tree holds them.
struct KFoldTree {
  SimplexTree tree;
  tdageom::KFoldCoverComplex complex;
};

KFoldTree buildKFoldTree(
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

  KFoldTree built;
  built.complex =
      tdageom::kfold_cover_complex_3d(points, k, threshold, max_simplex_dim);

  // Route through the simplex tree so the emitted order matches every other
  // complex in this module (faces before cofaces, GUDHI filtration order).
  fillSimplexTree(built.tree, built.complex.simplices);
  built.complex.simplices.clear();
  built.complex.simplices.shrink_to_fit();
  return built;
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

/// Compute Čech complex from point cloud
/// Points should be flattened: [x0, y0, z0, x1, y1, z1, ...]
/// Uses minimal enclosing ball (MEB) radius for filtration (exact geometry)
SimplexTree buildCechTree(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension) {

  validateCechPoints(points, dimension);

  // Construct the Čech complex (permissive geometry module).
  SimplexTree simplex_tree;
  fillSimplexTree(simplex_tree,
                  tdageom::cech_complex(points, dimension, max_radius,
                                        max_simplex_dimension));
  return simplex_tree;
}

std::vector<SimplexData> computeCechComplex(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension = 3) {
  return extractSimplexData(
      buildCechTree(points, dimension, max_radius, max_simplex_dimension));
}

//=============================================================================
// DELAUNAY–ČECH COMPLEX (points in dimension 1, 2 or 3)
//=============================================================================

/// The Delaunay–Čech complex (src/geom/delaunay_cech.hpp): every face of the
/// Delaunay triangulation valued by the radius of the smallest ball enclosing
/// its vertices (the value rule of computeCechComplex, so a simplex of both
/// complexes has the same value bit for bit), the simplices of dimension <=
/// max_simplex_dimension valued <= max_radius, in GUDHI's filtration order.
/// Its persistence is that of the Čech complex (Bauer and Edelsbrunner,
/// Trans. AMS 2017); the Čech Pipeline and Handle use it for points in
/// dimension 1 to 3. Repeated points keep their first copy.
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

std::vector<SimplexData> computeDelaunayCechComplex(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
    int max_simplex_dimension = 3) {
  return simplexDataOf(buildDelaunayCech(points, dimension, max_radius, max_simplex_dimension));
}

/// The Čech Pipeline and Handle on points in dimension 1 to 3: the Čech
/// entry points' own checks and messages first, then the Delaunay–Čech
/// complex, whose persistence is the Čech complex's.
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
// Implemented in src/geom/ellipsoid_complex.hpp, not in GUDHI: GUDHI has no
// ellipsoid complex. Only the flag expansion is GUDHI's, via the same
// Simplex_tree insert + expansion() path the Rips builder uses.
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
SimplexTree buildEllipsoidRipsTree(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension,
    double max_filtration) {

  const tdageom::EllipsoidOptions options = makeEllipsoidOptions(
      points, dimension, neighborhood_size, axes_ratio, max_filtration);
  const int num_points =
      static_cast<int>(points.size() / static_cast<std::size_t>(dimension));

  SimplexTree simplex_tree;
  for (int i = 0; i < num_points; ++i) {
    simplex_tree.insert_simplex({static_cast<SimplexTree::Vertex_handle>(i)}, 0.0);
  }

  // Same pipeline shape as the Rips builder: a monotone edge stream, then
  // GUDHI's flag expansion. Nothing above dimension 0 is requested when
  // max_simplex_dimension is 0 (issue #4 semantics).
  if (max_simplex_dimension >= 1) {
    const auto stream =
        tdageom::ellipsoid_rips_edges(points, dimension, options);
    for (const auto& edge : stream.edges) {
      simplex_tree.insert_simplex(
          {static_cast<SimplexTree::Vertex_handle>(edge.u),
           static_cast<SimplexTree::Vertex_handle>(edge.v)},
          edge.filtration);
    }
    simplex_tree.expansion(max_simplex_dimension);
  }

  return simplex_tree;
}

//=============================================================================
// ELLIPSOIDAL CECH COMPLEX (a true nerve)
//=============================================================================
// src/geom/ellipsoid_cech.hpp, implementing arXiv:2606.01548 (Giunti, Hill,
// Ye). Same ellipsoids as the Rips-type builder above -- same local-PCA fitting,
// same pairwise solver for the 1-skeleton, same 2 * radius filtration scale --
// but a simplex enters only when the ellipsoids of ALL its vertices share a
// common point. Ellipsoids are convex, so every subfamily intersection is
// convex, the cover is good at every radius, and the nerve lemma applies: this
// output IS a nerve and may be labelled one.
//
// Unlike the flag path there is no GUDHI expansion() here: membership is decided
// per simplex by the minimal intersection radius, so the builder enumerates
// clique candidates itself (the nerve is a subcomplex of the flag complex) and
// GUDHI is used only to put the result in canonical filtration order.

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
/// @param max_filtration Cutoff on the emitted filtration value (the
///        Rips-comparable 2 * radius scale, same units and same convention as
///        computeEllipsoidRipsComplex). Non-positive means no cutoff. Note that
///        computeCechComplex, the Euclidean MEB-based builder, emits the RADIUS
///        instead, so comparing the two means dividing this one by two.
SimplexTree buildEllipsoidCechTree(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension,
    double max_filtration) {

  tdageom::EllipsoidCechOptions options;
  options.fit = makeEllipsoidOptions(points, dimension, neighborhood_size,
                                     axes_ratio, max_filtration);
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "maxSimplexDimension must be non-negative, got " +
        std::to_string(max_simplex_dimension));
  }
  options.max_simplex_dimension = max_simplex_dimension;

  const tdageom::EllipsoidCechResult complex =
      tdageom::ellipsoid_cech_complex(points, dimension, options);

  // Route through the simplex tree so the emitted order matches every other
  // complex in this module (faces before cofaces, GUDHI filtration order).
  SimplexTree simplex_tree;
  fillSimplexTree(simplex_tree, complex.simplices);
  return simplex_tree;
}

std::vector<SimplexData> computeEllipsoidCechComplex(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension = 2,
    double max_filtration = 0.0) {
  return extractSimplexData(buildEllipsoidCechTree(
      points, dimension, neighborhood_size, axes_ratio, max_simplex_dimension,
      max_filtration));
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
// Pairwise analytic births from src/geom/wing_complex.hpp, then the same
// Simplex_tree insertion + expansion() pipeline as the manual Rips path.
// 2D only; the complex is the flag complex of the edge-weight function
// (Eq. 3.5 / 3.8), not a nerve.

/// Compute the (q,θ)-wing complex of a 2D point cloud.
/// `points2d` is a flat [x0,y0,x1,y1,...] cloud.
/// `normals_or_k` is either a single integer k >= 2 (estimate normals by
/// osculating-circle fit on k nearest neighbours) or a flat 2n array of
/// supplied unit normals (exact-sampling / fixture mode).
SimplexTree buildWingTree(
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

  SimplexTree simplex_tree;
  for (int i = 0; i < num_points; ++i) {
    simplex_tree.insert_simplex({static_cast<SimplexTree::Vertex_handle>(i)},
                                0.0);
  }
  if (max_simplex_dimension >= 1) {
    for (const auto& e : edges) {
      simplex_tree.insert_simplex(
          {static_cast<SimplexTree::Vertex_handle>(e.i),
           static_cast<SimplexTree::Vertex_handle>(e.j)},
          e.birth);
    }
    simplex_tree.expansion(max_simplex_dimension);
  }
  return simplex_tree;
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
/// The box simplex tree plus the grown boxes and diagnostics.
/// `filtration.simplices` is dropped once the tree holds them.
struct BoxTree {
  SimplexTree tree;
  tdageom::BoxFiltrationResult filtration;
};

BoxTree buildBoxTree(
    const std::vector<double>& points,
    int dimension,
    double step_size,
    double alpha,
    int max_steps,
    int max_simplex_dim) {
  BoxTree built;
  built.filtration = tdageom::box_filtration(
      points, dimension, step_size, alpha, max_steps, max_simplex_dim);

  // Route through the simplex tree so the emitted order matches every other
  // complex in this module (faces before cofaces, GUDHI filtration order).
  fillSimplexTree(built.tree, built.filtration.simplices);
  built.filtration.simplices.clear();
  built.filtration.simplices.shrink_to_fit();
  return built;
}

//=============================================================================
// EUCLIDEAN WITNESS COMPLEX
//=============================================================================
// (Weak) witness complex, CGAL-free: src/geom/witness_complex.hpp transcribes
// GUDHI's Witness_complex enumeration and src/geom/sampling.hpp its
// farthest-point subsampling, both onto flat coordinates. Landmark selection
// uses a fixed starting index, so it is deterministic for a given input rather
// than random.
// This is the *weak* witness variant only: a landmark l is in the witnessing
// simplex of witness w as soon as l is among w's k nearest landmarks within
// the alpha relaxation. The strong witness complex is not wired up.

/// The Euclidean (weak) witness complex of a point cloud, in a simplex tree.
/// Points should be flattened: [x0, y0, z0, ..., x1, y1, z1, ...]
/// @param points Flattened witness point coordinates (row-major).
/// @param dimension Ambient dimension of each point.
/// @param num_landmarks Number of landmarks to sample from the witnesses via
///        deterministic farthest-point sampling. Clamped to the number of
///        witnesses if larger.
/// @param max_alpha_square Maximal squared relaxation parameter (GUDHI's
///        alpha^2, not a Euclidean radius).
/// @param max_simplex_dimension Maximal dimension of simplices to construct.
SimplexTree buildWitnessTree(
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

  // Dimension by dimension, so every face is in the tree before its cofaces
  // (the complex is closed under faces). The tree orders the simplices as
  // GUDHI's filtration_simplex_range does, whatever the insertion order.
  SimplexTree simplex_tree;
  for (std::size_t k = 0; k < complex.values.size(); ++k) {
    const std::size_t width = k + 1;
    const int* vertices = complex.vertices[k].data();
    for (std::size_t r = 0; r < complex.values[k].size(); ++r) {
      simplex_tree.insert_simplex(std::span<const int>(vertices + r * width, width),
                                  complex.values[k][r]);
    }
  }
  return simplex_tree;
}

//=============================================================================
// CUBICAL COMPLEX
//=============================================================================

using Cubical_complex = Gudhi::cubical_complex::Bitmap_cubical_complex<Gudhi::cubical_complex::Bitmap_cubical_complex_base<double>>;

// The cells of a cubical complex come from the Rust core
// (rust/tda-core/src/complex/cubical.rs, cubicalComplexFlat below); GUDHI's
// bitmap remains for the persistence of grids that are neither 2D nor 3D.

/// Persistence of a cubical complex of any dimension by GUDHI's
/// Bitmap_cubical_complex and Persistent_cohomology. cubicalPersistenceFlat
/// uses it for grids that are neither 2D nor 3D; those go to the Rust core.
/// AXIS ORDER: dimensions[0] is the fastest-varying axis of filtration_values
/// (see computeCubicalComplex above for the GUDHI citation), so a row-major
/// image is {width, height}.
std::vector<PersistencePair> gudhiCubicalPersistence(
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

  Cubical_complex cubical_complex(dimensions, filtration_values);

  using Cubical_persistence = Gudhi::persistent_cohomology::Persistent_cohomology<
      Cubical_complex, Gudhi::persistent_cohomology::Field_Zp>;

  Cubical_persistence persistence(cubical_complex);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  std::vector<PersistencePair> result;
  for (int dim = 0; dim <= static_cast<int>(dimensions.size()); ++dim) {
    for (const auto& interval : persistence.intervals_in_dimension(dim)) {
      result.emplace_back(dim, std::get<0>(interval), std::get<1>(interval));
    }
  }
  return result;
}

//=============================================================================
// PERSISTENT HOMOLOGY
//=============================================================================

/// Persistence of a simplex tree that is already built, by the reducers of
/// src/geom/twist_persistence.hpp (cohomology when the top dimension
/// outnumbers the one below, as in a Rips or other flag skeleton; homology
/// otherwise; the same output either way): the pairs GUDHI's
/// Persistent_cohomology (persistence_dim_max = true, Field_Zp) lists for the
/// same tree, in its order (intervals_in_dimension(0), ..., (top)), with its
/// values and its coefficient-field checks and messages. The fused and handle
/// entry points of the tree-based builders call it on the builder's own tree,
/// after lowering faces valued above a coface (flatabi::LowerToCofaceMinimum).
/// computePersistence (persistenceFlat) and the Rips paths reduce a
/// rustcore::Complex instead (flatabi::pairsOf).
std::vector<PersistencePair> persistencePairsOfTree(
    SimplexTree& simplex_tree,
    int coeff_field) {
  const std::vector<tdageom::DiagramPair> pairs =
      tdageom::persistence_diagram_auto(tdageom::filtered_complex_of(simplex_tree), coeff_field);
  std::vector<PersistencePair> result;
  result.reserve(pairs.size());
  for (const auto& pair : pairs) result.emplace_back(pair.dimension, pair.birth, pair.death);
  return result;
}

/// Filter persistence pairs by minimum lifetime
std::vector<PersistencePair> filterByLifetime(
    const std::vector<PersistencePair>& pairs,
    double min_lifetime) {

  std::vector<PersistencePair> result;

  for (const auto& pair : pairs) {
    if (pair.lifetime() >= min_lifetime) {
      result.push_back(pair);
    }
  }

  return result;
}

/// Get persistence pairs for specific dimension
std::vector<PersistencePair> getPersistencePairsByDimension(
    const std::vector<PersistencePair>& pairs,
    int dimension) {

  std::vector<PersistencePair> result;

  for (const auto& pair : pairs) {
    if (dimension < 0 || pair.dimension == dimension) {
      result.push_back(pair);
    }
  }

  return result;
}

/// Get only essential (infinite lifetime) features
std::vector<PersistencePair> getEssentialPairs(
    const std::vector<PersistencePair>& pairs) {

  std::vector<PersistencePair> result;

  for (const auto& pair : pairs) {
    if (pair.is_essential()) {
      result.push_back(pair);
    }
  }

  return result;
}

/// Compute persistent Betti numbers within filtration bounds
/// Returns Betti numbers for features alive in [birth_filtration, death_filtration]
std::vector<int> computePersistentBettiNumbers(
    const std::vector<SimplexData>& simplices,
    double birth_filtration,
    double death_filtration,
    int coeff_field = 2) {

  if (simplices.empty()) {
    return std::vector<int>();
  }

  // Build simplex tree
  SimplexTree simplex_tree;

  for (const auto& simplex : simplices) {
    simplex_tree.insert_simplex_and_subfaces(simplex.vertices, simplex.filtration);
  }

  // Compute persistence
  // persistence_dim_max=true: without it GUDHI skips homology in the
  // complex's top dimension (issues #2, #3)
  Persistence persistence(simplex_tree, true);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  // Get persistent Betti numbers
  std::vector<int> persistent_betti;

  for (int dim = 0; dim <= simplex_tree.dimension(); ++dim) {
    int betti = 0;
    auto intervals = persistence.intervals_in_dimension(dim);

    for (const auto& interval : intervals) {
      double birth = std::get<0>(interval);
      double death = std::get<1>(interval);

      // Feature is alive in [birth_filtration, death_filtration] if:
      // birth <= birth_filtration AND (death > death_filtration OR death is infinite)
      if (birth <= birth_filtration &&
          (std::isinf(death) || death > death_filtration)) {
        betti++;
      }
    }

    persistent_betti.push_back(betti);
  }

  return persistent_betti;
}

/// Compute persistent Betti number for specific dimension within filtration bounds
int computePersistentBettiNumber(
    const std::vector<SimplexData>& simplices,
    int dimension,
    double birth_filtration,
    double death_filtration,
    int coeff_field = 2) {

  auto betti_numbers = computePersistentBettiNumbers(
      simplices, birth_filtration, death_filtration, coeff_field);

  if (dimension < 0 || dimension >= static_cast<int>(betti_numbers.size())) {
    return 0;
  }

  return betti_numbers[dimension];
}

/// Output persistence diagram in GUDHI format
/// Format: "dimension birth death" per line
std::string outputDiagram(const std::vector<PersistencePair>& pairs) {
  std::string result;

  for (const auto& pair : pairs) {
    result += std::to_string(pair.dimension) + " ";
    result += std::to_string(pair.birth) + " ";

    if (std::isinf(pair.death)) {
      result += "inf";
    } else {
      result += std::to_string(pair.death);
    }

    result += "\n";
  }

  return result;
}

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

/// Get persistence pairs with simplex information
/// Returns birth/death simplices for each persistent feature
std::vector<SimplexPair> getPersistentPairs(
    const std::vector<SimplexData>& simplices,
    int coeff_field = 2) {

  if (simplices.empty()) {
    return std::vector<SimplexPair>();
  }

  // Keep the tree alive while reading the exact reduction handles. Pairing
  // simplex identities cannot be recovered from filtration values under ties.
  SimplexTree simplex_tree;

  for (const auto& simplex : simplices) {
    std::vector<int> verts = simplex.vertices;
    std::sort(verts.begin(), verts.end());
    simplex_tree.insert_simplex_and_subfaces(verts, simplex.filtration);
  }

  // Compute persistence
  // persistence_dim_max=true: without it GUDHI skips homology in the
  // complex's top dimension (issues #2, #3)
  Persistence persistence(simplex_tree, true);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  // Extract the simplices used by GUDHI's reduction, including implicit faces
  // inserted by insert_simplex_and_subfaces. Essential deaths use null_simplex.
  std::vector<SimplexPair> result;
  for (const auto& pair : persistence.get_persistent_pairs()) {
    const auto birth_handle = std::get<0>(pair);
    const auto death_handle = std::get<1>(pair);
    const auto birth_range = simplex_tree.simplex_vertex_range(birth_handle);
    std::vector<int> birth_simplex(birth_range.begin(), birth_range.end());
    std::sort(birth_simplex.begin(), birth_simplex.end());
    std::vector<int> death_simplex;
    double death = std::numeric_limits<double>::infinity();
    if (death_handle != simplex_tree.null_simplex()) {
      const auto death_range = simplex_tree.simplex_vertex_range(death_handle);
      death_simplex.assign(death_range.begin(), death_range.end());
      std::sort(death_simplex.begin(), death_simplex.end());
      death = simplex_tree.filtration(death_handle);
    }
    result.emplace_back(simplex_tree.dimension(birth_handle), std::move(birth_simplex),
                        std::move(death_simplex), simplex_tree.filtration(birth_handle), death);
  }
  // Preserve the dimension-grouped return convention. Pair order within a
  // dimension is an implementation detail, not a canonical pairing order.
  std::stable_sort(result.begin(), result.end(), [](const SimplexPair& a, const SimplexPair& b) {
    return a.dimension < b.dimension;
  });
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
// DIAGRAM DISTANCES (Rust core, rust/tda-core/src/diagram: exact)
//=============================================================================
// Diagrams cross as flat [birth, death, ...] Float64Arrays; the TypeScript
// wrapper validates the pairs (with their indices) and selects a dimension
// before the call. The Rust side checks them again.

namespace {

std::vector<double> flatDiagram(const std::vector<PersistencePair>& pairs) {
  std::vector<double> out;
  out.reserve(2 * pairs.size());
  for (const auto& p : pairs) {
    out.push_back(p.birth);
    out.push_back(p.death);
  }
  return out;
}

double rustBottleneck(const std::vector<double>& a, const std::vector<double>& b) {
  const rustcore::Result r(tda_bottleneck(a.data(), a.size(), b.data(), b.size()));
  return r.data()[0];
}

double rustBottleneck(const std::vector<PersistencePair>& pairs1,
                      const std::vector<PersistencePair>& pairs2) {
  return rustBottleneck(flatDiagram(pairs1), flatDiagram(pairs2));
}

}  // namespace

/// Exact bottleneck distance (L-infinity ground metric). Essential points
/// match only their own kind, by sorted finite coordinate; different counts
/// give +infinity.
double bottleneckDistanceFlat(const emscripten::val& diagram1, const emscripten::val& diagram2) {
  return rustBottleneck(rustcore::doubles(diagram1), rustcore::doubles(diagram2));
}

/// Exact q-Wasserstein distance W_q (L-infinity ground metric, as Hera's and
/// GUDHI's default), by the network simplex on the diagonal-augmented
/// transport problem; q = +infinity is the bottleneck distance.
double wassersteinDistanceFlat(const emscripten::val& diagram1, const emscripten::val& diagram2,
                               double q) {
  const std::vector<double> a = rustcore::doubles(diagram1);
  const std::vector<double> b = rustcore::doubles(diagram2);
  if (std::isinf(q) && q > 0) return rustBottleneck(a, b);
  const rustcore::Result r(tda_wasserstein(a.data(), a.size(), b.data(), b.size(), q,
                                           std::numeric_limits<double>::infinity()));
  return r.data()[0];
}

/// Compute q-Wasserstein distance using the retained greedy approximation.
/// For q=infinity, delegates to bottleneck distance.
double computeWassersteinDistanceGreedy(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    double q = 2.0) {

  if (!(q >= 1.0)) {
    throw std::invalid_argument("Wasserstein exponent q must be at least 1");
  }

  if (std::isinf(q)) {
    return rustBottleneck(pairs1, pairs2);
  }

  std::vector<std::pair<double, double>> diagram1;
  std::vector<std::pair<double, double>> diagram2;

  for (const auto& p : pairs1) {
    diagram1.emplace_back(p.birth, p.death);
  }

  for (const auto& p : pairs2) {
    diagram2.emplace_back(p.birth, p.death);
  }

  double total_cost = 0.0;
  std::vector<bool> matched2(diagram2.size(), false);

  // Match each point in diagram1 to nearest unmatched point in diagram2 or diagonal
  for (const auto& p1 : diagram1) {
    double min_cost = std::numeric_limits<double>::max();
    int best_match = -1;

    // Try matching to each unmatched point in diagram2
    for (size_t j = 0; j < diagram2.size(); ++j) {
      if (!matched2[j]) {
        const auto& p2 = diagram2[j];
        // L^infinity distance in birth-death plane
        double cost = std::max(std::abs(p1.first - p2.first),
                                std::abs(p1.second - p2.second));
        if (cost < min_cost) {
          min_cost = cost;
          best_match = static_cast<int>(j);
        }
      }
    }

    // Try matching to diagonal (cost = persistence/2)
    double diag_cost = std::abs(p1.second - p1.first) / 2.0;
    if (diag_cost < min_cost) {
      min_cost = diag_cost;
      best_match = -1;
    }

    if (best_match >= 0) {
      matched2[best_match] = true;
    }

    total_cost += std::pow(min_cost, q);
  }

  // Match remaining points in diagram2 to diagonal
  for (size_t j = 0; j < diagram2.size(); ++j) {
    if (!matched2[j]) {
      const auto& p2 = diagram2[j];
      double diag_cost = std::abs(p2.second - p2.first) / 2.0;
      total_cost += std::pow(diag_cost, q);
    }
  }

  return std::pow(total_cost, 1.0 / q);
}

/// Compute greedy q-Wasserstein distance for a specific dimension.
double computeWassersteinDistanceForDimensionGreedy(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    int dimension,
    double q = 2.0) {

  std::vector<PersistencePair> filtered1;
  std::vector<PersistencePair> filtered2;

  for (const auto& p : pairs1) {
    if (p.dimension == dimension) {
      filtered1.push_back(p);
    }
  }

  for (const auto& p : pairs2) {
    if (p.dimension == dimension) {
      filtered2.push_back(p);
    }
  }

  return computeWassersteinDistanceGreedy(filtered1, filtered2, q);
}

//=============================================================================
// PERSISTENCE REPRESENTATIONS
//=============================================================================

/// Compute persistence landscape values at specified points
/// Returns landscape function values for a given level
/// @param pairs Persistence pairs
/// @param level Landscape level (1 = first landscape, 2 = second, etc.)
/// @param evaluation_points Points at which to evaluate the landscape
/// @return Vector of landscape values at evaluation points
std::vector<double> computePersistenceLandscape(
    const std::vector<PersistencePair>& pairs,
    int level,
    const std::vector<double>& evaluation_points) {

  if (pairs.empty() || evaluation_points.empty() || level < 1) {
    return std::vector<double>(evaluation_points.size(), 0.0);
  }

  std::vector<double> result;
  result.reserve(evaluation_points.size());

  // For each evaluation point, compute the landscape value
  for (double x : evaluation_points) {
    std::vector<double> lambda_values;
    lambda_values.reserve(pairs.size());

    // Compute landscape value for each persistence pair
    for (const auto& p : pairs) {
      double birth = p.birth;
      double death = p.death;

      // Skip infinite death (essential features)
      if (std::isinf(death)) {
        continue;
      }

      // Landscape function for interval [birth, death] is:
      // λ(x) = min(x - birth, death - x, (death - birth)/2)
      // which is non-zero only for birth < x < death

      if (x > birth && x < death) {
        double val = std::min({x - birth, death - x, (death - birth) / 2.0});
        lambda_values.push_back(val);
      }
    }

    // Sort in descending order and take the k-th value
    if (lambda_values.empty()) {
      result.push_back(0.0);
    } else {
      std::sort(lambda_values.begin(), lambda_values.end(), std::greater<double>());

      if (static_cast<size_t>(level) <= lambda_values.size()) {
        result.push_back(lambda_values[level - 1]);
      } else {
        result.push_back(0.0);
      }
    }
  }

  return result;
}

/// Compute persistence image representation
/// Converts persistence diagram to a 2D image using Gaussian kernels
/// @param pairs Persistence pairs
/// @param resolution_x Number of pixels in birth (x) direction
/// @param resolution_y Number of pixels in persistence (y) direction
/// @param birth_min Minimum birth value for grid
/// @param birth_max Maximum birth value for grid
/// @param pers_min Minimum persistence value for grid (usually 0)
/// @param pers_max Maximum persistence value for grid
/// @param sigma Gaussian kernel bandwidth (standard deviation)
/// @param weight_power Weighting function exponent: w(persistence) = persistence^weight_power
/// @return Flattened 2D image as JavaScript array (row-major order)
emscripten::val computePersistenceImage(
    const std::vector<PersistencePair>& pairs,
    int resolution_x,
    int resolution_y,
    double birth_min,
    double birth_max,
    double pers_min,
    double pers_max,
    double sigma = 1.0,
    double weight_power = 1.0) {

  using emscripten::val;

  if (pairs.empty() || resolution_x <= 0 || resolution_y <= 0) {
    return val::array();
  }

  if (birth_max <= birth_min || pers_max <= pers_min) {
    return val::array();
  }

  // Calculate pixel sizes
  double dx = (birth_max - birth_min) / resolution_x;
  double dy = (pers_max - pers_min) / resolution_y;

  // Initialize image (flattened 2D array)
  std::vector<double> image(resolution_x * resolution_y, 0.0);

  // Precompute constant factor for Gaussian kernel
  const double gaussian_factor = 1.0 / (2.0 * sigma * sigma);

  // For each persistence pair, add its contribution to the image
  for (const auto& pair : pairs) {
    double birth = pair.birth;
    double death = pair.death;

    // Skip infinite death (essential features)
    if (std::isinf(death)) {
      continue;
    }

    // Calculate persistence
    double persistence = death - birth;

    // Skip very small persistence (noise)
    if (persistence <= 0.0) {
      continue;
    }

    // Apply weighting function
    double weight = std::pow(persistence, weight_power);

    // Transform to (birth, persistence) coordinates
    double point_x = birth;
    double point_y = persistence;

    // For each pixel in the grid
    for (int iy = 0; iy < resolution_y; ++iy) {
      // Calculate y coordinate of pixel center
      double pixel_y = pers_min + (iy + 0.5) * dy;

      for (int ix = 0; ix < resolution_x; ++ix) {
        // Calculate x coordinate of pixel center
        double pixel_x = birth_min + (ix + 0.5) * dx;

        // Compute squared distance
        double dist_x = pixel_x - point_x;
        double dist_y = pixel_y - point_y;
        double dist_sq = dist_x * dist_x + dist_y * dist_y;

        // Compute Gaussian kernel value
        double gaussian_value = std::exp(-dist_sq * gaussian_factor);

        // Add weighted contribution to this pixel
        int pixel_idx = iy * resolution_x + ix;
        image[pixel_idx] += weight * gaussian_value;
      }
    }
  }

  // Convert to JavaScript array
  val result = val::array();
  for (double value : image) {
    result.call<void>("push", value);
  }

  return result;
}

//=============================================================================
// ZIGZAG PERSISTENCE
//=============================================================================

/// Zigzag persistence bar (birth index, death index, dimension)
struct ZigzagBar {
  int dimension;
  int birth_index;    // Operation index when feature was born
  int death_index;    // Operation index when feature died (-1 for infinite)

  ZigzagBar() noexcept : dimension(0), birth_index(0), death_index(-1) {}
  ZigzagBar(int dim, int birth, int death) noexcept
      : dimension(dim), birth_index(birth), death_index(death) {}

  ZigzagBar(const ZigzagBar&) = default;
  ZigzagBar(ZigzagBar&&) noexcept = default;
  ZigzagBar& operator=(const ZigzagBar&) = default;
  ZigzagBar& operator=(ZigzagBar&&) noexcept = default;
  ~ZigzagBar() = default;

  bool is_infinite() const { return death_index < 0; }
};

/// Filtered zigzag persistence bar (birth filtration, death filtration, dimension)
struct FilteredZigzagBar {
  int dimension;
  double birth_value;   // Filtration value when feature was born
  double death_value;   // Filtration value when feature died (Inf for infinite)

  FilteredZigzagBar() noexcept : dimension(0), birth_value(0.0), death_value(0.0) {}
  FilteredZigzagBar(int dim, double birth, double death) noexcept
      : dimension(dim), birth_value(birth), death_value(death) {}

  FilteredZigzagBar(const FilteredZigzagBar&) = default;
  FilteredZigzagBar(FilteredZigzagBar&&) noexcept = default;
  FilteredZigzagBar& operator=(const FilteredZigzagBar&) = default;
  FilteredZigzagBar& operator=(FilteredZigzagBar&&) noexcept = default;
  ~FilteredZigzagBar() = default;

  bool is_infinite() const { return std::isinf(death_value); }
  double lifetime() const {
    return is_infinite() ? std::numeric_limits<double>::infinity() : (death_value - birth_value);
  }
};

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

// Type aliases for zigzag persistence
using ZigzagPersistence = Gudhi::zigzag_persistence::Zigzag_persistence<>;
using FilteredZigzagPersistence = Gudhi::zigzag_persistence::Filtered_zigzag_persistence_with_storage<>;

/// Compute zigzag persistence from a sequence of operations
/// Operations are given as a flat array: [op_type, cell_id, dimension, boundary_size, boundary..., ...]
/// op_type: 0 = insert, 1 = remove
/// For insertions: boundary contains cell_ids of boundary cells
/// For removals: boundary is empty (cell_id identifies the cell to remove)
/// Returns vector of ZigzagBar (dimension, birth_index, death_index)
std::vector<ZigzagBar> computeZigzagPersistence(
    const std::vector<ZigzagOperation>& operations) {

  if (operations.empty()) {
    return std::vector<ZigzagBar>();
  }

  std::vector<ZigzagBar> result;

  // Callback for closed bars
  auto bar_callback = [&result](int dim, int birth, int death) {
    result.emplace_back(dim, birth, death);
  };

  ZigzagPersistence zp(bar_callback);

  // Map from cell_id to operation index (for removals)
  std::unordered_map<int, int> cell_to_op_index;

  for (size_t i = 0; i < operations.size(); ++i) {
    const auto& op = operations[i];

    if (op.op_type == 0) {
      // Insert operation
      std::vector<int> boundary_indices;
      boundary_indices.reserve(op.boundary.size());

      // Convert cell_ids to operation indices
      for (int cell_id : op.boundary) {
        auto it = cell_to_op_index.find(cell_id);
        if (it != cell_to_op_index.end()) {
          boundary_indices.push_back(it->second);
        }
      }

      int op_index = zp.insert_cell(boundary_indices, op.dimension);
      cell_to_op_index[op.cell_id] = op_index;
    } else {
      // Remove operation
      auto it = cell_to_op_index.find(op.cell_id);
      if (it != cell_to_op_index.end()) {
        zp.remove_cell(it->second);
        // Keep the mapping for potential future references
      }
    }
  }

  // Get infinite bars
  zp.get_current_infinite_intervals([&result](int dim, int birth) {
    result.emplace_back(dim, birth, -1);
  });

  return result;
}

/// Compute filtered zigzag persistence from a sequence of operations
/// Similar to computeZigzagPersistence but uses filtration values instead of indices
/// Returns vector of FilteredZigzagBar (dimension, birth_value, death_value)
std::vector<FilteredZigzagBar> computeFilteredZigzagPersistence(
    const std::vector<ZigzagOperation>& operations) {

  if (operations.empty()) {
    return std::vector<FilteredZigzagBar>();
  }

  FilteredZigzagPersistence zp;

  for (const auto& op : operations) {
    if (op.op_type == 0) {
      // Insert operation
      zp.insert_cell(op.cell_id, op.boundary, op.dimension, op.filtration);
    } else {
      // Remove operation
      zp.remove_cell(op.cell_id, op.filtration);
    }
  }

  // Get the persistence diagram (includeInfiniteBars = true by default)
  std::vector<FilteredZigzagBar> result;
  auto diagram = zp.get_persistence_diagram(0., true);

  for (const auto& bar : diagram) {
    result.emplace_back(bar.dim, bar.birth, bar.death);
  }

  return result;
}

//-----------------------------------------------------------------------------
// FAST ZIGZAG: conversion to a standard filtration (src/geom/zigzag_fast.hpp)
//-----------------------------------------------------------------------------

/// Compute zigzag persistence through the FastZigzag conversion.
///
/// Same input contract and same output shape as computeZigzagPersistence
/// above: operation indices into the input array, `death_index < 0` for an
/// essential bar, zero-length bars reported. A different algorithm gets there
/// -- the zigzag is converted to one ordinary filtration of the cone over a
/// non-repetitive copy of it, that filtration is reduced over Z/2, and the
/// pairs are read back as zigzag intervals. What the conversion preserves and
/// how a pair of the standard filtration becomes a zigzag bar is written out
/// in the header; the short version is that a cone cell w*c carries the
/// operation index at which c was removed, a base copy carries the index at
/// which it was inserted, and a pair (i, j) becomes the bar
/// [min(v(i), v(j)), max(v(i), v(j))) in dimension dim(i) or dim(i) - 1
/// according to which endpoint is which.
std::vector<ZigzagBar> computeZigzagPersistenceFast(
    const std::vector<ZigzagOperation>& operations) {

  if (operations.empty()) {
    return std::vector<ZigzagBar>();
  }

  const auto bars = tda_zigzag_fast::compute(operations);

  std::vector<ZigzagBar> result;
  result.reserve(bars.size());
  for (const auto& b : bars) {
    result.emplace_back(b.dimension, b.birth_index, b.death_index);
  }
  return result;
}

/// Filtered form of the fast path.
///
/// The conversion works in operation indices, so the filtration values are
/// applied afterwards: each endpoint becomes the filtration value the caller
/// supplied for that operation, copied through and never arithmetic on. The
/// endpoint conventions are the shipped filtered path's, i.e. GUDHI
/// `get_persistence_diagram(0., true)`: endpoints are swapped when a
/// decreasing filtration puts birth above death, and a bar is dropped unless
/// `death - birth > 0`.
std::vector<FilteredZigzagBar> computeFilteredZigzagPersistenceFast(
    const std::vector<ZigzagOperation>& operations) {

  if (operations.empty()) {
    return std::vector<FilteredZigzagBar>();
  }

  const auto bars = tda_zigzag_fast::compute(operations);
  const double inf = std::numeric_limits<double>::infinity();

  std::vector<FilteredZigzagBar> result;
  result.reserve(bars.size());
  for (const auto& b : bars) {
    double birth = operations[static_cast<std::size_t>(b.birth_index)].filtration;
    double death = b.death_index < 0
                       ? inf
                       : operations[static_cast<std::size_t>(b.death_index)].filtration;
    if (birth > death) std::swap(birth, death);
    if (!(death - birth > 0.0)) continue;  // zero-length bars are dropped
    result.emplace_back(b.dimension, birth, death);
  }
  return result;
}

/// Helper function to create a zigzag insert operation
ZigzagOperation createInsertOperation(
    int cell_id,
    const std::vector<int>& boundary,
    int dimension,
    double filtration = 0.0) {
  return ZigzagOperation(0, cell_id, std::vector<int>(boundary), dimension, filtration);
}

/// Helper function to create a zigzag remove operation
ZigzagOperation createRemoveOperation(
    int cell_id,
    double filtration = 0.0) {
  return ZigzagOperation(1, cell_id, std::vector<int>(), 0, filtration);
}

/// Compute zigzag persistence from simplicial operations given as flat arrays
/// This is a convenience wrapper that accepts JavaScript-friendly flat arrays
/// Format: operations_data = [op_type, cell_id, dimension, filtration, boundary_size, boundary...]
/// Returns persistence bars
emscripten::val computeZigzagPersistenceFromFlat(
    const std::vector<double>& operations_data) {

  using emscripten::val;

  if (operations_data.empty()) {
    return val::array();
  }

  std::vector<ZigzagOperation> operations;
  size_t i = 0;

  while (i < operations_data.size()) {
    if (i + 4 > operations_data.size()) break;

    int op_type = static_cast<int>(operations_data[i++]);
    int cell_id = static_cast<int>(operations_data[i++]);
    int dimension = static_cast<int>(operations_data[i++]);
    double filtration = operations_data[i++];

    if (i >= operations_data.size()) break;
    int boundary_size = static_cast<int>(operations_data[i++]);

    std::vector<int> boundary;
    boundary.reserve(boundary_size);

    for (int j = 0; j < boundary_size && i < operations_data.size(); ++j) {
      boundary.push_back(static_cast<int>(operations_data[i++]));
    }

    operations.emplace_back(op_type, cell_id, std::move(boundary), dimension, filtration);
  }

  // Compute persistence
  auto bars = computeZigzagPersistence(operations);

  // Convert to JavaScript array
  val result = val::array();
  for (const auto& bar : bars) {
    val bar_obj = val::object();
    bar_obj.set("dimension", bar.dimension);
    bar_obj.set("birth", bar.birth_index);
    bar_obj.set("death", bar.death_index);
    result.call<void>("push", bar_obj);
  }

  return result;
}

/// Compute filtered zigzag persistence from flat array
/// Format: operations_data = [op_type, cell_id, dimension, filtration, boundary_size, boundary...]
/// Returns filtered persistence bars with filtration values
emscripten::val computeFilteredZigzagPersistenceFromFlat(
    const std::vector<double>& operations_data) {

  using emscripten::val;

  if (operations_data.empty()) {
    return val::array();
  }

  std::vector<ZigzagOperation> operations;
  size_t i = 0;

  while (i < operations_data.size()) {
    if (i + 4 > operations_data.size()) break;

    int op_type = static_cast<int>(operations_data[i++]);
    int cell_id = static_cast<int>(operations_data[i++]);
    int dimension = static_cast<int>(operations_data[i++]);
    double filtration = operations_data[i++];

    if (i >= operations_data.size()) break;
    int boundary_size = static_cast<int>(operations_data[i++]);

    std::vector<int> boundary;
    boundary.reserve(boundary_size);

    for (int j = 0; j < boundary_size && i < operations_data.size(); ++j) {
      boundary.push_back(static_cast<int>(operations_data[i++]));
    }

    operations.emplace_back(op_type, cell_id, std::move(boundary), dimension, filtration);
  }

  // Compute filtered persistence
  auto bars = computeFilteredZigzagPersistence(operations);

  // Convert to JavaScript array
  val result = val::array();
  for (const auto& bar : bars) {
    val bar_obj = val::object();
    bar_obj.set("dimension", bar.dimension);
    bar_obj.set("birth", bar.birth_value);
    // Handle infinity properly for JavaScript
    if (std::isinf(bar.death_value)) {
      bar_obj.set("death", val::global("Infinity"));
    } else {
      bar_obj.set("death", bar.death_value);
    }
    result.call<void>("push", bar_obj);
  }

  return result;
}


/// Flat-array bridge for the fast zigzag path. Identical marshalling to
/// computeZigzagPersistenceFromFlat; only the backend differs.
/// Format: operations_data = [op_type, cell_id, dimension, filtration, boundary_size, boundary...]
emscripten::val computeZigzagPersistenceFastFromFlat(
    const std::vector<double>& operations_data) {

  using emscripten::val;

  if (operations_data.empty()) {
    return val::array();
  }

  std::vector<ZigzagOperation> operations;
  size_t i = 0;

  while (i < operations_data.size()) {
    if (i + 4 > operations_data.size()) break;

    int op_type = static_cast<int>(operations_data[i++]);
    int cell_id = static_cast<int>(operations_data[i++]);
    int dimension = static_cast<int>(operations_data[i++]);
    double filtration = operations_data[i++];

    if (i >= operations_data.size()) break;
    int boundary_size = static_cast<int>(operations_data[i++]);

    std::vector<int> boundary;
    boundary.reserve(boundary_size);

    for (int j = 0; j < boundary_size && i < operations_data.size(); ++j) {
      boundary.push_back(static_cast<int>(operations_data[i++]));
    }

    operations.emplace_back(op_type, cell_id, std::move(boundary), dimension, filtration);
  }

  // Compute persistence
  auto bars = computeZigzagPersistenceFast(operations);

  // Convert to JavaScript array
  val result = val::array();
  for (const auto& bar : bars) {
    val bar_obj = val::object();
    bar_obj.set("dimension", bar.dimension);
    bar_obj.set("birth", bar.birth_index);
    bar_obj.set("death", bar.death_index);
    result.call<void>("push", bar_obj);
  }

  return result;
}

/// Flat-array bridge for the filtered fast zigzag path.
/// Format: operations_data = [op_type, cell_id, dimension, filtration, boundary_size, boundary...]
/// Returns filtered persistence bars with filtration values
emscripten::val computeFilteredZigzagPersistenceFastFromFlat(
    const std::vector<double>& operations_data) {

  using emscripten::val;

  if (operations_data.empty()) {
    return val::array();
  }

  std::vector<ZigzagOperation> operations;
  size_t i = 0;

  while (i < operations_data.size()) {
    if (i + 4 > operations_data.size()) break;

    int op_type = static_cast<int>(operations_data[i++]);
    int cell_id = static_cast<int>(operations_data[i++]);
    int dimension = static_cast<int>(operations_data[i++]);
    double filtration = operations_data[i++];

    if (i >= operations_data.size()) break;
    int boundary_size = static_cast<int>(operations_data[i++]);

    std::vector<int> boundary;
    boundary.reserve(boundary_size);

    for (int j = 0; j < boundary_size && i < operations_data.size(); ++j) {
      boundary.push_back(static_cast<int>(operations_data[i++]));
    }

    operations.emplace_back(op_type, cell_id, std::move(boundary), dimension, filtration);
  }

  // Compute filtered persistence
  auto bars = computeFilteredZigzagPersistenceFast(operations);

  // Convert to JavaScript array
  val result = val::array();
  for (const auto& bar : bars) {
    val bar_obj = val::object();
    bar_obj.set("dimension", bar.dimension);
    bar_obj.set("birth", bar.birth_value);
    // Handle infinity properly for JavaScript
    if (std::isinf(bar.death_value)) {
      bar_obj.set("death", val::global("Infinity"));
    } else {
      bar_obj.set("death", bar.death_value);
    }
    result.call<void>("push", bar_obj);
  }

  return result;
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
// Rips complexes (points or matrix) and explicit complexes are built by the
// Rust core (rust/tda-core/src/complex) without a simplex tree, in the
// documented order (value, dimension, colex); the other builders still go
// through GUDHI's simplex tree (its order: value, then reverse lexicographic).
// Fused (*Pipeline): build + persistence in one call on the builder's own
// complex; the complex leaves wasm only when with_simplices is true.
// Handles (*Handle + complexHandle*): the complex stays in wasm under an
// integer id until complexHandleFree(id).

namespace flatabi {

using emscripten::val;

/// Marks an exception thrown by the persistence stage of a fused or handle
/// call, so the wrapper can report it under the same prefix the two-call path
/// uses ("Persistence computation failed: ...").
constexpr const char* kPersistenceStage = "[persistence] ";

template <typename T>
val copyOut(const std::vector<T>& v) {
  return val(emscripten::typed_memory_view(v.size(), v.data())).call<val>("slice");
}

std::vector<double> doublesIn(const val& array) {
  return emscripten::convertJSArrayToNumberVector<double>(array);
}

/// The simplex tree in filtration order, same order and same per-simplex
/// vertex order as extractSimplexData, as three typed arrays.
val simplicesOf(const SimplexTree& simplex_tree) {
  const auto& range = simplex_tree.filtration_simplex_range();
  std::size_t total_vertices = 0;
  for (const auto& f_simplex : range) {
    total_vertices += static_cast<std::size_t>(simplex_tree.dimension(f_simplex) + 1);
  }
  std::vector<std::int32_t> vertices;
  std::vector<std::uint32_t> offsets;
  std::vector<double> filtrations;
  vertices.reserve(total_vertices);
  offsets.reserve(range.size() + 1);
  filtrations.reserve(range.size());
  offsets.push_back(0);
  for (const auto& f_simplex : range) {
    for (const auto vertex : simplex_tree.simplex_vertex_range(f_simplex)) {
      vertices.push_back(static_cast<std::int32_t>(vertex));
    }
    offsets.push_back(static_cast<std::uint32_t>(vertices.size()));
    filtrations.push_back(simplex_tree.filtration(f_simplex));
  }
  val out = val::object();
  out.set("vertices", copyOut(vertices));
  out.set("offsets", copyOut(offsets));
  out.set("filtrations", copyOut(filtrations));
  return out;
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

/// The two-call path before the flat API rebuilt the tree from the emitted
/// list with insert_simplex_and_subfaces, which LOWERS any face whose value
/// exceeds one of its cofaces' (it never raises one): the persistence it
/// reported was that of f'(t) = min over cofaces-or-self of f (computePersistence
/// now refuses such a list).
/// Builders whose values come from separate per-simplex geometry (Čech MEB
/// radii) emit 1-ulp violations, so the fused/handle paths apply the same
/// lowering to the builder's own tree, top dimension down, and restore the raw
/// values afterwards so a handle's simplices() still match the builder output.
class LowerToCofaceMinimum {
 public:
  explicit LowerToCofaceMinimum(SimplexTree& simplex_tree) : tree_(simplex_tree) {
    const int top = tree_.dimension();
    if (top < 1) return;
    std::vector<std::vector<SimplexTree::Simplex_handle>> by_dimension(
        static_cast<std::size_t>(top) + 1);
    for (auto sh : tree_.complex_simplex_range()) {
      by_dimension[static_cast<std::size_t>(tree_.dimension(sh))].push_back(sh);
    }
    for (int d = top; d >= 1; --d) {
      for (auto sh : by_dimension[static_cast<std::size_t>(d)]) {
        const double value = tree_.filtration(sh);
        for (auto facet : tree_.boundary_simplex_range(sh)) {
          const double facet_value = tree_.filtration(facet);
          if (facet_value > value) {
            changed_.emplace_back(facet, facet_value);
            tree_.assign_filtration(facet, value);
          }
        }
      }
    }
    if (!changed_.empty()) tree_.clear_filtration();
  }
  ~LowerToCofaceMinimum() {
    if (changed_.empty()) return;
    // Restore in reverse so a face lowered twice gets its original value back.
    for (auto it = changed_.rbegin(); it != changed_.rend(); ++it) {
      tree_.assign_filtration(it->first, it->second);
    }
    tree_.clear_filtration();
  }
  LowerToCofaceMinimum(const LowerToCofaceMinimum&) = delete;
  LowerToCofaceMinimum& operator=(const LowerToCofaceMinimum&) = delete;

 private:
  SimplexTree& tree_;
  std::vector<std::pair<SimplexTree::Simplex_handle, double>> changed_;
};

val pairsOfTree(SimplexTree& simplex_tree, int coeff_field) {
  try {
    const LowerToCofaceMinimum lowered(simplex_tree);
    return pairsOf(persistencePairsOfTree(simplex_tree, coeff_field));
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string(kPersistenceStage) + error.what());
  }
}

/// A bulk complex (weighted alpha, Delaunay–Čech) in GUDHI's filtration
/// order, same layout as simplicesOf.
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
  try {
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
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string(kPersistenceStage) + error.what());
  }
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
  try {
    const std::vector<tdageom::DiagramPair> pairs = diagramOf(complex, coeff_field);
    std::vector<double> flat;
    flat.reserve(pairs.size() * 3);
    for (const auto& pair : pairs) {
      flat.push_back(static_cast<double>(pair.dimension));
      flat.push_back(pair.birth);
      flat.push_back(pair.death);
    }
    return copyOut(flat);
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string(kPersistenceStage) + error.what());
  }
}

// ---- per-builder extras ---------------------------------------------------

SimplexTree& treeOf(SimplexTree& tree) { return tree; }
SimplexTree& treeOf(KFoldTree& built) { return built.tree; }
SimplexTree& treeOf(BoxTree& built) { return built.tree; }

void addExtras(val&, const SimplexTree&, bool) {}

void addExtras(val& out, const KFoldTree& built, bool) {
  const auto& subsets = built.complex.mosaic_vertices;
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
  const auto& d = built.complex.diagnostics;
  out.set("numMosaicCells", static_cast<double>(d.num_mosaic_cells));
  out.set("numOctahedra", static_cast<double>(d.num_octahedra));
  out.set("numTopRhomboids", static_cast<double>(d.num_top_rhomboids));
  out.set("numClampedCells", static_cast<double>(d.clamped_cells));
  out.set("numExactSignFallbacks", static_cast<double>(d.exact_sign_fallbacks));
  out.set("numIntervalAnomalies", static_cast<double>(d.interval_anomalies));
  out.set("usedExactFallback", d.used_exact_fallback);
  out.set("squaredRadiusBound", d.squared_radius_bound);
}

void addExtras(val& out, const BoxTree& built, bool include_box_extents) {
  const auto& f = built.filtration;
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

// ---- the three result shapes ----------------------------------------------

template <typename Built>
val flatResult(Built built, bool extra_flag = false) {
  val out = simplicesOf(treeOf(built));
  addExtras(out, built, extra_flag);
  return out;
}

template <typename Built>
val pipelineResult(Built built, int coeff_field, bool with_simplices,
                   bool extra_flag = false) {
  val out = val::object();
  addExtras(out, built, extra_flag);
  SimplexTree& simplex_tree = treeOf(built);
  if (with_simplices) out.set("simplices", simplicesOf(simplex_tree));
  if (simplex_tree.num_simplices() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", pairsOfTree(simplex_tree, coeff_field));
  return out;
}

/// What a handle keeps in the wasm heap: the builder's simplex tree, the bulk
/// complex and its order (weighted alpha, Delaunay–Čech), or a Rust complex
/// (Rips).
using HeldComplex = std::variant<SimplexTree, BulkComplex, rustcore::Complex>;

std::unordered_map<int, std::unique_ptr<HeldComplex>>& handleRegistry() {
  static std::unordered_map<int, std::unique_ptr<HeldComplex>> registry;
  return registry;
}
int g_next_handle = 1;

HeldComplex& held(int id) {
  auto& registry = handleRegistry();
  const auto it = registry.find(id);
  if (it == registry.end()) {
    throw std::invalid_argument("complex handle " + std::to_string(id) +
                                " is unknown or has been freed");
  }
  return *it->second;
}

val registerHandle(val out, std::unique_ptr<HeldComplex> complex, double num_simplices) {
  const int id = g_next_handle++;
  handleRegistry().emplace(id, std::move(complex));
  out.set("id", id);
  out.set("numSimplices", num_simplices);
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

val bulkHandleResult(BulkComplex built) {
  auto complex = std::make_unique<HeldComplex>(std::in_place_type<BulkComplex>, std::move(built));
  const double num_simplices = static_cast<double>(std::get<BulkComplex>(*complex).size());
  return registerHandle(val::object(), std::move(complex), num_simplices);
}

template <typename Built>
val handleResult(Built built, bool extra_flag = false) {
  val out = val::object();
  addExtras(out, built, extra_flag);
  SimplexTree& simplex_tree = treeOf(built);
  const double num_simplices = static_cast<double>(simplex_tree.num_simplices());
  return registerHandle(
      out, std::make_unique<HeldComplex>(std::in_place_type<SimplexTree>, std::move(simplex_tree)),
      num_simplices);
}

}  // namespace flatabi

// ---- builders: flat / pipeline / handle -----------------------------------
// Same validation and same tree construction as the legacy entry points (they
// share build*Tree); only the input copy and the result shape differ.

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

emscripten::val ripsPipelineOf(rustcore::Complex complex, int coeff_field, bool with_simplices) {
  emscripten::val out = emscripten::val::object();
  if (with_simplices) out.set("simplices", flatabi::simplicesOf(complex));
  if (complex.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", flatabi::pairsOf(complex, coeff_field));
  return out;
}

emscripten::val ripsHandleOf(rustcore::Complex complex) {
  const double num_simplices = static_cast<double>(complex.size());
  return flatabi::registerHandle(
      emscripten::val::object(),
      std::make_unique<flatabi::HeldComplex>(std::in_place_type<rustcore::Complex>, std::move(complex)),
      num_simplices);
}

}  // namespace

/// The Vietoris-Rips complex of a point cloud (rust/tda-core/src/complex/flag.rs):
/// GUDHI's simplices and value bits, in the documented order.
emscripten::val ripsComplexFlat(const emscripten::val& points, int dimension,
                                double max_edge_length, int max_simplex_dimension) {
  rustcore::Complex complex = ripsFromPoints(points, dimension, max_edge_length, max_simplex_dimension);
  return flatabi::simplicesOf(complex);
}
emscripten::val ripsPipeline(const emscripten::val& points, int dimension,
                             double max_edge_length, int max_simplex_dimension,
                             int coeff_field, bool with_simplices) {
  return ripsPipelineOf(ripsFromPoints(points, dimension, max_edge_length, max_simplex_dimension),
                        coeff_field, with_simplices);
}
emscripten::val ripsHandle(const emscripten::val& points, int dimension,
                           double max_edge_length, int max_simplex_dimension) {
  return ripsHandleOf(ripsFromPoints(points, dimension, max_edge_length, max_simplex_dimension));
}
/// The Vietoris-Rips complex of a dense distance matrix (strict lower triangle).
emscripten::val ripsComplexFromMatrixFlat(const emscripten::val& matrix, int num_points,
                                          double max_edge_length, int max_simplex_dimension) {
  rustcore::Complex complex = ripsFromMatrix(matrix, num_points, max_edge_length, max_simplex_dimension);
  return flatabi::simplicesOf(complex);
}
// Weighted alpha: same validation and same complex as the legacy entry
// point (buildWeightedAlpha3D), same result shapes as the tree builders.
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
emscripten::val weightedAlphaHandle(const emscripten::val& coords,
                                    double max_squared_radius) {
  return flatabi::bulkHandleResult(
      buildWeightedAlpha3D(flatabi::doublesIn(coords), max_squared_radius));
}

emscripten::val kFoldCoverComplexFlat(const emscripten::val& points, int k,
                                      double max_squared_radius, int max_simplex_dim) {
  return flatabi::flatResult(buildKFoldTree(flatabi::doublesIn(points), k,
                                            max_squared_radius, max_simplex_dim));
}
emscripten::val kFoldCoverPipeline(const emscripten::val& points, int k,
                                   double max_squared_radius, int max_simplex_dim,
                                   int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildKFoldTree(flatabi::doublesIn(points), k, max_squared_radius, max_simplex_dim),
      coeff_field, with_simplices);
}
emscripten::val kFoldCoverHandle(const emscripten::val& points, int k,
                                 double max_squared_radius, int max_simplex_dim) {
  return flatabi::handleResult(buildKFoldTree(flatabi::doublesIn(points), k,
                                              max_squared_radius, max_simplex_dim));
}

emscripten::val cechComplexFlat(const emscripten::val& points, int dimension,
                                double max_radius, int max_simplex_dimension) {
  return flatabi::flatResult(buildCechTree(flatabi::doublesIn(points), dimension,
                                           max_radius, max_simplex_dimension));
}
// The Čech Pipeline and Handle: the Delaunay–Čech complex for points in
// dimension 1 to 3 (same diagram, a far smaller complex), the full Čech
// complex above.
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
      buildCechTree(pts, dimension, max_radius, max_simplex_dimension), coeff_field,
      with_simplices);
}
emscripten::val cechHandle(const emscripten::val& points, int dimension,
                           double max_radius, int max_simplex_dimension) {
  std::vector<double> pts = flatabi::doublesIn(points);
  if (dimension >= 1 && dimension <= 3) {
    return flatabi::bulkHandleResult(
        buildCechAsDelaunayCech(pts, dimension, max_radius, max_simplex_dimension));
  }
  return flatabi::handleResult(buildCechTree(pts, dimension, max_radius, max_simplex_dimension));
}

emscripten::val delaunayCechComplexFlat(const emscripten::val& points, int dimension,
                                        double max_radius, int max_simplex_dimension) {
  return flatabi::simplicesOf(buildDelaunayCech(flatabi::doublesIn(points), dimension,
                                                max_radius, max_simplex_dimension));
}
emscripten::val delaunayCechPipeline(const emscripten::val& points, int dimension,
                                     double max_radius, int max_simplex_dimension,
                                     int coeff_field, bool with_simplices) {
  return flatabi::bulkPipelineResult(
      buildDelaunayCech(flatabi::doublesIn(points), dimension, max_radius,
                        max_simplex_dimension),
      coeff_field, with_simplices);
}
emscripten::val delaunayCechHandle(const emscripten::val& points, int dimension,
                                   double max_radius, int max_simplex_dimension) {
  return flatabi::bulkHandleResult(buildDelaunayCech(flatabi::doublesIn(points), dimension,
                                                     max_radius, max_simplex_dimension));
}

emscripten::val ellipsoidRipsComplexFlat(const emscripten::val& points, int dimension,
                                         int neighborhood_size, double axes_ratio,
                                         int max_simplex_dimension, double max_filtration) {
  return flatabi::flatResult(buildEllipsoidRipsTree(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}
emscripten::val ellipsoidRipsPipeline(const emscripten::val& points, int dimension,
                                      int neighborhood_size, double axes_ratio,
                                      int max_simplex_dimension, double max_filtration,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildEllipsoidRipsTree(flatabi::doublesIn(points), dimension, neighborhood_size,
                             axes_ratio, max_simplex_dimension, max_filtration),
      coeff_field, with_simplices);
}
emscripten::val ellipsoidRipsHandle(const emscripten::val& points, int dimension,
                                    int neighborhood_size, double axes_ratio,
                                    int max_simplex_dimension, double max_filtration) {
  return flatabi::handleResult(buildEllipsoidRipsTree(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}

emscripten::val ellipsoidCechComplexFlat(const emscripten::val& points, int dimension,
                                         int neighborhood_size, double axes_ratio,
                                         int max_simplex_dimension, double max_filtration) {
  return flatabi::flatResult(buildEllipsoidCechTree(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}
emscripten::val ellipsoidCechPipeline(const emscripten::val& points, int dimension,
                                      int neighborhood_size, double axes_ratio,
                                      int max_simplex_dimension, double max_filtration,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildEllipsoidCechTree(flatabi::doublesIn(points), dimension, neighborhood_size,
                             axes_ratio, max_simplex_dimension, max_filtration),
      coeff_field, with_simplices);
}
emscripten::val ellipsoidCechHandle(const emscripten::val& points, int dimension,
                                    int neighborhood_size, double axes_ratio,
                                    int max_simplex_dimension, double max_filtration) {
  return flatabi::handleResult(buildEllipsoidCechTree(
      flatabi::doublesIn(points), dimension, neighborhood_size, axes_ratio,
      max_simplex_dimension, max_filtration));
}

emscripten::val wingComplexFlat(const emscripten::val& points2d, double q, double theta,
                                const emscripten::val& normals_or_k,
                                int max_simplex_dimension, double max_eps) {
  return flatabi::flatResult(buildWingTree(flatabi::doublesIn(points2d), q, theta,
                                           flatabi::doublesIn(normals_or_k),
                                           max_simplex_dimension, max_eps));
}
emscripten::val wingPipeline(const emscripten::val& points2d, double q, double theta,
                             const emscripten::val& normals_or_k,
                             int max_simplex_dimension, double max_eps,
                             int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildWingTree(flatabi::doublesIn(points2d), q, theta,
                    flatabi::doublesIn(normals_or_k), max_simplex_dimension, max_eps),
      coeff_field, with_simplices);
}
emscripten::val wingHandle(const emscripten::val& points2d, double q, double theta,
                           const emscripten::val& normals_or_k,
                           int max_simplex_dimension, double max_eps) {
  return flatabi::handleResult(buildWingTree(flatabi::doublesIn(points2d), q, theta,
                                             flatabi::doublesIn(normals_or_k),
                                             max_simplex_dimension, max_eps));
}

emscripten::val boxFiltrationFlat(const emscripten::val& points, int dimension,
                                  double step_size, double alpha, int max_steps,
                                  int max_simplex_dim, bool include_box_extents) {
  return flatabi::flatResult(
      buildBoxTree(flatabi::doublesIn(points), dimension, step_size, alpha, max_steps,
                   max_simplex_dim),
      include_box_extents);
}
emscripten::val boxFiltrationPipeline(const emscripten::val& points, int dimension,
                                      double step_size, double alpha, int max_steps,
                                      int max_simplex_dim, bool include_box_extents,
                                      int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildBoxTree(flatabi::doublesIn(points), dimension, step_size, alpha, max_steps,
                   max_simplex_dim),
      coeff_field, with_simplices, include_box_extents);
}
emscripten::val boxFiltrationHandle(const emscripten::val& points, int dimension,
                                    double step_size, double alpha, int max_steps,
                                    int max_simplex_dim, bool include_box_extents) {
  return flatabi::handleResult(
      buildBoxTree(flatabi::doublesIn(points), dimension, step_size, alpha, max_steps,
                   max_simplex_dim),
      include_box_extents);
}

// Euclidean witness complex: flat result only (typed arrays are its primary
// form; there is no object form any more).
emscripten::val euclideanWitnessComplexFlat(const emscripten::val& points, int dimension,
                                            int num_landmarks, double max_alpha_square,
                                            int max_simplex_dimension) {
  return flatabi::flatResult(buildWitnessTree(flatabi::doublesIn(points), dimension,
                                              num_landmarks, max_alpha_square,
                                              max_simplex_dimension));
}

// ---- handles ---------------------------------------------------------------

emscripten::val complexHandleSimplices(int id) {
  return std::visit([](auto& complex) { return flatabi::simplicesOf(complex); },
                    flatabi::held(id));
}
emscripten::val complexHandlePersistence(int id, int coeff_field) {
  flatabi::HeldComplex& complex = flatabi::held(id);
  emscripten::val out = emscripten::val::object();
  if (auto* simplex_tree = std::get_if<SimplexTree>(&complex)) {
    if (simplex_tree->num_simplices() == 0) {
      out.set("empty", true);
      return out;
    }
    out.set("pairs", flatabi::pairsOfTree(*simplex_tree, coeff_field));
    return out;
  }
  if (auto* rust = std::get_if<rustcore::Complex>(&complex)) {
    if (rust->size() == 0) {
      out.set("empty", true);
      return out;
    }
    out.set("pairs", flatabi::pairsOf(*rust, coeff_field));
    return out;
  }
  const BulkComplex& bulk = std::get<BulkComplex>(complex);
  if (bulk.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", flatabi::pairsOf(bulk, coeff_field));
  return out;
}
bool complexHandleFree(int id) { return flatabi::handleRegistry().erase(id) > 0; }
int complexHandleCount() { return static_cast<int>(flatabi::handleRegistry().size()); }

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
                                                 filtrations.size()));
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

/// Betti numbers at `value`: the persistence of the subcomplex of the
/// simplices valued <= value (a prefix of the documented order), counted
/// per dimension. Uint32Array of length (top dimension of that subcomplex)
/// + 1; empty when no simplex is <= value.
emscripten::val bettiNumbersFlat(const emscripten::val& vertices_in,
                                 const emscripten::val& offsets_in,
                                 const emscripten::val& filtrations_in,
                                 double value, int coeff_field) {
  tdageom::validate_coefficient_field(coeff_field);
  rustcore::Complex complex = explicitComplex(vertices_in, offsets_in, filtrations_in);
  std::vector<std::uint32_t> betti;
  if (complex.size() > 0) {
    complex.prepare(false, true);
    const TdaComplexView v = complex.view();
    const std::size_t count =
        static_cast<std::size_t>(std::upper_bound(v.values, v.values + v.len, value) - v.values);
    int top = -1;
    for (std::size_t k = 0; k < count; ++k) top = std::max(top, static_cast<int>(v.dims[k]));
    betti.assign(static_cast<std::size_t>(top + 1), 0);
    if (count > 0) {
      for (const auto& pair : flatabi::diagramOf(complex, coeff_field, count)) {
        if (std::isinf(pair.death)) ++betti[static_cast<std::size_t>(pair.dimension)];
      }
    }
  }
  return flatabi::copyOut(betti);
}

/// Betti curves on a grid from ONE persistence computation: for each
/// dimension d (0 .. top dimension) and grid value t, the number of pairs of
/// dimension d with birth <= t < death, by binary search in the sorted
/// births and deaths (O((pairs + grid) log pairs)). Uint32Array of
/// (top + 1) * grid.length, dimension-major.
emscripten::val bettiCurveFlat(const emscripten::val& vertices_in,
                               const emscripten::val& offsets_in,
                               const emscripten::val& filtrations_in,
                               const emscripten::val& grid_in, int coeff_field) {
  tdageom::validate_coefficient_field(coeff_field);
  rustcore::Complex complex = explicitComplex(vertices_in, offsets_in, filtrations_in);
  if (complex.size() == 0) {
    throw std::invalid_argument("Cannot compute Betti curve from empty simplicial complex");
  }
  const std::vector<double> grid = flatabi::doublesIn(grid_in);
  const std::vector<tdageom::DiagramPair> pairs = flatabi::diagramOf(complex, coeff_field);
  const TdaComplexView v = complex.view();
  int top = 0;
  for (std::size_t k = 0; k < v.len; ++k) top = std::max(top, static_cast<int>(v.dims[k]));
  const std::size_t dims = static_cast<std::size_t>(top) + 1;
  std::vector<std::vector<double>> births(dims), deaths(dims);
  for (const auto& pair : pairs) {
    births[static_cast<std::size_t>(pair.dimension)].push_back(pair.birth);
    if (!std::isinf(pair.death)) deaths[static_cast<std::size_t>(pair.dimension)].push_back(pair.death);
  }
  std::vector<std::uint32_t> out(dims * grid.size(), 0);
  for (std::size_t d = 0; d < dims; ++d) {
    std::sort(births[d].begin(), births[d].end());
    std::sort(deaths[d].begin(), deaths[d].end());
    for (std::size_t i = 0; i < grid.size(); ++i) {
      const double t = grid[i];
      const auto born = std::upper_bound(births[d].begin(), births[d].end(), t) - births[d].begin();
      const auto dead = std::upper_bound(deaths[d].begin(), deaths[d].end(), t) - deaths[d].begin();
      out[d * grid.size() + i] = static_cast<std::uint32_t>(born - dead);
    }
  }
  return flatabi::copyOut(out);
}

/// Every cell of the T-construction cubical complex (values on the top
/// cells, dimensions[0] the fastest axis), by the Rust core: GUDHI's cells,
/// values and order (value, dimension, bitmap position).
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
/// volumes over Z/coeff_field), every other dimension to GUDHI's bitmap.
/// Same multiset of pairs as GUDHI's bitmap on every grid; the order is the
/// engine's own.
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
  return flatabi::pairsOf(gudhiCubicalPersistence(dims, values, coeff_field));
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

} // namespace gudhi_wasm

//=============================================================================
// EMSCRIPTEN BINDINGS
//=============================================================================


EMSCRIPTEN_BINDINGS(gudhi_comprehensive_module) {
  using namespace emscripten;
  using namespace gudhi_wasm;

  // SimplexData - use class_ to expose constructor
  class_<SimplexData>("SimplexData")
    .constructor<>()
    .property("vertices", &SimplexData::vertices)
    .property("filtration", &SimplexData::filtration);

  // PersistencePair
  value_object<PersistencePair>("PersistencePair")
    .field("dimension", &PersistencePair::dimension)
    .field("birth", &PersistencePair::birth)
    .field("death", &PersistencePair::death);

  // SimplexPair - use class_ to expose constructor
  class_<SimplexPair>("SimplexPair")
    .constructor<>()
    .property("dimension", &SimplexPair::dimension)
    .property("birth_simplex", &SimplexPair::birth_simplex)
    .property("death_simplex", &SimplexPair::death_simplex)
    .property("birth_time", &SimplexPair::birth_time)
    .property("death_time", &SimplexPair::death_time);


  // Vectors
  register_vector<int>("VectorInt");
  register_vector<std::vector<int>>("VectorVectorInt");
  register_vector<unsigned>("VectorUnsigned");
  register_vector<double>("VectorDouble");
  register_vector<SimplexData>("VectorSimplexData");
  register_vector<PersistencePair>("VectorPersistencePair");
  register_vector<SimplexPair>("VectorSimplexPair");

#ifdef TDA_WASM_COVERAGE
  register_vector<unsigned char>("VectorUnsignedChar");
  function("getCoverageProfile", &getCoverageProfile);
#endif

  // Alpha complex as embind objects, for the bundled demos (the class uses weightedAlphaComplexFlat)
  function("computeWeightedAlphaComplex3D", &computeWeightedAlphaComplex3D);

  // Rips persistence with representatives (cycles or cocycles; the Rust core;
  // the complex itself is ripsComplexFlat)
  function("ripsRepresentativesFlat", &ripsRepresentativesFlat);
  function("ripsRepresentativesFromDistanceMatrixFlat", &ripsRepresentativesFromDistanceMatrixFlat);

  // Čech Complex
  function("computeCechComplex", &computeCechComplex);
  // Delaunay–Čech Complex (points in dimension 1 to 3; the Čech diagram)
  function("computeDelaunayCechComplex", &computeDelaunayCechComplex);

  // Ellipsoid geometry (the ellipsoids both ellipsoid complexes fit)
  function("computeEllipsoidGeometry", &computeEllipsoidGeometry);
  // Ellipsoidal Čech Complex (a TRUE NERVE: ellipsoids are convex, so the cover
  // is good and the nerve lemma applies at every radius)
  function("computeEllipsoidCechComplex", &computeEllipsoidCechComplex);
  // Wing geometry (the wings computeWingComplex builds)
  function("computeWingGeometry", &computeWingGeometry);

  // Euclidean Witness Complex (weak witness variant only), typed arrays
  function("euclideanWitnessComplexFlat", &euclideanWitnessComplexFlat);

  // Persistent Homology
  function("filterByLifetime", &filterByLifetime);
  function("getPersistencePairsByDimension", &getPersistencePairsByDimension);
  function("getEssentialPairs", &getEssentialPairs);

  // New Persistent Cohomology Methods
  function("computePersistentBettiNumbers", &computePersistentBettiNumbers);
  function("computePersistentBettiNumber", &computePersistentBettiNumber);
  function("outputDiagram", &outputDiagram);
  function("getPersistentPairs", &getPersistentPairs);
  function("volumeOptimalCycleFlat", &volumeOptimalCycleFlat);
  function("volumeOptimalCyclesFlat", &volumeOptimalCyclesFlat);

  // Diagram distances (Rust core, exact) and the retained greedy approximation
  function("bottleneckDistanceFlat", &bottleneckDistanceFlat);
  function("wassersteinDistanceFlat", &wassersteinDistanceFlat);
  function("computeWassersteinDistanceGreedy", &computeWassersteinDistanceGreedy);
  function("computeWassersteinDistanceForDimensionGreedy", &computeWassersteinDistanceForDimensionGreedy);

  // Persistence Representations
  function("computePersistenceLandscape", &computePersistenceLandscape);
  function("computePersistenceImage", &computePersistenceImage);

  // Zigzag Persistence Data Structures
  value_object<ZigzagBar>("ZigzagBar")
    .field("dimension", &ZigzagBar::dimension)
    .field("birth_index", &ZigzagBar::birth_index)
    .field("death_index", &ZigzagBar::death_index);

  value_object<FilteredZigzagBar>("FilteredZigzagBar")
    .field("dimension", &FilteredZigzagBar::dimension)
    .field("birth_value", &FilteredZigzagBar::birth_value)
    .field("death_value", &FilteredZigzagBar::death_value);

  value_object<ZigzagOperation>("ZigzagOperation")
    .field("op_type", &ZigzagOperation::op_type)
    .field("cell_id", &ZigzagOperation::cell_id)
    .field("boundary", &ZigzagOperation::boundary)
    .field("dimension", &ZigzagOperation::dimension)
    .field("filtration", &ZigzagOperation::filtration);

  register_vector<ZigzagBar>("VectorZigzagBar");
  register_vector<FilteredZigzagBar>("VectorFilteredZigzagBar");
  register_vector<ZigzagOperation>("VectorZigzagOperation");

  // Zigzag Persistence Functions
  function("computeZigzagPersistence", &computeZigzagPersistence);
  function("computeFilteredZigzagPersistence", &computeFilteredZigzagPersistence);
  function("computeZigzagPersistenceFromFlat", &computeZigzagPersistenceFromFlat);
  function("computeFilteredZigzagPersistenceFromFlat", &computeFilteredZigzagPersistenceFromFlat);
  function("computeZigzagPersistenceFastFromFlat", &computeZigzagPersistenceFastFromFlat);
  function("computeFilteredZigzagPersistenceFastFromFlat",
           &computeFilteredZigzagPersistenceFastFromFlat);
  function("createInsertOperation", &createInsertOperation);
  function("createRemoveOperation", &createRemoveOperation);

  // Flat typed-array ABI
  function("ripsComplexFlat", &ripsComplexFlat);
  function("ripsComplexFromMatrixFlat", &ripsComplexFromMatrixFlat);
  function("ripsPipeline", &ripsPipeline);
  function("ripsHandle", &ripsHandle);
  function("weightedAlphaComplexFlat", &weightedAlphaComplexFlat);
  function("weightedAlphaPipeline", &weightedAlphaPipeline);
  function("weightedAlphaHandle", &weightedAlphaHandle);
  function("kFoldCoverComplexFlat", &kFoldCoverComplexFlat);
  function("kFoldCoverPipeline", &kFoldCoverPipeline);
  function("kFoldCoverHandle", &kFoldCoverHandle);
  function("cechComplexFlat", &cechComplexFlat);
  function("cechPipeline", &cechPipeline);
  function("cechHandle", &cechHandle);
  function("delaunayCechComplexFlat", &delaunayCechComplexFlat);
  function("delaunayCechPipeline", &delaunayCechPipeline);
  function("delaunayCechHandle", &delaunayCechHandle);
  function("ellipsoidRipsComplexFlat", &ellipsoidRipsComplexFlat);
  function("ellipsoidRipsPipeline", &ellipsoidRipsPipeline);
  function("ellipsoidRipsHandle", &ellipsoidRipsHandle);
  function("ellipsoidCechComplexFlat", &ellipsoidCechComplexFlat);
  function("ellipsoidCechPipeline", &ellipsoidCechPipeline);
  function("ellipsoidCechHandle", &ellipsoidCechHandle);
  function("wingComplexFlat", &wingComplexFlat);
  function("wingPipeline", &wingPipeline);
  function("wingHandle", &wingHandle);
  function("boxFiltrationFlat", &boxFiltrationFlat);
  function("boxFiltrationPipeline", &boxFiltrationPipeline);
  function("boxFiltrationHandle", &boxFiltrationHandle);
  function("complexHandleSimplices", &complexHandleSimplices);
  function("complexHandlePersistence", &complexHandlePersistence);
  function("complexHandleFree", &complexHandleFree);
  function("complexHandleCount", &complexHandleCount);
  function("persistenceFlat", &persistenceFlat);
  function("bettiNumbersFlat", &bettiNumbersFlat);
  function("bettiCurveFlat", &bettiCurveFlat);
  function("cubicalComplexFlat", &cubicalComplexFlat);
  function("cubicalPersistenceFlat", &cubicalPersistenceFlat);
  function("cubicalVertexPersistenceFlat", &cubicalVertexPersistenceFlat);

  function("ripsPersistenceFlat", &ripsPersistenceFlat);
  function("ripsPersistenceFromDistanceMatrixFlat", &ripsPersistenceFromDistanceMatrixFlat);
}
