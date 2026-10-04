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

// Permissive geometry module (no CGAL): weighted alpha, Čech, bottleneck,
// Rips-type ellipsoid, Euclidean weak witness complex, the 2D wing complex
// (flag / Rips-type), the k-fold cover (order-k Delaunay mosaic), and the box
// filtration (a nerve, by the Helly property of boxes).
#include "geom/alpha_complex.hpp"
#include "geom/bottleneck.hpp"
#include "geom/box_filtration.hpp"
#include "geom/cech_complex.hpp"
#include "geom/ellipsoid_cech.hpp"
#include "geom/ellipsoid_complex.hpp"
#include "geom/kfold_cover.hpp"
#include "geom/twist_persistence.hpp"
#include "geom/witness_complex.hpp"
#include "geom/wing_complex.hpp"
#include "geom/vertex_cubical_persistence.hpp"
#include "geom/volume_optimal_cycle.hpp"
#include "geom/zigzag_fast.hpp"

// GUDHI includes (MIT-licensed, CGAL-free subset)
#include <gudhi/Simplex_tree.h>
#include <gudhi/Persistent_cohomology.h>
#include <gudhi/distance_functions.h>
#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_base.h>
#include <gudhi/Rips_complex.h>

// Hera optimal-transport Wasserstein (vendored, BSD-3 subset).
#include <hera/wasserstein.h>

// Force std::unordered_map instead of boost::unordered_flat_map for Emscripten compatibility
// boost::unordered_flat_map has memory issues with Emscripten's memmove implementation
#ifdef BOOST_VERSION
#undef BOOST_VERSION
#endif
#define BOOST_VERSION 108000  // Pretend we have Boost < 1.81 to use std::unordered_map
#include <gudhi/filtered_zigzag_persistence.h>

#include <emscripten/bind.h>
#include <emscripten/val.h>

#include "ripser_lib.hpp"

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

/// A JS array or typed array of numbers as doubles (one bulk copy).
inline std::vector<double> doubles(const emscripten::val& array) {
  return emscripten::convertJSArrayToNumberVector<double>(array);
}

/// Non-negative integer arguments arrive as int from embind; the C ABI takes u32.
inline std::uint32_t u32(int value, const char* name) {
  if (value < 0) throw std::invalid_argument(std::string(name) + " must be non-negative");
  return static_cast<std::uint32_t>(value);
}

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

/// The weighted alpha complex as every alpha entry point uses it: the
/// builder's bulk arrays (src/geom/alpha_complex.hpp) and, over the simplices
/// at or below the cutoff, the order GUDHI's simplex tree lists them in. The
/// object, flat, fused and handle forms all read this; none builds a simplex
/// tree, and persistence runs the reducer in src/geom/twist_persistence.hpp,
/// which lists the same pairs as GUDHI's cohomology on that tree did.
struct WeightedAlpha3D {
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
WeightedAlpha3D buildWeightedAlpha3D(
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
  WeightedAlpha3D built;
  built.filtration = tdageom::weighted_alpha_filtration_3d(coords);
  built.order = tdageom::gudhi_filtration_order(built.filtration, threshold);
  return built;
}

std::vector<SimplexData> computeWeightedAlphaComplex3D(
    const std::vector<double>& coords,
    double max_squared_radius = 0.0) {
  const WeightedAlpha3D built = buildWeightedAlpha3D(coords, max_squared_radius);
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

//=============================================================================
// K-FOLD COVER COMPLEX (order-k Delaunay mosaic + squared radius function)
//=============================================================================

/// Result of computeKFoldCoverComplex: the simplex stream plus the mapping
/// from mosaic vertex id to the k-subset of input points it stands for, plus
/// the builder's numerical diagnostics.
struct KFoldCoverData {
  std::vector<SimplexData> simplices;
  /// mosaicVertices[i] is the sorted k-subset of input point indices whose
  /// order-k Voronoi domain is dual to mosaic vertex i.
  std::vector<std::vector<int>> mosaicVertices;
  /// Counts are std::size_t, not int, so that they cannot wrap silently on a
  /// large mosaic. (In wasm32 that is 32 bits, which no mosaic that fits in the
  /// heap can exhaust; embind maps it to a JS number either way.)
  std::size_t numMosaicCells = 0;
  std::size_t numOctahedra = 0;
  std::size_t numTopRhomboids = 0;
  /// Mosaic cells whose squared radius exceeded the scale-aware degeneracy
  /// bound and therefore came out as +Infinity, counted over all radii. See
  /// the degeneracy policy in src/geom/kfold_cover.hpp.
  std::size_t numClampedCells = 0;
  /// A_I side tests that needed exact arithmetic.
  std::size_t numExactSignFallbacks = 0;
  /// Interval anomalies; must be 0 for input in general position.
  std::size_t numIntervalAnomalies = 0;
  /// True when the level sweep could not be certified (input cospherical to
  /// within double precision) and the exact enumeration built the mosaic.
  bool usedExactFallback = false;
  double squaredRadiusBound = 0.0;

  KFoldCoverData() noexcept = default;
  KFoldCoverData(const KFoldCoverData&) = default;
  KFoldCoverData(KFoldCoverData&&) noexcept = default;
  KFoldCoverData& operator=(const KFoldCoverData&) = default;
  KFoldCoverData& operator=(KFoldCoverData&&) noexcept = default;
  ~KFoldCoverData() = default;
};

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
/// The k-fold simplex tree plus the mosaic/diagnostics the
/// legacy KFoldCoverData carries. `complex.simplices` is dropped once the tree
/// holds them.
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

KFoldCoverData computeKFoldCoverComplex(
    const std::vector<double>& points,
    int k,
    double max_squared_radius,
    int max_simplex_dim) {
  const KFoldTree built =
      buildKFoldTree(points, k, max_squared_radius, max_simplex_dim);
  const tdageom::KFoldCoverComplex& complex = built.complex;

  KFoldCoverData result;
  result.simplices = extractSimplexData(built.tree);

  result.mosaicVertices = complex.mosaic_vertices;
  result.numMosaicCells = complex.diagnostics.num_mosaic_cells;
  result.numOctahedra = complex.diagnostics.num_octahedra;
  result.numTopRhomboids = complex.diagnostics.num_top_rhomboids;
  result.numClampedCells = complex.diagnostics.clamped_cells;
  result.numExactSignFallbacks = complex.diagnostics.exact_sign_fallbacks;
  result.numIntervalAnomalies = complex.diagnostics.interval_anomalies;
  result.usedExactFallback = complex.diagnostics.used_exact_fallback;
  result.squaredRadiusBound = complex.diagnostics.squared_radius_bound;
  return result;
}

//=============================================================================
// RIPS COMPLEX
//=============================================================================

namespace {

void validateRipsDistanceMatrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    int max_simplex_dimension) {
  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for Rips complex");
  }

  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "max_simplex_dimension must be non-negative, got " +
        std::to_string(max_simplex_dimension));
  }

  const auto expected_size = static_cast<std::size_t>(num_points) *
                             static_cast<std::size_t>(num_points);
  if (distance_matrix.size() != expected_size) {
    throw std::invalid_argument(
        "Distance matrix size must be num_points^2, got " +
        std::to_string(distance_matrix.size()) + " but expected " +
        std::to_string(expected_size));
  }
}

}  // namespace

/// Compute Rips complex from a distance matrix using the retained manual
/// simplex-tree expansion fallback.
/// Distance matrix should be flattened row-major: [d(0,0), d(0,1), ..., d(n-1,n-1)]
std::vector<SimplexData> computeRipsComplexFromDistanceMatrixManual(
    const std::vector<double>& distance_matrix,
    int num_points,
    double max_edge_length,
    int max_simplex_dimension = 3) {
  validateRipsDistanceMatrix(distance_matrix, num_points, max_simplex_dimension);

  SimplexTree simplex_tree;

  // Step 1: Insert all vertices (0-simplices) with filtration 0
  for (int i = 0; i < num_points; ++i) {
    simplex_tree.insert_simplex({static_cast<SimplexTree::Vertex_handle>(i)}, 0.0);
  }

  // Steps 2 and 3 only apply when simplices above dimension 0 are requested.
  // Issue #4 regression: max_simplex_dimension == 0 means vertices only —
  // edges used to be inserted unconditionally, so 0 behaved like 1.
  if (max_simplex_dimension >= 1) {
    // Step 2: Insert edges (1-simplices) with filtration = distance
    // Only insert edges with distance <= max_edge_length
    for (int i = 0; i < num_points; ++i) {
      for (int j = i + 1; j < num_points; ++j) {
        const double dist = distance_matrix[i * num_points + j];

        if (dist <= max_edge_length) {
          simplex_tree.insert_simplex(
              {static_cast<SimplexTree::Vertex_handle>(i),
               static_cast<SimplexTree::Vertex_handle>(j)},
              dist);
        }
      }
    }

    // Step 3: Expand to higher-dimensional simplices
    // This creates all k-simplices from (k-1)-cliques
    simplex_tree.expansion(max_simplex_dimension);
  }

  return extractSimplexData(simplex_tree);
}

/// Compute a GUDHI-native Rips complex from a flattened row-major distance
/// matrix. The full matrix is converted to the random-access matrix shape
/// expected by Gudhi::rips_complex::Rips_complex.
SimplexTree buildRipsTreeFromDistanceMatrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    double max_edge_length,
    int max_simplex_dimension) {
  validateRipsDistanceMatrix(distance_matrix, num_points, max_simplex_dimension);

  std::vector<std::vector<double>> matrix(
      static_cast<std::size_t>(num_points),
      std::vector<double>(static_cast<std::size_t>(num_points)));
  for (int row = 0; row < num_points; ++row) {
    for (int column = 0; column < num_points; ++column) {
      matrix[static_cast<std::size_t>(row)][static_cast<std::size_t>(column)] =
          distance_matrix[static_cast<std::size_t>(row) *
                              static_cast<std::size_t>(num_points) +
                          static_cast<std::size_t>(column)];
    }
  }

  Gudhi::rips_complex::Rips_complex<double> rips_complex(
      matrix, max_edge_length);
  SimplexTree simplex_tree;
  rips_complex.create_complex(simplex_tree, max_simplex_dimension);

  // Rips_complex creates its one-skeleton before expansion, so explicitly
  // prune edges for the public vertices-only max dimension contract.
  if (max_simplex_dimension == 0) {
    simplex_tree.prune_above_dimension(0);
  }

  return simplex_tree;
}

std::vector<SimplexData> computeRipsComplexFromDistanceMatrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    double max_edge_length,
    int max_simplex_dimension = 3) {
  return extractSimplexData(buildRipsTreeFromDistanceMatrix(
      distance_matrix, num_points, max_edge_length, max_simplex_dimension));
}

/// Compute Euclidean distance between two points
inline double euclidean_distance(
    const double* p1,
    const double* p2,
    int dimension) {
  double sum = 0.0;
  for (int d = 0; d < dimension; ++d) {
    const double diff = p1[d] - p2[d];
    sum += diff * diff;
  }
  return std::sqrt(sum);
}

std::vector<double> computeRipsDistanceMatrix(
    const std::vector<double>& points,
    int dimension) {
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
    throw std::invalid_argument("Need at least 2 points for Rips complex, got " +
                                std::to_string(num_points));
  }

  // Compute distance matrix
  std::vector<double> distance_matrix(num_points * num_points);

  for (std::size_t i = 0; i < num_points; ++i) {
    const double* p1 = points.data() + i * dimension;

    // Diagonal is 0
    distance_matrix[i * num_points + i] = 0.0;

    for (std::size_t j = i + 1; j < num_points; ++j) {
      const double* p2 = points.data() + j * dimension;
      const double dist = euclidean_distance(p1, p2, dimension);

      // Matrix is symmetric
      distance_matrix[i * num_points + j] = dist;
      distance_matrix[j * num_points + i] = dist;
    }
  }

  return distance_matrix;
}

/// Compute a GUDHI-native Rips complex from a point cloud.
/// Points should be flattened: [x0, y0, z0, x1, y1, z1, ...]
SimplexTree buildRipsTree(
    const std::vector<double>& points,
    int dimension,
    double max_edge_length,
    int max_simplex_dimension) {
  const auto distance_matrix = computeRipsDistanceMatrix(points, dimension);

  return buildRipsTreeFromDistanceMatrix(
      distance_matrix,
      static_cast<int>(points.size() / static_cast<std::size_t>(dimension)),
      max_edge_length,
      max_simplex_dimension);
}

std::vector<SimplexData> computeRipsComplex(
    const std::vector<double>& points,
    int dimension,
    double max_edge_length,
    int max_simplex_dimension = 3) {
  return extractSimplexData(
      buildRipsTree(points, dimension, max_edge_length, max_simplex_dimension));
}

/// Compute a Rips complex from a point cloud using the retained manual
/// simplex-tree expansion fallback.
std::vector<SimplexData> computeRipsComplexManual(
    const std::vector<double>& points,
    int dimension,
    double max_edge_length,
    int max_simplex_dimension = 3) {
  const auto distance_matrix = computeRipsDistanceMatrix(points, dimension);

  return computeRipsComplexFromDistanceMatrixManual(
      distance_matrix,
      static_cast<int>(points.size() / static_cast<std::size_t>(dimension)),
      max_edge_length,
      max_simplex_dimension);
}

//=============================================================================
// ČECH COMPLEX
//=============================================================================

/// Compute Čech complex from point cloud
/// Points should be flattened: [x0, y0, z0, x1, y1, z1, ...]
/// Uses minimal enclosing ball (MEB) radius for filtration (exact geometry)
SimplexTree buildCechTree(
    const std::vector<double>& points,
    int dimension,
    double max_radius,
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

  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for Čech complex, got " +
                                std::to_string(num_points));
  }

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

std::vector<SimplexData> computeEllipsoidRipsComplex(
    const std::vector<double>& points,
    int dimension,
    int neighborhood_size,
    double axes_ratio,
    int max_simplex_dimension = 2,
    double max_filtration = 0.0) {
  return extractSimplexData(buildEllipsoidRipsTree(
      points, dimension, neighborhood_size, axes_ratio, max_simplex_dimension,
      max_filtration));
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

std::vector<SimplexData> computeWingComplex(
    const std::vector<double>& points2d,
    double q,
    double theta,
    const std::vector<double>& normals_or_k,
    int max_simplex_dimension = 3,
    double max_eps = std::numeric_limits<double>::infinity()) {
  return extractSimplexData(buildWingTree(points2d, q, theta, normals_or_k,
                                          max_simplex_dimension, max_eps));
}

/// The wings the wing complex was built from, for renderers that want to draw
/// them rather than the complex. Same role as computeEllipsoidGeometry, and the
/// same rule: the normals come from `tdageom::resolve_wing_normals`, the call
/// `computeWingComplex` itself makes, so a renderer never re-estimates and the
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

/// Result of computeBoxFiltration: the simplex stream, optionally the grown
/// boxes, and the expansion engine's diagnostics.
struct BoxFiltrationData {
  std::vector<SimplexData> simplices;
  /// Flat box corners, empty unless the caller asked for them. Layout is
  /// step-major: (numSteps + 1) blocks of numBoxes boxes, each box being
  /// `dimension` lower coordinates followed by `dimension` upper ones.
  std::vector<double> boxExtents;
  int dimension = 0;
  int numBoxes = 0;
  /// m: filtration values are exactly {0, stepSize, ..., m * stepSize}.
  int numSteps = 0;
  double stepSize = 0.0;
  double alpha = 0.0;
  /// Last step at which any edge was born; 0 means every box already met its
  /// neighbours as a degenerate pivot (duplicated points only).
  int maxBirthStep = 0;
  std::size_t numEdges = 0;
  /// Growth subproblems solved: numBoxes * numSteps.
  std::size_t numExpansions = 0;
  /// Steepest-descent moves over all of them, a cost measure.
  std::size_t numDescentSteps = 0;
  /// Growth subproblems that stopped on the iteration cap instead of on a
  /// local minimum. Must be 0: the objective is L-natural-convex, so descent
  /// terminates, and a non-zero count means a numerical stall.
  std::size_t numIterationCapHits = 0;

  BoxFiltrationData() noexcept = default;
  BoxFiltrationData(const BoxFiltrationData&) = default;
  BoxFiltrationData(BoxFiltrationData&&) noexcept = default;
  BoxFiltrationData& operator=(const BoxFiltrationData&) = default;
  BoxFiltrationData& operator=(BoxFiltrationData&&) noexcept = default;
  ~BoxFiltrationData() = default;
};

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

BoxFiltrationData computeBoxFiltration(
    const std::vector<double>& points,
    int dimension,
    double step_size,
    double alpha,
    int max_steps,
    int max_simplex_dim,
    bool include_box_extents) {
  const BoxTree built = buildBoxTree(points, dimension, step_size, alpha,
                                     max_steps, max_simplex_dim);
  const tdageom::BoxFiltrationResult& filtration = built.filtration;

  BoxFiltrationData result;
  result.simplices = extractSimplexData(built.tree);

  if (include_box_extents) result.boxExtents = filtration.box_extents;
  result.dimension = filtration.dimension;
  result.numBoxes = filtration.num_boxes;
  result.numSteps = filtration.num_steps;
  result.stepSize = filtration.step_size;
  result.alpha = filtration.alpha;
  result.maxBirthStep = filtration.max_birth_step;
  result.numEdges = filtration.num_edges;
  result.numExpansions = filtration.num_expansions;
  result.numDescentSteps = filtration.num_descent_steps;
  result.numIterationCapHits = filtration.num_iteration_cap_hits;
  return result;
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

/// Compute the Euclidean (weak) witness complex from a point cloud.
/// Points should be flattened: [x0, y0, z0, ..., x1, y1, z1, ...]
/// @param points Flattened witness point coordinates (row-major).
/// @param dimension Ambient dimension of each point.
/// @param num_landmarks Number of landmarks to sample from the witnesses via
///        deterministic farthest-point sampling. Clamped to the number of
///        witnesses if larger.
/// @param max_alpha_square Maximal squared relaxation parameter (GUDHI's
///        alpha^2, not a Euclidean radius).
/// @param max_simplex_dimension Maximal dimension of simplices to construct.
std::vector<SimplexData> computeEuclideanWitnessComplex(
    const std::vector<double>& points,
    int dimension,
    int num_landmarks,
    double max_alpha_square,
    int max_simplex_dimension = 3) {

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
  SimplexTree simplex_tree;
  fillSimplexTree(simplex_tree,
                  tdageom::euclidean_weak_witness_complex(
                      points, dimension, num_landmarks, max_alpha_square,
                      max_simplex_dimension));

  // Extract simplices
  std::vector<SimplexData> result;
  result.reserve(simplex_tree.num_simplices());

  for (const auto& f_simplex : simplex_tree.filtration_simplex_range()) {
    std::vector<int> vertices;
    const auto vertex_range = simplex_tree.simplex_vertex_range(f_simplex);
    vertices.reserve(std::distance(vertex_range.begin(), vertex_range.end()));

    for (const auto vertex : vertex_range) {
      vertices.push_back(static_cast<int>(vertex));
    }

    const double filtration_value = simplex_tree.filtration(f_simplex);
    result.emplace_back(std::move(vertices), filtration_value);
  }

  return result;
}

//=============================================================================
// CUBICAL COMPLEX
//=============================================================================

using Cubical_complex = Gudhi::cubical_complex::Bitmap_cubical_complex<Gudhi::cubical_complex::Bitmap_cubical_complex_base<double>>;

/// Compute cubical complex from multi-dimensional grid
/// The grid is provided as a flat array with dimensions specified separately.
///
/// AXIS ORDER: `dimensions[0]` is the FASTEST-VARYING axis of the flat array.
/// GUDHI's Bitmap_cubical_complex_base<T>::set_up_containers
/// (gudhi/Bitmap_cubical_complex_base.h:564-576) walks `sizes` front to back
/// with `multiplier` starting at 1, so multipliers[0] == 1; and
/// Top_dimensional_cells_iterator::operator++ (same header, lines 325-338)
/// increments counter[0] before any other axis while filling the bitmap from
/// the caller's array. A row-major image (x fastest) is therefore
/// {width, height}, and a row-major volume is {width, height, depth}.
std::vector<SimplexData> computeCubicalComplex(
    const std::vector<unsigned>& dimensions,
    const std::vector<double>& filtration_values) {

  if (dimensions.empty()) {
    throw std::invalid_argument("Dimensions vector cannot be empty");
  }

  if (filtration_values.empty()) {
    throw std::invalid_argument("Filtration values cannot be empty");
  }

  // Verify data size matches dimensions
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

  // Create cubical complex
  Cubical_complex cubical_complex(dimensions, filtration_values);

  // Extract cubes with their filtration values
  std::vector<SimplexData> result;
  result.reserve(cubical_complex.num_simplices());

  // Iterate over all cells (cubes) in filtration order
  for (const auto& cell : cubical_complex.filtration_simplex_range()) {
    // For cubical complexes, we use cell index as the "vertex"
    // Since cubes are grid cells, not vertex-based simplices
    std::vector<int> cell_id = {static_cast<int>(cell)};

    const double filtration_value = cubical_complex.filtration(cell);
    result.emplace_back(std::move(cell_id), filtration_value);
  }

  return result;
}

/// Compute cubical complex from 2D image/grid
/// Convenience wrapper for 2D data (images, heatmaps, etc.)
std::vector<SimplexData> computeCubicalComplex2D(
    const std::vector<double>& image_data,
    unsigned width,
    unsigned height) {

  // sizes[0] is the fastest-varying axis of the flat array; image_data is
  // row-major (x fastest), so width comes first. See
  // gudhi/Bitmap_cubical_complex_base.h:564-576 (set_up_containers gives
  // multipliers[0] == 1) and lines 325-338
  // (Top_dimensional_cells_iterator::operator++ advances counter[0] first).
  std::vector<unsigned> dimensions = {width, height};
  return computeCubicalComplex(dimensions, image_data);
}

/// Compute cubical complex from 3D volume
/// Convenience wrapper for 3D data (medical imaging, voxel grids, etc.)
std::vector<SimplexData> computeCubicalComplex3D(
    const std::vector<double>& volume_data,
    unsigned width,
    unsigned height,
    unsigned depth) {

  // Row-major volume: x fastest, then y, then z, and sizes[0] is the
  // fastest-varying axis. See gudhi/Bitmap_cubical_complex_base.h:564-576 and
  // 325-338.
  std::vector<unsigned> dimensions = {width, height, depth};
  return computeCubicalComplex(dimensions, volume_data);
}

/// Compute persistent homology directly on a cubical complex
/// This avoids the simplex tree conversion which doesn't work for cubical cells
/// AXIS ORDER: dimensions[0] is the fastest-varying axis of filtration_values
/// (see computeCubicalComplex above for the GUDHI citation), so a row-major
/// image is {width, height}.
std::vector<PersistencePair> computeCubicalPersistence(
    const std::vector<unsigned>& dimensions,
    const std::vector<double>& filtration_values,
    int coeff_field = 2) {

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

  // Create cubical complex
  Cubical_complex cubical_complex(dimensions, filtration_values);

  // Compute persistence directly on cubical complex
  using Cubical_persistence = Gudhi::persistent_cohomology::Persistent_cohomology<
      Cubical_complex, Gudhi::persistent_cohomology::Field_Zp>;

  Cubical_persistence persistence(cubical_complex);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  // Extract persistence pairs
  std::vector<PersistencePair> result;

  for (int dim = 0; dim <= static_cast<int>(dimensions.size()); ++dim) {
    auto intervals = persistence.intervals_in_dimension(dim);

    for (const auto& interval : intervals) {
      double birth = std::get<0>(interval);
      double death = std::get<1>(interval);

      result.emplace_back(dim, birth, death);
    }
  }

  return result;
}

/// Compute persistent homology on a 2D cubical complex (image)
std::vector<PersistencePair> computeCubicalPersistence2D(
    const std::vector<double>& image_data,
    unsigned width,
    unsigned height,
    int coeff_field = 2) {

  // Row-major image (x fastest) and sizes[0] is the fastest-varying axis, so
  // width comes first. Passing {height, width} does not transpose the picture,
  // it reads the flat array with the wrong stride and scrambles it whenever
  // width != height. See gudhi/Bitmap_cubical_complex_base.h:564-576
  // (set_up_containers: multipliers[0] == 1) and lines 325-338
  // (Top_dimensional_cells_iterator::operator++ advances counter[0] first).
  std::vector<unsigned> dimensions = {width, height};
  return computeCubicalPersistence(dimensions, image_data, coeff_field);
}

/// Compute ordinary cubical persistence for a 2D vertex lower-star
/// (V-filtration). Unlike computeCubicalPersistence2D, the width*height values
/// belong to grid vertices, not top-dimensional pixels. This original C++17
/// path is F2-only and uses primal/planar-dual union-find rather than GUDHI.
std::vector<PersistencePair> computeCubicalPersistenceFromVertices2D(
    const emscripten::val& image_data,
    unsigned width,
    unsigned height) {
  const std::vector<double> values =
      emscripten::convertJSArrayToNumberVector<double>(image_data);
  const auto native_pairs = tdageom::compute_vertex_cubical_persistence_2d(
      values, static_cast<std::size_t>(height),
      static_cast<std::size_t>(width));

  std::vector<PersistencePair> result;
  result.reserve(native_pairs.size());
  for (const auto& pair : native_pairs) {
    result.emplace_back(pair.dimension, pair.birth, pair.death);
  }
  return result;
}

//=============================================================================
// PERSISTENT HOMOLOGY
//=============================================================================

/// Persistence of a simplex tree that is already built. The
/// legacy computePersistence rebuilds the tree from SimplexData and calls
/// this; the fused and handle entry points call it on the builder's own tree.
std::vector<PersistencePair> persistencePairsOfTree(
    SimplexTree& simplex_tree,
    int coeff_field) {
  // Compute persistence
  // persistence_dim_max=true: without it GUDHI skips homology in the
  // complex's top dimension (issues #2, #3)
  Persistence persistence(simplex_tree, true);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  // Extract persistence pairs
  std::vector<PersistencePair> result;

  for (int dim = 0; dim <= simplex_tree.dimension(); ++dim) {
    auto intervals = persistence.intervals_in_dimension(dim);

    for (const auto& interval : intervals) {
      double birth = std::get<0>(interval);
      double death = std::get<1>(interval);

      result.emplace_back(dim, birth, death);
    }
  }

  return result;
}

/// Compute persistence from simplicial complex
std::vector<PersistencePair> computePersistence(
    const std::vector<SimplexData>& simplices,
    int coeff_field = 2) {

  if (simplices.empty()) {
    throw std::invalid_argument("Cannot compute persistence from empty complex");
  }

  // Build simplex tree from simplices
  SimplexTree simplex_tree;

  for (const auto& simplex : simplices) {
    simplex_tree.insert_simplex_and_subfaces(simplex.vertices, simplex.filtration);
  }

  return persistencePairsOfTree(simplex_tree, coeff_field);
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

/// Compute Betti numbers at specific filtration value
std::vector<int> computeBettiNumbers(
    const std::vector<SimplexData>& simplices,
    double filtration_value,
    int coeff_field = 2) {

  if (simplices.empty()) {
    return std::vector<int>();
  }

  // Build simplex tree
  SimplexTree simplex_tree;

  for (const auto& simplex : simplices) {
    if (simplex.filtration <= filtration_value) {
      simplex_tree.insert_simplex_and_subfaces(simplex.vertices, simplex.filtration);
    }
  }

  // Compute persistence
  // persistence_dim_max=true: without it GUDHI skips homology in the
  // complex's top dimension (issues #2, #3)
  Persistence persistence(simplex_tree, true);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  // Get Betti numbers
  std::vector<int> betti_numbers;

  for (int dim = 0; dim <= simplex_tree.dimension(); ++dim) {
    int betti = 0;
    auto intervals = persistence.intervals_in_dimension(dim);

    for (const auto& interval : intervals) {
      double birth = std::get<0>(interval);
      double death = std::get<1>(interval);

      if (birth <= filtration_value &&
          (std::isinf(death) || death > filtration_value)) {
        betti++;
      }
    }

    betti_numbers.push_back(betti);
  }

  return betti_numbers;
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

/// Result mirror of tdageom::VolumeOptimalCycleResult for embind.
struct VolumeOptimalCycleResult {
  int dimension;
  double birth;
  double death;
  std::vector<int> cycle_vertices;
  std::vector<std::vector<int>> cycle_simplices;
  std::vector<std::vector<int>> volume_simplices;
  bool found;
  std::string method;

  VolumeOptimalCycleResult() noexcept
      : dimension(-1), birth(0.0), death(0.0), found(false) {}
};

namespace {

VolumeOptimalCycleResult to_wasm_volume_result(
    const tdageom::VolumeOptimalCycleResult& native) {
  VolumeOptimalCycleResult out;
  out.dimension = native.dimension;
  out.birth = native.birth;
  out.death = native.death;
  out.cycle_vertices = native.cycle_vertices;
  out.cycle_simplices = native.cycle_simplices;
  out.volume_simplices = native.volume_simplices;
  out.found = native.found;
  out.method = native.method;
  return out;
}

}  // namespace

/// Experimental: volume-optimal cycle for one finite (ambient_dim-1) pair via
/// the merge-tree algorithm (Obayashi 2018 §5). Only meaningful for
/// triangulations of convex domains in R^n (e.g. alpha complexes). General-q
/// L1 LP and stable volumes are not implemented in this MVP.
VolumeOptimalCycleResult computeVolumeOptimalCycle(
    const std::vector<SimplexData>& simplices,
    int ambient_dim,
    double birth,
    double death) {
  if (simplices.empty()) {
    throw std::invalid_argument(
        "computeVolumeOptimalCycle: empty complex");
  }
  std::vector<std::vector<int>> verts;
  std::vector<double> filts;
  verts.reserve(simplices.size());
  filts.reserve(simplices.size());
  for (const auto& s : simplices) {
    verts.push_back(s.vertices);
    filts.push_back(s.filtration);
  }
  return to_wasm_volume_result(
      tdageom::compute_volume_optimal_cycle_merge_tree(
          verts, filts, ambient_dim, birth, death));
}

/// Experimental: all finite (ambient_dim-1) volume-optimal cycles from the
/// merge-tree (Obayashi 2018 Algorithm 3 / Theorem 9).
std::vector<VolumeOptimalCycleResult> computeVolumeOptimalCyclesMergeTree(
    const std::vector<SimplexData>& simplices,
    int ambient_dim) {
  if (simplices.empty()) {
    return {};
  }
  std::vector<std::vector<int>> verts;
  std::vector<double> filts;
  verts.reserve(simplices.size());
  filts.reserve(simplices.size());
  for (const auto& s : simplices) {
    verts.push_back(s.vertices);
    filts.push_back(s.filtration);
  }
  const auto native = tdageom::compute_volume_optimal_cycles_merge_tree(
      verts, filts, ambient_dim);
  std::vector<VolumeOptimalCycleResult> out;
  out.reserve(native.size());
  for (const auto& r : native) out.push_back(to_wasm_volume_result(r));
  return out;
}

//=============================================================================
// BOTTLENECK DISTANCE
//=============================================================================

/// Compute bottleneck distance between two persistence diagrams.
/// Uses tdageom::bottleneck_distance (src/geom/bottleneck.hpp), the exact
/// permissive implementation. GUDHI's Bottleneck.h is not compiled in: it
/// depends on CGAL's GPL Kd_tree.
/// @param pairs1 First persistence diagram (vector of persistence pairs)
/// @param pairs2 Second persistence diagram (vector of persistence pairs)
/// @param epsilon Approximation parameter (0 for exact, >0 for approximation)
/// @return Bottleneck distance between the two diagrams
double computeBottleneckDistance(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    double epsilon = 0.0) {

  // Convert PersistencePair vectors to the (birth, death) pair container
  // tdageom::bottleneck_distance expects.
  std::vector<std::pair<double, double>> diagram1;
  std::vector<std::pair<double, double>> diagram2;

  diagram1.reserve(pairs1.size());
  for (const auto& p : pairs1) {
    diagram1.emplace_back(p.birth, p.death);
  }

  diagram2.reserve(pairs2.size());
  for (const auto& p : pairs2) {
    diagram2.emplace_back(p.birth, p.death);
  }

  // Exact bottleneck distance (permissive geometry module; exact results
  // satisfy any requested approximation epsilon).
  (void)epsilon;
  return tdageom::bottleneck_distance(diagram1, diagram2);
}

/// Compute bottleneck distance for a specific dimension only
/// @param pairs1 First persistence diagram
/// @param pairs2 Second persistence diagram
/// @param dimension Only compare features in this dimension
/// @param epsilon Approximation parameter
/// @return Bottleneck distance for the specified dimension
double computeBottleneckDistanceForDimension(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    int dimension,
    double epsilon = 0.0) {

  // Filter pairs by dimension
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

  return computeBottleneckDistance(filtered1, filtered2, epsilon);
}

//=============================================================================
// WASSERSTEIN DISTANCE
//=============================================================================

/// Compute q-Wasserstein distance between two persistence diagrams using Hera.
/// For q=infinity, delegates to bottleneck distance.
/// @param pairs1 First persistence diagram
/// @param pairs2 Second persistence diagram
/// @param q Wasserstein exponent (1, 2, etc.)
/// @return q-Wasserstein distance
double computeWassersteinDistanceWithTolerance(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    double q,
    double relative_error) {

  if (!(relative_error > 0.0 && relative_error <= 1.0 && std::isfinite(relative_error))) {
    throw std::invalid_argument("Wasserstein relativeError must be finite and in (0, 1]");
  }

  if (!(q >= 1.0)) {
    throw std::invalid_argument("Wasserstein exponent q must be at least 1");
  }

  if (std::isinf(q)) {
    return computeBottleneckDistance(pairs1, pairs2, 0.0);
  }

  std::vector<std::pair<double, double>> diagram1;
  std::vector<std::pair<double, double>> diagram2;

  diagram1.reserve(pairs1.size());
  for (const auto& p : pairs1) {
    diagram1.emplace_back(p.birth, p.death);
  }

  diagram2.reserve(pairs2.size());
  for (const auto& p : pairs2) {
    diagram2.emplace_back(p.birth, p.death);
  }

  hera::AuctionParams<double> params;
  params.wasserstein_power = q;
  params.delta = relative_error;
  params.max_num_phases = 1024;
  params.tolerate_max_iter_exceeded = false;
  return hera::wasserstein_dist(diagram1, diagram2, params);
}

// Retain the three-argument Embind export for existing consumers.
double computeWassersteinDistance(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    double q = 2.0) {
  return computeWassersteinDistanceWithTolerance(pairs1, pairs2, q, 0.01);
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
    return computeBottleneckDistance(pairs1, pairs2, 0.0);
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

/// Compute Hera q-Wasserstein distance for a specific dimension.
double computeWassersteinDistanceForDimension(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    int dimension,
    double q = 2.0) {

  // Filter by dimension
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

  return computeWassersteinDistance(filtered1, filtered2, q);
}

/// Hera distance with explicit tolerance after selecting one dimension.
double computeWassersteinDistanceForDimensionWithTolerance(
    const std::vector<PersistencePair>& pairs1,
    const std::vector<PersistencePair>& pairs2,
    int dimension, double q, double relative_error) {
  std::vector<PersistencePair> filtered1;
  std::vector<PersistencePair> filtered2;
  for (const auto& p : pairs1) if (p.dimension == dimension) filtered1.push_back(p);
  for (const auto& p : pairs2) if (p.dimension == dimension) filtered2.push_back(p);
  return computeWassersteinDistanceWithTolerance(filtered1, filtered2, q, relative_error);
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

/// Compute Betti curve: Betti numbers as a function of filtration value
/// Returns a vector of Betti numbers at specified filtration values
/// @param simplices Simplicial complex with filtration
/// @param filtration_values Points at which to evaluate Betti numbers
/// @param coeff_field Coefficient field for homology computation
/// @return JavaScript array of Betti number arrays (one per filtration value)
emscripten::val computeBettiCurve(
    const std::vector<SimplexData>& simplices,
    const std::vector<double>& filtration_values,
    int coeff_field = 2) {

  using emscripten::val;

  if (simplices.empty() || filtration_values.empty()) {
    return val::array();
  }

  // Build simplex tree
  // Note: We need to manually copy vertices because Emscripten bindings
  // don't automatically convert vector<int> inside SimplexData
  SimplexTree simplex_tree;
  for (const auto& simplex : simplices) {
    // Copy vertices to a proper std::vector<int>
    std::vector<int> verts;
    verts.reserve(simplex.vertices.size());
    for (const auto& v : simplex.vertices) {
      verts.push_back(v);
    }
    simplex_tree.insert_simplex_and_subfaces(verts, simplex.filtration);
  }

  // Compute persistence
  // persistence_dim_max=true: without it GUDHI skips homology in the
  // complex's top dimension (issues #2, #3)
  Persistence persistence(simplex_tree, true);
  persistence.init_coefficients(coeff_field);
  persistence.compute_persistent_cohomology();

  int max_dim = simplex_tree.dimension();
  val result = val::array();

  // For each filtration value, compute Betti numbers
  for (double filt_val : filtration_values) {
    val betti_array = val::array();

    // Count features alive at this filtration value
    for (int dim = 0; dim <= max_dim; ++dim) {
      int betti_count = 0;
      auto intervals = persistence.intervals_in_dimension(dim);

      for (const auto& interval : intervals) {
        double birth = std::get<0>(interval);
        double death = std::get<1>(interval);

        // Feature is alive if birth <= filt_val < death
        if (birth <= filt_val && (std::isinf(death) || death > filt_val)) {
          betti_count++;
        }
      }

      betti_array.call<void>("push", betti_count);
    }

    result.call<void>("push", betti_array);
  }

  return result;
}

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
// RIPSER VIETORIS–RIPS PERSISTENCE (no simplex tree)
//=============================================================================

/// Rips persistence via vendored Ripser. Implicit cofacets — does not build a
/// GUDHI simplex tree. Threshold is a diameter cutoff; +infinity selects
/// Ripser's enclosing-radius default. modulus must be a prime in [2, 251].
std::vector<PersistencePair> computeRipsPersistenceRipser(
    const std::vector<double>& points,
    int dimension,
    int max_dim,
    double threshold = std::numeric_limits<double>::infinity(),
    int modulus = 2) {
  const auto pairs = tda_ripser::compute_rips_persistence_from_points(
      points, dimension, max_dim, threshold, modulus);
  std::vector<PersistencePair> out;
  out.reserve(pairs.size());
  for (const auto& p : pairs) {
    out.emplace_back(p.dimension, p.birth, p.death);
  }
  return out;
}

std::vector<PersistencePair> computeRipsPersistenceRipserFromDistanceMatrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    int max_dim,
    double threshold = std::numeric_limits<double>::infinity(),
    int modulus = 2) {
  const auto pairs = tda_ripser::compute_rips_persistence_from_distance_matrix(
      distance_matrix, num_points, max_dim, threshold, modulus);
  std::vector<PersistencePair> out;
  out.reserve(pairs.size());
  for (const auto& p : pairs) {
    out.emplace_back(p.dimension, p.birth, p.death);
  }
  return out;
}

//-----------------------------------------------------------------------------
// Ripser representative CYCLES
//
// A representative COCYCLE is what Ripser's cohomology reduction produces
// natively and nearly for free, but it is a function on simplices, not a loop
// on the cloud. These entry points return the homology-side object: a chain of
// simplices whose boundary is zero, every simplex of which is present at the
// bar's birth. That costs a second matrix reduction — see docs/RIPSER.md.
//-----------------------------------------------------------------------------

namespace {

emscripten::val ripserRepresentativesToVal(const tda_ripser::RepresentativesResult& result) {
  using emscripten::val;

  val pairs = val::array();
  for (const auto& p : result.pairs) {
    val pair_obj = val::object();
    pair_obj.set("dimension", p.dimension);
    pair_obj.set("birth", p.birth);
    if (std::isinf(p.death)) {
      pair_obj.set("death", val::global("Infinity"));
    } else {
      pair_obj.set("death", p.death);
    }
    pairs.call<void>("push", pair_obj);
  }

  val representatives = val::array();
  for (const auto& rep : result.representatives) {
    val simplices = val::array();
    for (const auto& simplex : rep.simplices) {
      val vertices = val::array();
      for (int v : simplex) vertices.call<void>("push", v);
      simplices.call<void>("push", vertices);
    }
    val coefficients = val::array();
    for (int c : rep.coefficients) coefficients.call<void>("push", c);

    val rep_obj = val::object();
    rep_obj.set("dimension", rep.dimension);
    rep_obj.set("birth", rep.birth);
    rep_obj.set("death", rep.death);
    rep_obj.set("simplices", simplices);
    rep_obj.set("coefficients", coefficients);
    representatives.call<void>("push", rep_obj);
  }

  val out = val::object();
  out.set("pairs", pairs);
  out.set("representatives", representatives);
  return out;
}

}  // namespace

/// Rips persistence via vendored Ripser, plus a representative cycle for every
/// finite pair whose dimension appears in `representative_dims`. Same
/// filtration, same pairs, same threshold/modulus semantics as
/// `computeRipsPersistenceRipser`.
emscripten::val computeRipsPersistenceRipserWithRepresentatives(
    const std::vector<double>& points,
    int dimension,
    int max_dim,
    double threshold,
    int modulus,
    const std::vector<int>& representative_dims) {
  return ripserRepresentativesToVal(tda_ripser::compute_rips_representatives_from_points(
      points, dimension, max_dim, threshold, modulus, representative_dims));
}

emscripten::val computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    int max_dim,
    double threshold,
    int modulus,
    const std::vector<int>& representative_dims) {
  return ripserRepresentativesToVal(tda_ripser::compute_rips_representatives_from_distance_matrix(
      distance_matrix, num_points, max_dim, threshold, modulus, representative_dims));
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
//   simplices: { vertices: Int32Array (concatenated, GUDHI vertex order),
//                offsets: Uint32Array (n + 1, CSR),
//                filtrations: Float64Array (n) }
//   pairs:     Float64Array [dimension, birth, death] * m
// Fused (*Pipeline): build + persistence in one call on the builder's own
// simplex tree; the complex leaves wasm only when with_simplices is true.
// Handles (*Handle + complexHandle*): the simplex tree stays in wasm under an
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

/// The legacy two-call path rebuilds the tree from the emitted list with
/// insert_simplex_and_subfaces in filtration order, which LOWERS any face
/// whose value exceeds one of its cofaces' (it never raises one): the
/// persistence it reports is that of f'(t) = min over cofaces-or-self of f.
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

/// The alpha complex in GUDHI's filtration order, same layout as simplicesOf.
val simplicesOf(const WeightedAlpha3D& built) {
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

/// Persistence of the alpha complex by the direct reducer. No lowering step:
/// the builder's ascending repair sweep already makes every face's value <=
/// every coface's, exactly, so LowerToCofaceMinimum would change nothing
/// (pinned by values_are_exactly_monotone in test/native/test_alpha_fast.cpp).
val pairsOf(const WeightedAlpha3D& built, int coeff_field) {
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

/// What a handle keeps in the wasm heap: the builder's simplex tree, or (for
/// weighted alpha) the bulk complex and its order.
using HeldComplex = std::variant<SimplexTree, WeightedAlpha3D>;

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

emscripten::val ripsComplexFlat(const emscripten::val& points, int dimension,
                                double max_edge_length, int max_simplex_dimension) {
  return flatabi::flatResult(buildRipsTree(flatabi::doublesIn(points), dimension,
                                           max_edge_length, max_simplex_dimension));
}
emscripten::val ripsPipeline(const emscripten::val& points, int dimension,
                             double max_edge_length, int max_simplex_dimension,
                             int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildRipsTree(flatabi::doublesIn(points), dimension, max_edge_length,
                    max_simplex_dimension),
      coeff_field, with_simplices);
}
emscripten::val ripsHandle(const emscripten::val& points, int dimension,
                           double max_edge_length, int max_simplex_dimension) {
  return flatabi::handleResult(buildRipsTree(flatabi::doublesIn(points), dimension,
                                             max_edge_length, max_simplex_dimension));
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
  const WeightedAlpha3D built =
      buildWeightedAlpha3D(flatabi::doublesIn(coords), max_squared_radius);
  emscripten::val out = emscripten::val::object();
  if (with_simplices) out.set("simplices", flatabi::simplicesOf(built));
  if (built.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", flatabi::pairsOf(built, coeff_field));
  return out;
}
emscripten::val weightedAlphaHandle(const emscripten::val& coords,
                                    double max_squared_radius) {
  auto complex = std::make_unique<flatabi::HeldComplex>(
      std::in_place_type<WeightedAlpha3D>,
      buildWeightedAlpha3D(flatabi::doublesIn(coords), max_squared_radius));
  const double num_simplices =
      static_cast<double>(std::get<WeightedAlpha3D>(*complex).size());
  return flatabi::registerHandle(emscripten::val::object(), std::move(complex),
                                 num_simplices);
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
emscripten::val cechPipeline(const emscripten::val& points, int dimension,
                             double max_radius, int max_simplex_dimension,
                             int coeff_field, bool with_simplices) {
  return flatabi::pipelineResult(
      buildCechTree(flatabi::doublesIn(points), dimension, max_radius,
                    max_simplex_dimension),
      coeff_field, with_simplices);
}
emscripten::val cechHandle(const emscripten::val& points, int dimension,
                           double max_radius, int max_simplex_dimension) {
  return flatabi::handleResult(buildCechTree(flatabi::doublesIn(points), dimension,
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
  const WeightedAlpha3D& alpha = std::get<WeightedAlpha3D>(complex);
  if (alpha.size() == 0) {
    out.set("empty", true);
    return out;
  }
  out.set("pairs", flatabi::pairsOf(alpha, coeff_field));
  return out;
}
bool complexHandleFree(int id) { return flatabi::handleRegistry().erase(id) > 0; }
int complexHandleCount() { return static_cast<int>(flatabi::handleRegistry().size()); }

// ---- persistence on flat input ---------------------------------------------

/// Persistence of a complex the caller holds as flat typed arrays (the same
/// layout the flat builders return). Same tree construction as
/// computePersistence: insert_simplex_and_subfaces in the given order.
emscripten::val persistenceFlat(const emscripten::val& vertices_in,
                                const emscripten::val& offsets_in,
                                const emscripten::val& filtrations_in,
                                int coeff_field) {
  const auto vertices = emscripten::convertJSArrayToNumberVector<int>(vertices_in);
  const auto offsets = emscripten::convertJSArrayToNumberVector<unsigned>(offsets_in);
  const auto filtrations = flatabi::doublesIn(filtrations_in);
  if (offsets.size() != filtrations.size() + 1 || offsets.front() != 0 ||
      offsets.back() != vertices.size()) {
    throw std::invalid_argument(
        "flat simplices: offsets must have length n + 1, start at 0 and end at "
        "vertices.length");
  }
  if (filtrations.empty()) {
    throw std::invalid_argument("Cannot compute persistence from empty complex");
  }
  SimplexTree simplex_tree;
  for (std::size_t i = 0; i < filtrations.size(); ++i) {
    if (offsets[i + 1] < offsets[i]) {
      throw std::invalid_argument("flat simplices: offsets must be non-decreasing");
    }
    simplex_tree.insert_simplex_and_subfaces(
        std::span<const int>(vertices.data() + offsets[i], offsets[i + 1] - offsets[i]),
        filtrations[i]);
  }
  return flatabi::pairsOf(persistencePairsOfTree(simplex_tree, coeff_field));
}

emscripten::val cubicalPersistenceFlat(const emscripten::val& dimensions_in,
                                       const emscripten::val& values_in,
                                       int coeff_field) {
  return flatabi::pairsOf(computeCubicalPersistence(
      emscripten::convertJSArrayToNumberVector<unsigned>(dimensions_in),
      flatabi::doublesIn(values_in), coeff_field));
}

emscripten::val cubicalVertexPersistenceFlat(const emscripten::val& values_in,
                                             unsigned width, unsigned height) {
  return flatabi::pairsOf(
      computeCubicalPersistenceFromVertices2D(values_in, width, height));
}

// ---- Rust core: persistence on typed arrays ---------------------------------
// Pairs come back as one Float64Array [dimension, birth, death] * m, in the
// engines' own order. The Rust side validates its input again; its errors
// read "invalid input: ..." or "input too large: ...".

emscripten::val rustRipsPersistence(const emscripten::val& points, int dimension, int max_dim,
                                    double threshold, int modulus) {
  const std::vector<double> p = rustcore::doubles(points);
  return rustcore::Result(tda_rips_points(p.data(), p.size(), rustcore::u32(dimension, "dimension"),
                                          rustcore::u32(max_dim, "maxDim"), threshold,
                                          rustcore::u32(modulus, "modulus")))
      .toFloat64Array();
}

emscripten::val rustRipsPersistenceFromDistanceMatrix(const emscripten::val& matrix,
                                                      int num_points, int max_dim,
                                                      double threshold, int modulus) {
  const std::vector<double> m = rustcore::doubles(matrix);
  return rustcore::Result(tda_rips_matrix(m.data(), m.size(), rustcore::u32(num_points, "numPoints"),
                                          rustcore::u32(max_dim, "maxDim"), threshold,
                                          rustcore::u32(modulus, "modulus")))
      .toFloat64Array();
}

/// construction: 0 = T (values on pixels), 1 = V (values on vertices).
emscripten::val rustCubicalPersistence2D(const emscripten::val& values, unsigned width,
                                         unsigned height, int construction) {
  const std::vector<double> v = rustcore::doubles(values);
  return rustcore::Result(tda_cubical_2d(v.data(), v.size(), width, height,
                                         rustcore::u32(construction, "construction")))
      .toFloat64Array();
}

emscripten::val rustCubicalPersistence3D(const emscripten::val& values, unsigned width,
                                         unsigned height, unsigned depth, int modulus) {
  const std::vector<double> v = rustcore::doubles(values);
  return rustcore::Result(tda_cubical_3d(v.data(), v.size(), width, height, depth,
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

  // VolumeOptimalCycleResult (experimental merge-tree inverse PH)
  class_<VolumeOptimalCycleResult>("VolumeOptimalCycleResult")
    .constructor<>()
    .property("dimension", &VolumeOptimalCycleResult::dimension)
    .property("birth", &VolumeOptimalCycleResult::birth)
    .property("death", &VolumeOptimalCycleResult::death)
    .property("cycle_vertices", &VolumeOptimalCycleResult::cycle_vertices)
    .property("cycle_simplices", &VolumeOptimalCycleResult::cycle_simplices)
    .property("volume_simplices", &VolumeOptimalCycleResult::volume_simplices)
    .property("found", &VolumeOptimalCycleResult::found)
    .property("method", &VolumeOptimalCycleResult::method);


  // KFoldCoverData - the k-fold cover complex plus its vertex labelling
  class_<KFoldCoverData>("KFoldCoverData")
    .constructor<>()
    .property("simplices", &KFoldCoverData::simplices)
    .property("mosaicVertices", &KFoldCoverData::mosaicVertices)
    .property("numMosaicCells", &KFoldCoverData::numMosaicCells)
    .property("numOctahedra", &KFoldCoverData::numOctahedra)
    .property("numTopRhomboids", &KFoldCoverData::numTopRhomboids)
    .property("numClampedCells", &KFoldCoverData::numClampedCells)
    .property("numExactSignFallbacks", &KFoldCoverData::numExactSignFallbacks)
    .property("numIntervalAnomalies", &KFoldCoverData::numIntervalAnomalies)
    .property("usedExactFallback", &KFoldCoverData::usedExactFallback)
    .property("squaredRadiusBound", &KFoldCoverData::squaredRadiusBound);

  // BoxFiltrationData - the box filtration plus its grown boxes
  class_<BoxFiltrationData>("BoxFiltrationData")
    .constructor<>()
    .property("simplices", &BoxFiltrationData::simplices)
    .property("boxExtents", &BoxFiltrationData::boxExtents)
    .property("dimension", &BoxFiltrationData::dimension)
    .property("numBoxes", &BoxFiltrationData::numBoxes)
    .property("numSteps", &BoxFiltrationData::numSteps)
    .property("stepSize", &BoxFiltrationData::stepSize)
    .property("alpha", &BoxFiltrationData::alpha)
    .property("maxBirthStep", &BoxFiltrationData::maxBirthStep)
    .property("numEdges", &BoxFiltrationData::numEdges)
    .property("numExpansions", &BoxFiltrationData::numExpansions)
    .property("numDescentSteps", &BoxFiltrationData::numDescentSteps)
    .property("numIterationCapHits", &BoxFiltrationData::numIterationCapHits);

  // Vectors
  register_vector<int>("VectorInt");
  register_vector<std::vector<int>>("VectorVectorInt");
  register_vector<unsigned>("VectorUnsigned");
  register_vector<double>("VectorDouble");
  register_vector<SimplexData>("VectorSimplexData");
  register_vector<PersistencePair>("VectorPersistencePair");
  register_vector<SimplexPair>("VectorSimplexPair");
  register_vector<VolumeOptimalCycleResult>("VectorVolumeOptimalCycleResult");

#ifdef TDA_WASM_COVERAGE
  register_vector<unsigned char>("VectorUnsignedChar");
  function("getCoverageProfile", &getCoverageProfile);
#endif

  // Alpha Complex
  function("computeWeightedAlphaComplex3D", &computeWeightedAlphaComplex3D);

  // k-fold cover complex (order-k Delaunay mosaic, exact multicover nerve)
  function("computeKFoldCoverComplex", &computeKFoldCoverComplex);

  // Rips Complex
  function("computeRipsComplex", &computeRipsComplex);
  function("computeRipsComplexFromDistanceMatrix", &computeRipsComplexFromDistanceMatrix);
  function("computeRipsComplexManual", &computeRipsComplexManual);
  function("computeRipsComplexFromDistanceMatrixManual", &computeRipsComplexFromDistanceMatrixManual);
  function("computeRipsPersistenceRipser", &computeRipsPersistenceRipser);
  function("computeRipsPersistenceRipserFromDistanceMatrix",
           &computeRipsPersistenceRipserFromDistanceMatrix);
  function("computeRipsPersistenceRipserWithRepresentatives",
           &computeRipsPersistenceRipserWithRepresentatives);
  function("computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix",
           &computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix);

  // Čech Complex
  function("computeCechComplex", &computeCechComplex);

  // Rips-type Ellipsoid Complex (a flag complex, not a nerve)
  function("computeEllipsoidRipsComplex", &computeEllipsoidRipsComplex);
  function("computeEllipsoidGeometry", &computeEllipsoidGeometry);
  // Ellipsoidal Čech Complex (a TRUE NERVE: ellipsoids are convex, so the cover
  // is good and the nerve lemma applies at every radius)
  function("computeEllipsoidCechComplex", &computeEllipsoidCechComplex);
  // Wing Complex (2D, flag / Rips-type; first public implementation)
  function("computeWingComplex", &computeWingComplex);
  function("computeWingGeometry", &computeWingGeometry);

  // Box filtration (2D/3D; a nerve by Helly, first public implementation)
  function("computeBoxFiltration", &computeBoxFiltration);

  // Euclidean Witness Complex (weak witness variant only)
  function("computeEuclideanWitnessComplex", &computeEuclideanWitnessComplex);

  // Cubical Complex
  function("computeCubicalComplex", &computeCubicalComplex);
  function("computeCubicalComplex2D", &computeCubicalComplex2D);
  function("computeCubicalComplex3D", &computeCubicalComplex3D);
  function("computeCubicalPersistence", &computeCubicalPersistence);
  function("computeCubicalPersistence2D", &computeCubicalPersistence2D);
  function("computeCubicalPersistenceFromVertices2D",
           &computeCubicalPersistenceFromVertices2D);

  // Persistent Homology
  function("computePersistence", &computePersistence);
  function("filterByLifetime", &filterByLifetime);
  function("getPersistencePairsByDimension", &getPersistencePairsByDimension);
  function("getEssentialPairs", &getEssentialPairs);
  function("computeBettiNumbers", &computeBettiNumbers);

  // New Persistent Cohomology Methods
  function("computePersistentBettiNumbers", &computePersistentBettiNumbers);
  function("computePersistentBettiNumber", &computePersistentBettiNumber);
  function("outputDiagram", &outputDiagram);
  function("getPersistentPairs", &getPersistentPairs);
  function("computeVolumeOptimalCycle", &computeVolumeOptimalCycle);
  function("computeVolumeOptimalCyclesMergeTree",
           &computeVolumeOptimalCyclesMergeTree);

  // Bottleneck Distance
  function("computeBottleneckDistance", &computeBottleneckDistance);
  function("computeBottleneckDistanceForDimension", &computeBottleneckDistanceForDimension);

  // Wasserstein Distance
  function("computeWassersteinDistance", &computeWassersteinDistance);
  function("computeWassersteinDistanceForDimension", &computeWassersteinDistanceForDimension);
  function("computeWassersteinDistanceWithTolerance", &computeWassersteinDistanceWithTolerance);
  function("computeWassersteinDistanceForDimensionWithTolerance", &computeWassersteinDistanceForDimensionWithTolerance);
  function("computeWassersteinDistanceGreedy", &computeWassersteinDistanceGreedy);
  function("computeWassersteinDistanceForDimensionGreedy", &computeWassersteinDistanceForDimensionGreedy);

  // Persistence Representations
  function("computeBettiCurve", &computeBettiCurve);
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
  function("cubicalPersistenceFlat", &cubicalPersistenceFlat);
  function("cubicalVertexPersistenceFlat", &cubicalVertexPersistenceFlat);

  // Rust core (rust/tda-core-c), linked into this module
  function("rustRipsPersistence", &rustRipsPersistence);
  function("rustRipsPersistenceFromDistanceMatrix", &rustRipsPersistenceFromDistanceMatrix);
  function("rustCubicalPersistence2D", &rustCubicalPersistence2D);
  function("rustCubicalPersistence3D", &rustCubicalPersistence3D);
}
