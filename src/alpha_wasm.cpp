#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Disable exact number types to avoid GMP/MPFR dependencies
#define CGAL_DONT_USE_LAZY_KERNEL 1
#define CGAL_NO_MPFR 1
#define CGAL_NO_GMP 1
// Disable CGAL CORE library (which requires GMP)
#define CGAL_HEADER_ONLY 1
#define CGAL_NO_CORE 1
// Disable CGAL assertions that check FPU rounding (not supported in WASM)
#define CGAL_NDEBUG 1
#define CGAL_DISABLE_ROUNDING_MATH_CHECK 1

#include <CGAL/Epick_d.h>
#include <gudhi/Alpha_complex.h>
#include <gudhi/Simplex_tree.h>

#include <emscripten/bind.h>

namespace alpha_wasm {

// Use an inexact dD kernel to simplify WebAssembly builds (avoids GMP/MPFR).
// For robust results in production, consider switching to CGAL::Epeck_d and
// linking MPFR/GMP for exact predicates.
using Kernel = CGAL::Epick_d<CGAL::Dimension_tag<3>>; // 3D
using Bare_point = Kernel::Point_d;
using Weighted_point = Kernel::Weighted_point_d;

using SimplexTree = Gudhi::Simplex_tree<>;

struct SimplexData {
  std::vector<int> vertices;
  double filtration;

  SimplexData() noexcept = default;
  SimplexData(std::vector<int>&& verts, const double filt) noexcept
      : vertices(std::move(verts)), filtration(filt) {}

  SimplexData(const SimplexData&) = default;
  SimplexData(SimplexData&&) noexcept = default;
  SimplexData& operator=(const SimplexData&) = default;
  SimplexData& operator=(SimplexData&&) noexcept = default;
  ~SimplexData() = default;
};

namespace {
  constexpr std::size_t kCoordsPerPoint = 4;
  constexpr std::size_t kSpatialDim = 3;
  constexpr std::size_t kMinPoints = 1;
}  // namespace

/// Computes weighted alpha complex from 3D points with weights.
/// @param coords Flat array in format [x0, y0, z0, w0, x1, y1, z1, w1, ...]
/// @return Vector of simplices sorted by non-decreasing filtration value
/// @throws std::invalid_argument if coords size is invalid or too few points
/// @throws std::runtime_error if alpha complex construction fails
[[nodiscard]] std::vector<SimplexData> computeWeightedAlphaComplex3D(
    const std::vector<double>& coords) {

  // Validate input dimensions
  if (coords.size() % kCoordsPerPoint != 0) {
    throw std::invalid_argument(
        "coords length must be a multiple of 4 (x,y,z,weight per point), got " +
        std::to_string(coords.size()));
  }

  const std::size_t num_points = coords.size() / kCoordsPerPoint;

  if (num_points < kMinPoints) {
    throw std::invalid_argument(
        "Need at least " + std::to_string(kMinPoints) + " point(s), got " +
        std::to_string(num_points));
  }

  // Build weighted points with move semantics
  std::vector<Weighted_point> points;
  points.reserve(num_points);

  for (std::size_t i = 0; i < num_points; ++i) {
    const std::size_t offset = kCoordsPerPoint * i;
    const double* const begin = coords.data() + offset;
    const double* const end = begin + kSpatialDim;
    const double weight = coords[offset + kSpatialDim];

    // Validate weight is non-negative for numerical stability
    if (weight < 0.0) {
      throw std::invalid_argument(
          "Weight at point " + std::to_string(static_cast<size_t>(i)) + " must be non-negative, got " +
          std::to_string(weight));
    }

    points.emplace_back(Bare_point(kSpatialDim, begin, end), weight);
  }

  // Construct alpha complex
  Gudhi::alpha_complex::Alpha_complex<Kernel, true> alpha_complex(points);
  SimplexTree simplex_tree;

  // Create the full complex with no dimension limit
  // This matches Python GUDHI's create_simplex_tree() behavior
  // Without max_alpha_square parameter, it creates the full complex
  if (!alpha_complex.create_complex(simplex_tree,
                                     std::numeric_limits<double>::infinity())) {
    throw std::runtime_error(
        "Failed to create weighted alpha complex from " +
        std::to_string(num_points) + " point(s)");
  }

  // Extract simplices with efficient memory pre-allocation
  std::vector<SimplexData> result;
  result.reserve(static_cast<std::size_t>(simplex_tree.num_simplices()));

  for (const auto& f_simplex : simplex_tree.filtration_simplex_range()) {
    std::vector<int> vertices;
    const auto vertex_range = simplex_tree.simplex_vertex_range(f_simplex);
    vertices.reserve(std::distance(vertex_range.begin(), vertex_range.end()));

    for (const auto vertex : vertex_range) {
      vertices.push_back(static_cast<int>(vertex));
    }

    const double filtration_value = static_cast<double>(
        simplex_tree.filtration(f_simplex));

    result.emplace_back(std::move(vertices), filtration_value);
  }

  return result;
}

} // namespace alpha_wasm

EMSCRIPTEN_BINDINGS(gudhi_alpha_module) {
  using namespace emscripten;

  value_object<alpha_wasm::SimplexData>("SimplexData")
    .field("vertices", &alpha_wasm::SimplexData::vertices)
    .field("filtration", &alpha_wasm::SimplexData::filtration);

  register_vector<int>("VectorInt");
  register_vector<double>("VectorDouble");
  register_vector<alpha_wasm::SimplexData>("VectorSimplexData");

  function("computeWeightedAlphaComplex3D", &alpha_wasm::computeWeightedAlphaComplex3D);
}


