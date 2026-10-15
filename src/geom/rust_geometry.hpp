// The Rust geometry the C++ builders still in src/geom call
// (rust/tda-core/src/geometry through the C ABI of
// rust/tda-core-c/src/geometry.rs, linked into the module by
// scripts/build_ph.sh and into the native tests by test/native/run.sh):
//
//   rs::power_sphere      the sphere orthogonal to 1 to 4 weighted points in
//                         3D (weighted alpha, k-fold cover); until 2026-10-15
//                         src/geom/spheres.hpp
//   rs::cech_ball_values  the Čech value rule over a complex given with its
//                         facet tables (Delaunay–Čech); until 2026-10-15
//                         detail_cech::simplex_ball of src/geom/cech_complex.hpp
//
// The C++ they replaced is in test/native (spheres.hpp, cech_complex.hpp) as
// the native tests' oracle; the Rust gives the same bits
// (test/native/test_rust_geometry.cpp). Only argument plumbing is here.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

extern "C" {
struct TdaBallLevel {
  const std::int32_t* simplices;
  const std::uint32_t* facets;
  double* values;
  std::size_t count;
};
std::uint32_t tda_power_sphere(const double* points, std::size_t count, double* out);
std::uint32_t tda_cech_ball_values(const double* points, std::size_t len, std::uint32_t dim,
                                   const TdaBallLevel* levels, std::size_t num_levels);
}

namespace tdageom {
namespace rs {

/// A sphere: center and squared radius (may be negative).
struct Ball {
  std::array<double, 3> center{0, 0, 0};
  double r2 = 0;
};

/// A point and its weight (a squared radius).
struct WeightedPoint {
  std::array<double, 3> p{0, 0, 0};
  double w = 0;
};

/// The sphere orthogonal to `count` (1 to 4) weighted points, center in
/// their affine hull (rust/tda-core/src/geometry/power_sphere.rs).
inline Ball power_sphere(const WeightedPoint* wps, std::size_t count) {
  if (count == 0 || count > 4) throw std::invalid_argument("power_sphere: need 1 to 4 points");
  double in[16];
  for (std::size_t i = 0; i < count; ++i) {
    in[4 * i] = wps[i].p[0];
    in[4 * i + 1] = wps[i].p[1];
    in[4 * i + 2] = wps[i].p[2];
    in[4 * i + 3] = wps[i].w;
  }
  double out[4];
  if (tda_power_sphere(in, count, out) != 0) throw std::invalid_argument("power_sphere: need 1 to 4 points");
  return Ball{{out[0], out[1], out[2]}, out[3]};
}

inline Ball power_sphere(const std::vector<WeightedPoint>& wps) {
  if (wps.empty()) throw std::invalid_argument("power_sphere: need at least one point");
  return power_sphere(wps.data(), wps.size());
}

/// The Čech values of dimensions 1 to `top` of a complex
/// (rust/tda-core/src/geometry/cech.rs, ball_values): `simplices[d]` holds
/// d + 1 ascending vertex ids per simplex, `facets[d]` its facet indices into
/// dimension d - 1 (facet j omits vertex j), `values[d]` receives the radii
/// (resized here). Dimension 0 is not read.
inline void cech_ball_values(const std::vector<double>& points, int dim, int top,
                             const std::vector<int>* simplices, const std::vector<std::uint32_t>* facets,
                             std::vector<double>* values) {
  std::vector<TdaBallLevel> levels;
  for (int d = 1; d <= top; ++d) {
    const std::size_t count = simplices[d].size() / (std::size_t(d) + 1);
    values[d].resize(count);
    levels.push_back({simplices[d].data(), d >= 2 ? facets[d].data() : nullptr, values[d].data(), count});
  }
  if (tda_cech_ball_values(points.data(), points.size(), static_cast<std::uint32_t>(dim), levels.data(),
                           levels.size()) != 0) {
    throw std::logic_error("cech_ball_values: the complex's arrays do not fit together (internal)");
  }
}

}  // namespace rs
}  // namespace tdageom
