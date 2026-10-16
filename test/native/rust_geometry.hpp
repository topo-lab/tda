// The Rust geometry the C++ oracles here call (src/geom until 2026-10-16)
// (rust/tda-core/src/geometry through the C ABI of
// rust/tda-core-c/src/geometry.rs, linked into the native tests by
// test/native/run.sh; into the Emscripten module until 2026-10-16):
//
//   rs::power_sphere      the sphere orthogonal to 1 to 4 weighted points in
//                         3D (the k-fold cover); until 2026-10-15
//                         src/geom/spheres.hpp
//
// The C++ it replaced is in test/native (spheres.hpp) as the native tests'
// oracle; the Rust gives the same bits (test/native/test_rust_geometry.cpp).
// Only argument plumbing is here.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

extern "C" {
std::uint32_t tda_power_sphere(const double* points, std::size_t count, double* out);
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

}  // namespace rs
}  // namespace tdageom
