// Native TDD for power_sphere (src/geom/spheres.hpp) on 1 to 4 weighted
// points given as a pointer and a count, the form the alpha sweep calls
// (alpha_complex.hpp, sphere_of) since 2026-10-05, with its linear solve
// specialized by size. It must return the frozen copy below (the
// std::vector form as it was at b880a127) bit for bit: centre and r2.
//
// Failure list, written before the change:
//   P1 a pivot chosen differently: ties in |A[r][col]| (the original keeps
//      the first maximal row, strict >), equal points
//   P2 the dependent column it reports changed, so another point is dropped
//   P3 the back substitution or the centre accumulated in another order
//   P4 the degenerate path changed: dropped point, residual test, the second
//      solve with tolerance 0, an exactly singular system
//   P5 the weights entering b (|v_i|^2 - w_i + w_0) or r2 (- w_0) differently
//   P6 counts 1 to 4 not all served (one point: centre p, r2 = -w)
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <stdexcept>
#include <vector>

#include "../../src/geom/spheres.hpp"
#include "tdd.hpp"

namespace frozen {

using tdageom::Ball;
using tdageom::WeightedPoint;

inline double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline std::array<double, 3> sub(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline double dist2(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  const auto d = sub(a, b);
  return dot(d, d);
}
inline int solve(double A[3][3], double b[3], int k, const double col_scale[3], double x[3],
                 double tol_factor = 1e-12) {
  int perm[3] = {0, 1, 2};
  for (int col = 0; col < k; ++col) {
    int piv = col;
    for (int r = col + 1; r < k; ++r) {
      if (std::fabs(A[perm[r]][col]) > std::fabs(A[perm[piv]][col])) piv = r;
    }
    std::swap(perm[col], perm[piv]);
    const double p = A[perm[col]][col];
    if (std::fabs(p) <= tol_factor * (col_scale[col] > 0 ? col_scale[col] : 1.0)) return col;
    for (int r = col + 1; r < k; ++r) {
      const double f = A[perm[r]][col] / p;
      for (int c = col; c < k; ++c) A[perm[r]][c] -= f * A[perm[col]][c];
      b[perm[r]] -= f * b[perm[col]];
    }
  }
  for (int col = k - 1; col >= 0; --col) {
    double s = b[perm[col]];
    for (int c = col + 1; c < k; ++c) s -= A[perm[col]][c] * x[c];
    x[col] = s / A[perm[col]][col];
  }
  return -1;
}
inline Ball power_sphere(const std::vector<WeightedPoint>& wps) {
  if (wps.empty()) throw std::invalid_argument("power_sphere: need at least one point");
  const std::size_t k = wps.size() - 1;
  const auto& p0 = wps[0].p;
  if (k == 0) return {p0, -wps[0].w};
  std::array<double, 3> v[3];
  double A[3][3] = {}, b[3] = {}, lambda[3] = {}, col_scale[3] = {};
  for (std::size_t i = 0; i < k; ++i) v[i] = sub(wps[i + 1].p, p0);
  const auto fill = [&] {
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) A[i][j] = 2.0 * dot(v[i], v[j]);
      b[i] = dot(v[i], v[i]) - wps[i + 1].w + wps[0].w;
      col_scale[i] = A[i][i];
    }
  };
  const auto make_ball = [&] {
    Ball ball;
    ball.center = p0;
    for (std::size_t i = 0; i < k; ++i) {
      for (int c = 0; c < 3; ++c) ball.center[c] += lambda[i] * v[i][c];
    }
    ball.r2 = dist2(ball.center, p0) - wps[0].w;
    return ball;
  };
  fill();
  const int bad_col = solve(A, b, static_cast<int>(k), col_scale, lambda);
  if (bad_col < 0) return make_ball();
  std::vector<WeightedPoint> reduced(wps);
  reduced.erase(reduced.begin() + (bad_col + 1));
  const Ball s = frozen::power_sphere(reduced);
  const WeightedPoint& dropped = wps[bad_col + 1];
  const double residual = dist2(dropped.p, s.center) - s.r2 - dropped.w;
  double scale = std::fabs(s.r2) + std::fabs(dropped.w);
  for (std::size_t i = 0; i < k; ++i) scale = std::max(scale, col_scale[i]);
  if (std::fabs(residual) <= 1e-6 * (scale > 0 ? scale : 1.0)) return s;
  fill();
  if (solve(A, b, static_cast<int>(k), col_scale, lambda, 0.0) < 0) return make_ball();
  return s;
}

}  // namespace frozen

namespace {

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

bool same_ball(const tdageom::Ball& a, const tdageom::Ball& b) {
  return bits(a.r2) == bits(b.r2) && bits(a.center[0]) == bits(b.center[0]) &&
         bits(a.center[1]) == bits(b.center[1]) && bits(a.center[2]) == bits(b.center[2]);
}

}  // namespace

TEST(power_sphere_pointer_form_is_the_frozen_one_bit_for_bit_P1_to_P6) {
  std::mt19937_64 rng(20261005);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  int compared = 0, mismatches = 0;
  for (int trial = 0; trial < 60000; ++trial) {
    const int count = 1 + trial % 4;
    const int kind = (trial / 4) % 8;
    std::vector<tdageom::WeightedPoint> wps(static_cast<std::size_t>(count));
    for (auto& w : wps) {
      w.p = {u(rng), u(rng), u(rng)};
      w.w = kind >= 6 ? 0.01 * u(rng) : 0.0;
    }
    if (kind == 1 && count >= 2) wps[std::size_t(count - 1)].p = wps[0].p;  // repeated point
    if (kind == 2 && count >= 3) {                                          // collinear
      for (int i = 2; i < count; ++i) {
        const double t = 3 * u(rng) - 1;
        for (int d = 0; d < 3; ++d) wps[std::size_t(i)].p[std::size_t(d)] = wps[0].p[std::size_t(d)] + t * (wps[1].p[std::size_t(d)] - wps[0].p[std::size_t(d)]);
      }
    }
    if (kind == 3 && count == 4) {  // coplanar
      const double a = u(rng), b = u(rng);
      for (int d = 0; d < 3; ++d) wps[3].p[std::size_t(d)] = wps[0].p[std::size_t(d)] + a * (wps[1].p[std::size_t(d)] - wps[0].p[std::size_t(d)]) + b * (wps[2].p[std::size_t(d)] - wps[0].p[std::size_t(d)]);
    }
    if (kind == 4 && count >= 3) {  // nearly collinear / coplanar (sliver)
      for (int d = 0; d < 3; ++d) wps[std::size_t(count - 1)].p[std::size_t(d)] = 0.5 * (wps[0].p[std::size_t(d)] + wps[1].p[std::size_t(d)]) + 1e-13 * u(rng);
    }
    if (kind == 5) {  // a lattice: exact ties in the pivot search
      for (auto& w : wps) for (auto& x : w.p) x = std::floor(4 * x) / 4;
    }
    if (kind == 7) {  // far from the origin
      for (auto& w : wps) for (auto& x : w.p) x += 1e6;
    }
    const tdageom::Ball want = frozen::power_sphere(wps);
    const tdageom::Ball got = tdageom::power_sphere(wps.data(), wps.size());
    const tdageom::Ball got_vector = tdageom::power_sphere(wps);
    if (!same_ball(want, got) || !same_ball(want, got_vector)) {
      if (mismatches++ < 3) std::printf("  trial %d (count %d, kind %d): r2 %.17g vs %.17g\n", trial, count, kind, want.r2, got.r2);
    }
    ++compared;
  }
  CHECK(mismatches == 0);
  CHECK(compared == 60000);
  CHECK_THROWS(tdageom::power_sphere(static_cast<const tdageom::WeightedPoint*>(nullptr), 0));
}
