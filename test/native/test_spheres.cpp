// TDD tests for src/geom/spheres.hpp — written before the implementation.
//
// Two primitives:
//   1. min_enclosing_ball(points)  — smallest ball containing 3D points (Welzl).
//      Used for Čech filtration values.
//   2. power_sphere(weighted pts)  — sphere orthogonal to k+1 weighted points
//      (k <= 3), i.e. the weighted circumsphere. Used for alpha filtration.
//      Convention matches GUDHI/CGAL: point weight w acts as squared radius;
//      sphere (c, r2) is orthogonal to (p, w) iff |c-p|^2 = r2 + w.
#include "tdd.hpp"

#include "../../src/geom/spheres.hpp"

#include <array>
#include <cstdint>
#include <vector>

using tdageom::Ball;
using tdageom::min_enclosing_ball;
using tdageom::power_sphere;
using tdageom::WeightedPoint;

namespace {

// Deterministic LCG so tests are reproducible without <random> seeding drift.
struct Rng {
  std::uint64_t s = 88172645463325252ull;
  double next() {  // uniform-ish in [-1, 1]
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};

double dist2(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  const double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
  return dx * dx + dy * dy + dz * dz;
}

}  // namespace

//---------------------------------------------------------------------------
// min_enclosing_ball
//---------------------------------------------------------------------------

TEST(meb_single_point) {
  const Ball b = min_enclosing_ball({{1.0, 2.0, 3.0}});
  CHECK_CLOSE(b.center[0], 1.0, 1e-12);
  CHECK_CLOSE(b.center[1], 2.0, 1e-12);
  CHECK_CLOSE(b.center[2], 3.0, 1e-12);
  CHECK_CLOSE(b.r2, 0.0, 1e-12);
}

TEST(meb_two_points_midpoint) {
  const Ball b = min_enclosing_ball({{0, 0, 0}, {2, 0, 0}});
  CHECK_CLOSE(b.center[0], 1.0, 1e-12);
  CHECK_CLOSE(b.r2, 1.0, 1e-12);
}

TEST(meb_collinear_inner_point_ignored) {
  const Ball b = min_enclosing_ball({{0, 0, 0}, {1, 0, 0}, {4, 0, 0}});
  CHECK_CLOSE(b.center[0], 2.0, 1e-12);
  CHECK_CLOSE(b.r2, 4.0, 1e-12);
}

TEST(meb_equilateral_triangle) {
  // Side 1 in the xy-plane; circumradius = 1/sqrt(3).
  const Ball b = min_enclosing_ball(
      {{0, 0, 0}, {1, 0, 0}, {0.5, 0.8660254037844386, 0}});
  CHECK_CLOSE(b.r2, 1.0 / 3.0, 1e-12);
}

TEST(meb_obtuse_triangle_diameter_pair) {
  // Obtuse: MEB is the diameter ball of the longest edge, not circumsphere.
  const Ball b = min_enclosing_ball({{0, 0, 0}, {4, 0, 0}, {2, 0.1, 0}});
  CHECK_CLOSE(b.center[0], 2.0, 1e-9);
  CHECK_CLOSE(b.r2, 4.0, 1e-9);
}

TEST(meb_regular_tetrahedron) {
  // Vertices of a regular tetrahedron with side sqrt(8): circumradius sqrt(3).
  const std::vector<std::array<double, 3>> pts = {
      {1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  const Ball b = min_enclosing_ball(pts);
  CHECK_CLOSE(b.center[0], 0.0, 1e-12);
  CHECK_CLOSE(b.r2, 3.0, 1e-12);
}

TEST(meb_random_contains_all_and_is_tight) {
  Rng rng;
  for (int trial = 0; trial < 200; ++trial) {
    const int n = 1 + trial % 12;
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i < n; ++i) pts.push_back({rng.next(), rng.next(), rng.next()});
    const Ball b = min_enclosing_ball(pts);
    // Contains all points.
    double max_d2 = 0;
    for (const auto& p : pts) max_d2 = std::max(max_d2, dist2(p, b.center));
    CHECK(max_d2 <= b.r2 + 1e-9);
    // Tight: some point is (numerically) on the boundary.
    CHECK(max_d2 >= b.r2 - 1e-7);
  }
}

TEST(meb_duplicate_points) {
  const Ball b = min_enclosing_ball({{1, 1, 1}, {1, 1, 1}, {1, 1, 1}});
  CHECK_CLOSE(b.r2, 0.0, 1e-12);
}

//---------------------------------------------------------------------------
// power_sphere — orthogonal sphere of 1..4 weighted points.
// Orthogonality: |c - p|^2 == r2 + w for every defining point (r2 may be
// negative for large weights; it is a power-sphere "squared radius").
//---------------------------------------------------------------------------

namespace {
void check_orthogonal(const Ball& s, const std::vector<WeightedPoint>& wps,
                      double tol = 1e-9) {
  for (const auto& wp : wps) {
    CHECK_CLOSE(dist2(wp.p, s.center), s.r2 + wp.w, tol);
  }
}
}  // namespace

TEST(power_sphere_single_point) {
  // Sphere orthogonal to one weighted point, centered at it: r2 = -w.
  const std::vector<WeightedPoint> wps = {{{2, 0, 0}, 0.25}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 2.0, 1e-12);
  CHECK_CLOSE(s.r2, -0.25, 1e-12);
}

TEST(power_sphere_unweighted_tetra_is_circumsphere) {
  const std::vector<WeightedPoint> wps = {
      {{1, 1, 1}, 0}, {{1, -1, -1}, 0}, {{-1, 1, -1}, 0}, {{-1, -1, 1}, 0}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 0.0, 1e-12);
  CHECK_CLOSE(s.center[1], 0.0, 1e-12);
  CHECK_CLOSE(s.center[2], 0.0, 1e-12);
  CHECK_CLOSE(s.r2, 3.0, 1e-12);
  check_orthogonal(s, wps);
}

TEST(power_sphere_unweighted_edge_is_diametral) {
  const std::vector<WeightedPoint> wps = {{{0, 0, 0}, 0}, {{2, 0, 0}, 0}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, 1.0, 1e-12);
}

TEST(power_sphere_weighted_edge_shifts_center) {
  // Weight on one endpoint pulls the orthogonal center toward the other.
  const std::vector<WeightedPoint> wps = {{{0, 0, 0}, 1.0}, {{2, 0, 0}, 0.0}};
  const Ball s = power_sphere(wps);
  check_orthogonal(s, wps, 1e-12);
  CHECK(s.center[0] > 1.0);
}

TEST(power_sphere_weighted_triangle_orthogonality) {
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0.1}, {{1, 0, 0}, 0.2}, {{0.3, 0.9, 0}, 0.05}};
  const Ball s = power_sphere(wps);
  check_orthogonal(s, wps);
  // Center of the orthogonal sphere of a triangle lies in the triangle plane.
  CHECK_CLOSE(s.center[2], 0.0, 1e-12);
}

TEST(power_sphere_random_orthogonality_all_dims) {
  Rng rng;
  for (int trial = 0; trial < 200; ++trial) {
    const int k = 1 + trial % 4;  // 1..4 defining points
    std::vector<WeightedPoint> wps;
    for (int i = 0; i < k; ++i) {
      wps.push_back({{rng.next() * 3, rng.next() * 3, rng.next() * 3},
                     std::fabs(rng.next()) * 0.2});
    }
    const Ball s = power_sphere(wps);
    check_orthogonal(s, wps, 1e-7);
  }
}

TEST(power_sphere_dependent_first_points) {
  // The DUPLICATE point is not last: the fallback must drop the dependent
  // point, not blindly the last one (regression: returned r2 = 0 at p0).
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0.0}, {{0, 0, 0}, 0.0}, {{2, 0, 0}, 0.0}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, 1.0, 1e-12);
}

TEST(power_sphere_duplicate_at_ends) {
  // Duplicate point NOT adjacent: [A, B, A]. The trailing duplicate is the
  // dependent one; exact solution is the diametral sphere of {A, B}.
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0.0}, {{2, 0, 0}, 0.0}, {{0, 0, 0}, 0.0}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, 1.0, 1e-12);
}

TEST(meb_two_close_points_not_swallowed) {
  // Distinct points 1e-6 apart: the ball must have r2 = (d/2)^2, not 0
  // (regression: absolute containment slack swallowed the second point).
  const double d = 1e-6;
  const Ball b = min_enclosing_ball({{0, 0, 0}, {d, 0, 0}});
  CHECK_CLOSE(b.center[0], d / 2, 1e-13);
  CHECK_CLOSE(b.r2, d * d / 4, d * d / 4 * 1e-6);
}

TEST(meb_small_scale_cluster) {
  // A whole configuration at 1e-6 scale must not collapse.
  const double s = 1e-6;
  const Ball b = min_enclosing_ball(
      {{0, 0, 0}, {s, 0, 0}, {0, s, 0}, {0, 0, s}});
  CHECK(b.r2 > 0.1 * s * s);
  CHECK(b.r2 < s * s);
}

TEST(power_sphere_sliver_tet_not_collapsed) {
  // Sliver tetrahedron (droid finding): ill-conditioned but full-rank.
  // Must NOT be misclassified as rank-deficient and collapsed to a facet
  // sphere (0.5); CGAL gives r2 ≈ 2.56e12 for h = 1e-7.
  const double h = 1e-7;
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0}, {{1, 0, 0}, 0}, {{0, 1, 0}, 0}, {{0.2, 0.2, h}, 0}};
  const Ball s = power_sphere(wps);
  CHECK(s.r2 > 1e11);
  CHECK(std::fabs(s.r2 - 2.56e12) / 2.56e12 < 1e-2);
}

TEST(meb_far_from_origin_cluster) {
  // Cluster of extent 1e-3 offset by 1e8: differences must be computed
  // relative to the cloud, not in absolute coordinates.
  Rng rng;
  std::vector<std::array<double, 3>> pts;
  for (int i = 0; i < 20; ++i) {
    pts.push_back({1e8 + rng.next() * 1e-3, 1e8 + rng.next() * 1e-3,
                   1e8 + rng.next() * 1e-3});
  }
  const Ball b = min_enclosing_ball(pts);
  CHECK(b.r2 < 4e-6);  // sane radius for the cluster extent
  for (const auto& p : pts) {
    CHECK(dist2(p, b.center) <= b.r2 * (1.0 + 1e-3));
  }
}
