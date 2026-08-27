// Edge-case coverage for src/geom: input-validation errors and the
// degenerate-geometry fallbacks (affinely dependent point sets) that the
// mainline TDD suites don't reach.
#include "tdd.hpp"

#include "../../src/geom/cech_complex.hpp"
#include "../../src/geom/regular_triangulation.hpp"
#include "../../src/geom/sampling.hpp"
#include "../../src/geom/spheres.hpp"
#include "../../src/geom/spheres_nd.hpp"

#include <cmath>
#include <vector>

using tdageom::Ball;
using tdageom::BallNd;
using tdageom::cech_complex;
using tdageom::choose_n_farthest_points;
using tdageom::min_enclosing_ball;
using tdageom::min_enclosing_ball_nd;
using tdageom::nearest_landmark_table;
using tdageom::power_sphere;
using tdageom::regular_triangulation_3d;
using tdageom::WeightedPoint;

//---------------------------------------------------------------------------
// Input validation
//---------------------------------------------------------------------------

TEST(validation_spheres) {
  CHECK_THROWS(power_sphere({}));
  CHECK_THROWS(min_enclosing_ball({}));
}

TEST(validation_spheres_nd) {
  CHECK_THROWS(min_enclosing_ball_nd({1, 2, 3}, 0));
  CHECK_THROWS(min_enclosing_ball_nd({}, 3));
  CHECK_THROWS(min_enclosing_ball_nd({1, 2, 3, 4}, 3));  // not a multiple
}

TEST(validation_regular_triangulation) {
  CHECK_THROWS(regular_triangulation_3d({1, 2, 3}));           // not [x,y,z,w]
  CHECK_THROWS(regular_triangulation_3d({0, 0, 0, -1.0,        // negative w
                                         1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0}));
}

TEST(validation_cech) {
  const std::vector<double> pts = {0, 0, 0, 1, 0, 0};
  CHECK_THROWS(cech_complex(pts, 0, 1.0, 3));
  CHECK_THROWS(cech_complex({1, 2, 3, 4}, 3, 1.0, 3));  // not a multiple
  CHECK_THROWS(cech_complex(pts, 3, 0.0, 3));           // radius must be > 0
  CHECK_THROWS(cech_complex(pts, 3, 1.0, -1));
}

TEST(validation_sampling) {
  CHECK_THROWS(choose_n_farthest_points({1, 2, 3, 4}, 3, 2, 0));
  CHECK_THROWS(choose_n_farthest_points({0, 0, 0, 1, 0, 0}, 3, 2, 5));
  CHECK_THROWS(nearest_landmark_table({1, 2, 3, 4}, 3, {0}));
}

//---------------------------------------------------------------------------
// Degenerate geometry: affinely dependent defining sets must fall back to
// the sphere of an independent subset instead of dividing by ~0.
//---------------------------------------------------------------------------

TEST(power_sphere_collinear_points_falls_back) {
  // Three collinear points: the third is dropped; result is the orthogonal
  // sphere of the first two, which the third must also be orthogonal to
  // only if consistent — here we just require a finite, sane result that is
  // orthogonal to the two retained points.
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0.0}, {{2, 0, 0}, 0.0}, {{1, 0, 0}, 0.0}};
  const Ball s = power_sphere(wps);
  CHECK(std::isfinite(s.r2));
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, 1.0, 1e-12);
}

TEST(power_sphere_duplicate_points_fall_back) {
  const std::vector<WeightedPoint> wps = {
      {{1, 1, 1}, 0.1}, {{1, 1, 1}, 0.1}, {{1, 1, 1}, 0.1}};
  const Ball s = power_sphere(wps);
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, -0.1, 1e-12);
}

TEST(power_sphere_coplanar_four_points_fall_back) {
  // Four coplanar points: degenerate as a tetrahedron; must return the
  // sphere of the first three (all in the z = 0 plane).
  const std::vector<WeightedPoint> wps = {
      {{0, 0, 0}, 0}, {{2, 0, 0}, 0}, {{0, 2, 0}, 0}, {{2, 2, 0}, 0}};
  const Ball s = power_sphere(wps);
  CHECK(std::isfinite(s.r2));
  CHECK_CLOSE(s.center[2], 0.0, 1e-12);
}

TEST(circumsphere_nd_degenerate_support_falls_back) {
  // Exercise the n-d fallback directly with a dependent support set.
  const std::vector<double> a = {0, 0}, b = {2, 0}, c = {1, 0};
  std::vector<const double*> support = {a.data(), b.data(), c.data()};
  const BallNd s = tdageom::detail_nd::circumsphere(support, 2);
  CHECK_CLOSE(s.center[0], 1.0, 1e-12);
  CHECK_CLOSE(s.r2, 1.0, 1e-12);
}

TEST(meb_many_collinear_points) {
  // Collinear inputs stress Welzl's degenerate support handling end to end.
  std::vector<std::array<double, 3>> pts;
  std::vector<double> flat;
  for (int i = 0; i <= 10; ++i) {
    pts.push_back({double(i), 0, 0});
    flat.insert(flat.end(), {double(i), 0, 0});
  }
  const Ball b3 = min_enclosing_ball(pts);
  CHECK_CLOSE(b3.center[0], 5.0, 1e-9);
  CHECK_CLOSE(b3.r2, 25.0, 1e-9);
  const BallNd bn = min_enclosing_ball_nd(flat, 3);
  CHECK_CLOSE(bn.center[0], 5.0, 1e-9);
  CHECK_CLOSE(bn.r2, 25.0, 1e-9);
}

TEST(cech_max_dim_zero_returns_vertices_only) {
  const std::vector<double> pts = {0, 0, 0, 1, 0, 0};
  const auto simplices = cech_complex(pts, 3, 1.0, 0);
  CHECK(simplices.size() == 2);
  for (const auto& s : simplices) CHECK(s.vertices.size() == 1);
}

TEST(fps_single_landmark_early_return) {
  const auto lm = choose_n_farthest_points({0, 0, 0, 1, 0, 0}, 3, 1, 1);
  CHECK(lm.size() == 1);
  CHECK(lm[0] == 1);
}
