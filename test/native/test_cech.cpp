// TDD tests for src/geom/spheres_nd.hpp (d-dimensional min enclosing ball)
// and src/geom/cech_complex.hpp (permissive Čech complex).
//
// Oracle: cech_fixture.hpp generated from the CGAL-backed WASM build.
#include "tdd.hpp"

#include "../../src/geom/cech_complex.hpp"
#include "../../src/geom/spheres_nd.hpp"
#include "cech_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

using tdageom::BallNd;
using tdageom::cech_complex;
using tdageom::min_enclosing_ball_nd;
using tdageom::Simplex;

namespace {

struct Rng {
  std::uint64_t s = 777777777ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};

void normalize(std::vector<Simplex>& simplices) {
  for (auto& s : simplices) std::sort(s.vertices.begin(), s.vertices.end());
  std::sort(simplices.begin(), simplices.end(),
            [](const Simplex& a, const Simplex& b) {
              if (a.vertices.size() != b.vertices.size())
                return a.vertices.size() < b.vertices.size();
              return a.vertices < b.vertices;
            });
}

}  // namespace

//---------------------------------------------------------------------------
// n-dimensional min enclosing ball
//---------------------------------------------------------------------------

TEST(mebnd_matches_3d_regular_tetrahedron) {
  const std::vector<double> pts = {1, 1, 1,  1, -1, -1,  -1, 1, -1,  -1, -1, 1};
  const BallNd b = min_enclosing_ball_nd(pts, 3);
  CHECK_CLOSE(b.r2, 3.0, 1e-12);
}

TEST(mebnd_2d_obtuse_triangle) {
  const std::vector<double> pts = {0, 0,  4, 0,  2, 0.1};
  const BallNd b = min_enclosing_ball_nd(pts, 2);
  CHECK_CLOSE(b.center[0], 2.0, 1e-9);
  CHECK_CLOSE(b.r2, 4.0, 1e-9);
}

TEST(mebnd_4d_cross_polytope) {
  // Unit vectors +/- e_i in R^4: MEB is the unit ball.
  std::vector<double> pts;
  for (int i = 0; i < 4; ++i) {
    for (int sign = -1; sign <= 1; sign += 2) {
      std::vector<double> p(4, 0.0);
      p[i] = sign;
      pts.insert(pts.end(), p.begin(), p.end());
    }
  }
  const BallNd b = min_enclosing_ball_nd(pts, 4);
  CHECK_CLOSE(b.r2, 1.0, 1e-9);
  for (int d = 0; d < 4; ++d) CHECK_CLOSE(b.center[d], 0.0, 1e-9);
}

TEST(mebnd_random_contains_all_tight) {
  Rng rng;
  for (int trial = 0; trial < 100; ++trial) {
    const int dim = 2 + trial % 4;  // 2..5
    const int n = 1 + trial % 9;
    std::vector<double> pts;
    for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next());
    const BallNd b = min_enclosing_ball_nd(pts, dim);
    double max_d2 = 0;
    for (int i = 0; i < n; ++i) {
      double d2 = 0;
      for (int d = 0; d < dim; ++d) {
        const double diff = pts[i * dim + d] - b.center[d];
        d2 += diff * diff;
      }
      max_d2 = std::max(max_d2, d2);
    }
    CHECK(max_d2 <= b.r2 + 1e-9);
    CHECK(max_d2 >= b.r2 - 1e-7);
  }
}

//---------------------------------------------------------------------------
// Čech complex
//---------------------------------------------------------------------------

TEST(cech_filtration_monotone_and_bounded) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 18 * 3; ++i) pts.push_back(rng.next() * 2);
  const double max_radius = 0.9;
  auto simplices = cech_complex(pts, 3, max_radius, 3);
  CHECK(!simplices.empty());
  std::map<std::vector<int>, double> filt;
  for (auto& s : simplices) {
    auto v = s.vertices;
    std::sort(v.begin(), v.end());
    CHECK(s.filtration <= max_radius + 1e-12);
    filt[v] = s.filtration;
  }
  for (const auto& [v, f] : filt) {
    if (v.size() < 2) continue;
    for (std::size_t skip = 0; skip < v.size(); ++skip) {
      std::vector<int> facet;
      for (std::size_t i = 0; i < v.size(); ++i) {
        if (i != skip) facet.push_back(v[i]);
      }
      auto it = filt.find(facet);
      CHECK(it != filt.end());
      if (it != filt.end()) CHECK(it->second <= f + 1e-12);
    }
  }
}

TEST(cech_matches_cgal_oracle) {
  for (const auto& fixture : cech_fixture_cases()) {
    auto simplices = cech_complex(fixture.points, fixture.dim,
                                  fixture.max_radius, fixture.max_simplex_dim);
    normalize(simplices);
    if (simplices.size() != fixture.simplices.size()) {
      std::printf("  case %s: got %zu simplices, oracle has %zu\n",
                  fixture.name.c_str(), simplices.size(),
                  fixture.simplices.size());
      CHECK(false);
      continue;
    }
    int bad = 0;
    for (std::size_t i = 0; i < simplices.size(); ++i) {
      if (simplices[i].vertices != fixture.simplices[i]) { ++bad; continue; }
      const double expect = fixture.filtrations[i];
      if (std::fabs(simplices[i].filtration - expect) >
          1e-9 * (1.0 + std::fabs(expect))) {
        ++bad;
      }
    }
    if (bad) {
      std::printf("  case %s: %d mismatches\n", fixture.name.c_str(), bad);
    }
    CHECK(bad == 0);
  }
}

TEST(mebnd_two_close_points_not_swallowed) {
  const double d = 1e-6;
  const BallNd b = min_enclosing_ball_nd({0, 0, d, 0}, 2);
  CHECK_CLOSE(b.center[0], d / 2, 1e-13);
  CHECK_CLOSE(b.r2, d * d / 4, d * d / 4 * 1e-6);
}

TEST(mebnd_far_from_origin_cluster) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 20 * 3; ++i) pts.push_back(1e8 + rng.next() * 1e-3);
  const BallNd b = min_enclosing_ball_nd(pts, 3);
  CHECK(b.r2 < 4e-6);
  for (int i = 0; i < 20; ++i) {
    double d2 = 0;
    for (int d = 0; d < 3; ++d) {
      const double diff = pts[i * 3 + d] - b.center[d];
      d2 += diff * diff;
    }
    CHECK(d2 <= b.r2 * (1.0 + 1e-3));
  }
}

TEST(cech_simplex_budget_throws) {
  // Dense cluster: every subset qualifies; a tiny budget must fail fast
  // with an exception instead of exhausting browser memory.
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 12 * 3; ++i) pts.push_back(rng.next() * 0.01);
  CHECK_THROWS(cech_complex(pts, 3, 1.0, 4, /*max_simplices=*/50));
}
