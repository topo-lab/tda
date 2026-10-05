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
#include <cstdio>
#include <cstring>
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

// min_enclosing_ball_small (dimensions 1 to 3, no allocation) is the generic
// code operation for operation: every center coordinate and r2 bit for bit,
// on random clouds and on the inputs that take its rare branches (repeated
// and collinear / coplanar points, which send circumsphere through the
// dropped-point test and ball_of_support through the subset search),
// cospherical lattices, far-from-origin and tiny clouds, 1 to 16 points.
TEST(meb_small_is_the_generic_ball_bit_for_bit) {
  std::uint64_t state = 20261005ull;
  const auto uniform = [&] {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  const auto bits = [](double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, sizeof u);
    return u;
  };
  int compared = 0, mismatches = 0;
  const auto check = [&](const std::vector<double>& pts, int dim) {
    const std::size_t n = pts.size() / std::size_t(dim);
    double center[3] = {0, 0, 0};
    double r2 = 0;
    CHECK(tdageom::min_enclosing_ball_small(pts.data(), n, dim, center, r2));
    const BallNd want = min_enclosing_ball_nd(pts, dim);
    bool same = bits(r2) == bits(want.r2);
    for (int d = 0; d < dim; ++d) same = same && bits(center[d]) == bits(want.center[std::size_t(d)]);
    if (!same && mismatches++ < 3) {
      std::printf("  dim %d, %zu points: r2 %.17g vs %.17g\n", dim, n, r2, want.r2);
    }
    ++compared;
  };
  for (int dim = 1; dim <= 3; ++dim) {
    for (std::size_t n = 1; n <= 16; ++n) {
      for (int trial = 0; trial < 300; ++trial) {
        std::vector<double> pts(n * std::size_t(dim));
        const int kind = trial % 6;
        const double scale = kind == 4 ? 1e-9 : 1.0;
        const double offset = kind == 3 ? 1e6 : 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          for (int d = 0; d < dim; ++d) {
            double x = uniform();
            if (kind == 1) x = std::floor(4 * x) / 4;  // lattice: cospherical, repeated
            pts[i * std::size_t(dim) + std::size_t(d)] = offset + scale * x;
          }
          if (kind == 2 && dim >= 2) {  // on a line (2D) or a plane (3D) through 0
            const std::size_t at = i * std::size_t(dim);
            pts[at + std::size_t(dim) - 1] = 0.5 * pts[at];
          }
          if (kind == 5 && i > 0 && uniform() < 0.4) {  // a repeat of an earlier point
            const std::size_t from = std::size_t(uniform() * double(i));
            for (int d = 0; d < dim; ++d) pts[i * std::size_t(dim) + std::size_t(d)] = pts[from * std::size_t(dim) + std::size_t(d)];
          }
        }
        check(pts, dim);
      }
    }
    // Exact degeneracies: all points equal; two points; three collinear.
    check(std::vector<double>(std::size_t(dim) * 5, 0.25), dim);
  }
  check({0, 0, 1, 0, 2, 0}, 2);
  check({0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3}, 3);
  check({0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0}, 3);  // four coplanar, cocircular
  CHECK(mismatches == 0);
  CHECK(compared == 3 * 16 * 300 + 3 + 3);
  double c[4];
  double r2;
  CHECK(!tdageom::min_enclosing_ball_small(std::vector<double>(8, 0.0).data(), 2, 4, c, r2));  // 4-D: generic
  CHECK(!tdageom::min_enclosing_ball_small(std::vector<double>(17 * 3, 0.0).data(), 17, 3, c, r2));
}

// The same on degenerate supports handed to ball_of_support directly, which
// is where the rare branches live: a repeated point, collinear and coplanar
// supports, nearly collinear ones (1e-13 off the line). On these 20,000
// supports the generic code takes the dropped-point test about 10,000 times,
// the second (tolerance 0) solve about 7,000 times and the subset search
// about 1,800 times (counted once, by instrumenting a copy of the header).
TEST(meb_small_support_branches_bit_for_bit) {
  std::uint64_t state = 99ull;
  const auto uniform = [&] {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  const auto bits = [](double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, sizeof u);
    return u;
  };
  int mismatches = 0;
  for (int trial = 0; trial < 20000; ++trial) {
    const int dim = 1 + trial % 3;
    const int count = 1 + (trial / 3) % (dim + 1);
    std::vector<double> pts(std::size_t(count * dim));
    const int kind = (trial / 12) % 5;
    for (auto& x : pts) x = uniform();
    const auto at = [&](int i, int d) -> double& { return pts[std::size_t(i * dim + d)]; };
    if (kind == 1 && count >= 2) {  // a repeat of point 0
      const int j = 1 + int(uniform() * (count - 1));
      for (int d = 0; d < dim; ++d) at(j, d) = at(0, d);
    }
    if (kind == 2 && count >= 3) {  // collinear
      for (int i = 2; i < count; ++i) {
        const double t = uniform() * 3 - 1;
        for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d));
      }
    }
    if (kind == 3 && count >= 4 && dim == 3) {  // coplanar
      for (int i = 3; i < count; ++i) {
        const double a = uniform(), b = uniform();
        for (int d = 0; d < 3; ++d) at(i, d) = at(0, d) + a * (at(1, d) - at(0, d)) + b * (at(2, d) - at(0, d));
      }
    }
    if (kind == 4 && count >= 3) {  // nearly collinear
      for (int i = 2; i < count; ++i) {
        const double t = uniform();
        for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d)) + 1e-13 * uniform();
      }
    }
    std::vector<const double*> support(static_cast<std::size_t>(count));
    const double* ptrs[4];
    for (int i = 0; i < count; ++i) ptrs[i] = support[std::size_t(i)] = pts.data() + i * dim;
    const BallNd want = tdageom::detail_nd::ball_of_support(support, dim);
    double center[3] = {0, 0, 0};
    double r2 = 0;
    if (dim == 1) {
      const auto b = tdageom::detail_nd_small::ball_of_support<1>(ptrs, count);
      std::copy(b.center, b.center + 1, center);
      r2 = b.r2;
    } else if (dim == 2) {
      const auto b = tdageom::detail_nd_small::ball_of_support<2>(ptrs, count);
      std::copy(b.center, b.center + 2, center);
      r2 = b.r2;
    } else {
      const auto b = tdageom::detail_nd_small::ball_of_support<3>(ptrs, count);
      std::copy(b.center, b.center + 3, center);
      r2 = b.r2;
    }
    bool same = bits(r2) == bits(want.r2);
    for (int d = 0; d < dim; ++d) same = same && bits(center[d]) == bits(want.center[std::size_t(d)]);
    if (!same) ++mismatches;
  }
  CHECK(mismatches == 0);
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
