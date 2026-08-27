// TDD tests for src/geom/regular_triangulation.hpp — a thin wrapper around
// the vendored Geogram Delaunay PSM (third_party/geogram_delaunay, BSD-3),
// exposing the weighted (regular) 3D triangulation needed by the weighted
// alpha complex.
//
// Input convention matches the existing tda-wasm API: flat [x,y,z,w] per
// point, non-negative weights.
#include "tdd.hpp"

#include "../../src/geom/regular_triangulation.hpp"
#include "../../src/geom/spheres.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <set>
#include <vector>

using tdageom::Ball;
using tdageom::power_sphere;
using tdageom::regular_triangulation_3d;
using tdageom::WeightedPoint;

namespace {

struct Rng {
  std::uint64_t s = 424242424242ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};

double tet_volume(const std::vector<double>& c, const std::array<int, 4>& t) {
  double m[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int d = 0; d < 3; ++d) {
      m[i][d] = c[4 * t[i + 1] + d] - c[4 * t[0] + d];
    }
  }
  const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
                     m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
                     m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  return std::fabs(det) / 6.0;
}

}  // namespace

TEST(rt_single_unweighted_tet) {
  const std::vector<double> coords = {
      0, 0, 0, 0,  1, 0, 0, 0,  0, 1, 0, 0,  0, 0, 1, 0};
  const auto rt = regular_triangulation_3d(coords);
  CHECK(rt.tets.size() == 1);
  if (rt.tets.size() == 1) {
    std::set<int> vs(rt.tets[0].begin(), rt.tets[0].end());
    CHECK(vs == std::set<int>({0, 1, 2, 3}));
  }
  CHECK(std::count(rt.is_hidden.begin(), rt.is_hidden.end(), 1) == 0);
}

TEST(rt_cube_partitions_volume) {
  std::vector<double> coords;
  for (int x = 0; x <= 1; ++x)
    for (int y = 0; y <= 1; ++y)
      for (int z = 0; z <= 1; ++z) {
        coords.insert(coords.end(),
                      {double(x), double(y), double(z), 0.0});
      }
  const auto rt = regular_triangulation_3d(coords);
  CHECK(rt.tets.size() >= 5);
  double vol = 0;
  std::set<int> used;
  for (const auto& t : rt.tets) {
    vol += tet_volume(coords, t);
    used.insert(t.begin(), t.end());
  }
  CHECK_CLOSE(vol, 1.0, 1e-9);
  CHECK(used.size() == 8);  // no hidden vertices in the unweighted cube
}

TEST(rt_heavy_neighbors_hide_center) {
  // Regular tetra corners with large weight; unweighted center is redundant
  // (its power cell is empty), so it must be reported hidden and appear in
  // no tetrahedron.
  // Corners at distance^2 = 3 from the center: the orthogonal sphere of the
  // four corners has r2 = 3 - W, and the center's power distance to it is
  // W - 3. Strictly hidden requires W > 3 (W = 3 is a degenerate tie).
  const double W = 4.0;
  const std::vector<double> coords = {
      1, 1, 1, W,   1, -1, -1, W,   -1, 1, -1, W,   -1, -1, 1, W,
      0, 0, 0, 0.0};
  const auto rt = regular_triangulation_3d(coords);
  CHECK(rt.is_hidden.size() == 5);
  CHECK(rt.is_hidden[4] == 1);
  for (const auto& t : rt.tets) {
    CHECK(std::count(t.begin(), t.end(), 4) == 0);
  }
  CHECK(rt.tets.size() == 1);
}

TEST(rt_unhidden_center_without_weights) {
  // Same configuration but unweighted: the center vertex must participate.
  const std::vector<double> coords = {
      1, 1, 1, 0,   1, -1, -1, 0,   -1, 1, -1, 0,   -1, -1, 1, 0,
      0, 0, 0, 0};
  const auto rt = regular_triangulation_3d(coords);
  CHECK(rt.is_hidden[4] == 0);
  CHECK(rt.tets.size() == 4);  // center splits the tetra into 4
}

TEST(rt_fewer_than_four_points_gives_no_tets) {
  const auto rt = regular_triangulation_3d({0, 0, 0, 0,  1, 0, 0, 0,  0, 1, 0, 0});
  CHECK(rt.tets.empty());
  CHECK(rt.is_hidden.size() == 3);
}

TEST(rt_empty_power_sphere_property_random) {
  // Cross-validation against our own power_sphere primitive: for every
  // tetrahedron of the regular triangulation, the sphere orthogonal to its
  // four weighted vertices has non-negative power distance to every other
  // non-hidden point:  |x - c|^2 - r2 - w_x >= -eps.
  Rng rng;
  for (int trial = 0; trial < 20; ++trial) {
    const int n = 12 + trial;
    std::vector<double> coords;
    for (int i = 0; i < n; ++i) {
      coords.insert(coords.end(), {rng.next() * 5, rng.next() * 5,
                                   rng.next() * 5, std::fabs(rng.next()) * 0.3});
    }
    const auto rt = regular_triangulation_3d(coords);
    CHECK(!rt.tets.empty());
    for (const auto& t : rt.tets) {
      std::vector<WeightedPoint> wps;
      for (int lv = 0; lv < 4; ++lv) {
        const int v = t[lv];
        wps.push_back({{coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]},
                       coords[4 * v + 3]});
      }
      const Ball s = power_sphere(wps);
      for (int j = 0; j < n; ++j) {
        if (rt.is_hidden[j]) continue;
        if (std::count(t.begin(), t.end(), j)) continue;
        const double dx = coords[4 * j] - s.center[0];
        const double dy = coords[4 * j + 1] - s.center[1];
        const double dz = coords[4 * j + 2] - s.center[2];
        const double pow_dist =
            dx * dx + dy * dy + dz * dz - s.r2 - coords[4 * j + 3];
        CHECK(pow_dist >= -1e-7);
      }
    }
  }
}

TEST(rt_interior_faces_shared_by_two_tets) {
  // Combinatorial sanity: in a valid triangulation each triangle face is
  // shared by at most two tetrahedra.
  Rng rng;
  std::vector<double> coords;
  for (int i = 0; i < 30; ++i) {
    coords.insert(coords.end(),
                  {rng.next(), rng.next(), rng.next(), std::fabs(rng.next()) * 0.05});
  }
  const auto rt = regular_triangulation_3d(coords);
  std::set<std::array<int, 3>> seen_once, seen_twice;
  for (const auto& t : rt.tets) {
    for (int skip = 0; skip < 4; ++skip) {
      std::array<int, 3> f;
      int k = 0;
      for (int lv = 0; lv < 4; ++lv) {
        if (lv != skip) f[k++] = t[lv];
      }
      std::sort(f.begin(), f.end());
      if (seen_twice.count(f)) {
        CHECK(false);  // face in more than two tets
      } else if (seen_once.count(f)) {
        seen_once.erase(f);
        seen_twice.insert(f);
      } else {
        seen_once.insert(f);
      }
    }
  }
}

TEST(rt_translation_invariance) {
  // Same combinatorics after a large uniform offset (coordinates should be
  // centered internally before Geogram's paraboloid lifting).
  Rng rng;
  std::vector<double> coords, shifted;
  for (int i = 0; i < 15; ++i) {
    const double x = rng.next(), y = rng.next(), z = rng.next(),
                 w = std::fabs(rng.next()) * 0.1;
    coords.insert(coords.end(), {x, y, z, w});
    shifted.insert(shifted.end(), {x + 1e6, y + 1e6, z + 1e6, w});
  }
  const auto a = regular_triangulation_3d(coords);
  const auto b = regular_triangulation_3d(shifted);
  auto key = [](const std::vector<std::array<int, 4>>& tets) {
    std::set<std::array<int, 4>> k;
    for (auto t : tets) {
      std::sort(t.begin(), t.end());
      k.insert(t);
    }
    return k;
  };
  CHECK(key(a.tets) == key(b.tets));
}
