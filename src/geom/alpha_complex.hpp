// Permissive weighted alpha complex in 3D — no CGAL.
//
// Combinatorics: weighted (regular) triangulation from the vendored Geogram
// Delaunay PSM (BSD-3). Filtration values: reimplementation of the GUDHI
// Alpha_complex algorithm (GUDHI is MIT-licensed) on our power_sphere
// primitive.
//
// Degenerate (lower affine rank) input degrades gracefully like the CGAL
// build: coplanar clouds are projected onto their affine hull and
// triangulated with Geogram's 2D weighted Delaunay ("BPOW2d"); collinear
// clouds use a 1D regular triangulation (lower convex hull of the lifted
// parabola); coincident clouds keep the max-weight vertex. The filtration
// sweep is dimension-agnostic and always computes spheres in the original
// 3D coordinates.
//
// Sweep, per simplex σ by decreasing dimension:
//   - if unassigned, filtration(σ) = squared radius of the sphere orthogonal
//     to σ's weighted vertices (may be negative in the weighted case);
//   - for each facet τ of σ:
//       if assigned(τ):        filtration(τ) = min(filtration(τ), filtration(σ))
//       else if τ not Gabriel: filtration(τ) = filtration(σ)
//     where "τ not Gabriel" means the vertex of σ opposite τ has negative
//     power distance to τ's orthogonal sphere.
// A final ascending repair sweep enforces monotonicity against rounding
// (GUDHI runs make_filtration_non_decreasing likewise).
//
// Optional cutoff: `max_squared_radius` (default +infinity, i.e. unbounded)
// drops simplices whose filtration value exceeds it from the emitted stream.
// This is a pure emission filter, applied after the full sweep above, so it
// cannot change any surviving simplex's value and cannot violate closure
// under faces: the alpha filtration is monotone (a facet's value is <= its
// coface's), so if a coface's value clears the bound and is dropped, every
// one of its facets already has a value <= the bound and is kept regardless.
// Dropping simplices above the bound therefore never requires dropping
// anything below it. Unbounded callers (the default) see bit-identical
// output to the pre-cutoff implementation.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "regular_triangulation.hpp"
#include "spheres.hpp"

namespace tdageom {

struct AlphaSimplex {
  std::vector<int> vertices;
  double filtration = 0;
};

namespace detail_alpha {

// 1D weighted regular triangulation: indices of surviving (non-hidden)
// points in line order, via the lower convex hull of (t, t^2 - w). A point
// below the hull chord of its neighbours has an empty power cell.
inline std::vector<int> regular_1d(const std::vector<double>& t,
                                   const std::vector<double>& w) {
  const std::size_t n = t.size();
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    if (t[a] != t[b]) return t[a] < t[b];
    return w[a] > w[b];  // coincident along the line: max weight first
  });
  const auto h = [&](int i) { return t[i] * t[i] - w[i]; };
  std::vector<int> hull;
  for (const int i : order) {
    if (!hull.empty() && t[hull.back()] == t[i]) continue;  // dominated tie
    while (hull.size() >= 2) {
      const int o = hull[hull.size() - 2], a = hull.back();
      const double cross = (t[a] - t[o]) * (h(i) - h(o)) -
                           (h(a) - h(o)) * (t[i] - t[o]);
      if (cross <= 0) {
        hull.pop_back();  // a lies on or above chord o->i: hidden
      } else {
        break;
      }
    }
    hull.push_back(i);
  }
  return hull;
}

}  // namespace detail_alpha

inline std::vector<AlphaSimplex> weighted_alpha_complex_3d(
    const std::vector<double>& coords,
    double max_squared_radius = std::numeric_limits<double>::infinity()) {
  if (coords.size() % 4 != 0 || coords.empty()) {
    throw std::invalid_argument(
        "weighted_alpha_complex_3d: coords must be non-empty [x,y,z,w] per "
        "point");
  }
  const std::size_t n = coords.size() / 4;
  for (std::size_t i = 0; i < n; ++i) {
    if (coords[4 * i + 3] < 0) {
      throw std::invalid_argument(
          "weighted_alpha_complex_3d: weights must be non-negative");
    }
  }

  const auto wpoint = [&coords](int v) {
    return WeightedPoint{{coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]},
                         coords[4 * v + 3]};
  };

  //--- Affine rank detection on centered coordinates -----------------------
  double c[3] = {0, 0, 0};
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) c[d] += coords[4 * i + d];
  }
  for (int d = 0; d < 3; ++d) c[d] /= double(n);
  const auto centered = [&](std::size_t i, int d) {
    return coords[4 * i + d] - c[d];
  };

  const auto largest_residual = [&](const double* e1, const double* e2,
                                    std::size_t& arg) {
    double best = 0;
    arg = n;
    for (std::size_t i = 0; i < n; ++i) {
      double q[3] = {centered(i, 0), centered(i, 1), centered(i, 2)};
      if (e1) {
        const double p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
        for (int d = 0; d < 3; ++d) q[d] -= p * e1[d];
      }
      if (e2) {
        const double p = q[0] * e2[0] + q[1] * e2[1] + q[2] * e2[2];
        for (int d = 0; d < 3; ++d) q[d] -= p * e2[d];
      }
      const double norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
      if (norm2 > best) {
        best = norm2;
        arg = i;
      }
    }
    return best;
  };

  std::size_t arg = 0;
  const double extent2 = largest_residual(nullptr, nullptr, arg);
  // Relative rank tolerance: directions thinner than ~1e-11 of the cloud
  // extent are treated as flat (exactly representable planes/lines have
  // residual 0; genuinely-3D slivers above this survive on the 3D path).
  const double tol2 = 1e-22 * extent2;

  int rank = 0;
  double e1[3] = {0, 0, 0}, e2[3] = {0, 0, 0};
  if (extent2 > 0) {
    rank = 1;
    double norm = std::sqrt(extent2);
    for (int d = 0; d < 3; ++d) e1[d] = centered(arg, d) / norm;
    const double r2 = largest_residual(e1, nullptr, arg);
    if (r2 > tol2) {
      rank = 2;
      double q[3] = {centered(arg, 0), centered(arg, 1), centered(arg, 2)};
      const double p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
      for (int d = 0; d < 3; ++d) q[d] -= p * e1[d];
      norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
      for (int d = 0; d < 3; ++d) e2[d] = q[d] / norm;
      if (largest_residual(e1, e2, arg) > tol2) rank = 3;
    }
  }

  //--- Rank 0: coincident points — the max-weight vertex survives ----------
  if (rank == 0) {
    int best = 0;
    for (std::size_t i = 1; i < n; ++i) {
      if (coords[4 * i + 3] > coords[4 * std::size_t(best) + 3]) best = int(i);
    }
    const double f = -coords[4 * std::size_t(best) + 3];
    if (f > max_squared_radius) return {};
    return {{{best}, f}};
  }

  //--- Triangulate at the detected rank ------------------------------------
  std::vector<std::vector<int>> cells;
  std::vector<char> is_hidden(n, 0);
  const int max_dim = rank;

  if (rank == 3) {
    const RegularTriangulation3D rt = regular_triangulation_3d(coords);
    if (rt.tets.empty()) {
      throw std::runtime_error(
          "weighted_alpha_complex_3d: full-rank input produced no "
          "tetrahedra (unexpected)");
    }
    is_hidden = rt.is_hidden;
    cells.reserve(rt.tets.size());
    for (const auto& t : rt.tets) cells.push_back({t[0], t[1], t[2], t[3]});
  } else if (rank == 2) {
    std::vector<double> uvw(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
      uvw[3 * i] = centered(i, 0) * e1[0] + centered(i, 1) * e1[1] +
                   centered(i, 2) * e1[2];
      uvw[3 * i + 1] = centered(i, 0) * e2[0] + centered(i, 1) * e2[1] +
                       centered(i, 2) * e2[2];
      uvw[3 * i + 2] = coords[4 * i + 3];
    }
    const RegularTriangulation2D rt = regular_triangulation_2d(uvw);
    is_hidden = rt.is_hidden;
    cells.reserve(rt.tris.size());
    for (const auto& t : rt.tris) cells.push_back({t[0], t[1], t[2]});
  } else {  // rank == 1
    std::vector<double> t(n), w(n);
    for (std::size_t i = 0; i < n; ++i) {
      t[i] = centered(i, 0) * e1[0] + centered(i, 1) * e1[1] +
             centered(i, 2) * e1[2];
      w[i] = coords[4 * i + 3];
    }
    const std::vector<int> hull = detail_alpha::regular_1d(t, w);
    std::vector<char> on_hull(n, 0);
    for (const int i : hull) on_hull[std::size_t(i)] = 1;
    for (std::size_t i = 0; i < n; ++i) is_hidden[i] = !on_hull[i];
    for (std::size_t i = 0; i + 1 < hull.size(); ++i) {
      cells.push_back({hull[i], hull[i + 1]});
    }
  }

  //--- Collect faces of all cells, grouped by dimension --------------------
  //
  // A simplex is a sorted vertex tuple padded to four slots with -1. Since
  // every vertex index is >= 0 > -1, lexicographic order on the padded tuple
  // is exactly std::vector<int>'s lexicographic order (a proper prefix still
  // sorts first), so the per-dimension sweep order and the final emission
  // order match the earlier std::map<std::vector<int>, double> layout
  // element for element. Keys live in one sorted, contiguous array per
  // dimension and facets are located by binary search, which keeps the hot
  // loops free of per-simplex allocation and node chasing.
  using Key = std::array<int, 4>;
  constexpr double kUnassigned = std::numeric_limits<double>::quiet_NaN();
  const std::size_t dims = std::size_t(max_dim) + 1;

  std::vector<std::vector<Key>> keys(dims);
  for (auto cell : cells) {
    std::sort(cell.begin(), cell.end());
    const int m = int(cell.size());
    for (int mask = 1; mask < (1 << m); ++mask) {
      Key face{-1, -1, -1, -1};
      std::size_t len = 0;
      for (int b = 0; b < m; ++b) {
        if (mask & (1 << b)) face[len++] = cell[std::size_t(b)];
      }
      keys[len - 1].push_back(face);
    }
  }
  for (std::size_t v = 0; v < n; ++v) {
    if (!is_hidden[v]) keys[0].push_back(Key{int(v), -1, -1, -1});
  }
  for (auto& kd : keys) {
    std::sort(kd.begin(), kd.end());
    kd.erase(std::unique(kd.begin(), kd.end()), kd.end());
  }

  std::vector<std::vector<double>> filt(dims);
  std::vector<std::vector<Ball>> sphere(dims);
  std::vector<std::vector<char>> has_sphere(dims);
  for (std::size_t d = 0; d < dims; ++d) {
    filt[d].assign(keys[d].size(), kUnassigned);
    sphere[d].resize(keys[d].size());
    has_sphere[d].assign(keys[d].size(), 0);
  }

  // Facet table: facets[d][i * (d + 1) + skip] is the index in keys[d - 1] of
  // simplex i's facet opposite its skip-th vertex (-1 if absent, which the
  // full-face enumeration above should make impossible). Resolving every
  // facet once here serves both sweeps below.
  std::vector<std::vector<int>> facets(dims);
  for (std::size_t d = 1; d < dims; ++d) {
    const std::size_t m = d + 1;
    const std::vector<Key>& lower = keys[d - 1];
    facets[d].resize(keys[d].size() * m);
    for (std::size_t i = 0; i < keys[d].size(); ++i) {
      const Key& vs = keys[d][i];
      for (std::size_t skip = 0; skip < m; ++skip) {
        Key facet{-1, -1, -1, -1};
        std::size_t len = 0;
        for (std::size_t j = 0; j < m; ++j) {
          if (j != skip) facet[len++] = vs[j];
        }
        const auto it = std::lower_bound(lower.begin(), lower.end(), facet);
        facets[d][i * m + skip] = (it != lower.end() && *it == facet)
                                      ? int(it - lower.begin())
                                      : -1;
      }
    }
  }

  // Memoized: each facet's sphere is queried once per coface during the
  // Gabriel sweep (GUDHI caches likewise). One slot per simplex, so the
  // returned reference stays valid across later calls.
  std::vector<WeightedPoint> wps_buf;
  wps_buf.reserve(4);
  const auto sphere_of = [&](std::size_t d, std::size_t i) -> const Ball& {
    if (!has_sphere[d][i]) {
      const Key& vs = keys[d][i];
      wps_buf.clear();
      for (std::size_t j = 0; j <= d; ++j) wps_buf.push_back(wpoint(vs[j]));
      sphere[d][i] = power_sphere(wps_buf);
      has_sphere[d][i] = 1;
    }
    return sphere[d][i];
  };

  const auto power_distance = [&](const Ball& s, int v) {
    const WeightedPoint wp = wpoint(v);
    const double dx = wp.p[0] - s.center[0];
    const double dy = wp.p[1] - s.center[1];
    const double dz = wp.p[2] - s.center[2];
    return dx * dx + dy * dy + dz * dz - s.r2 - wp.w;
  };

  //--- Decreasing-dimension sweep with Gabriel propagation -----------------
  for (int dim = max_dim; dim >= 0; --dim) {
    const std::size_t d = std::size_t(dim);
    const std::size_t m = d + 1;
    for (std::size_t i = 0; i < keys[d].size(); ++i) {
      if (std::isnan(filt[d][i])) filt[d][i] = sphere_of(d, i).r2;
      if (d == 0) continue;
      const double f_i = filt[d][i];
      for (std::size_t skip = 0; skip < m; ++skip) {
        const int fj = facets[d][i * m + skip];
        if (fj < 0) continue;
        double& target = filt[d - 1][std::size_t(fj)];
        if (!std::isnan(target)) {
          target = std::min(target, f_i);
        } else {
          const bool gabriel =
              power_distance(sphere_of(d - 1, std::size_t(fj)), keys[d][i][skip]) >= 0;
          if (!gabriel) target = f_i;
        }
      }
    }
  }

  //--- Ascending repair sweep (rounding-safe monotonicity) -----------------
  for (int dim = 1; dim <= max_dim; ++dim) {
    const std::size_t d = std::size_t(dim);
    const std::size_t m = d + 1;
    for (std::size_t i = 0; i < keys[d].size(); ++i) {
      for (std::size_t skip = 0; skip < m; ++skip) {
        const int fj = facets[d][i * m + skip];
        if (fj >= 0) {
          filt[d][i] = std::max(filt[d][i], filt[d - 1][std::size_t(fj)]);
        }
      }
    }
  }

  //--- Emit in vertex-tuple lexicographic order ----------------------------
  std::size_t total = 0;
  for (const auto& kd : keys) total += kd.size();
  std::vector<std::pair<Key, double>> flat;
  flat.reserve(total);
  for (std::size_t d = 0; d < dims; ++d) {
    for (std::size_t i = 0; i < keys[d].size(); ++i) {
      flat.emplace_back(keys[d][i], filt[d][i]);
    }
  }
  std::sort(flat.begin(), flat.end(),
            [](const std::pair<Key, double>& a,
               const std::pair<Key, double>& b) { return a.first < b.first; });

  std::vector<AlphaSimplex> result;
  result.reserve(total);
  for (const auto& [vs, f] : flat) {
    // Emission-only cutoff: values are already final at this point, and
    // monotonicity (enforced by the repair sweep above) guarantees dropping
    // simplices above the bound cannot orphan a face below it.
    if (f > max_squared_radius) continue;
    std::size_t len = 0;
    while (len < 4 && vs[len] >= 0) ++len;
    AlphaSimplex s;
    s.vertices.assign(vs.begin(), vs.begin() + std::ptrdiff_t(len));
    s.filtration = f;
    result.push_back(std::move(s));
  }
  return result;
}

}  // namespace tdageom
