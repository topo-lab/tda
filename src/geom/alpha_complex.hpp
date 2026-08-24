// Permissive weighted alpha complex in 3D.
//
// Combinatorics: weighted (regular) triangulation from the vendored Geogram
// Delaunay PSM (BSD-3). Filtration values: reimplementation of the GUDHI
// Alpha_complex algorithm (GUDHI is MIT-licensed) on top of our own
// power_sphere primitive — no CGAL.
//
// For each simplex σ, processed by decreasing dimension:
//   - if unassigned, filtration(σ) = squared radius of the sphere orthogonal
//     to σ's weighted vertices (may be negative in the weighted case);
//   - for each facet τ of σ:
//       if assigned(τ):        filtration(τ) = min(filtration(τ), filtration(σ))
//       else if τ not Gabriel: filtration(τ) = filtration(σ)
//     where "τ not Gabriel" means the vertex of σ opposite τ has negative
//     power distance to τ's orthogonal sphere.
#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include "regular_triangulation.hpp"
#include "spheres.hpp"

namespace tdageom {

struct AlphaSimplex {
  std::vector<int> vertices;
  double filtration = 0;
};

inline std::vector<AlphaSimplex> weighted_alpha_complex_3d(
    const std::vector<double>& coords) {
  const RegularTriangulation3D rt = regular_triangulation_3d(coords);
  const std::size_t n = coords.size() / 4;

  // Geogram's regular triangulation requires full-dimensional input. Fail
  // loudly rather than return a silently empty/vertex-only complex:
  // degenerate (coplanar/collinear) clouds need a dedicated lower-dimensional
  // code path, and silent jitter would fabricate topology.
  if (n < 4) {
    throw std::invalid_argument(
        "weighted_alpha_complex_3d: need at least 4 points; got " +
        std::to_string(n));
  }
  if (rt.tets.empty()) {
    throw std::invalid_argument(
        "weighted_alpha_complex_3d: degenerate input — points are affinely "
        "dependent (coplanar/collinear) or all hidden by weights; a "
        "full-dimensional 3D point set is required");
  }

  const auto wpoint = [&coords](int v) {
    return WeightedPoint{{coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]},
                         coords[4 * v + 3]};
  };

  // Collect all faces of all tetrahedra, keyed by sorted vertex list.
  // Simplices start unassigned (NaN filtration).
  constexpr double kUnassigned = std::numeric_limits<double>::quiet_NaN();
  std::map<std::vector<int>, double> filt;
  for (const auto& tet : rt.tets) {
    std::array<int, 4> vs = tet;
    std::sort(vs.begin(), vs.end());
    for (int mask = 1; mask < 16; ++mask) {
      std::vector<int> face;
      for (int b = 0; b < 4; ++b) {
        if (mask & (1 << b)) face.push_back(vs[b]);
      }
      filt.emplace(std::move(face), kUnassigned);
    }
  }
  // Non-hidden vertices always belong to the complex (in a full-dimensional
  // triangulation every non-hidden vertex is in some tetrahedron, but keep
  // this for safety with tiny inputs).
  for (std::size_t v = 0; v < n; ++v) {
    if (!rt.is_hidden[v]) filt.emplace(std::vector<int>{int(v)}, kUnassigned);
  }

  // Memoized: each facet's sphere is queried once per coface during the
  // Gabriel sweep (GUDHI caches likewise).
  std::map<std::vector<int>, Ball> sphere_cache;
  const auto sphere_of = [&](const std::vector<int>& vs) -> const Ball& {
    auto it = sphere_cache.find(vs);
    if (it == sphere_cache.end()) {
      std::vector<WeightedPoint> wps;
      wps.reserve(vs.size());
      for (int v : vs) wps.push_back(wpoint(v));
      it = sphere_cache.emplace(vs, power_sphere(wps)).first;
    }
    return it->second;
  };

  const auto power_distance = [&](const Ball& s, int v) {
    const WeightedPoint wp = wpoint(v);
    const double dx = wp.p[0] - s.center[0];
    const double dy = wp.p[1] - s.center[1];
    const double dz = wp.p[2] - s.center[2];
    return dx * dx + dy * dy + dz * dz - s.r2 - wp.w;
  };

  // Group simplices by dimension for the decreasing-dimension sweep.
  std::vector<std::vector<std::map<std::vector<int>, double>::iterator>> by_dim(4);
  for (auto it = filt.begin(); it != filt.end(); ++it) {
    by_dim[it->first.size() - 1].push_back(it);
  }

  for (int dim = 3; dim >= 0; --dim) {
    for (auto& it : by_dim[dim]) {
      const std::vector<int>& vs = it->first;
      if (std::isnan(it->second)) {
        it->second = sphere_of(vs).r2;
      }
      if (dim == 0) continue;
      for (std::size_t skip = 0; skip < vs.size(); ++skip) {
        std::vector<int> facet;
        facet.reserve(vs.size() - 1);
        for (std::size_t i = 0; i < vs.size(); ++i) {
          if (i != skip) facet.push_back(vs[i]);
        }
        auto facet_it = filt.find(facet);
        if (facet_it == filt.end()) continue;
        if (!std::isnan(facet_it->second)) {
          facet_it->second = std::min(facet_it->second, it->second);
        } else {
          const bool gabriel = power_distance(sphere_of(facet), vs[skip]) >= 0;
          if (!gabriel) facet_it->second = it->second;
        }
      }
    }
  }

  // Repair sweep (GUDHI runs make_filtration_non_decreasing likewise): the
  // sphere computations are inexact, so raise every coface to at least the
  // filtration of its facets, ascending by dimension.
  for (int dim = 1; dim <= 3; ++dim) {
    for (auto& it : by_dim[dim]) {
      const std::vector<int>& vs = it->first;
      for (std::size_t skip = 0; skip < vs.size(); ++skip) {
        std::vector<int> facet;
        facet.reserve(vs.size() - 1);
        for (std::size_t i = 0; i < vs.size(); ++i) {
          if (i != skip) facet.push_back(vs[i]);
        }
        const auto facet_it = filt.find(facet);
        if (facet_it != filt.end()) {
          it->second = std::max(it->second, facet_it->second);
        }
      }
    }
  }

  std::vector<AlphaSimplex> result;
  result.reserve(filt.size());
  for (auto& [vs, f] : filt) {
    result.push_back({vs, f});
  }
  return result;
}

}  // namespace tdageom
