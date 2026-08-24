// Permissive Čech complex in arbitrary ambient dimension — no CGAL.
//
// A simplex enters the complex iff the radius of the smallest enclosing ball
// of its vertices is <= max_radius; its filtration value is that radius
// (GUDHI's convention: radius, not squared). Radius is monotone under vertex
// insertion, so the filtration is monotone by construction.
//
// Construction: proximity graph (edges with half-distance <= max_radius),
// then incremental clique expansion up to max_simplex_dimension, checking
// the enclosing-ball radius of each candidate simplex.
#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "spheres_nd.hpp"

namespace tdageom {

struct Simplex {
  std::vector<int> vertices;
  double filtration = 0;
};

inline std::vector<Simplex> cech_complex(const std::vector<double>& points,
                                         int dim, double max_radius,
                                         int max_simplex_dimension) {
  if (dim <= 0) {
    throw std::invalid_argument("cech_complex: dim must be positive");
  }
  if (points.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument(
        "cech_complex: points length must be a multiple of dim");
  }
  if (max_radius <= 0) {
    throw std::invalid_argument("cech_complex: max_radius must be positive");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "cech_complex: max_simplex_dimension must be non-negative");
  }
  const int n = static_cast<int>(points.size() / std::size_t(dim));

  std::vector<Simplex> result;

  // Vertices (filtration 0).
  for (int i = 0; i < n; ++i) result.push_back({{i}, 0.0});
  if (max_simplex_dimension == 0) return result;

  // Proximity graph: neighbors j > i with |pi - pj| / 2 <= max_radius.
  const auto point = [&](int i) { return points.data() + std::size_t(i) * dim; };
  std::vector<std::vector<int>> nbr(n);  // ascending, only j > i
  std::vector<Simplex> frontier;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const double half_dist =
          0.5 * std::sqrt(detail_nd::dist2(point(i), point(j), dim));
      if (half_dist <= max_radius) {
        nbr[i].push_back(j);
        frontier.push_back({{i, j}, half_dist});
      }
    }
  }
  result.insert(result.end(), frontier.begin(), frontier.end());

  // Clique expansion: extend each simplex by a common neighbor v greater than
  // its last vertex, keeping it iff the enclosing-ball radius allows.
  for (int d = 2; d <= max_simplex_dimension && !frontier.empty(); ++d) {
    std::vector<Simplex> next;
    std::vector<double> simplex_pts;
    for (const auto& s : frontier) {
      // Candidates: neighbors (greater than last vertex) of every vertex.
      std::vector<int> cand = nbr[s.vertices.back()];
      for (std::size_t vi = 0; vi + 1 < s.vertices.size() && !cand.empty(); ++vi) {
        const auto& list = nbr[s.vertices[vi]];
        std::vector<int> merged;
        std::set_intersection(cand.begin(), cand.end(),
                              list.begin(), list.end(),
                              std::back_inserter(merged));
        cand.swap(merged);
      }
      for (int v : cand) {
        simplex_pts.clear();
        for (int u : s.vertices) {
          simplex_pts.insert(simplex_pts.end(), point(u), point(u) + dim);
        }
        simplex_pts.insert(simplex_pts.end(), point(v), point(v) + dim);
        const double radius =
            std::sqrt(min_enclosing_ball_nd(simplex_pts, dim).r2);
        if (radius <= max_radius) {
          auto vs = s.vertices;
          vs.push_back(v);
          next.push_back({std::move(vs), radius});
        }
      }
    }
    result.insert(result.end(), next.begin(), next.end());
    frontier.swap(next);
  }
  return result;
}

}  // namespace tdageom
