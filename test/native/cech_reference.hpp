// FROZEN copy of src/geom/cech_complex.hpp as of feat/engine-routing 3580c3c8,
// before the facet-reuse rule (2026-10-05). Do not edit: test_delaunay_cech.cpp
// compares the current builder against it (same simplices, values moved by
// rounding only), the way alpha_reference.hpp pins the alpha builder.
//
// Its value rule: a simplex reuses its expansion parent's ball when the new
// vertex lies inside it, and otherwise recomputes the minimum enclosing ball of
// its vertices from scratch (Welzl), so a simplex whose ball is the ball of a
// DIFFERENT facet gets that radius from different arithmetic.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/geom/spheres_nd.hpp"

namespace cech_reference {

using tdageom::BallNd;
using tdageom::min_enclosing_ball_nd;
namespace detail_nd = tdageom::detail_nd;

struct Simplex {
  std::vector<int> vertices;
  double filtration = 0;
};

// `max_simplices` bounds the total output size: clique expansion on dense
// input grows combinatorially, and in a browser an unbounded run means an
// OOM-killed tab rather than a catchable error.
inline std::vector<Simplex> cech_complex(
    const std::vector<double>& points, int dim, double max_radius,
    int max_simplex_dimension,
    std::size_t max_simplices = std::numeric_limits<std::size_t>::max()) {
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
  const auto check_budget = [&](std::size_t count) {
    if (count > max_simplices) {
      throw std::runtime_error(
          "cech_complex: simplex budget exceeded (" +
          std::to_string(max_simplices) +
          "); reduce max_radius/max_simplex_dimension or raise max_simplices");
    }
  };

  // Vertices (filtration 0).
  check_budget(std::size_t(n));
  for (int i = 0; i < n; ++i) result.push_back({{i}, 0.0});
  if (max_simplex_dimension == 0) return result;

  // Proximity graph: neighbors j > i with |pi - pj| / 2 <= max_radius.
  // Each frontier entry carries its enclosing ball so a coface whose new
  // vertex already lies inside the parent ball reuses it (the MEB of a
  // superset with the new point inside is unchanged) instead of re-running
  // Welzl.
  const auto point = [&](int i) { return points.data() + std::size_t(i) * dim; };
  struct Entry {
    Simplex simplex;
    BallNd ball;
  };
  std::vector<std::vector<int>> nbr(n);  // ascending, only j > i
  std::vector<Entry> frontier;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const double d2 = detail_nd::dist2(point(i), point(j), dim);
      const double half_dist = 0.5 * std::sqrt(d2);
      if (half_dist <= max_radius) {
        nbr[i].push_back(j);
        BallNd ball;
        ball.center.resize(dim);
        for (int d = 0; d < dim; ++d) {
          ball.center[d] = 0.5 * (point(i)[d] + point(j)[d]);
        }
        ball.r2 = d2 / 4.0;
        frontier.push_back({{{i, j}, half_dist}, std::move(ball)});
      }
    }
  }
  check_budget(result.size() + frontier.size());
  for (const auto& e : frontier) result.push_back(e.simplex);

  // Clique expansion: extend each simplex by a common neighbor v greater than
  // its last vertex, keeping it iff the enclosing-ball radius allows.
  for (int d = 2; d <= max_simplex_dimension && !frontier.empty(); ++d) {
    std::vector<Entry> next;
    std::vector<double> simplex_pts;
    for (const auto& e : frontier) {
      const Simplex& s = e.simplex;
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
        BallNd ball;
        if (detail_nd::contains(e.ball, point(v), dim)) {
          ball = e.ball;  // MEB unchanged: new vertex already inside
        } else {
          simplex_pts.clear();
          for (int u : s.vertices) {
            simplex_pts.insert(simplex_pts.end(), point(u), point(u) + dim);
          }
          simplex_pts.insert(simplex_pts.end(), point(v), point(v) + dim);
          ball = min_enclosing_ball_nd(simplex_pts, dim);
        }
        const double radius = std::sqrt(std::max(ball.r2, 0.0));
        if (radius <= max_radius) {
          auto vs = s.vertices;
          vs.push_back(v);
          next.push_back({{std::move(vs), radius}, std::move(ball)});
          check_budget(result.size() + next.size());
        }
      }
    }
    for (const auto& e : next) result.push_back(e.simplex);
    frontier.swap(next);
  }
  return result;
}

}  // namespace cech_reference
