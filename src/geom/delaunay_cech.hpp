// Delaunay–Čech complex of points in R^1, R^2 or R^3 — no CGAL.
//
// Every face of the Delaunay triangulation, each valued by the radius of the
// smallest ball enclosing its vertices. Bauer and Edelsbrunner ("The Morse
// theory of Čech and Delaunay complexes", Trans. AMS 369 (2017) 3741-3762):
// for a finite point set in general position the Čech, Delaunay–Čech and
// alpha filtrations have homotopy-equivalent sublevel sets, compatibly with
// the inclusions, so the three persistence diagrams are the same, and the
// critical simplices are Delaunay simplices, so the critical values are
// enclosing-ball radii of the same vertex sets. On the 2,000-point noisy torus
// of benchmarks/delaunay_cech at radius 0.15, simplices up to dimension 3, the
// full Čech complex has 1,994,733 simplices and this one 41,718, with the same
// diagram below dimension 3.
//
// Triangulation: the alpha builder's (alpha_complex.hpp: affine rank
// detection, then Geogram's 3D or 2D regular triangulation, here with equal
// weights, or the 1D path for collinear input), with two differences that
// make the complex a pure function of the input:
//   - repeated points are merged onto their first copy before Geogram sees
//     them (regular_triangulation.hpp, merge_repeated_sites: Geogram's 3D
//     walk can run away on repeated sites, and which copy survives would
//     follow its randomized order). The copies are not vertices of the
//     complex (GUDHI's DelaunayCechComplex, the test oracle, does the same);
//     in the Čech complex they only add classes of length zero.
//   - the insertion order is a Morton order, Geogram's reorder is off and
//     its RNG is reset (morton_order / morton_order_2d): on cospherical input
//     several triangulations are Delaunay and the order picks one.
// Points are padded to 3D for the triangulation only; every radius is
// computed on the input coordinates in the input dimension.
//
// Values: the value rule of the full Čech builder (cech_complex.hpp,
// detail_cech::simplex_ball: the rule of GUDHI's MEB_filtration.h on this
// package's own enclosing-ball code), dimension by dimension: an edge's ball is its diametral ball; a
// higher simplex takes the ball of the first facet (omitting the last vertex,
// then the one before, ...) whose ball contains the omitted vertex, and
// otherwise the enclosing ball of its vertices from scratch. The
// Delaunay triangulation is closed under faces, and every facet of a simplex
// of both complexes has the same ball in both, so a simplex of both complexes
// gets the same value bit for bit (test/native/test_delaunay_cech.cpp).
//
// Monotone: a final ascending sweep raises a simplex to the largest value of
// its facets, as the alpha builder's repair sweep does. In exact arithmetic an
// enclosing ball never shrinks when a vertex is added; the sweep only absorbs
// rounding, and `repairs` counts it (0 on every general-position cloud
// measured). So the output is a filtration and a cutoff on the value is a
// pure filter that keeps the complex closed under faces.
//
// Degenerate input. The theorem assumes general position. Geogram's
// predicates are exact with symbolic perturbation, so on cospherical input
// the triangulation is the Delaunay triangulation of a perturbed input, the
// limit of Delaunay triangulations of perturbed point sets; enclosing-ball
// radii are continuous in the points and persistence diagrams are stable, so
// the diagram of the complex below is still the Čech diagram of the input.
// Points that coincide are merged (above); input within ~1e-11 of its extent
// of a line or plane is triangulated on that line or plane, as the alpha
// builder does. What double precision does to ties is measured in
// test/delaunay_cech.test.mjs and recorded in WASM_HONESTY.md (row
// "Delaunay–Čech").
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "alpha_complex.hpp"
#include "cech_complex.hpp"
#include "regular_triangulation.hpp"

namespace tdageom {

/// The Delaunay–Čech filtration before any cutoff, in the bulk layout of the
/// alpha builder (AlphaFiltration: per dimension one lexicographically sorted
/// array of vertex tuples, its facet table and its values, here
/// enclosing-ball radii).
struct DelaunayCechFiltration {
  AlphaFiltration filtration;
  /// Values raised to a facet's value by the monotonicity sweep.
  std::size_t repairs = 0;
  /// Input points that are not vertices: repeated points (and points of a
  /// flat input that the projection onto its line or plane identifies).
  std::size_t merged_points = 0;
};

namespace detail_dcech {

/// The cells of the Delaunay triangulation of `coords` ([x, y, z, 0] per
/// point), at the affine rank of the input; repeated points hidden.
inline detail_alpha::AlphaCells delaunay_cells(const std::vector<double>& coords) {
  const std::size_t n = coords.size() / 4;
  const detail_alpha::AffineFrame frame = detail_alpha::affine_frame(coords);
  detail_alpha::AlphaCells out;
  out.rank = frame.rank;
  if (frame.rank == 0) {  // every point equal: the first survives
    out.best = 0;
    out.is_hidden.assign(n, 1);
    out.is_hidden[0] = 0;
    return out;
  }
  out.is_hidden.assign(n, 0);
  if (frame.rank == 3) {
    const RegularTriangulation3D rt = delaunay_triangulation_3d(coords);
    if (rt.tets.empty()) {
      throw std::runtime_error("delaunay_cech: full-rank input produced no tetrahedra (unexpected)");
    }
    out.is_hidden = rt.is_hidden;
    out.cells.reserve(4 * rt.tets.size());
    for (const auto& t : rt.tets) out.cells.insert(out.cells.end(), t.begin(), t.end());
  } else if (frame.rank == 2) {
    std::vector<double> uvw(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
      uvw[3 * i] = frame.along_e1(coords, i);
      uvw[3 * i + 1] = frame.along_e2(coords, i);
      uvw[3 * i + 2] = 0.0;
    }
    const RegularTriangulation2D rt =
        regular_triangulation_2d(uvw, /*deterministic_order=*/true, /*merge_repeated=*/true);
    if (rt.tris.empty()) {
      throw std::runtime_error("delaunay_cech: planar input produced no triangles (unexpected)");
    }
    out.is_hidden = rt.is_hidden;
    out.cells.reserve(3 * rt.tris.size());
    for (const auto& t : rt.tris) out.cells.insert(out.cells.end(), t.begin(), t.end());
  } else {  // rank 1: the points in line order; repeated positions keep the first
    std::vector<std::pair<double, int>> line(n);
    for (std::size_t i = 0; i < n; ++i) line[i] = {frame.along_e1(coords, i), int(i)};
    std::sort(line.begin(), line.end());
    int previous = -1;
    for (std::size_t k = 0; k < n; ++k) {
      if (k > 0 && line[k].first == line[k - 1].first) {
        out.is_hidden[std::size_t(line[k].second)] = 1;
        continue;
      }
      if (previous >= 0) {
        out.cells.push_back(previous);
        out.cells.push_back(line[k].second);
      }
      previous = line[k].second;
    }
  }
  return out;
}

inline void validate_cutoff(double max_radius, int max_simplex_dimension) {
  if (!(max_radius > 0)) {
    throw std::invalid_argument("delaunay_cech: max_radius must be positive");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument("delaunay_cech: max_simplex_dimension must be non-negative");
  }
}

}  // namespace detail_dcech

/// The whole Delaunay–Čech filtration of `points` (flat, `dim` coordinates
/// per point, dim 1 to 3).
inline DelaunayCechFiltration delaunay_cech_filtration(const std::vector<double>& points, int dim) {
  if (dim < 1 || dim > 3) {
    throw std::invalid_argument("delaunay_cech: dim must be 1, 2 or 3");
  }
  if (points.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument("delaunay_cech: points length must be a multiple of dim");
  }
  if (points.empty()) {
    throw std::invalid_argument("delaunay_cech: need at least one point");
  }
  for (const double x : points) {
    if (!std::isfinite(x)) throw std::invalid_argument("delaunay_cech: coordinates must be finite");
  }
  const std::size_t n = points.size() / std::size_t(dim);
  std::vector<double> coords(4 * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) coords[4 * i + std::size_t(d)] = points[i * std::size_t(dim) + std::size_t(d)];
  }

  DelaunayCechFiltration out;
  const detail_alpha::AlphaCells cells = detail_dcech::delaunay_cells(coords);
  for (const char hidden : cells.is_hidden) out.merged_points += hidden ? 1 : 0;
  AlphaFiltration& f = out.filtration;
  if (cells.rank == 0) {
    f.dimension = 0;
    f.simplices[0] = {cells.best};
    f.values[0] = {0.0};
    return out;
  }
  detail_alpha::faces_from_cells(n, cells, f);
  const int top = f.dimension;
  const auto point = [&](int v) { return points.data() + std::size_t(v) * std::size_t(dim); };

  //--- Values by the full Čech builder's rule, dimension by dimension -------
  f.values[0].assign(f.count(0), 0.0);
  std::vector<double> centers, r2s, lower_centers, lower_r2s;
  detail_cech::BallScratch scratch;
  {
    const std::size_t count = f.count(1);
    centers.resize(count * std::size_t(dim));
    r2s.resize(count);
    f.values[1].resize(count);
    const std::vector<int>& edges = f.simplices[1];
    for (std::size_t e = 0; e < count; ++e) {
      f.values[1][e] = detail_cech::edge_ball(point(edges[2 * e]), point(edges[2 * e + 1]), dim,
                                              &centers[e * std::size_t(dim)], r2s[e]);
    }
  }
  for (int d = 2; d <= top; ++d) {
    lower_centers.swap(centers);
    lower_r2s.swap(r2s);
    const std::size_t count = f.count(d), m = std::size_t(d) + 1;
    centers.resize(count * std::size_t(dim));
    r2s.resize(count);
    f.values[d].resize(count);
    for (std::size_t i = 0; i < count; ++i) {
      const int* s = &f.simplices[d][i * m];
      const std::uint32_t* facets = &f.facets[d][i * m];
      f.values[d][i] = detail_cech::simplex_ball(
          points, dim, s, int(m),
          [&](int j, double& facet_r2) {
            const std::size_t fi = facets[j];
            facet_r2 = lower_r2s[fi];
            return &lower_centers[fi * std::size_t(dim)];
          },
          &centers[i * std::size_t(dim)], r2s[i], scratch);
    }
  }

  //--- Refuse NaN, then the ascending monotonicity sweep --------------------
  for (int d = 1; d <= top; ++d) {
    for (const double v : f.values[d]) {
      if (std::isnan(v)) {
        throw std::domain_error(
            "delaunay_cech: an enclosing-ball radius is NaN (coordinates beyond the range of "
            "double arithmetic)");
      }
    }
  }
  for (int d = 1; d <= top; ++d) {
    const std::size_t m = std::size_t(d) + 1;
    std::vector<double>& value = f.values[d];
    const std::vector<double>& lower = f.values[d - 1];
    for (std::size_t i = 0; i < f.count(d); ++i) {
      double v = value[i];
      for (std::size_t skip = 0; skip < m; ++skip) v = std::max(v, lower[f.facets[d][i * m + skip]]);
      if (v != value[i]) {
        value[i] = v;
        ++out.repairs;
      }
    }
  }
  return out;
}

/// The simplices of `f` of dimension <= max_simplex_dimension valued <=
/// max_radius, in the documented order (value, then dimension, then
/// lexicographic on the increasing vertex lists; alpha_complex.hpp,
/// filtration_order). The values are monotone, so the set is closed.
inline AlphaFiltrationOrder delaunay_cech_order(const AlphaFiltration& f, double max_radius,
                                                int max_simplex_dimension) {
  detail_dcech::validate_cutoff(max_radius, max_simplex_dimension);
  return filtration_order(f, max_radius, max_simplex_dimension);
}

/// The number of simplices delaunay_cech_order() holds, after its checks,
/// without ordering them (filtration_order_size).
inline std::size_t delaunay_cech_order_size(const AlphaFiltration& f, double max_radius,
                                            int max_simplex_dimension) {
  detail_dcech::validate_cutoff(max_radius, max_simplex_dimension);
  return filtration_order_size(f, max_radius, max_simplex_dimension);
}

/// The Delaunay–Čech complex as a list (each dimension in lexicographic
/// order, vertices ascending), for comparison with cech_complex().
inline std::vector<Simplex> delaunay_cech_complex(const std::vector<double>& points, int dim,
                                                  double max_radius, int max_simplex_dimension) {
  detail_dcech::validate_cutoff(max_radius, max_simplex_dimension);
  const DelaunayCechFiltration dc = delaunay_cech_filtration(points, dim);
  const AlphaFiltration& f = dc.filtration;
  std::vector<Simplex> out;
  for (int d = 0; d <= std::min(f.dimension, max_simplex_dimension); ++d) {
    for (std::size_t i = 0; i < f.count(d); ++i) {
      if (!(f.values[d][i] <= max_radius)) continue;
      const int* row = &f.simplices[d][i * (std::size_t(d) + 1)];
      out.push_back({std::vector<int>(row, row + d + 1), f.values[d][i]});
    }
  }
  return out;
}

}  // namespace tdageom
