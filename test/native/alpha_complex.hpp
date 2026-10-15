// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/alpha_complex.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/alpha (weighted.rs, faces.rs, frame.rs, order.rs), which gives the same bits
// (test_rust_alpha_dcech.cpp compares them). Kept unchanged below as the
// reference of the native tests (the C++ power sphere of spheres.hpp, the
// triangulation of src/geom/regular_triangulation.hpp, as the module had it
// before the port).
//
// Permissive weighted alpha complex in 3D — no CGAL.
//
// Combinatorics: weighted (regular) triangulation (regular_triangulation.hpp:
// the Rust core's, 3D and 2D). Filtration values: the alpha (size) function of the
// weighted alpha complex (H. Edelsbrunner, "The union of balls and its dual
// shape", Discrete Comput. Geom. 13, 1995; H. Edelsbrunner and E. P. Mücke,
// "Three-dimensional alpha shapes", ACM Trans. Graph. 13, 1994): a simplex
// that is not attached (Gabriel) enters at the squared radius of its
// orthogonal sphere, an attached one with its first coface that attaches it;
// computed by the sweep below on our power_sphere primitive. GUDHI's
// Alpha_complex (the former CGAL-backed build, and the test oracle) computes
// the same function the same way.
//
// Degenerate (lower affine rank) input degrades gracefully like the CGAL
// build: coplanar clouds are projected onto their affine hull and
// triangulated with the 2D regular triangulation; collinear
// clouds use a 1D regular triangulation (lower convex hull of the lifted
// parabola); coincident clouds keep the max-weight vertex. The filtration
// sweep is dimension-agnostic and always computes spheres in the original
// 3D coordinates.
//
// Sweep, per simplex σ by decreasing dimension, and within a dimension in
// lexicographic order of the (ascending) vertex tuples:
//   - if unassigned, filtration(σ) = squared radius of the sphere orthogonal
//     to σ's weighted vertices (may be negative in the weighted case);
//   - for each facet τ of σ:
//       if assigned(τ):        filtration(τ) = min(filtration(τ), filtration(σ))
//       else if τ not Gabriel: filtration(τ) = filtration(σ)
//     where "τ not Gabriel" means the vertex of σ opposite τ has negative
//     power distance to τ's orthogonal sphere.
// The order matters: a facet that is Gabriel for one coface and not for a
// later one only takes the later coface's value. A final ascending repair
// sweep enforces monotonicity against rounding, so every face's value is <=
// every coface's, exactly.
//
// Bulk form (2026-10-04). The builder keeps each dimension as one sorted
// array of vertex tuples with a facet table (`AlphaFiltration`), found by
// sorting each dimension's facets once, bucketed by first vertex, instead of
// enumerating all 2^m - 1 faces of every cell into padded keys, sorting them
// and binary-searching each facet. The triangulation, the sweep order and
// every floating-point operation of the sweep are those of the previous
// builder, so the output is bit-identical to it: same simplices, same values
// (test/native/test_alpha_fast.cpp compares the two, handed one
// triangulation, against a frozen copy of the old builder).
//
// Two orders are offered. `weighted_alpha_complex_3d` lists simplices in
// vertex-tuple lexicographic order, as before. `filtration_order` lists them
// in the package's documented order: by value, then by dimension, then
// lexicographically on the increasing vertex lists, the order the Rust core
// gives every other complex (until 2026-10-10 it was a simplex tree's: value,
// then reverse lexicographic across dimensions; until 2026-10-11 the last
// key was lexicographic on the decreasing lists). The module hands these
// arrays to the Rust reducer in place (tda_ranked_persistence);
// `AlphaOrderedView` presents them to the C++ reducer that test/native keeps
// as its oracle (test/native/twist_persistence.hpp).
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
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/geom/regular_triangulation.hpp"
#include "spheres.hpp"

namespace tdageom {

struct AlphaSimplex {
  std::vector<int> vertices;
  double filtration = 0;
};

/// The weighted alpha filtration in bulk form, before any cutoff.
///
/// Dimension d (0 <= d <= dimension) holds count(d) simplices. Simplex i is
/// simplices[d][(d+1) i .. (d+1) i + d], its vertex ids ascending; the
/// simplices of a dimension are in strict lexicographic order. values[d][i]
/// is its filtration value. For d >= 1, facets[d][(d+1) i + s] is the index,
/// in dimension d - 1, of the facet that omits the s-th vertex.
struct AlphaFiltration {
  int dimension = -1;
  std::vector<int> simplices[4];
  std::vector<double> values[4];
  std::vector<std::uint32_t> facets[4];

  std::size_t count(int d) const {
    return (d < 0 || d > dimension) ? 0 : simplices[std::size_t(d)].size() / (std::size_t(d) + 1);
  }
};

namespace detail_alpha {

// 1D weighted regular triangulation: indices of surviving (non-hidden)
// points in line order, via the lower convex hull of (t, t^2 - w). A point
// below the hull chord of its neighbours has an empty power cell.
//
// Points are sorted by t, then by decreasing weight (coincident along the
// line: max weight first), then by index, so of points equal in both the
// smallest index is kept, the rule of the 2D and 3D paths. (Until
// 2026-10-15 the index was not part of the order, and std::sort, which is
// not stable, kept whichever copy its implementation put first.) The keys
// order doubles by value, -0 equal to +0 and NaN last (a NaN t comes from
// coordinates whose centroid overflows), so the comparison is a strict
// weak order on every input.
inline std::vector<int> regular_1d(const std::vector<double>& t,
                                   const std::vector<double>& w) {
  const std::size_t n = t.size();
  const auto key = [](double v) {
    if (std::isnan(v)) return std::numeric_limits<std::uint64_t>::max();
    if (v == 0) v = 0.0;
    std::uint64_t u = 0;
    std::memcpy(&u, &v, sizeof u);
    return (u >> 63) ? ~u : (u | (std::uint64_t(1) << 63));
  };
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    const std::uint64_t ta = key(t[a]), tb = key(t[b]);
    if (ta != tb) return ta < tb;
    const std::uint64_t wa = key(w[a]), wb = key(w[b]);
    if (wa != wb) return wa > wb;  // coincident along the line: max weight first
    return a < b;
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

/// The triangulation stage: the affine rank, and the cells at that rank.
struct AlphaCells {
  int rank = 0;
  /// rank 0 (coincident input): the surviving, maximum-weight point.
  int best = 0;
  /// rank >= 1: rank + 1 point indices per cell, as the triangulation
  /// returned them.
  std::vector<int> cells;
  std::vector<char> is_hidden;
};

/// The affine hull of a cloud as the triangulation stage sees it: its rank
/// (0 to 3), the centroid `c`, and orthonormal directions `e1` (rank >= 1)
/// and `e2` (rank >= 2). Directions thinner than ~1e-11 of the cloud extent
/// count as flat (exactly representable planes and lines have residual 0;
/// genuinely 3D slivers above this survive on the 3D path). Shared with the
/// Delaunay–Čech builder (delaunay_cech.hpp).
struct AffineFrame {
  int rank = 0;
  double c[3] = {0, 0, 0};
  double e1[3] = {0, 0, 0};
  double e2[3] = {0, 0, 0};

  /// Coordinate d of point i of `coords` ([x, y, z, w] per point), centered.
  double centered(const std::vector<double>& coords, std::size_t i, int d) const {
    return coords[4 * i + std::size_t(d)] - c[d];
  }
  /// The coordinates of point i along e1 and e2, as the 2D and 1D paths
  /// triangulate it.
  double along_e1(const std::vector<double>& coords, std::size_t i) const {
    return centered(coords, i, 0) * e1[0] + centered(coords, i, 1) * e1[1] +
           centered(coords, i, 2) * e1[2];
  }
  double along_e2(const std::vector<double>& coords, std::size_t i) const {
    return centered(coords, i, 0) * e2[0] + centered(coords, i, 1) * e2[1] +
           centered(coords, i, 2) * e2[2];
  }
};

/// Affine rank detection on centered coordinates ([x, y, z, w] per point,
/// at least one point; the weights are not read).
inline AffineFrame affine_frame(const std::vector<double>& coords) {
  const std::size_t n = coords.size() / 4;
  AffineFrame fr;
  double* c = fr.c;
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) c[d] += coords[4 * i + d];
  }
  for (int d = 0; d < 3; ++d) c[d] /= double(n);
  // The rank is decided on the centred coordinates times one power of two
  // that brings the largest into [1, 2). The squared norms below overflow
  // from about 2^512 and underflow below about 2^-537 on unscaled
  // coordinates (a 3D cloud at 2^600 came out as a line, at 2^-600 as one
  // point, until 2026-10-16); the decision is relative (tol2 = 1e-22 times
  // the extent), and a power-of-two scale commutes with every rounding in
  // the normal range, so where nothing overflowed or underflowed the
  // decision and the directions e1, e2 are the same bits as before.
  double largest = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      const double x = coords[4 * i + d] - c[d];
      if (!std::isfinite(x)) {
        throw std::invalid_argument(
            "input outside the range of the exact predicates: centring the coordinates overflowed "
            "(coordinates near the largest double)");
      }
      largest = std::max(largest, std::fabs(x));
    }
  }
  const int shift = largest > 0 ? -std::ilogb(largest) : 0;
  const auto centered = [&](std::size_t i, int d) {
    return std::ldexp(coords[4 * i + d] - c[d], shift);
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
  const double tol2 = 1e-22 * extent2;

  int rank = 0;
  double* e1 = fr.e1;
  double* e2 = fr.e2;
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
  fr.rank = rank;
  return fr;
}

/// Validation, affine rank detection and triangulation, unchanged from the
/// previous builder (only its output container differs).
inline AlphaCells alpha_cells(const std::vector<double>& coords) {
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
  // Since 2026-10-15: a non-finite coordinate collapsed the rank detection
  // below (rank 0 for NaN, a line of NaN positions for an infinity) and the
  // result was meaningless; a non-finite weight was refused by the 2D and
  // 3D triangulations only.
  for (const double x : coords) {
    if (!std::isfinite(x)) {
      throw std::invalid_argument(
          "weighted_alpha_complex_3d: coordinates and weights must be finite");
    }
  }

  const AffineFrame frame = affine_frame(coords);
  const int rank = frame.rank;

  AlphaCells out;
  out.rank = rank;

  //--- Rank 0: coincident points — the max-weight vertex survives ----------
  if (rank == 0) {
    int best = 0;
    for (std::size_t i = 1; i < n; ++i) {
      if (coords[4 * i + 3] > coords[4 * std::size_t(best) + 3]) best = int(i);
    }
    out.best = best;
    return out;
  }

  //--- Triangulate at the detected rank ------------------------------------
  out.is_hidden.assign(n, 0);
  if (rank == 3) {
    const RegularTriangulation3D rt = regular_triangulation_3d(coords);
    if (rt.tets.empty()) {
      throw std::runtime_error(
          "weighted_alpha_complex_3d: full-rank input produced no "
          "tetrahedra (unexpected)");
    }
    out.is_hidden = rt.is_hidden;
    out.cells.reserve(4 * rt.tets.size());
    for (const auto& t : rt.tets) out.cells.insert(out.cells.end(), t.begin(), t.end());
  } else if (rank == 2) {
    std::vector<double> uvw(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
      uvw[3 * i] = frame.along_e1(coords, i);
      uvw[3 * i + 1] = frame.along_e2(coords, i);
      uvw[3 * i + 2] = coords[4 * i + 3];
    }
    const RegularTriangulation2D rt = regular_triangulation_2d(uvw);
    out.is_hidden = rt.is_hidden;
    out.cells.reserve(3 * rt.tris.size());
    for (const auto& t : rt.tris) out.cells.insert(out.cells.end(), t.begin(), t.end());
  } else {  // rank == 1
    std::vector<double> t(n), w(n);
    for (std::size_t i = 0; i < n; ++i) {
      t[i] = frame.along_e1(coords, i);
      w[i] = coords[4 * i + 3];
    }
    const std::vector<int> hull = regular_1d(t, w);
    std::vector<char> on_hull(n, 0);
    for (const int i : hull) on_hull[std::size_t(i)] = 1;
    for (std::size_t i = 0; i < n; ++i) out.is_hidden[i] = !on_hull[i];
    for (std::size_t i = 0; i + 1 < hull.size(); ++i) {
      out.cells.push_back(hull[i]);
      out.cells.push_back(hull[i + 1]);
    }
  }
  return out;
}

/// A row being sorted: its first column is the bucket it sits in; columns
/// 1-3 are packed into `hi` (columns 1 and 2) and `lo` (column 3), so that
/// (hi, lo) order is lexicographic order of the rest of the row. Vertex ids
/// are non-negative ints, so each fits its 32-bit half exactly.
struct SortRow {
  std::uint64_t hi;
  std::uint32_t lo;
  std::uint32_t tag;
};

/// Sorts `count` rows of `width` ascending ints in [0, n) lexicographically
/// and merges duplicates. `row(r, out)` writes row r. The distinct rows go to
/// `unique` in order; `index_of[r]` is the position of row r among them.
/// Bucketed by first column (a counting pass), then each bucket sorted on the
/// packed rest: no limit on n beyond int, and buckets are a few dozen rows.
template <class RowOf>
void sort_unique_rows(std::size_t count, int width, std::size_t n, const RowOf& row,
                      std::vector<int>& unique, std::vector<std::uint32_t>& index_of) {
  std::vector<std::uint32_t> start(n + 1, 0);
  int v[4] = {0, 0, 0, 0};
  for (std::size_t r = 0; r < count; ++r) {
    row(r, v);
    ++start[std::size_t(v[0]) + 1];
  }
  for (std::size_t a = 0; a < n; ++a) start[a + 1] += start[a];
  std::vector<SortRow> rows(count);
  {
    std::vector<std::uint32_t> at(start.begin(), start.end() - 1);
    for (std::size_t r = 0; r < count; ++r) {
      row(r, v);
      SortRow s{0, 0, std::uint32_t(r)};
      if (width >= 2) s.hi = std::uint64_t(std::uint32_t(v[1])) << 32;
      if (width >= 3) s.hi |= std::uint32_t(v[2]);
      if (width >= 4) s.lo = std::uint32_t(v[3]);
      rows[at[std::size_t(v[0])]++] = s;
    }
  }
  const auto less = [](const SortRow& x, const SortRow& y) {
    return x.hi != y.hi ? x.hi < y.hi : x.lo < y.lo;
  };
  index_of.assign(count, 0);
  unique.clear();
  unique.reserve(count * std::size_t(width));
  std::uint32_t distinct = 0;
  for (std::size_t a = 0; a < n; ++a) {
    const auto first = rows.begin() + std::ptrdiff_t(start[a]);
    const auto last = rows.begin() + std::ptrdiff_t(start[a + 1]);
    if (last - first > 1) std::sort(first, last, less);
    for (auto it = first; it != last; ++it) {
      if (it == first || it->hi != (it - 1)->hi || it->lo != (it - 1)->lo) {
        unique.push_back(int(a));
        if (width >= 2) unique.push_back(int(std::uint32_t(it->hi >> 32)));
        if (width >= 3) unique.push_back(int(std::uint32_t(it->hi)));
        if (width >= 4) unique.push_back(int(it->lo));
        ++distinct;
      }
      index_of[it->tag] = distinct - 1;
    }
  }
}

/// The simplices of a triangulation of rank >= 1 on points 0..n-1, without
/// values: every face of every cell, each dimension as one sorted array with
/// its facet table, and as vertices every non-hidden point and every edge
/// endpoint. Shared with the Delaunay–Čech builder (delaunay_cech.hpp).
inline void faces_from_cells(std::size_t n, const AlphaCells& tri, AlphaFiltration& f) {
  const int top = tri.rank;
  f.dimension = top;

  //--- Top dimension: each cell's vertices ascending, cells in order -------
  {
    const std::size_t m = std::size_t(top) + 1;
    std::vector<int> cells = tri.cells;
    const std::size_t count = cells.size() / m;
    for (std::size_t i = 0; i < count; ++i) {
      std::sort(cells.begin() + std::ptrdiff_t(i * m), cells.begin() + std::ptrdiff_t(i * m + m));
    }
    std::vector<std::uint32_t> unused;
    sort_unique_rows(
        count, top + 1, n,
        [&](std::size_t r, int* out) {
          for (std::size_t j = 0; j < m; ++j) out[j] = cells[r * m + j];
        },
        f.simplices[top], unused);
  }

  //--- Facets, dimension by dimension, down to the edges ------------------
  for (int d = top; d >= 2; --d) {
    const std::size_t m = std::size_t(d) + 1;
    const std::vector<int>& upper = f.simplices[d];
    sort_unique_rows(
        upper.size(), d, n,
        [&](std::size_t r, int* out) {
          const std::size_t i = r / m, skip = r % m;
          std::size_t at = 0;
          for (std::size_t j = 0; j < m; ++j)
            if (j != skip) out[at++] = upper[i * m + j];
        },
        f.simplices[d - 1], f.facets[d]);
  }

  //--- Vertices: every non-hidden point and every edge endpoint -----------
  {
    std::vector<char> present(n, 0);
    for (std::size_t v = 0; v < n; ++v)
      if (!tri.is_hidden[v]) present[v] = 1;
    const std::vector<int>& edges = f.simplices[1];
    for (const int v : edges) present[std::size_t(v)] = 1;
    std::vector<std::uint32_t> vertex_index(n, 0);
    f.simplices[0].reserve(n);
    for (std::size_t v = 0; v < n; ++v) {
      if (!present[v]) continue;
      vertex_index[v] = std::uint32_t(f.simplices[0].size());
      f.simplices[0].push_back(int(v));
    }
    f.facets[1].resize(edges.size());
    for (std::size_t e = 0; 2 * e < edges.size(); ++e) {
      f.facets[1][2 * e] = vertex_index[std::size_t(edges[2 * e + 1])];      // omits the 1st
      f.facets[1][2 * e + 1] = vertex_index[std::size_t(edges[2 * e])];      // omits the 2nd
    }
  }
}

/// Faces, facet tables, the sweep and the repair sweep, from the cells.
inline AlphaFiltration filtration_from_cells(const std::vector<double>& coords,
                                             const AlphaCells& tri) {
  AlphaFiltration f;
  const std::size_t n = coords.size() / 4;
  if (tri.rank == 0) {
    f.dimension = 0;
    f.simplices[0] = {tri.best};
    f.values[0] = {-coords[4 * std::size_t(tri.best) + 3]};
    return f;
  }
  const int top = tri.rank;
  faces_from_cells(n, tri, f);

  //--- Decreasing-dimension sweep with Gabriel propagation -----------------
  const auto wpoint = [&coords](int v) {
    return WeightedPoint{{coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]},
                             coords[4 * v + 3]};
  };
  const auto power_distance = [&](const Ball& s, int v) {
    const WeightedPoint wp = wpoint(v);
    const double dx = wp.p[0] - s.center[0];
    const double dy = wp.p[1] - s.center[1];
    const double dz = wp.p[2] - s.center[2];
    return dx * dx + dy * dy + dz * dz - s.r2 - wp.w;
  };
  const auto sphere_of = [&](int d, std::size_t i) {
    const int* s = &f.simplices[d][i * (std::size_t(d) + 1)];
    WeightedPoint wps[4];
    for (int j = 0; j <= d; ++j) wps[j] = wpoint(s[j]);
    return power_sphere(wps, std::size_t(d) + 1);
  };

  constexpr double kUnassigned = std::numeric_limits<double>::quiet_NaN();
  for (int d = 0; d <= top; ++d) f.values[d].assign(f.count(d), kUnassigned);

  // Spheres are memoized for the dimension being swept (`own`, filled while
  // its cofaces were swept) and the one below (`lower`). A top-dimensional
  // simplex is nobody's facet, so it needs no cache. power_sphere is a pure
  // function, so memoization changes the work, never a value.
  std::vector<Ball> own_sphere, lower_sphere;
  std::vector<char> own_has, lower_has;
  for (int d = top; d >= 0; --d) {
    const std::size_t m = std::size_t(d) + 1;
    if (d >= 1) {
      lower_sphere.assign(f.count(d - 1), Ball{});
      lower_has.assign(f.count(d - 1), 0);
    }
    std::vector<double>& value = f.values[d];
    for (std::size_t i = 0; i < f.count(d); ++i) {
      if (std::isnan(value[i])) {
        if (d == top) {
          value[i] = sphere_of(d, i).r2;
        } else {
          if (!own_has[i]) {
            own_sphere[i] = sphere_of(d, i);
            own_has[i] = 1;
          }
          value[i] = own_sphere[i].r2;
        }
      }
      if (d == 0) continue;
      const double f_i = value[i];
      const int* s = &f.simplices[d][i * m];
      for (std::size_t skip = 0; skip < m; ++skip) {
        const std::uint32_t fj = f.facets[d][i * m + skip];
        double& target = f.values[d - 1][fj];
        if (!std::isnan(target)) {
          target = std::min(target, f_i);
        } else {
          if (!lower_has[fj]) {
            lower_sphere[fj] = sphere_of(d - 1, fj);
            lower_has[fj] = 1;
          }
          const bool gabriel = power_distance(lower_sphere[fj], s[skip]) >= 0;
          if (!gabriel) target = f_i;
        }
      }
    }
    own_sphere.swap(lower_sphere);
    own_has.swap(lower_has);
  }

  //--- Ascending repair sweep (rounding-safe monotonicity) -----------------
  for (int d = 1; d <= top; ++d) {
    const std::size_t m = std::size_t(d) + 1;
    std::vector<double>& value = f.values[d];
    const std::vector<double>& lower = f.values[d - 1];
    for (std::size_t i = 0; i < f.count(d); ++i) {
      for (std::size_t skip = 0; skip < m; ++skip) {
        value[i] = std::max(value[i], lower[f.facets[d][i * m + skip]]);
      }
    }
  }
  return f;
}

}  // namespace detail_alpha

/// The full weighted alpha filtration (no cutoff), in bulk form.
inline AlphaFiltration weighted_alpha_filtration_3d(const std::vector<double>& coords) {
  return detail_alpha::filtration_from_cells(coords, detail_alpha::alpha_cells(coords));
}

/// The simplices of `f` valued <= max_squared_radius (NaN is kept, as it
/// always was), in vertex-tuple lexicographic order across dimensions (a
/// proper prefix first), one AlphaSimplex each.
inline std::vector<AlphaSimplex> alpha_simplices(
    const AlphaFiltration& f,
    double max_squared_radius = std::numeric_limits<double>::infinity()) {
  std::vector<AlphaSimplex> result;
  if (f.dimension < 0) return result;
  std::size_t total = 0;
  for (int d = 0; d <= f.dimension; ++d) total += f.count(d);
  result.reserve(total);
  std::size_t at[4] = {0, 0, 0, 0};
  const auto row = [&f](int d, std::size_t i) {
    return &f.simplices[d][i * (std::size_t(d) + 1)];
  };
  const auto before = [&](int d1, std::size_t i1, int d2, std::size_t i2) {
    const int* a = row(d1, i1);
    const int* b = row(d2, i2);
    for (int k = 0; k <= std::min(d1, d2); ++k)
      if (a[k] != b[k]) return a[k] < b[k];
    return d1 < d2;
  };
  for (;;) {
    int next = -1;
    for (int d = 0; d <= f.dimension; ++d) {
      if (at[d] == f.count(d)) continue;
      if (next < 0 || before(d, at[d], next, at[next])) next = d;
    }
    if (next < 0) break;
    const std::size_t i = at[next]++;
    const double value = f.values[next][i];
    // Emission-only cutoff: values are already final at this point, and
    // monotonicity (enforced by the repair sweep) guarantees dropping
    // simplices above the bound cannot orphan a face below it.
    if (value > max_squared_radius) continue;
    AlphaSimplex s;
    s.vertices.assign(row(next, i), row(next, i) + next + 1);
    s.filtration = value;
    result.push_back(std::move(s));
  }
  return result;
}

inline std::vector<AlphaSimplex> weighted_alpha_complex_3d(
    const std::vector<double>& coords,
    double max_squared_radius = std::numeric_limits<double>::infinity()) {
  return alpha_simplices(weighted_alpha_filtration_3d(coords), max_squared_radius);
}

/// The simplices of an AlphaFiltration valued <= a bound, in the documented
/// order (filtration_order below): by value (-0 equal to +0), then by
/// dimension, then lexicographically on the increasing vertex lists. That is
/// a total order, so the result does not depend on how ties arrive.
///
/// A simplex is named by its id: base[d] + i for simplex i of dimension d.
struct AlphaFiltrationOrder {
  static constexpr std::uint32_t kAbsent = std::numeric_limits<std::uint32_t>::max();
  std::uint32_t base[5] = {0, 0, 0, 0, 0};
  /// order[r] = id of the r-th simplex.
  std::vector<std::uint32_t> order;
  /// rank[id] = r, or kAbsent for a simplex above the bound.
  std::vector<std::uint32_t> rank;

  void locate(std::uint32_t id, int& d, std::size_t& i) const {
    d = id < base[1] ? 0 : id < base[2] ? 1 : id < base[3] ? 2 : 3;
    i = id - base[d];
  }
};

namespace detail_alpha {

/// Monotone map from doubles to unsigned keys, with -0 and +0 equal. NaN has
/// no place in it; callers refuse NaN first.
inline std::uint64_t order_key(double v) {
  if (v == 0) v = 0.0;
  std::uint64_t u = 0;
  std::memcpy(&u, &v, sizeof u);
  return (u >> 63) ? ~u : (u | (std::uint64_t(1) << 63));
}

/// Stable sort of (keys, ids) by key: insertion sort up to 64 keys, a
/// comparison sort of (key, position) up to 384, else an LSD radix sort, 8
/// bits per pass below 2^16 keys and 16 bits above, on the digits that vary
/// (one counting pass for all of them). Every branch is a stable sort by key,
/// so they all give the same permutation. (Until 2026-10-05 every call ran
/// 16-bit passes, zeroing and summing a 65,536-entry table per pass: about
/// 0.1 ms per call whatever the size, which dominated the alpha and
/// Delaunay–Čech builders on small inputs.)
inline void radix_sort_by_key(std::vector<std::uint64_t>& keys, std::vector<std::uint32_t>& ids) {
  const std::size_t n = keys.size();
  if (n < 2) return;
  if (n <= 64) {
    for (std::size_t i = 1; i < n; ++i) {
      const std::uint64_t k = keys[i];
      const std::uint32_t id = ids[i];
      std::size_t j = i;
      while (j > 0 && keys[j - 1] > k) {
        keys[j] = keys[j - 1];
        ids[j] = ids[j - 1];
        --j;
      }
      keys[j] = k;
      ids[j] = id;
    }
    return;
  }
  if (n <= 384) {
    // (key, position) is a total order: sorting by it is the stable sort by key.
    std::vector<std::pair<std::uint64_t, std::uint32_t>> rows(n);
    for (std::size_t i = 0; i < n; ++i) rows[i] = {keys[i], std::uint32_t(i)};
    std::sort(rows.begin(), rows.end());
    std::vector<std::uint32_t> ids2(n);
    for (std::size_t i = 0; i < n; ++i) {
      keys[i] = rows[i].first;
      ids2[i] = ids[rows[i].second];
    }
    ids.swap(ids2);
    return;
  }
  std::uint64_t varying = 0;
  for (const std::uint64_t k : keys) varying |= k ^ keys[0];
  if (varying == 0) return;
  const int bits = n < (std::size_t(1) << 16) ? 8 : 16;
  const std::size_t radix = std::size_t(1) << bits;
  const std::uint64_t mask = radix - 1;
  int shifts[8];
  int passes = 0;
  for (int s = 0; s < 64; s += bits) {
    if ((varying >> s) & mask) shifts[passes++] = s;
  }
  std::vector<std::uint32_t> count(std::size_t(passes) * radix, 0u);
  for (const std::uint64_t k : keys) {
    for (int p = 0; p < passes; ++p) ++count[std::size_t(p) * radix + ((k >> shifts[p]) & mask)];
  }
  std::vector<std::uint64_t> keys2(n);
  std::vector<std::uint32_t> ids2(n);
  for (int p = 0; p < passes; ++p) {
    std::uint32_t* c = &count[std::size_t(p) * radix];
    std::uint32_t sum = 0;
    for (std::size_t b = 0; b < radix; ++b) {
      const std::uint32_t t = c[b];
      c[b] = sum;
      sum += t;
    }
    const int shift = shifts[p];
    for (std::size_t r = 0; r < n; ++r) {
      const std::uint32_t at = c[(keys[r] >> shift) & mask]++;
      keys2[at] = keys[r];
      ids2[at] = ids[r];
    }
    keys.swap(keys2);
    ids.swap(ids2);
  }
}

}  // namespace detail_alpha

/// The documented filtration order of the simplices of `f` valued <= the
/// bound: by value (-0 equal to +0), then by dimension, then
/// lexicographically on the increasing vertex lists. Throws
/// std::domain_error if one of them is NaN: there is then no such order.
///
/// `max_dimension` (default: no cap) also leaves out every simplex of a
/// higher dimension; the Delaunay–Čech builder caps the dimension with it.
/// The ids and base offsets stay those of the whole filtration.
inline AlphaFiltrationOrder filtration_order(
    const AlphaFiltration& f,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_dimension = 3) {
  AlphaFiltrationOrder o;
  std::uint64_t total = 0;
  for (int d = 0; d < 4; ++d) {
    o.base[d] = std::uint32_t(total);
    total += f.count(d);
    if (total >= AlphaFiltrationOrder::kAbsent) {
      throw std::length_error("weighted alpha complex: too many simplices to index in 32 bits");
    }
  }
  o.base[4] = std::uint32_t(total);

  std::vector<std::uint64_t> keys;
  std::vector<std::uint32_t> ids;
  keys.reserve(std::size_t(total));
  ids.reserve(std::size_t(total));
  std::size_t nan_count = 0;
  for (int d = 0; d <= std::min(f.dimension, max_dimension); ++d) {
    for (std::size_t i = 0; i < f.count(d); ++i) {
      const double v = f.values[d][i];
      if (v > max_squared_radius) continue;
      if (std::isnan(v)) {
        ++nan_count;
        continue;
      }
      keys.push_back(detail_alpha::order_key(v));
      ids.push_back(o.base[d] + std::uint32_t(i));
    }
  }
  if (nan_count > 0) {
    throw std::domain_error(
        "weighted alpha complex: " + std::to_string(nan_count) +
        " filtration value(s) are NaN (the power-sphere arithmetic overflowed: weights or squared "
        "coordinates beyond the range of a double), so the complex has no filtration order");
  }
  detail_alpha::radix_sort_by_key(keys, ids);

  // Equal values: lower dimensions first, then lexicographic order on the
  // increasing vertex lists (smallest vertex first). The stable sort above
  // left each run in (dimension, vertex-tuple lexicographic) order, which is
  // that order, so the check below finds every run sorted unless a builder
  // lists its tuples otherwise.
  const auto documented_before = [&](std::uint32_t x, std::uint32_t y) {
    int dx = 0, dy = 0;
    std::size_t ix = 0, iy = 0;
    o.locate(x, dx, ix);
    o.locate(y, dy, iy);
    if (dx != dy) return dx < dy;
    const int* a = &f.simplices[dx][ix * (std::size_t(dx) + 1)];
    const int* b = &f.simplices[dy][iy * (std::size_t(dy) + 1)];
    for (int j = 0; j <= dx; ++j) {
      if (a[j] != b[j]) return a[j] < b[j];
    }
    return false;
  };
  for (std::size_t a = 0; a < keys.size();) {
    std::size_t b = a + 1;
    while (b < keys.size() && keys[b] == keys[a]) ++b;
    if (b - a > 1) {
      bool sorted = true;
      for (std::size_t r = a + 1; r < b && sorted; ++r) sorted = documented_before(ids[r - 1], ids[r]);
      if (!sorted) {
        std::sort(ids.begin() + std::ptrdiff_t(a), ids.begin() + std::ptrdiff_t(b), documented_before);
      }
    }
    a = b;
  }

  o.order = std::move(ids);
  o.rank.assign(std::size_t(total), AlphaFiltrationOrder::kAbsent);
  for (std::size_t r = 0; r < o.order.size(); ++r) o.rank[o.order[r]] = std::uint32_t(r);
  return o;
}

/// The number of simplices filtration_order(f, max_squared_radius,
/// max_dimension) holds, after the same checks with the same errors (too many
/// simplices to index, a NaN value among those it would order), without
/// ordering them: for a handle, which sorts its complex on first use.
inline std::size_t filtration_order_size(
    const AlphaFiltration& f,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_dimension = 3) {
  std::uint64_t total = 0;
  for (int d = 0; d < 4; ++d) {
    total += f.count(d);
    if (total >= AlphaFiltrationOrder::kAbsent) {
      throw std::length_error("weighted alpha complex: too many simplices to index in 32 bits");
    }
  }
  std::size_t kept = 0;
  std::size_t nan_count = 0;
  for (int d = 0; d <= std::min(f.dimension, max_dimension); ++d) {
    for (std::size_t i = 0; i < f.count(d); ++i) {
      const double v = f.values[d][i];
      if (v > max_squared_radius) continue;
      if (std::isnan(v)) {
        ++nan_count;
        continue;
      }
      ++kept;
    }
  }
  if (nan_count > 0) {
    throw std::domain_error(
        "weighted alpha complex: " + std::to_string(nan_count) +
        " filtration value(s) are NaN (the power-sphere arithmetic overflowed: weights or squared "
        "coordinates beyond the range of a double), so the complex has no filtration order");
  }
  return kept;
}

/// The ordered alpha complex as the C++ reducer (test/native/
/// twist_persistence.hpp, the native tests' oracle) reads a filtered
/// complex: simplex r is the r-th in the documented order
/// (filtration_order), and its facets are listed with facet j omitting the
/// j-th largest vertex, as ranks.
class AlphaOrderedView {
 public:
  AlphaOrderedView(const AlphaFiltration& f, const AlphaFiltrationOrder& o) : f_(f), o_(o) {}

  std::uint32_t size() const { return std::uint32_t(o_.order.size()); }
  int dimension(std::uint32_t r) const {
    int d = 0;
    std::size_t i = 0;
    o_.locate(o_.order[r], d, i);
    return d;
  }
  double value(std::uint32_t r) const {
    int d = 0;
    std::size_t i = 0;
    o_.locate(o_.order[r], d, i);
    return f_.values[d][i];
  }
  int boundary(std::uint32_t r, std::uint32_t* out) const {
    int d = 0;
    std::size_t i = 0;
    o_.locate(o_.order[r], d, i);
    if (d == 0) return 0;
    const std::size_t m = std::size_t(d) + 1;
    for (int j = 0; j <= d; ++j) {
      out[j] = o_.rank[o_.base[d - 1] + f_.facets[d][i * m + std::size_t(d - j)]];
    }
    return d + 1;
  }

 private:
  const AlphaFiltration& f_;
  const AlphaFiltrationOrder& o_;
};

}  // namespace tdageom
