// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/cech_complex.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/geometry/cech.rs (with nerve.rs), which gives the same bits
// (test_rust_geometry.cpp compares them). Kept unchanged below as the
// reference of the native tests.
//
// Permissive Čech complex in arbitrary ambient dimension — no CGAL.
//
// A simplex enters the complex iff the radius of the smallest enclosing ball
// of its vertices is <= max_radius; its filtration value is that radius (a
// radius, not squared).
//
// Construction: proximity graph (edges with half-distance <= max_radius),
// then incremental clique expansion up to max_simplex_dimension, checking
// the enclosing-ball radius of each candidate simplex.
//
// Value rule (detail_cech::simplex_ball, shared with the Delaunay–Čech
// builder in delaunay_cech.hpp): the rule of GUDHI's assign_MEB_filtration
// (include/gudhi/MEB_filtration.h, MIT), implemented on this package's own
// enclosing-ball code and justified here from the definition of the smallest
// enclosing ball. Write meb(P) for the smallest closed ball containing the
// point set P; it exists and is unique. For a point v of P:
//   (1) if v lies in meb(P \ {v}), then meb(P) = meb(P \ {v}): that ball
//       contains P, and no ball containing P is smaller than the smallest
//       ball containing P \ {v};
//   (2) otherwise v lies on the boundary sphere of meb(P) (E. Welzl,
//       "Smallest enclosing disks (balls and ellipsoids)", New Results and
//       New Trends in Computer Science, LNCS 555, 1991, the lemma behind his
//       algorithm).
// So a simplex s whose facet t (s without the vertex v) has a ball containing
// v has the ball of t: the very same ball, so the builder copies t's center
// and squared radius instead of computing them again, and two simplices with
// one smallest ball get one radius, bit for bit. When no facet's ball
// contains its opposite vertex, every vertex lies on the boundary of meb(s)
// by (2), and the ball is computed from the vertices (Welzl's algorithm,
// spheres_nd.hpp). Facets are tried in a fixed order: first the one without
// the largest vertex (the expansion parent, built just before), then without
// the next largest, and so on to the smallest; in exact arithmetic every
// facet that qualifies has the same ball, and the order decides which of its
// rounded copies is taken. A ball computed from scratch takes its points in
// lexicographic order of their coordinates (simplex_ball), so the value
// depends on where the vertices are, not on how they are numbered.
//
// Until 2026-10-05 a simplex inherited only its expansion parent's ball and
// otherwise recomputed its own, so a simplex whose ball is another facet's
// got a second rounding of the same radius, which could differ in the last
// bit both ways: a facet one ulp above its coface (an inversion) or a coface
// one ulp above a facet with the same ball (a class of persistence one ulp
// long). Measured with that rule on test/fixtures/datasets/sphere_3d.json
// (150 points, radius <= 0.5, simplices up to dimension 3): 2,008 inversions
// and 1 such class; on the 200-point noisy torus of benchmarks/delaunay_cech
// (radius <= 0.35): 1,515 and 27. With the rule above, none on either, nor on
// the general-position clouds of test/native/test_delaunay_cech.cpp
// (WASM_HONESTY.md, row "Čech: filtration monotonicity", has what remains on
// input whose ties double precision cannot represent). Values moved by
// rounding against the old builder (at most 6.6e-16 relatively on the
// recorded CGAL fixtures and the native test clouds).
//
// Where the input's ties are not exact in double precision, mathematically
// equal balls computed from different point subsets can still round apart,
// and a facet can come out a few ulps above a coface. Since 2026-10-13 the
// value of a kept simplex is raised to the largest value of its facets
// (GUDHI's make_filtration_non_decreasing semantics; a face is never
// lowered), so the complex is a filtration and `persistence` accepts it.
// The raise only ever absorbs rounding disagreement between equal exact
// radii: measured at most 7 ulps on the symmetric inputs of
// test/monotone_filtration.test.mjs (the rule above keeps exact values
// whenever a facet's ball is the simplex's ball; the raise fires only when
// rounding defeats that rule).
//
// The complex is closed under faces: a candidate simplex is kept only if all
// its facets were kept (its radius is never below a facet's in exact
// arithmetic, so this only decides ties with rounding at max_radius).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "spheres_nd.hpp"

namespace tdageom {

struct Simplex {
  std::vector<int> vertices;
  double filtration = 0;
};

namespace detail_cech {

/// detail_nd::contains, on a ball given as a center and a squared radius:
/// the same expression, so the same decision bit for bit.
inline bool ball_contains(const double* center, double r2, const double* p, int dim) {
  const double d2 = detail_nd::dist2(p, center, dim);
  return d2 <= r2 + 1e-10 * (d2 + std::fabs(r2));
}

/// Ball of the edge {a, b}: the midpoint and a quarter of the squared length.
/// Returns the radius, 0.5 * |a - b| (equal, bit for bit, to the square root
/// of the returned r2: division by 4 and the square root commute exactly).
inline double edge_ball(const double* a, const double* b, int dim, double* center, double& r2) {
  const double d2 = detail_nd::dist2(a, b, dim);
  for (int d = 0; d < dim; ++d) center[d] = 0.5 * (a[d] + b[d]);
  r2 = d2 / 4.0;
  return 0.5 * std::sqrt(d2);
}

/// Reusable buffers of simplex_ball().
struct BallScratch {
  std::vector<int> ids;
  std::vector<double> points;
};

/// Ball of the simplex s[0] < ... < s[m-1] (m >= 3), by the value rule at the
/// top of this file. `facet_ball(j, r2)` returns the center of the facet that
/// omits s[j] (and its squared radius in r2), or nullptr if that facet has no
/// ball; facets are tried for j = m - 1, m - 2, ..., 0, and the first whose
/// ball contains s[j] gives the ball of s (rule (1)). Writes the center and
/// squared radius; returns the radius sqrt(max(r2, 0)).
///
/// From scratch (rule (2)), the points go to the enclosing-ball code in
/// lexicographic order of their coordinates, not of their ids, so the ball
/// depends on where the vertices are and not on how they are numbered: two
/// simplices on the same points (a repeated input point in place of the
/// original) get the same value bit for bit, and so do the same points in
/// another complex. Coordinates are finite here: an edge with a non-finite
/// length is never kept, so no simplex reaching this point has a non-finite
/// vertex.
template <class FacetBall>
double simplex_ball(const std::vector<double>& points, int dim, const int* s, int m,
                    const FacetBall& facet_ball, double* center, double& r2,
                    BallScratch& scratch) {
  const auto point = [&](int v) { return points.data() + std::size_t(v) * std::size_t(dim); };
  // Rule (1): a facet whose ball holds the opposite vertex has the ball of s.
  for (int j = m - 1; j >= 0; --j) {
    double facet_r2 = 0;
    const double* facet_center = facet_ball(j, facet_r2);
    if (facet_center != nullptr && ball_contains(facet_center, facet_r2, point(s[j]), dim)) {
      std::copy(facet_center, facet_center + dim, center);
      r2 = facet_r2;
      return std::sqrt(std::max(r2, 0.0));
    }
  }
  // Rule (2): every vertex is on the boundary; the ball of the points.
  scratch.ids.assign(s, s + m);
  const auto before = [&](int a, int b) {
    const double* pa = point(a);
    const double* pb = point(b);
    for (int d = 0; d < dim; ++d) {
      if (pa[d] != pb[d]) return pa[d] < pb[d];
    }
    return a < b;
  };
  // `before` is a total order (ties go to the smaller id), so the sorted
  // order is unique: insertion sort for the few vertices of a simplex of
  // dimension <= 7, std::sort beyond.
  if (m <= 8) {
    for (int i = 1; i < m; ++i) {
      const int v = scratch.ids[std::size_t(i)];
      int j = i;
      while (j > 0 && before(v, scratch.ids[std::size_t(j - 1)])) {
        scratch.ids[std::size_t(j)] = scratch.ids[std::size_t(j - 1)];
        --j;
      }
      scratch.ids[std::size_t(j)] = v;
    }
  } else {
    std::sort(scratch.ids.begin(), scratch.ids.end(), before);
  }
  scratch.points.clear();
  for (const int v : scratch.ids) scratch.points.insert(scratch.points.end(), point(v), point(v) + dim);
  // Dimensions 1 to 3: the same ball without allocating (spheres_nd.hpp).
  if (!min_enclosing_ball_small(scratch.points.data(), std::size_t(m), dim, center, r2)) {
    const BallNd ball = min_enclosing_ball_nd(scratch.points, dim);
    std::copy(ball.center.begin(), ball.center.end(), center);
    r2 = ball.r2;
  }
  return std::sqrt(std::max(r2, 0.0));
}

/// The simplices of one dimension of the clique expansion: rows of m vertex
/// ids in lexicographic order, each with its ball and radius.
struct Level {
  static constexpr std::size_t npos = std::numeric_limits<std::size_t>::max();
  int m = 0;
  int dim = 0;
  std::vector<int> verts;
  std::vector<double> centers;  // dim per row
  std::vector<double> r2;
  std::vector<double> values;
  std::vector<std::size_t> first;  // rows starting with vertex a: [first[a], first[a + 1])

  std::size_t size() const { return r2.size(); }
  const int* row(std::size_t i) const { return verts.data() + i * std::size_t(m); }
  const double* center(std::size_t i) const { return centers.data() + i * std::size_t(dim); }

  void index_first_vertices(int n) {
    first.assign(std::size_t(n) + 1, 0);
    for (std::size_t i = 0; i < size(); ++i) ++first[std::size_t(row(i)[0]) + 1];
    for (int a = 0; a < n; ++a) first[std::size_t(a) + 1] += first[std::size_t(a)];
  }

  /// The row equal to `key` (m ids), or npos.
  std::size_t find(const int* key) const {
    std::size_t lo = first[std::size_t(key[0])], hi = first[std::size_t(key[0]) + 1];
    while (lo < hi) {
      const std::size_t mid = lo + (hi - lo) / 2;
      const int* r = row(mid);
      int c = 0;
      for (int t = 1; t < m && c == 0; ++t) c = r[t] < key[t] ? -1 : (r[t] > key[t] ? 1 : 0);
      if (c == 0) return mid;
      if (c < 0) {
        lo = mid + 1;
      } else {
        hi = mid;
      }
    }
    return npos;
  }
};

}  // namespace detail_cech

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
  const auto emit = [&](const detail_cech::Level& level) {
    for (std::size_t i = 0; i < level.size(); ++i) {
      result.push_back({std::vector<int>(level.row(i), level.row(i) + level.m), level.values[i]});
    }
  };

  // Vertices (filtration 0).
  check_budget(std::size_t(n));
  for (int i = 0; i < n; ++i) result.push_back({{i}, 0.0});
  if (max_simplex_dimension == 0) return result;

  // Proximity graph: neighbors j > i with |pi - pj| / 2 <= max_radius; these
  // are also the edges, in lexicographic order.
  const auto point = [&](int i) { return points.data() + std::size_t(i) * std::size_t(dim); };
  std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));  // ascending, only j > i
  detail_cech::Level level;
  level.m = 2;
  level.dim = dim;
  {
    std::vector<double> center(static_cast<std::size_t>(dim));
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        double r2 = 0;
        const double half_dist = detail_cech::edge_ball(point(i), point(j), dim, center.data(), r2);
        if (half_dist <= max_radius) {
          nbr[std::size_t(i)].push_back(j);
          level.verts.insert(level.verts.end(), {i, j});
          level.centers.insert(level.centers.end(), center.begin(), center.end());
          level.r2.push_back(r2);
          level.values.push_back(half_dist);
        }
      }
    }
  }
  check_budget(result.size() + level.size());
  emit(level);

  // Clique expansion: extend each simplex by a common neighbor v greater than
  // its last vertex, keeping it iff all its facets were kept and its
  // enclosing-ball radius allows. Rows stay lexicographic: parents are
  // visited in order and their candidates ascend.
  std::vector<int> cand, merged, s, key;
  std::vector<std::size_t> facet_row;
  std::vector<double> center(static_cast<std::size_t>(dim));
  detail_cech::BallScratch scratch;
  for (int d = 2; d <= max_simplex_dimension && level.size() > 0; ++d) {
    level.index_first_vertices(n);
    detail_cech::Level next;
    next.m = d + 1;
    next.dim = dim;
    const int m = d + 1;
    s.resize(std::size_t(m));
    key.resize(std::size_t(d));
    facet_row.resize(std::size_t(m));
    for (std::size_t e = 0; e < level.size(); ++e) {
      const int* parent = level.row(e);
      // Candidates: neighbors (greater than last vertex) of every vertex.
      cand = nbr[std::size_t(parent[d - 1])];
      for (int vi = 0; vi + 1 < d && !cand.empty(); ++vi) {
        const auto& list = nbr[std::size_t(parent[vi])];
        merged.clear();
        std::set_intersection(cand.begin(), cand.end(), list.begin(), list.end(),
                              std::back_inserter(merged));
        cand.swap(merged);
      }
      for (const int v : cand) {
        std::copy(parent, parent + d, s.begin());
        s[std::size_t(d)] = v;
        // The facets: the one omitting v is the parent; find the others.
        facet_row[std::size_t(d)] = e;
        bool closed = true;
        for (int j = 0; j < d && closed; ++j) {
          int at = 0;
          for (int t = 0; t < m; ++t) {
            if (t != j) key[std::size_t(at++)] = s[std::size_t(t)];
          }
          facet_row[std::size_t(j)] = level.find(key.data());
          closed = facet_row[std::size_t(j)] != detail_cech::Level::npos;
        }
        if (!closed) continue;
        double r2 = 0;
        const double radius = detail_cech::simplex_ball(
            points, dim, s.data(), m,
            [&](int j, double& facet_r2) {
              const std::size_t f = facet_row[std::size_t(j)];
              facet_r2 = level.r2[f];
              return level.center(f);
            },
            center.data(), r2, scratch);
        // A filtration is non-decreasing along faces: where rounding puts a
        // facet's value above this radius (equal exact balls, see the file
        // header), take the largest facet value instead. Level values are
        // already monotone in their own facets, so one level back suffices.
        // The cutoff is unaffected: kept facets are within max_radius, so
        // the raised value exceeds it only when the radius did.
        double value = radius;
        for (int j = 0; j < m; ++j) value = std::max(value, level.values[facet_row[std::size_t(j)]]);
        if (value <= max_radius) {
          next.verts.insert(next.verts.end(), s.begin(), s.end());
          next.centers.insert(next.centers.end(), center.begin(), center.end());
          next.r2.push_back(r2);
          next.values.push_back(value);
          check_budget(result.size() + next.size());
        }
      }
    }
    emit(next);
    level = std::move(next);
  }
  return result;
}

}  // namespace tdageom
