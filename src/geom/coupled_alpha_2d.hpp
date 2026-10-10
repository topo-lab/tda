// Planar binary coupled-alpha nerve, Reani--Bobrowski (2021), Definition 3.1
// and Section 4.2, equation (7): https://arxiv.org/html/2105.08113.
// Original bounded implementation, derived from the published definition, not
// from reference code: no implementation of the paper was installed, run or
// read (docs/REFERENCES.md also records the one file of chromatic_tda that
// was read, for its API only).
//
// For each site p, intersect its CLOSED ball with its own-color Voronoi cell.
// A simplex is born at min_x max_{p in simplex} |x-p|^2, constrained by all
// those cells. The planar convex minimizer is either an unconstrained MEB
// center, a one-boundary minimum/switch, or a two-boundary intersection.
// No triangulation, random perturbation, or flag completion is performed.
//
// Output is the requested skeleton (dimension 0..3). Dimension 3 contains
// the whole nerve for generic planar binary input. Degenerate closed-cell
// intersections can have higher-dimensional faces; they are NOT claimed to
// be enumerated. Dimension 2 preserves full-nerve H0/H1, including its maps.
// Labels are input indices, including coincident sites. Weights unsupported.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace tdageom {

struct CoupledAlphaSimplex {
  std::vector<int> vertices;
  double filtration = 0;
};

constexpr std::size_t kCoupledAlphaPointLimit = 24;
constexpr long double kCoupledAlphaTolerance = 1e-12L;

namespace detail_coupled_alpha {
struct Point { long double x, y; };
struct Halfspace { long double x, y, b; };  // unit normal, x*cx+y*cy <= b

inline long double distance2(Point a, Point b) {
  const long double x = a.x-b.x, y = a.y-b.y;
  return x*x+y*y;
}

inline Halfspace bisector(Point p, Point q) {
  const long double x = q.x-p.x, y = q.y-p.y;
  const long double length = std::hypot(x, y);
  // Callers skip exact coincident sites before constructing a bisector.
  return {x/length, y/length,
          (x*(p.x+q.x)/2+y*(p.y+q.y)/2)/length};
}

inline bool intersection(Halfspace a, Halfspace b, Point& p) {
  const long double determinant = a.x*b.y-a.y*b.x;
  // No angle threshold: a thin but nonparallel cell must not be discarded.
  if (determinant == 0) return false;
  p = {(a.b*b.y-a.y*b.b)/determinant,
       (a.x*b.b-a.b*b.x)/determinant};
  return std::isfinite(p.x) && std::isfinite(p.y);
}

inline long double birth(const std::vector<Point>& points,
                         const std::vector<int>& colors,
                         const std::vector<int>& simplex) {
  std::vector<Halfspace> cells;
  for (int i : simplex) {
    for (std::size_t j = 0; j < points.size(); ++j) {
      if (colors[std::size_t(i)] != colors[j] ||
          distance2(points[std::size_t(i)], points[j]) == 0) continue;
      cells.push_back(bisector(points[std::size_t(i)], points[j]));
    }
  }
  long double best = std::numeric_limits<long double>::infinity();
  const auto consider = [&](Point p) {
    if (!std::isfinite(p.x) || !std::isfinite(p.y)) return;
    for (const auto& h : cells) {
      const long double ax = h.x*p.x, ay = h.y*p.y;
      const long double tolerance = kCoupledAlphaTolerance *
          (1+std::abs(h.b)+std::abs(ax)+std::abs(ay));
      if (ax+ay > h.b+tolerance) return;
    }
    long double value = 0;
    for (int i : simplex) {
      value = std::max(value, distance2(p, points[std::size_t(i)]));
      if (value >= best) return;
    }
    best = value;
  };

  // Unconstrained minima: a planar MEB has support size at most three.
  for (int i : simplex) consider(points[std::size_t(i)]);
  for (std::size_t i = 0; i < simplex.size(); ++i) {
    const Point a = points[std::size_t(simplex[i])];
    for (std::size_t j = i+1; j < simplex.size(); ++j) {
      const Point b = points[std::size_t(simplex[j])];
      consider({(a.x+b.x)/2, (a.y+b.y)/2});
      for (std::size_t k = j+1; k < simplex.size(); ++k) {
        const Point c = points[std::size_t(simplex[k])];
        const long double bx = b.x-a.x, by = b.y-a.y;
        const long double cx = c.x-a.x, cy = c.y-a.y;
        const long double det = 2*(bx*cy-by*cx);
        if (det == 0) continue;
        const long double bb = bx*bx+by*by, cc = cx*cx+cy*cy;
        consider({a.x+(bb*cy-by*cc)/det, a.y+(bx*cc-bb*cx)/det});
      }
    }
  }
  // On a boundary line, max of quadratics has a minimum at a projected
  // site or a switch of the active squared-distance function. Endpoints of
  // feasible boundary segments are included by the two-boundary loop.
  for (const auto& h : cells) {
    for (int i : simplex) {
      const Point p = points[std::size_t(i)];
      const long double t = h.b-h.x*p.x-h.y*p.y;
      consider({p.x+t*h.x, p.y+t*h.y});
    }
    for (std::size_t i = 0; i < simplex.size(); ++i) {
      for (std::size_t j = i+1; j < simplex.size(); ++j) {
        const Point a = points[std::size_t(simplex[i])];
        const Point b = points[std::size_t(simplex[j])];
        if (distance2(a, b) == 0) continue;
        Point p{};
        if (intersection(h, bisector(a, b), p)) consider(p);
      }
    }
  }
  for (std::size_t i = 0; i < cells.size(); ++i) {
    for (std::size_t j = i+1; j < cells.size(); ++j) {
      Point p{};
      if (intersection(cells[i], cells[j], p)) consider(p);
    }
  }
  return best;
}
}  // namespace detail_coupled_alpha

// Flat Euclidean [x,y] and one binary color per input label. Inclusive cutoff
// is a SQUARED radius; zero is a real cutoff, +infinity is unbounded.
inline std::vector<CoupledAlphaSimplex> coupled_alpha_complex_2d(
    const std::vector<double>& coords, const std::vector<int>& colors,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_simplex_dimension = 3) {
  if (coords.size()%2 != 0 || colors.size() != coords.size()/2)
    throw std::invalid_argument("coupled_alpha_complex_2d: expected [x,y] per binary color");
  if (colors.size() > kCoupledAlphaPointLimit)
    throw std::invalid_argument("coupled_alpha_complex_2d: at most 24 labelled points");
  if (std::isnan(max_squared_radius) || max_squared_radius < 0)
    throw std::invalid_argument("coupled_alpha_complex_2d: squared radius must be non-negative");
  if (max_simplex_dimension < 0 || max_simplex_dimension > 3)
    throw std::invalid_argument("coupled_alpha_complex_2d: skeleton dimension must be 0..3");
  for (double x : coords) if (!std::isfinite(x))
    throw std::invalid_argument("coupled_alpha_complex_2d: coordinates must be finite");
  for (int c : colors) if (c != 0 && c != 1)
    throw std::invalid_argument("coupled_alpha_complex_2d: colors must be 0 or 1");
  if (colors.empty()) return {};

  // Translate/scale before subtracting squared norms. Long-double arithmetic
  // avoids unnecessary overflow and cancellation; emitted radii retain the
  // original Euclidean scale. The tolerance is dimensionless in these units.
  long double lo_x = coords[0], hi_x = coords[0];
  long double lo_y = coords[1], hi_y = coords[1];
  for (std::size_t i = 0; i < colors.size(); ++i) {
    lo_x = std::min(lo_x, static_cast<long double>(coords[2*i]));
    hi_x = std::max(hi_x, static_cast<long double>(coords[2*i]));
    lo_y = std::min(lo_y, static_cast<long double>(coords[2*i+1]));
    hi_y = std::max(hi_y, static_cast<long double>(coords[2*i+1]));
  }
  const long double scale = std::max(hi_x-lo_x, hi_y-lo_y);
  if (!std::isfinite(scale))
    throw std::overflow_error("coupled_alpha_complex_2d: coordinate span exceeds arithmetic range");
  const long double divisor = scale == 0 ? 1 : scale;
  const long double cx = lo_x+(hi_x-lo_x)/2, cy = lo_y+(hi_y-lo_y)/2;
  std::vector<detail_coupled_alpha::Point> points;
  for (std::size_t i = 0; i < colors.size(); ++i)
    points.push_back({(coords[2*i]-cx)/divisor, (coords[2*i+1]-cy)/divisor});

  std::vector<CoupledAlphaSimplex> result;
  std::unordered_map<std::uint32_t, double> births;
  std::vector<int> simplex;
  const auto emit = [&](std::uint32_t mask) {
    double face_max = 0;
    if (simplex.size() > 1) {
      for (int i : simplex) {
        const auto face = births.find(mask & ~(std::uint32_t(1)<<i));
        if (face == births.end()) return;  // impossible/cut off face
        face_max = std::max(face_max, face->second);
      }
    }
    const long double normalized = detail_coupled_alpha::birth(points, colors, simplex);
    if (!std::isfinite(normalized)) return;  // empty cell intersection
    const long double physical = normalized*divisor*divisor;
    if (physical > static_cast<long double>(max_squared_radius)) return;
    if (!std::isfinite(physical) || physical > std::numeric_limits<double>::max())
      throw std::overflow_error("coupled_alpha_complex_2d: squared birth exceeds double range");
    const double value = std::max(face_max, static_cast<double>(physical));
    if (value > max_squared_radius) return;
    births.emplace(mask, value);
    result.push_back({simplex, value});
  };
  std::function<void(int,int,std::uint32_t)> choose = [&](int next, int left, std::uint32_t mask) {
    if (left == 0) { emit(mask); return; }
    for (int i = next; i <= int(colors.size())-left; ++i) {
      simplex.push_back(i);
      choose(i+1, left-1, mask | (std::uint32_t(1)<<i));
      simplex.pop_back();
    }
  };
  for (int size = 1; size <= std::min(int(colors.size()), max_simplex_dimension+1); ++size)
    choose(0, size, 0);
  return result;  // dimension then lexicographic label order
}
}  // namespace tdageom
