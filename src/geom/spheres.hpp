// Permissive (MIT) geometric primitives replacing CGAL kernel calls.
//
//   min_enclosing_ball — smallest enclosing ball of 3D points (Welzl).
//   power_sphere       — sphere orthogonal to 1..4 weighted points
//                        (|c - p|^2 = r2 + w for each defining point).
//
// Weight convention matches GUDHI/CGAL weighted alpha complexes: a point's
// weight acts as its squared radius; r2 of a power sphere may be negative.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace tdageom {

struct Ball {
  std::array<double, 3> center{0, 0, 0};
  double r2 = 0;
};

struct WeightedPoint {
  std::array<double, 3> p{0, 0, 0};
  double w = 0;
};

namespace detail {

inline double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline std::array<double, 3> sub(const std::array<double, 3>& a,
                                 const std::array<double, 3>& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double dist2(const std::array<double, 3>& a,
                    const std::array<double, 3>& b) {
  const auto d = sub(a, b);
  return dot(d, d);
}

// Solve the k x k system A x = b (k <= 3) by Gaussian elimination with
// partial pivoting. Returns -1 on success; otherwise the index of the column
// whose pivot vanished (i.e. the basis vector that is numerically dependent
// on the previous ones), judged against that column's own scale.
inline int solve(double A[3][3], double b[3], int k, const double col_scale[3],
                 double x[3], double tol_factor = 1e-12) {
  int perm[3] = {0, 1, 2};
  for (int col = 0; col < k; ++col) {
    int piv = col;
    for (int r = col + 1; r < k; ++r) {
      if (std::fabs(A[perm[r]][col]) > std::fabs(A[perm[piv]][col])) piv = r;
    }
    std::swap(perm[col], perm[piv]);
    const double p = A[perm[col]][col];
    if (std::fabs(p) <= tol_factor * (col_scale[col] > 0 ? col_scale[col] : 1.0)) {
      return col;
    }
    for (int r = col + 1; r < k; ++r) {
      const double f = A[perm[r]][col] / p;
      for (int c = col; c < k; ++c) A[perm[r]][c] -= f * A[perm[col]][c];
      b[perm[r]] -= f * b[perm[col]];
    }
  }
  for (int col = k - 1; col >= 0; --col) {
    double s = b[perm[col]];
    for (int c = col + 1; c < k; ++c) s -= A[perm[col]][c] * x[c];
    x[col] = s / A[perm[col]][col];
  }
  return -1;
}

}  // namespace detail

// Sphere orthogonal to the given weighted points, with center in their
// affine hull. For unweighted points this is the circumsphere (or the
// diametral ball of an edge, or the point itself for a single point).
// If the points are affinely dependent, the numerically DEPENDENT point
// (identified by the vanishing pivot column) is dropped and the sphere of
// the remaining points is returned.
inline Ball power_sphere(const std::vector<WeightedPoint>& wps) {
  if (wps.empty()) {
    throw std::invalid_argument("power_sphere: need at least one point");
  }
  const std::size_t k = wps.size() - 1;
  const auto& p0 = wps[0].p;
  if (k == 0) return {p0, -wps[0].w};

  // Basis v_i = p_i - p0; solve 2 (v_i . v_j) lambda_j = |v_i|^2 - w_i + w0.
  std::array<double, 3> v[3];
  double A[3][3] = {}, b[3] = {}, lambda[3] = {}, col_scale[3] = {};
  for (std::size_t i = 0; i < k; ++i) {
    v[i] = detail::sub(wps[i + 1].p, p0);
  }
  const auto fill = [&] {
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) A[i][j] = 2.0 * detail::dot(v[i], v[j]);
      b[i] = detail::dot(v[i], v[i]) - wps[i + 1].w + wps[0].w;
      col_scale[i] = A[i][i];
    }
  };
  const auto make_ball = [&] {
    Ball ball;
    ball.center = p0;
    for (std::size_t i = 0; i < k; ++i) {
      for (int c = 0; c < 3; ++c) ball.center[c] += lambda[i] * v[i][c];
    }
    ball.r2 = detail::dist2(ball.center, p0) - wps[0].w;
    return ball;
  };

  fill();
  const int bad_col = detail::solve(A, b, static_cast<int>(k), col_scale, lambda);
  if (bad_col < 0) return make_ball();

  // A tiny pivot means EITHER a genuinely dependent point OR an
  // ill-conditioned but full-rank system (e.g. a sliver tetrahedron, whose
  // orthogonal sphere is huge but well-defined). Distinguish by dropping the
  // suspect point and checking whether the reduced sphere still satisfies
  // its constraint; if not, the system had full rank — force the solve
  // (only an exactly zero pivot then fails).
  std::vector<WeightedPoint> reduced(wps);
  reduced.erase(reduced.begin() + (bad_col + 1));
  const Ball s = power_sphere(reduced);
  const WeightedPoint& dropped = wps[bad_col + 1];
  const double residual =
      detail::dist2(dropped.p, s.center) - s.r2 - dropped.w;
  double scale = std::fabs(s.r2) + std::fabs(dropped.w);
  for (std::size_t i = 0; i < k; ++i) scale = std::max(scale, col_scale[i]);
  if (std::fabs(residual) <= 1e-6 * (scale > 0 ? scale : 1.0)) return s;

  fill();
  if (detail::solve(A, b, static_cast<int>(k), col_scale, lambda,
                    /*tol_factor=*/0.0) < 0) {
    return make_ball();
  }
  return s;  // exactly singular: the reduced sphere is the best available
}

namespace detail {

// Relative containment slack: scale-free so tiny configurations (r2 ~ 1e-13)
// are not swallowed by an absolute epsilon.
inline bool contains(const Ball& b, const std::array<double, 3>& p) {
  const double d2 = dist2(p, b.center);
  return d2 <= b.r2 + 1e-10 * (d2 + std::fabs(b.r2));
}

inline Ball ball_of_support(const std::vector<std::array<double, 3>>& support) {
  if (support.empty()) return {{0, 0, 0}, -1.0};  // contains nothing
  std::vector<WeightedPoint> wps;
  wps.reserve(support.size());
  for (const auto& p : support) wps.push_back({p, 0.0});
  Ball ball = power_sphere(wps);
  // A degenerate support may have had a point dropped whose constraint the
  // remaining sphere does not satisfy. Validate; if violated, search all
  // subsets exhaustively (support has at most 4 points, so at most 15
  // candidates) for the smallest sphere containing the whole support.
  bool ok = true;
  for (const auto& p : support) ok = ok && contains(ball, p);
  if (!ok && support.size() > 1) {
    bool found = false;
    const std::size_t m = support.size();
    for (unsigned mask = 1; mask < (1u << m); ++mask) {
      std::vector<WeightedPoint> sub;
      for (std::size_t i = 0; i < m; ++i) {
        if (mask & (1u << i)) sub.push_back({support[i], 0.0});
      }
      const Ball cand = power_sphere(sub);
      bool cand_ok = true;
      for (const auto& p : support) cand_ok = cand_ok && contains(cand, p);
      if (cand_ok && (!found || cand.r2 < ball.r2)) {
        ball = cand;
        found = true;
      }
    }
  }
  return ball;
}

inline Ball welzl(const std::vector<std::array<double, 3>>& pts, std::size_t n,
                  std::vector<std::array<double, 3>>& support) {
  if (n == 0 || support.size() == 4) return ball_of_support(support);
  const Ball ball = welzl(pts, n - 1, support);
  if (contains(ball, pts[n - 1])) return ball;
  support.push_back(pts[n - 1]);
  const Ball with_pt = welzl(pts, n - 1, support);
  support.pop_back();
  return with_pt;
}

}  // namespace detail

// Smallest enclosing ball of 3D points (Welzl's algorithm). Intended for the
// small point sets arising per simplex (Čech/alpha filtrations); recursion
// depth equals the number of points.
inline Ball min_enclosing_ball(const std::vector<std::array<double, 3>>& pts) {
  if (pts.empty()) {
    throw std::invalid_argument("min_enclosing_ball: need at least one point");
  }
  // Work in coordinates relative to the first point: far-from-origin clouds
  // otherwise lose the low-order digits that the ball radius lives in.
  const std::array<double, 3> origin = pts[0];
  std::vector<std::array<double, 3>> local(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) {
    local[i] = detail::sub(pts[i], origin);
  }
  std::vector<std::array<double, 3>> support;
  Ball ball = detail::welzl(local, local.size(), support);
  for (int d = 0; d < 3; ++d) ball.center[d] += origin[d];
  return ball;
}

}  // namespace tdageom
