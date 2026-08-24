// d-dimensional smallest enclosing ball (Welzl), the arbitrary-dimension
// counterpart of spheres.hpp. Used by the Čech complex, whose public API
// accepts any ambient dimension.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace tdageom {

struct BallNd {
  std::vector<double> center;
  double r2 = 0;
};

namespace detail_nd {

inline double dist2(const double* a, const double* b, int dim) {
  double s = 0;
  for (int d = 0; d < dim; ++d) {
    const double diff = a[d] - b[d];
    s += diff * diff;
  }
  return s;
}

// Solve A x = b (k x k) with partial pivoting. Returns -1 on success, or the
// index of the column whose pivot vanished relative to that column's scale.
inline int solve(std::vector<std::vector<double>>& A, std::vector<double>& b,
                 const std::vector<double>& col_scale, std::vector<double>& x) {
  const int k = static_cast<int>(b.size());
  std::vector<int> perm(k);
  for (int i = 0; i < k; ++i) perm[i] = i;
  for (int col = 0; col < k; ++col) {
    int piv = col;
    for (int r = col + 1; r < k; ++r) {
      if (std::fabs(A[perm[r]][col]) > std::fabs(A[perm[piv]][col])) piv = r;
    }
    std::swap(perm[col], perm[piv]);
    const double p = A[perm[col]][col];
    if (std::fabs(p) <= 1e-12 * (col_scale[col] > 0 ? col_scale[col] : 1.0)) {
      return col;
    }
    for (int r = col + 1; r < k; ++r) {
      const double f = A[perm[r]][col] / p;
      for (int c = col; c < k; ++c) A[perm[r]][c] -= f * A[perm[col]][c];
      b[perm[r]] -= f * b[perm[col]];
    }
  }
  x.assign(k, 0.0);
  for (int col = k - 1; col >= 0; --col) {
    double s = b[perm[col]];
    for (int c = col + 1; c < k; ++c) s -= A[perm[col]][c] * x[c];
    x[col] = s / A[perm[col]][col];
  }
  return -1;
}

// Circumsphere of the support points (centers in their affine hull);
// drops numerically dependent points, mirroring spheres.hpp.
inline BallNd circumsphere(std::vector<const double*> support, int dim) {
  while (true) {
    const std::size_t k = support.size() - 1;
    const double* p0 = support[0];
    if (k == 0) {
      return {std::vector<double>(p0, p0 + dim), 0.0};
    }
    std::vector<std::vector<double>> v(k, std::vector<double>(dim));
    for (std::size_t i = 0; i < k; ++i) {
      for (int d = 0; d < dim; ++d) v[i][d] = support[i + 1][d] - p0[d];
    }
    std::vector<std::vector<double>> A(k, std::vector<double>(k));
    std::vector<double> b(k), lambda, col_scale(k);
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) {
        double dot = 0;
        for (int d = 0; d < dim; ++d) dot += v[i][d] * v[j][d];
        A[i][j] = 2.0 * dot;
      }
      b[i] = A[i][i] / 2.0;
      col_scale[i] = A[i][i];
    }
    const int bad_col = solve(A, b, col_scale, lambda);
    if (bad_col >= 0) {
      support.erase(support.begin() + (bad_col + 1));
      continue;
    }
    BallNd ball;
    ball.center.assign(p0, p0 + dim);
    for (std::size_t i = 0; i < k; ++i) {
      for (int d = 0; d < dim; ++d) ball.center[d] += lambda[i] * v[i][d];
    }
    ball.r2 = dist2(ball.center.data(), p0, dim);
    return ball;
  }
}

// Relative containment slack: scale-free so tiny configurations are not
// swallowed by an absolute epsilon.
inline bool contains(const BallNd& b, const double* p, int dim) {
  const double d2 = dist2(p, b.center.data(), dim);
  return d2 <= b.r2 + 1e-10 * (d2 + std::fabs(b.r2));
}

inline BallNd ball_of_support(const std::vector<const double*>& support, int dim) {
  if (support.empty()) return {std::vector<double>(std::size_t(dim), 0.0), -1.0};
  BallNd ball = circumsphere(support, dim);
  // Validate against the full support; on violation (a dependent point whose
  // constraint the reduced sphere misses) take the smallest drop-one
  // candidate containing everything.
  bool ok = true;
  for (const double* p : support) ok = ok && contains(ball, p, dim);
  if (!ok && support.size() > 1) {
    bool found = false;
    for (std::size_t skip = 0; skip < support.size(); ++skip) {
      std::vector<const double*> sub;
      for (std::size_t i = 0; i < support.size(); ++i) {
        if (i != skip) sub.push_back(support[i]);
      }
      const BallNd cand = ball_of_support(sub, dim);
      bool cand_ok = true;
      for (const double* p : support) cand_ok = cand_ok && contains(cand, p, dim);
      if (cand_ok && (!found || cand.r2 < ball.r2)) {
        ball = cand;
        found = true;
      }
    }
  }
  return ball;
}

inline BallNd welzl(const std::vector<const double*>& pts, std::size_t n,
                    std::vector<const double*>& support, int dim) {
  if (n == 0 || support.size() == std::size_t(dim) + 1) {
    return ball_of_support(support, dim);
  }
  const BallNd ball = welzl(pts, n - 1, support, dim);
  if (contains(ball, pts[n - 1], dim)) return ball;
  support.push_back(pts[n - 1]);
  const BallNd with_pt = welzl(pts, n - 1, support, dim);
  support.pop_back();
  return with_pt;
}

}  // namespace detail_nd

// Smallest enclosing ball of points in R^dim; `pts` is flat row-major.
// Intended for the small per-simplex point sets of Čech filtrations.
inline BallNd min_enclosing_ball_nd(const std::vector<double>& pts, int dim) {
  if (dim <= 0) {
    throw std::invalid_argument("min_enclosing_ball_nd: dim must be positive");
  }
  if (pts.empty() || pts.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument(
        "min_enclosing_ball_nd: pts must be a non-empty multiple of dim");
  }
  const std::size_t n = pts.size() / std::size_t(dim);
  std::vector<const double*> ptrs(n);
  for (std::size_t i = 0; i < n; ++i) ptrs[i] = pts.data() + i * std::size_t(dim);
  std::vector<const double*> support;
  return detail_nd::welzl(ptrs, n, support, dim);
}

}  // namespace tdageom
