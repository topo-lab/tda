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

// Solve A x = b (k x k) with partial pivoting; false if singular.
inline bool solve(std::vector<std::vector<double>>& A, std::vector<double>& b,
                  double scale, std::vector<double>& x) {
  const int k = static_cast<int>(b.size());
  const double eps = 1e-12 * (scale > 0 ? scale : 1.0);
  std::vector<int> perm(k);
  for (int i = 0; i < k; ++i) perm[i] = i;
  for (int col = 0; col < k; ++col) {
    int piv = col;
    for (int r = col + 1; r < k; ++r) {
      if (std::fabs(A[perm[r]][col]) > std::fabs(A[perm[piv]][col])) piv = r;
    }
    std::swap(perm[col], perm[piv]);
    const double p = A[perm[col]][col];
    if (std::fabs(p) <= eps) return false;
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
  return true;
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
    double scale = 0;
    for (std::size_t i = 0; i < k; ++i) {
      double norm2 = 0;
      for (int d = 0; d < dim; ++d) {
        v[i][d] = support[i + 1][d] - p0[d];
        norm2 += v[i][d] * v[i][d];
      }
      scale = std::max(scale, norm2);
    }
    std::vector<std::vector<double>> A(k, std::vector<double>(k));
    std::vector<double> b(k), lambda;
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) {
        double dot = 0;
        for (int d = 0; d < dim; ++d) dot += v[i][d] * v[j][d];
        A[i][j] = 2.0 * dot;
      }
      double norm2 = 0;
      for (int d = 0; d < dim; ++d) norm2 += v[i][d] * v[i][d];
      b[i] = norm2;
    }
    if (!solve(A, b, 2.0 * scale, lambda)) {
      support.pop_back();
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

inline BallNd ball_of_support(const std::vector<const double*>& support, int dim) {
  if (support.empty()) return {std::vector<double>(std::size_t(dim), 0.0), -1.0};
  return circumsphere(support, dim);
}

inline bool contains(const BallNd& b, const double* p, int dim) {
  return dist2(p, b.center.data(), dim) <=
         b.r2 + 1e-10 * (1.0 + std::fabs(b.r2));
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
