// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/spheres_nd.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/geometry/ball.rs, which gives the same bits
// (test_rust_geometry.cpp compares them). Kept unchanged below as the
// reference of the native tests.
//
// d-dimensional smallest enclosing ball (Welzl), the arbitrary-dimension
// counterpart of spheres.hpp. Used by the Čech complex, whose public API
// accepts any ambient dimension.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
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
                 const std::vector<double>& col_scale, std::vector<double>& x,
                 double tol_factor = 1e-12) {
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
    if (std::fabs(p) <= tol_factor * (col_scale[col] > 0 ? col_scale[col] : 1.0)) {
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
inline BallNd circumsphere(const std::vector<const double*>& support, int dim) {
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
  const auto fill = [&] {
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) {
        double dot = 0;
        for (int d = 0; d < dim; ++d) dot += v[i][d] * v[j][d];
        A[i][j] = 2.0 * dot;
      }
      b[i] = A[i][i] / 2.0;
      col_scale[i] = A[i][i];
    }
  };
  const auto make_ball = [&] {
    BallNd ball;
    ball.center.assign(p0, p0 + dim);
    for (std::size_t i = 0; i < k; ++i) {
      for (int d = 0; d < dim; ++d) ball.center[d] += lambda[i] * v[i][d];
    }
    ball.r2 = dist2(ball.center.data(), p0, dim);
    return ball;
  };

  fill();
  const int bad_col = solve(A, b, col_scale, lambda);
  if (bad_col < 0) return make_ball();

  // Distinguish genuine affine dependence from mere ill-conditioning: drop
  // the suspect point, and if the reduced sphere violates its constraint,
  // force the full solve (see spheres.hpp for the rationale).
  std::vector<const double*> reduced(support);
  reduced.erase(reduced.begin() + (bad_col + 1));
  const BallNd s = circumsphere(reduced, dim);
  const double residual = dist2(support[bad_col + 1], s.center.data(), dim) - s.r2;
  double scale = std::fabs(s.r2);
  for (std::size_t i = 0; i < k; ++i) scale = std::max(scale, col_scale[i]);
  if (std::fabs(residual) <= 1e-6 * (scale > 0 ? scale : 1.0)) return s;

  fill();
  if (solve(A, b, col_scale, lambda, /*tol_factor=*/0.0) < 0) {
    return make_ball();
  }
  return s;  // exactly singular: reduced sphere is the best available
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
  // Validate against the full support; on violation search all subsets
  // exhaustively (support has at most dim+1 points) for the smallest sphere
  // containing everything.
  bool ok = true;
  for (const double* p : support) ok = ok && contains(ball, p, dim);
  if (!ok && support.size() > 1) {
    bool found = false;
    const std::size_t m = support.size();
    for (unsigned mask = 1; mask < (1u << m); ++mask) {
      std::vector<const double*> sub;
      for (std::size_t i = 0; i < m; ++i) {
        if (mask & (1u << i)) sub.push_back(support[i]);
      }
      const BallNd cand = circumsphere(sub, dim);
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

namespace detail_nd_small {

// The code above for a fixed dimension D <= 3 and at most kMaxPoints points,
// on the stack: no allocation. It is the same algorithm in the same order,
// operation for operation (the same partial pivoting, the same dropped-point
// test, the same subset search and the same Welzl recursion), so its balls
// are the generic code's bit for bit (test/native/test_cech.cpp compares
// them on degenerate and random input). The Čech and Delaunay–Čech builders
// call it for every simplex whose ball no facet provides, where the generic
// code's vector temporaries were most of the cost.

constexpr std::size_t kMaxPoints = 16;

template <int D>
struct Ball {
  double center[D];
  double r2 = 0;
};

template <int D>
inline double dist2(const double* a, const double* b) {
  double s = 0;
  for (int d = 0; d < D; ++d) {
    const double diff = a[d] - b[d];
    s += diff * diff;
  }
  return s;
}

template <int D>
inline bool contains(const Ball<D>& b, const double* p) {
  const double d2 = dist2<D>(p, b.center);
  return d2 <= b.r2 + 1e-10 * (d2 + std::fabs(b.r2));
}

// detail_nd::solve on a K x K system, K <= D, for one K: the same
// eliminations in the same order, with the pivot rows swapped in place of a
// permutation array (moving values, never changing one), so the system can
// stay in registers. A and b are left in the swapped order; no caller reads
// them afterwards (circumsphere refills them before a second solve).
template <int D, int K>
inline int solve_k(double (&A)[D][D], double (&b)[D], const double (&col_scale)[D], double (&x)[D],
                   double tol_factor) {
  for (int col = 0; col < K; ++col) {
    int piv = col;
    for (int r = col + 1; r < K; ++r) {
      if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
    }
    if (piv != col) {
      for (int c = 0; c < K; ++c) std::swap(A[col][c], A[piv][c]);
      std::swap(b[col], b[piv]);
    }
    const double p = A[col][col];
    if (std::fabs(p) <= tol_factor * (col_scale[col] > 0 ? col_scale[col] : 1.0)) {
      return col;
    }
    for (int r = col + 1; r < K; ++r) {
      const double f = A[r][col] / p;
      for (int c = col; c < K; ++c) A[r][c] -= f * A[col][c];
      b[r] -= f * b[col];
    }
  }
  for (int i = 0; i < K; ++i) x[i] = 0.0;
  for (int col = K - 1; col >= 0; --col) {
    double s = b[col];
    for (int c = col + 1; c < K; ++c) s -= A[col][c] * x[c];
    x[col] = s / A[col][col];
  }
  return -1;
}

// detail_nd::solve on a k x k system, k <= D.
template <int D>
inline int solve(double (&A)[D][D], double (&b)[D], const double (&col_scale)[D], double (&x)[D], int k,
                 double tol_factor = 1e-12) {
  switch (k) {
    case 1:
      return solve_k<D, 1>(A, b, col_scale, x, tol_factor);
    case 2:
      if constexpr (D >= 2) return solve_k<D, 2>(A, b, col_scale, x, tol_factor);
      break;
    case 3:
      if constexpr (D >= 3) return solve_k<D, 3>(A, b, col_scale, x, tol_factor);
      break;
    default:
      break;
  }
  return -1;  // k = 0 (nothing to solve); k > D does not occur
}

template <int D>
inline Ball<D> circumsphere(const double* const* support, int count);

// detail_nd::circumsphere on COUNT (1 to D + 1) support points; the number
// of points a template argument, so the loops below have fixed bounds.
template <int D, int COUNT>
inline Ball<D> circumsphere_n(const double* const* support) {
  const int count = COUNT;
  constexpr int k = COUNT - 1;
  const double* p0 = support[0];
  if constexpr (k == 0) {
    Ball<D> ball;
    for (int d = 0; d < D; ++d) ball.center[d] = p0[d];
    ball.r2 = 0.0;
    return ball;
  } else {
  double v[D][D];
  for (int i = 0; i < k; ++i) {
    for (int d = 0; d < D; ++d) v[i][d] = support[i + 1][d] - p0[d];
  }
  double A[D][D], b[D], lambda[D], col_scale[D];
  const auto fill = [&] {
    for (int i = 0; i < k; ++i) {
      for (int j = 0; j < k; ++j) {
        double dot = 0;
        for (int d = 0; d < D; ++d) dot += v[i][d] * v[j][d];
        A[i][j] = 2.0 * dot;
      }
      b[i] = A[i][i] / 2.0;
      col_scale[i] = A[i][i];
    }
  };
  const auto make_ball = [&] {
    Ball<D> out;
    for (int d = 0; d < D; ++d) out.center[d] = p0[d];
    for (int i = 0; i < k; ++i) {
      for (int d = 0; d < D; ++d) out.center[d] += lambda[i] * v[i][d];
    }
    out.r2 = dist2<D>(out.center, p0);
    return out;
  };

  fill();
  const int bad_col = solve<D>(A, b, col_scale, lambda, k);
  if (bad_col < 0) return make_ball();

  const double* reduced[D + 1];
  int reduced_count = 0;
  for (int i = 0; i < count; ++i) {
    if (i != bad_col + 1) reduced[reduced_count++] = support[i];
  }
  const Ball<D> s = circumsphere<D>(reduced, reduced_count);
  const double residual = dist2<D>(support[bad_col + 1], s.center) - s.r2;
  double scale = std::fabs(s.r2);
  for (int i = 0; i < k; ++i) scale = std::max(scale, col_scale[i]);
  if (std::fabs(residual) <= 1e-6 * (scale > 0 ? scale : 1.0)) return s;

  fill();
  if (solve<D>(A, b, col_scale, lambda, k, /*tol_factor=*/0.0) < 0) {
    return make_ball();
  }
  return s;
  }
}

// detail_nd::circumsphere on `count` (1 to D + 1) support points.
template <int D>
inline Ball<D> circumsphere(const double* const* support, int count) {
  switch (count) {
    case 1:
      return circumsphere_n<D, 1>(support);
    case 2:
      return circumsphere_n<D, 2>(support);
    case 3:
      if constexpr (D >= 2) return circumsphere_n<D, 3>(support);
      break;
    case 4:
      if constexpr (D >= 3) return circumsphere_n<D, 4>(support);
      break;
    default:
      break;
  }
  throw std::invalid_argument("circumsphere: 1 to D + 1 support points");
}

// detail_nd::ball_of_support.
template <int D>
inline Ball<D> ball_of_support(const double* const* support, int count) {
  if (count == 0) {
    Ball<D> empty;
    for (int d = 0; d < D; ++d) empty.center[d] = 0.0;
    empty.r2 = -1.0;
    return empty;
  }
  Ball<D> ball = circumsphere<D>(support, count);
  bool ok = true;
  for (int i = 0; i < count; ++i) ok = ok && contains<D>(ball, support[i]);
  if (!ok && count > 1) {
    bool found = false;
    for (unsigned mask = 1; mask < (1u << count); ++mask) {
      const double* sub[D + 1];
      int sub_count = 0;
      for (int i = 0; i < count; ++i) {
        if (mask & (1u << i)) sub[sub_count++] = support[i];
      }
      const Ball<D> cand = circumsphere<D>(sub, sub_count);
      bool cand_ok = true;
      for (int i = 0; i < count; ++i) cand_ok = cand_ok && contains<D>(cand, support[i]);
      if (cand_ok && (!found || cand.r2 < ball.r2)) {
        ball = cand;
        found = true;
      }
    }
  }
  return ball;
}

// detail_nd::welzl on the first N points, N a template argument (the
// recursion below, unrolled by the compiler: the same calls in the same
// order).
template <int D, int N>
inline Ball<D> welzl_n(const double* const* pts, const double** support, int& count) {
  if constexpr (N == 0) {
    return ball_of_support<D>(support, count);
  } else {
    if (count == D + 1) return ball_of_support<D>(support, count);
    const Ball<D> ball = welzl_n<D, N - 1>(pts, support, count);
    if (contains<D>(ball, pts[N - 1])) return ball;
    support[count++] = pts[N - 1];
    const Ball<D> with_pt = welzl_n<D, N - 1>(pts, support, count);
    --count;
    return with_pt;
  }
}

// detail_nd::welzl.
template <int D>
inline Ball<D> welzl(const double* const* pts, std::size_t n, const double** support, int& count) {
  switch (n) {
    case 0:
      return welzl_n<D, 0>(pts, support, count);
    case 1:
      return welzl_n<D, 1>(pts, support, count);
    case 2:
      return welzl_n<D, 2>(pts, support, count);
    case 3:
      return welzl_n<D, 3>(pts, support, count);
    case 4:
      return welzl_n<D, 4>(pts, support, count);
    default:
      break;
  }
  if (count == D + 1) {
    return ball_of_support<D>(support, count);
  }
  const Ball<D> ball = welzl<D>(pts, n - 1, support, count);
  if (contains<D>(ball, pts[n - 1])) return ball;
  support[count++] = pts[n - 1];
  const Ball<D> with_pt = welzl<D>(pts, n - 1, support, count);
  --count;
  return with_pt;
}

template <int D>
inline void min_enclosing_ball(const double* pts, std::size_t n, double* center, double& r2) {
  double local[kMaxPoints * D];
  const double* ptrs[kMaxPoints];
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < D; ++d) local[i * D + std::size_t(d)] = pts[i * D + std::size_t(d)] - pts[d];
    ptrs[i] = local + i * D;
  }
  const double* support[D + 1];
  int count = 0;
  Ball<D> ball = welzl<D>(ptrs, n, support, count);
  for (int d = 0; d < D; ++d) center[d] = ball.center[d] + pts[d];
  r2 = ball.r2;
}

}  // namespace detail_nd_small

/// min_enclosing_ball_nd for 1 to kMaxPoints points in dimension 1, 2 or 3,
/// without allocating, bit for bit the same ball (center written to `center`,
/// `dim` values). Returns false, writing nothing, for any other size, so the
/// caller falls back to min_enclosing_ball_nd.
inline bool min_enclosing_ball_small(const double* pts, std::size_t n, int dim, double* center,
                                     double& r2) {
  if (n == 0 || n > detail_nd_small::kMaxPoints) return false;
  switch (dim) {
    case 1:
      detail_nd_small::min_enclosing_ball<1>(pts, n, center, r2);
      return true;
    case 2:
      detail_nd_small::min_enclosing_ball<2>(pts, n, center, r2);
      return true;
    case 3:
      detail_nd_small::min_enclosing_ball<3>(pts, n, center, r2);
      return true;
    default:
      return false;
  }
}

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
  // Work relative to the first point so far-from-origin clouds keep the
  // low-order digits that the ball radius lives in.
  std::vector<double> local(pts.size());
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      local[i * std::size_t(dim) + d] =
          pts[i * std::size_t(dim) + d] - pts[std::size_t(d)];
    }
  }
  std::vector<const double*> ptrs(n);
  for (std::size_t i = 0; i < n; ++i) ptrs[i] = local.data() + i * std::size_t(dim);
  std::vector<const double*> support;
  BallNd ball = detail_nd::welzl(ptrs, n, support, dim);
  for (int d = 0; d < dim; ++d) ball.center[d] += pts[std::size_t(d)];
  return ball;
}

}  // namespace tdageom
