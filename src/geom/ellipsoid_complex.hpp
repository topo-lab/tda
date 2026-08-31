// Rips-type ellipsoid complex — permissive, CGAL-free, header-only.
//
// This builds the complex of Canova, Kališnik, Moser, Rieck and Žegarac,
// "Persistent Homology via Ellipsoids" (arXiv:2408.11450). Every point gets an
// anisotropic ellipsoid from a local PCA frame; a simplex enters as soon as all
// its vertices' ellipsoids intersect PAIRWISE. That makes the result a FLAG
// complex, exactly as the paper says (Def. 2.2, "the Rips-type ellipsoid
// complex is a flag complex"). It is NOT a nerve and no nerve lemma applies to
// it — §2.1 of the paper considers the Čech-like variant and rejects it as too
// expensive. Do not label the output a nerve anywhere.
//
// Filtration convention. The paper's scale parameter eps is a *radius*: at
// scale eps the tangent semi-axes are eps and the normal semi-axes eps/q. This
// header emits `2 * r_star`, the Rips-comparable scale, so that the isotropic
// limit q = 1 reproduces the Rips edge length bit for bit (see
// `ellipsoid_rips_edges`). The reference implementation converts the same way
// (`ConversionType.RADIUS_TO_RIPS`, a factor 2).
//
// Ellipsoid model. With the local frame F (rows = principal axes, orthonormal)
// and normalized semi-axis profile L (descending, L[0] == 1), define
//
//     Sigma = F^T diag(L^2) F,     M = Sigma^{-1},
//     E_r(c) = { x : (x - c)^T M (x - c) <= r^2 },
//
// i.e. a Mahalanobis ball of radius r whose semi-axes are r * L. This is the
// paper's Eq. 3-4 with A = M / r^2, and it is also the "growing ellipsoid" of
// Giunti, Hill and Ye (arXiv:2606.01548, Def. 2.1-2.2).
//
// Pair birth radius. Two ellipsoids first touch at
//
//     r_star = min_x max( (x-c_A)^T M_A (x-c_A), (x-c_B)^T M_B (x-c_B) )^{1/2}.
//
// The minimax has a one-dimensional concave dual (Lagrangian duality; this is
// Giunti-Hill-Ye Thm. 2.12-2.13 specialized to a family of two, whose simplex
// Delta^1 is the interval [0,1]):
//
//     r_star^2 = max_{mu in [0,1]} g(mu),
//     g(mu)    = mu (1-mu) v^T N(mu)^{-1} v,   N(mu) = mu Sigma_A + (1-mu) Sigma_B,
//     v        = c_A - c_B.
//
// g is concave (a pointwise minimum of functions affine in mu), vanishes at
// both endpoints, and has an analytic derivative, so `ellipsoid_pair_birth`
// finds mu* by a bracketed root-find on g' and then reads r_star off in closed
// form. Concavity also yields a *certified* two-sided enclosure of r_star from
// the final bracket (secant below, tangent above), which is what the solver
// tolerance is stated against.
//
// This replaces the nested outer-bisection-on-r / inner-minimization loop of
// the paper (Alg. 2 with Prop. 3.1) and of the reference implementation. The
// two agree because the Gilitschenski-Hanebeck test function of Prop. 3.1
// factors as
//
//     K(s; r) = 1 - g(s) / r^2       (see `EllipsoidPencil::k`),
//
// so min_s K(s; r) = 1 - r_star^2 / r^2 and the outer bisection on r recovers
// nothing that max_s g(s) does not already give exactly. Note that Prop. 3.1's
// HTML text contains a contradictory sentence about the sign; the correct
// statement, which the identity above confirms, is: the ellipsoids intersect
// iff min_s K(s; r) >= 0.
//
// `EllipsoidPencil` and `ellipsoid_pair_birth_gh12` implement that K-function
// and the reference's nested bisection anyway. They are not the default path;
// they exist as an independent second opinion (different basis, different
// arithmetic) for differential tests and for the fixture verifier.
//
// Scope: ambient dimension 2 and 3 only. Higher dimensions need a general
// symmetric eigensolver and are rejected with an explicit error.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace tdageom {

// Largest ambient dimension this header supports.
constexpr int kEllipsoidMaxDim = 3;

namespace detail_ellipsoid {

// --- small dense linear algebra on row-major dim x dim blocks (dim <= 3) ---

inline void mat_vec(const double* A, const double* x, int dim, double* out) {
  for (int i = 0; i < dim; ++i) {
    double s = 0;
    for (int j = 0; j < dim; ++j) s += A[i * dim + j] * x[j];
    out[i] = s;
  }
}

inline double dot(const double* a, const double* b, int dim) {
  double s = 0;
  for (int i = 0; i < dim; ++i) s += a[i] * b[i];
  return s;
}

// Quadratic form x^T A x for symmetric A.
inline double quad_form(const double* A, const double* x, int dim) {
  double s = 0;
  for (int i = 0; i < dim; ++i) {
    double row = 0;
    for (int j = 0; j < dim; ++j) row += A[i * dim + j] * x[j];
    s += x[i] * row;
  }
  return s;
}

// Lower-triangular Cholesky factor of a symmetric positive definite A.
// Returns false (leaving `L` partially written) if A is not numerically SPD.
inline bool cholesky(const double* A, int dim, double* L) {
  for (int i = 0; i < dim * dim; ++i) L[i] = 0.0;
  for (int i = 0; i < dim; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A[i * dim + j];
      for (int k = 0; k < j; ++k) s -= L[i * dim + k] * L[j * dim + k];
      if (i == j) {
        if (!(s > 0.0)) return false;
        L[i * dim + i] = std::sqrt(s);
      } else {
        L[i * dim + j] = s / L[j * dim + j];
      }
    }
  }
  return true;
}

// Solves A x = b given the Cholesky factor L of A.
inline void cholesky_solve(const double* L, const double* b, int dim,
                           double* x) {
  double y[kEllipsoidMaxDim];
  for (int i = 0; i < dim; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= L[i * dim + k] * y[k];
    y[i] = s / L[i * dim + i];
  }
  for (int i = dim - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < dim; ++k) s -= L[k * dim + i] * x[k];
    x[i] = s / L[i * dim + i];
  }
}

// Sorts (values, row-major eigenvector rows) by descending eigenvalue and
// applies a deterministic sign convention: in each eigenvector the entry of
// largest magnitude is made positive. This is NOT scikit-learn's `svd_flip`:
// sklearn decides the sign from the LEFT singular vectors (U), while this code
// decides from the eigenvector entries themselves (~V), so a frame here may
// differ from sklearn's by a row sign. That cannot affect births — Sigma =
// F^T diag(L^2) F is invariant under row sign flips of F — but a renderer
// comparing frames against sklearn may see flips, which is exactly why the
// fixtures pin Sigma and not the frames. Without some deterministic convention
// the frame handed to a renderer would flip arbitrarily with rounding.
inline void sort_and_flip(int dim, double* values, double* vectors) {
  for (int i = 0; i < dim; ++i) {
    int best = i;
    for (int j = i + 1; j < dim; ++j) {
      if (values[j] > values[best]) best = j;
    }
    if (best != i) {
      std::swap(values[i], values[best]);
      for (int d = 0; d < dim; ++d) {
        std::swap(vectors[i * dim + d], vectors[best * dim + d]);
      }
    }
  }
  for (int i = 0; i < dim; ++i) {
    int lead = 0;
    for (int d = 1; d < dim; ++d) {
      if (std::fabs(vectors[i * dim + d]) > std::fabs(vectors[i * dim + lead])) {
        lead = d;
      }
    }
    if (vectors[i * dim + lead] < 0.0) {
      for (int d = 0; d < dim; ++d) vectors[i * dim + d] = -vectors[i * dim + d];
    }
  }
}

// Closed-form symmetric 2x2 eigensolve. `vectors` receives the orthonormal
// eigenvectors as rows. The eigenvector formula is chosen by the sign of
// (a - c) so the surviving component is the one built by addition, never by
// cancellation.
inline void eigen_symmetric_2x2(const double* A, double* values,
                                double* vectors) {
  const double a = A[0], b = 0.5 * (A[1] + A[2]), c = A[3];
  const double mid = 0.5 * (a + c);
  const double half_diff = 0.5 * (a - c);
  const double disc = std::hypot(half_diff, b);
  values[0] = mid + disc;
  values[1] = mid - disc;
  double x, y;
  if (b == 0.0) {
    // Already diagonal: the dominant axis is whichever coordinate carries the
    // larger diagonal entry.
    x = a >= c ? 1.0 : 0.0;
    y = a >= c ? 0.0 : 1.0;
  } else if (half_diff >= 0.0) {
    x = half_diff + disc;  // = values[0] - c
    y = b;
  } else {
    x = b;
    y = -half_diff + disc;  // = values[0] - a
  }
  const double norm = std::hypot(x, y);
  x /= norm;
  y /= norm;
  vectors[0] = x;
  vectors[1] = y;
  vectors[2] = -y;
  vectors[3] = x;
  sort_and_flip(2, values, vectors);
}

// Cyclic Jacobi eigensolve for a small symmetric matrix (Golub & Van Loan,
// "Matrix Computations", 4th ed., §8.5.3 "Cyclic-by-row Jacobi"). Preferred
// over Cardano for 3x3 because the accumulated plane rotations stay orthonormal
// to machine precision even when eigenvalues coincide — which is precisely the
// rank-deficient and isotropic-neighbourhood case this builder must survive.
// The sweep count is capped, so the routine is bounded-iteration like the rest
// of the module.
inline void eigen_symmetric_jacobi(const double* A, int dim, double* values,
                                   double* vectors) {
  double a[kEllipsoidMaxDim * kEllipsoidMaxDim];
  for (int i = 0; i < dim; ++i) {
    for (int j = 0; j < dim; ++j) {
      a[i * dim + j] = 0.5 * (A[i * dim + j] + A[j * dim + i]);
    }
  }
  for (int i = 0; i < dim; ++i) {
    for (int j = 0; j < dim; ++j) vectors[i * dim + j] = (i == j) ? 1.0 : 0.0;
  }

  constexpr int kMaxSweeps = 32;
  for (int sweep = 0; sweep < kMaxSweeps; ++sweep) {
    double off = 0;
    for (int p = 0; p < dim; ++p) {
      for (int q = p + 1; q < dim; ++q) off += a[p * dim + q] * a[p * dim + q];
    }
    double diag = 0;
    for (int p = 0; p < dim; ++p) diag += a[p * dim + p] * a[p * dim + p];
    // Converged once the off-diagonal energy is at rounding level.
    if (off <= 1e-32 * (diag + 1e-300)) break;

    for (int p = 0; p < dim; ++p) {
      for (int q = p + 1; q < dim; ++q) {
        const double apq = a[p * dim + q];
        if (apq == 0.0) continue;
        const double theta = 0.5 * (a[q * dim + q] - a[p * dim + p]) / apq;
        const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                         (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const double cs = 1.0 / std::sqrt(t * t + 1.0);
        const double sn = t * cs;
        for (int k = 0; k < dim; ++k) {
          const double akp = a[k * dim + p], akq = a[k * dim + q];
          a[k * dim + p] = cs * akp - sn * akq;
          a[k * dim + q] = sn * akp + cs * akq;
        }
        for (int k = 0; k < dim; ++k) {
          const double apk = a[p * dim + k], aqk = a[q * dim + k];
          a[p * dim + k] = cs * apk - sn * aqk;
          a[q * dim + k] = sn * apk + cs * aqk;
        }
        // Rows of `vectors` are eigenvectors, so rotate rows p and q.
        for (int k = 0; k < dim; ++k) {
          const double vpk = vectors[p * dim + k], vqk = vectors[q * dim + k];
          vectors[p * dim + k] = cs * vpk - sn * vqk;
          vectors[q * dim + k] = sn * vpk + cs * vqk;
        }
      }
    }
  }
  for (int i = 0; i < dim; ++i) values[i] = a[i * dim + i];
  sort_and_flip(dim, values, vectors);
}

inline void eigen_symmetric(const double* A, int dim, double* values,
                            double* vectors) {
  if (dim == 2) {
    eigen_symmetric_2x2(A, values, vectors);
  } else {
    eigen_symmetric_jacobi(A, dim, values, vectors);
  }
}

}  // namespace detail_ellipsoid

//=============================================================================
// Ellipsoid fitting (paper Algorithm 1)
//=============================================================================

// How the semi-axis profile is chosen.
enum class EllipsoidAxesMode {
  // Paper §2.1 "Choice of Tangent and Normal Directions": the first
  // `tangent_dimension` axes get length 1 and the remaining (normal) axes get
  // 1 / axes_ratio. The default tangent dimension is dim - 1.
  FixedRatio,
  // Paper Appendix 8.1: axes proportional to the local PCA singular values,
  // normalized by the largest and floored at `min_semi_axis`. The paper reports
  // this performing slightly worse than a fixed ratio (Fig. 14).
  PcaSingularValues,
};

struct EllipsoidOptions {
  // Neighbourhood size k for the local PCA. Counts the point itself, matching
  // the reference (`scipy.spatial.KDTree.query(points, k)` returns the query
  // point as its own nearest neighbour). Clamped to the number of points.
  int neighborhood_size = 10;
  EllipsoidAxesMode axes_mode = EllipsoidAxesMode::FixedRatio;
  // q >= 1. Only read in FixedRatio mode.
  double axes_ratio = 2.0;
  // m, the number of tangent directions. -1 means dim - 1 (the paper default).
  // Only read in FixedRatio mode.
  int tangent_dimension = -1;
  // Floor on the normalized semi-axis lengths; mirrors the reference's
  // `min_axes_length = 1e-4`. Keeps Sigma numerically invertible when the local
  // covariance is rank deficient.
  double min_semi_axis = 1e-4;
  // Cutoff on the emitted filtration value (the Rips-comparable 2 * r_star
  // scale, same units as a Rips edge length). Pairs certified to be born later
  // are dropped without running the solver.
  double max_filtration = std::numeric_limits<double>::infinity();
  // Certified relative tolerance on r_star: the solver stops once its two-sided
  // enclosure satisfies (upper - lower) <= solver_tolerance * upper.
  double solver_tolerance = 1e-6;
  // Hard cap on solver iterations. Reached only if the tolerance cannot be met.
  int solver_max_iterations = 64;
};

// One fitted ellipsoid. `frame` rows are the orthonormal principal axes in
// descending order of local variance, so row 0 is the dominant (tangent)
// direction. `semi_axes` is the profile at unit scale, descending, with
// semi_axes[0] == 1; at filtration scale r the semi-axes are r * semi_axes.
struct Ellipsoid {
  int dim = 0;
  std::vector<double> center;         // dim
  std::vector<double> frame;          // dim * dim, row-major, rows = axes
  std::vector<double> semi_axes;      // dim, descending, semi_axes[0] == 1
  std::vector<double> shape;          // Sigma = frame^T diag(semi^2) frame
  std::vector<double> inverse_shape;  // M = Sigma^{-1}
  std::vector<double> shape_cholesky; // lower Cholesky factor of Sigma
  // True when every semi-axis is exactly 1, i.e. the ellipsoid is a unit ball
  // and `shape` is exactly the identity. The q = 1 path relies on this to
  // reproduce Rips bit for bit rather than to within eigensolver rounding.
  bool is_ball = false;

  double max_semi_axis() const { return semi_axes.front(); }
  double min_semi_axis() const { return semi_axes.back(); }
};

namespace detail_ellipsoid {

// Indices of the k points nearest to `query` (including `query` itself when it
// is one of the candidates), ascending by squared distance with the point index
// as a deterministic tie-break.
//
// TODO(feat/geom-kdtree): this is the O(n^2) brute-force scan. The kd-tree
// landing on the parallel geometry branch replaces exactly this function body;
// nothing else in the fitting path looks at coordinates, so the swap is one
// call site (`knn_indices` below).
inline void knn_indices(const std::vector<double>& points, int dim, int n,
                        int query, int k, std::vector<int>& out,
                        std::vector<std::pair<double, int>>& scratch) {
  scratch.clear();
  scratch.reserve(std::size_t(n));
  const double* q = points.data() + std::size_t(query) * dim;
  for (int i = 0; i < n; ++i) {
    const double* p = points.data() + std::size_t(i) * dim;
    double d2 = 0;
    for (int d = 0; d < dim; ++d) {
      const double diff = p[d] - q[d];
      d2 += diff * diff;
    }
    scratch.emplace_back(d2, i);
  }
  const int kk = std::min(k, n);
  std::partial_sort(scratch.begin(), scratch.begin() + kk, scratch.end());
  out.clear();
  out.reserve(std::size_t(kk));
  for (int i = 0; i < kk; ++i) out.push_back(scratch[std::size_t(i)].second);
}

}  // namespace detail_ellipsoid

// Rejects input the rest of the header is not prepared to reason about.
inline void validate_ellipsoid_input(const std::vector<double>& points, int dim,
                                     const EllipsoidOptions& opts) {
  if (dim != 2 && dim != 3) {
    throw std::invalid_argument(
        "ellipsoid_complex: only ambient dimension 2 and 3 are supported, got " +
        std::to_string(dim) +
        "; higher dimensions need a general symmetric eigensolver and are out "
        "of scope");
  }
  if (points.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument(
        "ellipsoid_complex: points length must be a multiple of dim");
  }
  for (const double x : points) {
    if (!std::isfinite(x)) {
      throw std::invalid_argument(
          "ellipsoid_complex: point coordinates must be finite");
    }
  }
  if (opts.neighborhood_size < 2) {
    throw std::invalid_argument(
        "ellipsoid_complex: neighborhood_size must be at least 2, got " +
        std::to_string(opts.neighborhood_size));
  }
  if (opts.axes_mode == EllipsoidAxesMode::FixedRatio) {
    if (!(opts.axes_ratio >= 1.0) || !std::isfinite(opts.axes_ratio)) {
      throw std::invalid_argument(
          "ellipsoid_complex: axes_ratio must be finite and >= 1");
    }
    const int m = opts.tangent_dimension < 0 ? dim - 1 : opts.tangent_dimension;
    if (m < 1 || m > dim) {
      throw std::invalid_argument(
          "ellipsoid_complex: tangent_dimension must be in [1, dim], got " +
          std::to_string(m));
    }
  }
  if (!(opts.min_semi_axis > 0.0) || opts.min_semi_axis > 1.0) {
    throw std::invalid_argument(
        "ellipsoid_complex: min_semi_axis must be in (0, 1]");
  }
  if (!(opts.solver_tolerance > 0.0)) {
    throw std::invalid_argument(
        "ellipsoid_complex: solver_tolerance must be positive");
  }
  if (opts.solver_max_iterations < 1) {
    throw std::invalid_argument(
        "ellipsoid_complex: solver_max_iterations must be positive");
  }
}

// Completes an Ellipsoid from its centre, frame and semi-axis profile.
inline void finalize_ellipsoid(Ellipsoid& e) {
  const int dim = e.dim;
  e.shape.assign(std::size_t(dim * dim), 0.0);
  e.inverse_shape.assign(std::size_t(dim * dim), 0.0);
  e.is_ball = true;
  for (int i = 1; i < dim; ++i) {
    if (e.semi_axes[std::size_t(i)] != e.semi_axes[0]) e.is_ball = false;
  }
  if (e.is_ball && e.semi_axes[0] == 1.0) {
    // Exactly the unit ball: skip the frame entirely so Sigma and M are the
    // identity to the last bit. Any orthonormal frame gives the same ellipsoid,
    // but only this path gives it exactly.
    for (int i = 0; i < dim; ++i) {
      e.shape[std::size_t(i * dim + i)] = 1.0;
      e.inverse_shape[std::size_t(i * dim + i)] = 1.0;
    }
  } else {
    for (int a = 0; a < dim; ++a) {
      const double l2 = e.semi_axes[std::size_t(a)] * e.semi_axes[std::size_t(a)];
      const double inv_l2 = 1.0 / l2;
      const double* row = e.frame.data() + std::size_t(a) * dim;
      for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
          e.shape[std::size_t(i * dim + j)] += l2 * row[i] * row[j];
          e.inverse_shape[std::size_t(i * dim + j)] += inv_l2 * row[i] * row[j];
        }
      }
    }
    // Symmetrize away the accumulation asymmetry so Cholesky sees an exactly
    // symmetric matrix.
    for (int i = 0; i < dim; ++i) {
      for (int j = i + 1; j < dim; ++j) {
        const double s = 0.5 * (e.shape[std::size_t(i * dim + j)] +
                                e.shape[std::size_t(j * dim + i)]);
        e.shape[std::size_t(i * dim + j)] = s;
        e.shape[std::size_t(j * dim + i)] = s;
        const double t = 0.5 * (e.inverse_shape[std::size_t(i * dim + j)] +
                                e.inverse_shape[std::size_t(j * dim + i)]);
        e.inverse_shape[std::size_t(i * dim + j)] = t;
        e.inverse_shape[std::size_t(j * dim + i)] = t;
      }
    }
  }
  // Cached per point: the GH12 verifier path factors one of the two shape
  // matrices per pair, so caching it here turns a per-pair O(d^3) factorization
  // into a per-point one. The default dual solver factors N(mu), which mixes
  // both shapes and cannot reuse it.
  e.shape_cholesky.assign(std::size_t(dim * dim), 0.0);
  if (!detail_ellipsoid::cholesky(e.shape.data(), dim,
                                  e.shape_cholesky.data())) {
    throw std::runtime_error(
        "ellipsoid_complex: fitted shape matrix is not positive definite; "
        "raise min_semi_axis");
  }
}

// Local-PCA ellipsoid fitting, paper Algorithm 1.
//
// The PCA is taken over the k nearest neighbours *centred at their own mean*
// (what `sklearn.decomposition.PCA` does), while the ellipsoid is centred at
// the query point. The reference implementation does the same.
inline std::vector<Ellipsoid> fit_ellipsoids(const std::vector<double>& points,
                                            int dim,
                                            const EllipsoidOptions& opts) {
  validate_ellipsoid_input(points, dim, opts);
  const int n = static_cast<int>(points.size() / std::size_t(dim));
  const int m = opts.tangent_dimension < 0 ? dim - 1 : opts.tangent_dimension;

  std::vector<Ellipsoid> fits;
  fits.reserve(std::size_t(n));
  std::vector<int> nbr;
  std::vector<std::pair<double, int>> scratch;
  double cov[kEllipsoidMaxDim * kEllipsoidMaxDim];
  double values[kEllipsoidMaxDim];

  for (int i = 0; i < n; ++i) {
    detail_ellipsoid::knn_indices(points, dim, n, i, opts.neighborhood_size,
                                  nbr, scratch);
    const int k = static_cast<int>(nbr.size());

    double mean[kEllipsoidMaxDim] = {0, 0, 0};
    for (const int j : nbr) {
      const double* p = points.data() + std::size_t(j) * dim;
      for (int d = 0; d < dim; ++d) mean[d] += p[d];
    }
    for (int d = 0; d < dim; ++d) mean[d] /= double(k);

    for (int a = 0; a < dim * dim; ++a) cov[a] = 0.0;
    for (const int j : nbr) {
      const double* p = points.data() + std::size_t(j) * dim;
      double c[kEllipsoidMaxDim];
      for (int d = 0; d < dim; ++d) c[d] = p[d] - mean[d];
      for (int a = 0; a < dim; ++a) {
        for (int b = 0; b < dim; ++b) cov[a * dim + b] += c[a] * c[b];
      }
    }
    for (int a = 0; a < dim * dim; ++a) cov[a] /= double(k);

    Ellipsoid e;
    e.dim = dim;
    e.center.assign(points.data() + std::size_t(i) * dim,
                    points.data() + std::size_t(i + 1) * dim);
    e.frame.assign(std::size_t(dim * dim), 0.0);
    detail_ellipsoid::eigen_symmetric(cov, dim, values, e.frame.data());

    e.semi_axes.assign(std::size_t(dim), 1.0);
    if (opts.axes_mode == EllipsoidAxesMode::FixedRatio) {
      // Tangent axes length 1, normal axes length 1/q. Normalizing the long
      // axis to 1 is what the reference does with `axes_ratios / axes_ratios[0]`.
      for (int a = m; a < dim; ++a) {
        e.semi_axes[std::size_t(a)] = 1.0 / opts.axes_ratio;
      }
    } else {
      // Singular values of the centred neighbourhood are sqrt(k * eigenvalue),
      // so the normalized singular-value profile is sqrt(lambda_a / lambda_0).
      const double lead = values[0];
      if (!(lead > 0.0) || !std::isfinite(lead)) {
        // Degenerate neighbourhood (all neighbours coincide, or a non-finite
        // covariance). The reference logs a warning and sets every axis to 1;
        // mirror that so the point contributes a plain ball.
        for (int a = 0; a < dim; ++a) e.semi_axes[std::size_t(a)] = 1.0;
      } else {
        for (int a = 0; a < dim; ++a) {
          const double ratio = values[a] > 0.0 ? values[a] / lead : 0.0;
          const double len = std::sqrt(ratio);
          e.semi_axes[std::size_t(a)] =
              std::max(std::isfinite(len) ? len : 0.0, opts.min_semi_axis);
        }
        e.semi_axes[0] = 1.0;  // exact, not sqrt(1.0)
      }
    }
    finalize_ellipsoid(e);
    fits.push_back(std::move(e));
  }
  return fits;
}

//=============================================================================
// Pair birth radius — default solver (concave dual)
//=============================================================================

struct EllipsoidPairBirth {
  // Certified enclosure: radius_lower <= r_star <= radius_upper. `radius` is
  // radius_lower, the value the filtration uses.
  double radius = 0;
  double radius_lower = 0;
  double radius_upper = 0;
  double mu = 0.5;   // argmax of the dual
  int iterations = 0;
  // True when the certified enclosure met `solver_tolerance`.
  bool converged = true;
};

namespace detail_ellipsoid {

// g(mu) and g'(mu) for the concave dual. With u = N(mu)^{-1} v,
//   g  = mu (1-mu) v.u
//   g' = (1 - 2 mu) v.u - mu (1-mu) u^T (Sigma_A - Sigma_B) u
// The derivative follows from d/dmu N^{-1} = -N^{-1} (dN/dmu) N^{-1} and
// dN/dmu = Sigma_A - Sigma_B.
struct DualEval {
  double g = 0;
  double gp = 0;
  bool ok = false;
};

inline DualEval dual_eval(const double* sa, const double* sb, const double* diff,
                          const double* v, int dim, double mu) {
  double N[kEllipsoidMaxDim * kEllipsoidMaxDim];
  for (int i = 0; i < dim * dim; ++i) N[i] = mu * sa[i] + (1.0 - mu) * sb[i];
  double L[kEllipsoidMaxDim * kEllipsoidMaxDim];
  DualEval out;
  if (!cholesky(N, dim, L)) return out;
  double u[kEllipsoidMaxDim];
  cholesky_solve(L, v, dim, u);
  const double vu = dot(v, u, dim);
  out.g = mu * (1.0 - mu) * vu;
  out.gp = (1.0 - 2.0 * mu) * vu - mu * (1.0 - mu) * quad_form(diff, u, dim);
  out.ok = true;
  return out;
}

}  // namespace detail_ellipsoid

// Birth radius of the edge {a, b}: the smallest r at which E_r(a) and E_r(b)
// intersect. Bounded iteration count, certified two-sided enclosure.
inline EllipsoidPairBirth ellipsoid_pair_birth(const Ellipsoid& a,
                                              const Ellipsoid& b,
                                              double tolerance = 1e-6,
                                              int max_iterations = 64) {
  using namespace detail_ellipsoid;
  const int dim = a.dim;
  EllipsoidPairBirth out;
  if (b.dim != dim) {
    throw std::invalid_argument(
        "ellipsoid_pair_birth: mismatched ambient dimensions");
  }

  double v[kEllipsoidMaxDim];
  bool coincident = true;
  for (int d = 0; d < dim; ++d) {
    v[d] = a.center[std::size_t(d)] - b.center[std::size_t(d)];
    if (v[d] != 0.0) coincident = false;
  }
  // Duplicate points: the ellipsoids share their centre at every scale.
  if (coincident) return out;

  double diff[kEllipsoidMaxDim * kEllipsoidMaxDim];
  for (int i = 0; i < dim * dim; ++i) {
    diff[i] = a.shape[std::size_t(i)] - b.shape[std::size_t(i)];
  }

  // Warm start. The support function of E_r(c) in the unit direction w is
  // r * sqrt(w^T Sigma w) — the half-width of the ellipsoid's *projection* onto
  // w, which is not the same as its radius along w unless it is a ball. Writing
  // sa, sb for the two support coefficients along v, the pair is separated by a
  // hyperplane orthogonal to v whenever r (sa + sb) < |v|, so
  //   mu_0 = sb / (sa + sb),   r_0 = |v| / (sa + sb) <= r_star.
  // mu_0 is the *exact* maximizer whenever the two shapes are proportional (in
  // particular for the isotropic q = 1 case, where it lands on 1/2 and the
  // derivative below is exactly zero). That is a strictly better seed than
  // walking mu* along an outer bisection on r, which is what the reference does.
  const double norm_v = std::sqrt(dot(v, v, dim));
  const double sa = std::sqrt(quad_form(a.shape.data(), v, dim)) / norm_v;
  const double sb = std::sqrt(quad_form(b.shape.data(), v, dim)) / norm_v;
  double mu0 = 0.5;
  if (sa > 0.0 && sb > 0.0) mu0 = sb / (sa + sb);
  if (!(mu0 > 0.0 && mu0 < 1.0)) mu0 = 0.5;
  const double qa = quad_form(a.inverse_shape.data(), v, dim);
  const double qb = quad_form(b.inverse_shape.data(), v, dim);

  // Bracket the root of g' on [0, 1]. g'(0) = v^T Sigma_B^{-1} v > 0 and
  // g'(1) = -v^T Sigma_A^{-1} v < 0, so a root always exists in the interior.
  double lo = 0.0, hi = 1.0;
  DualEval e_lo{0.0, qb, true};   // g(0) = 0, g'(0) = v^T Sigma_B^{-1} v
  DualEval e_hi{0.0, -qa, true};  // g(1) = 0, g'(1) = -v^T Sigma_A^{-1} v

  const DualEval e0 = dual_eval(a.shape.data(), b.shape.data(), diff, v, dim, mu0);
  if (e0.ok) {
    if (e0.gp == 0.0) {
      out.radius = out.radius_lower = out.radius_upper =
          std::sqrt(std::max(e0.g, 0.0));
      out.mu = mu0;
      return out;
    }
    if (e0.gp > 0.0) {
      lo = mu0;
      e_lo = e0;
    } else {
      hi = mu0;
      e_hi = e0;
    }
  }

  // Certified enclosure of g* = max g from the current bracket. Concavity gives
  // a secant lower bound (any evaluated value) and a tangent upper bound
  // (g(x) <= g(t) + g'(t)(x - t) for every t).
  const auto enclose = [&](double& g_lo, double& g_hi) {
    g_lo = std::max(e_lo.g, e_hi.g);
    const double w = hi - lo;
    g_hi = std::min(e_lo.g + e_lo.gp * w, e_hi.g - e_hi.gp * w);
    if (g_hi < g_lo) g_hi = g_lo;
    if (g_lo < 0.0) g_lo = 0.0;
  };

  double g_lo = 0, g_hi = 0;
  enclose(g_lo, g_hi);
  out.converged = false;

  // Bracketed root-find on g'. Illinois-modified regula falsi: superlinear,
  // never leaves the bracket, and needs no second derivative. Contrast with the
  // reference's outer bisection on r, which spends a whole inner minimization
  // per probe.
  double f_lo = e_lo.gp, f_hi = e_hi.gp;
  for (int it = 0; it < max_iterations; ++it) {
    out.iterations = it + 1;
    double r_lo = std::sqrt(g_lo), r_hi = std::sqrt(g_hi);
    if (r_hi - r_lo <= tolerance * r_hi) {
      out.converged = true;
      break;
    }

    double mid = lo + (hi - lo) * (f_lo / (f_lo - f_hi));
    // Keep the probe strictly inside and away from the endpoints.
    const double guard = 0.01 * (hi - lo);
    if (!(mid > lo + guard) || !(mid < hi - guard)) mid = 0.5 * (lo + hi);

    const DualEval em =
        dual_eval(a.shape.data(), b.shape.data(), diff, v, dim, mid);
    if (!em.ok) break;
    if (em.gp == 0.0) {
      g_lo = g_hi = std::max(em.g, 0.0);
      out.mu = mid;
      out.converged = true;
      break;
    }
    if (em.gp > 0.0) {
      lo = mid;
      e_lo = em;
      f_lo = em.gp;
      f_hi *= 0.5;  // Illinois relaxation on the retained endpoint
    } else {
      hi = mid;
      e_hi = em;
      f_hi = em.gp;
      f_lo *= 0.5;
    }
    enclose(g_lo, g_hi);
    out.mu = 0.5 * (lo + hi);
  }

  out.radius_lower = std::sqrt(g_lo);
  out.radius_upper = std::sqrt(g_hi);
  out.radius = out.radius_lower;
  return out;
}

//=============================================================================
// Gilitschenski-Hanebeck K-function — independent second opinion
//=============================================================================

// The pencil of a pair in the joint eigenbasis of (Sigma_A, Sigma_B), which is
// how the reference implementation evaluates Prop. 3.1: solve the generalized
// symmetric eigenproblem Sigma_A phi = lambda Sigma_B phi, then
//
//   K(s; r) = 1 - (1/r^2) sum_i w_i^2 * s(1-s) / (1 + s(lambda_i - 1)),
//   w = Phi^T (c_A - c_B),   Phi^T Sigma_B Phi = I,  Phi^T Sigma_A Phi = diag(lambda).
//
// The ellipsoids at radius r intersect iff min_s K(s; r) >= 0.
//
// This lives in a different basis and uses different arithmetic from
// `ellipsoid_pair_birth`, so agreement between the two is real evidence rather
// than a tautology. The identity K(s; r) = 1 - g(s)/r^2 is what makes them the
// same mathematics.
struct EllipsoidPencil {
  int dim = 0;
  double lambda[kEllipsoidMaxDim] = {0, 0, 0};
  double w2[kEllipsoidMaxDim] = {0, 0, 0};

  double k(double s, double r) const {
    double sum = 0;
    for (int i = 0; i < dim; ++i) {
      const double den = 1.0 + s * (lambda[i] - 1.0);
      if (den <= 0.0) return -std::numeric_limits<double>::infinity();
      sum += w2[i] * (s * (1.0 - s)) / den;
    }
    return 1.0 - sum / (r * r);
  }
};

// Reduces (Sigma_A, Sigma_B) to the joint eigenbasis. Uses the cached Cholesky
// factor of Sigma_B (per point, not per pair) to whiten, then the same
// symmetric eigensolver the fitting phase uses.
inline EllipsoidPencil ellipsoid_pencil(const Ellipsoid& a, const Ellipsoid& b) {
  using namespace detail_ellipsoid;
  const int dim = a.dim;
  EllipsoidPencil out;
  out.dim = dim;
  const double* L = b.shape_cholesky.data();

  // W = L^{-1} Sigma_A L^{-T}, formed column by column with triangular solves.
  double W[kEllipsoidMaxDim * kEllipsoidMaxDim];
  double col[kEllipsoidMaxDim], sol[kEllipsoidMaxDim];
  for (int j = 0; j < dim; ++j) {
    for (int i = 0; i < dim; ++i) col[i] = a.shape[std::size_t(i * dim + j)];
    // Forward substitution with L only (not the full Cholesky solve).
    for (int i = 0; i < dim; ++i) {
      double s = col[i];
      for (int t = 0; t < i; ++t) s -= L[i * dim + t] * sol[t];
      sol[i] = s / L[i * dim + i];
    }
    for (int i = 0; i < dim; ++i) W[i * dim + j] = sol[i];
  }
  for (int i = 0; i < dim; ++i) {
    for (int t = 0; t < dim; ++t) col[t] = W[i * dim + t];
    for (int j = 0; j < dim; ++j) {
      double s = col[j];
      for (int t = 0; t < j; ++t) s -= L[j * dim + t] * sol[t];
      sol[j] = s / L[j * dim + j];
    }
    for (int j = 0; j < dim; ++j) W[i * dim + j] = sol[j];
  }

  double psi[kEllipsoidMaxDim * kEllipsoidMaxDim];
  eigen_symmetric(W, dim, out.lambda, psi);

  // Phi = L^{-T} Psi^T, so Phi^T v = Psi L^{-1} v.
  double v[kEllipsoidMaxDim];
  for (int d = 0; d < dim; ++d) {
    v[d] = a.center[std::size_t(d)] - b.center[std::size_t(d)];
  }
  for (int i = 0; i < dim; ++i) {
    double s = v[i];
    for (int t = 0; t < i; ++t) s -= L[i * dim + t] * sol[t];
    sol[i] = s / L[i * dim + i];
  }
  for (int i = 0; i < dim; ++i) {
    const double wi = dot(psi + std::size_t(i) * dim, sol, dim);
    out.w2[i] = wi * wi;
  }
  return out;
}

// min_s K(s; r) over (0, 1) by golden-section search on the convex K, with the
// early exit paper C uses (once K < 0 the pair is already known to be
// separated, so no further refinement is needed). `iterations` is a hard cap.
inline double ellipsoid_min_k(const EllipsoidPencil& pencil, double r,
                              int iterations = 200, bool early_exit = true) {
  static const double kInvPhi = 0.6180339887498949;  // 1/phi
  double lo = 0.0, hi = 1.0;
  double c = hi - kInvPhi * (hi - lo);
  double d = lo + kInvPhi * (hi - lo);
  double fc = pencil.k(c, r), fd = pencil.k(d, r);
  double best = std::min(fc, fd);
  for (int it = 0; it < iterations; ++it) {
    if (early_exit && best < 0.0) return best;
    if (fc < fd) {
      hi = d;
      d = c;
      fd = fc;
      c = hi - kInvPhi * (hi - lo);
      fc = pencil.k(c, r);
    } else {
      lo = c;
      c = d;
      fc = fd;
      d = lo + kInvPhi * (hi - lo);
      fd = pencil.k(d, r);
    }
    best = std::min(best, std::min(fc, fd));
    if (hi - lo <= 1e-15) break;
  }
  return best;
}

// Reference-shaped birth radius: outer bisection on r, inner minimization of
// the GH12 K-function. Mirrors `find_intersection_radius` in a-zeg/ellipsoids
// (bracket [dist/2 - epsilon, (dist/2) * max_axes_ratio + epsilon], bisect
// until the bracket is narrower than `threshold`).
//
// Retained only for differential testing against the default solver: it is
// slower by two orders of magnitude and its accuracy is capped by `threshold`,
// where the default solver's is capped by the double-precision enclosure.
inline double ellipsoid_pair_birth_gh12(const Ellipsoid& a, const Ellipsoid& b,
                                        double threshold = 1e-3,
                                        double epsilon = 1e-3,
                                        int max_iterations = 64) {
  const int dim = a.dim;
  double dist2 = 0;
  for (int d = 0; d < dim; ++d) {
    const double diff = a.center[std::size_t(d)] - b.center[std::size_t(d)];
    dist2 += diff * diff;
  }
  if (dist2 == 0.0) return 0.0;
  const double dist = std::sqrt(dist2);
  const double max_ratio =
      std::max(a.max_semi_axis() / a.min_semi_axis(),
               b.max_semi_axis() / b.min_semi_axis());
  double lo = dist / 2.0 - epsilon;
  double hi = dist / 2.0 * max_ratio + epsilon;
  const EllipsoidPencil pencil = ellipsoid_pencil(a, b);
  double r = 0.5 * (lo + hi);
  for (int it = 0; it < max_iterations; ++it) {
    if (ellipsoid_min_k(pencil, r) >= 0.0) {
      hi = r;
    } else {
      lo = r;
    }
    if (hi - lo < threshold) break;
    r = 0.5 * (lo + hi);
  }
  return r;
}

//=============================================================================
// Edge stream
//=============================================================================

struct EllipsoidEdge {
  int u = 0;
  int v = 0;
  // 2 * r_star: the Rips-comparable scale. See the header comment.
  double filtration = 0;
};

struct EllipsoidComplexResult {
  std::vector<Ellipsoid> ellipsoids;
  std::vector<EllipsoidEdge> edges;
  // Pairs skipped by the cheap lower bound without running the solver.
  std::size_t pruned_pairs = 0;
  // Pairs whose certified enclosure did not reach `solver_tolerance`.
  std::size_t unconverged_pairs = 0;
};

// Fits the ellipsoids and emits the edge stream of the Rips-type ellipsoid
// complex. Vertices are implicit (all n of them, filtration 0); higher simplices
// come from flag expansion by the caller, which is what makes this a flag
// complex rather than a nerve.
inline EllipsoidComplexResult ellipsoid_rips_edges(
    const std::vector<double>& points, int dim, const EllipsoidOptions& opts) {
  EllipsoidComplexResult out;
  out.ellipsoids = fit_ellipsoids(points, dim, opts);
  const int n = static_cast<int>(out.ellipsoids.size());

  for (int i = 0; i < n; ++i) {
    const Ellipsoid& ei = out.ellipsoids[std::size_t(i)];
    // TODO(feat/geom-kdtree): with the kd-tree in place this inner loop becomes
    // a range query of radius max_filtration * max_semi_axis around ei, turning
    // the pair phase from O(n^2) into output-sensitive. Until then the same
    // bound is applied as a filter, which skips the solver but not the scan.
    for (int j = i + 1; j < n; ++j) {
      const Ellipsoid& ej = out.ellipsoids[std::size_t(j)];

      if (std::isfinite(opts.max_filtration)) {
        // Rigorous lower bound on the birth. At radius r the two ellipsoids
        // project onto the centre direction with half-widths r * sa and r * sb,
        // sa = sqrt(v^T Sigma_i v) / |v|, so a separating hyperplane orthogonal
        // to v exists whenever r (sa + sb) < |v|; hence
        //   2 r_star >= 2 |v| / (sa + sb).
        // Both semi-axis profiles are normalized to a maximum of 1, so sa <= 1
        // and this is never weaker than the plain Rips bound dist <= cap.
        double v[kEllipsoidMaxDim];
        double dist2 = 0;
        for (int d = 0; d < dim; ++d) {
          v[d] = ei.center[std::size_t(d)] - ej.center[std::size_t(d)];
          dist2 += v[d] * v[d];
        }
        if (dist2 > 0.0) {
          const double norm_v = std::sqrt(dist2);
          const double support =
              (std::sqrt(detail_ellipsoid::quad_form(ei.shape.data(), v, dim)) +
               std::sqrt(detail_ellipsoid::quad_form(ej.shape.data(), v, dim))) /
              norm_v;
          if (support > 0.0 &&
              2.0 * norm_v / support > opts.max_filtration) {
            ++out.pruned_pairs;
            continue;
          }
        }
      }

      const EllipsoidPairBirth birth = ellipsoid_pair_birth(
          ei, ej, opts.solver_tolerance, opts.solver_max_iterations);
      if (!birth.converged) ++out.unconverged_pairs;
      const double filtration = 2.0 * birth.radius;
      if (filtration <= opts.max_filtration) {
        out.edges.push_back({i, j, filtration});
      }
    }
  }
  return out;
}

}  // namespace tdageom
