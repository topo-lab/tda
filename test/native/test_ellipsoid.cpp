// TDD tests for ellipsoid_complex.hpp (until 2026-10-15 src/geom/; the module
// now runs its Rust port, rust/tda-core/src/ellipsoid) — the Rips-type ellipsoid
// complex of arXiv:2408.11450 (a FLAG complex, never a nerve).
//
// Oracles, in order of authority (see gen_ellipsoid_fixture.py for the policy):
//
//   B  the verifier, and the primary gate. For every fixture edge with claimed
//      birth r*, an independent high-iteration evaluation of the
//      Gilitschenski-Hanebeck K-function must satisfy
//        min_s K(s; r* - delta) < 0 <= min_s K(s; r* + delta).
//      Nothing iterative is pinned, so this is stable across compilers.
//   C  t-uda/ellphi 0.1.2 (MIT), an independent solver for the same quantity,
//      recorded in the fixture. Agreement to ~1e-9.
//   A  a-zeg/ellipsoids, the paper's reference implementation, run out of tree
//      by gen_ellipsoid_fixture.py; only its output numbers are in the
//      fixture. Its own bisection tolerance is 1e-3 on the radius, so 2e-3 on
//      the filtration value; that is the tolerance pinned here, and it is the
//      loosest of the three on purpose.
//
// Plus the paper's own structural properties: monotonicity of K in r, the Rips
// sandwich of Prop. 2.5, and the isotropic limit q = 1, which must reproduce the
// repo's Rips edge lengths bit for bit.
#include "tdd.hpp"

#include "ellipsoid_complex.hpp"
#include "ellipsoid_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

using tdageom::Ellipsoid;
using tdageom::ellipsoid_min_k;
using tdageom::ellipsoid_pair_birth;
using tdageom::ellipsoid_pencil;
using tdageom::EllipsoidAxesMode;
using tdageom::EllipsoidOptions;
using tdageom::EllipsoidPencil;
using tdageom::ellipsoid_rips_edges;
using tdageom::fit_ellipsoids;

namespace {

struct Rng {
  std::uint64_t s = 0x9E3779B97F4A7C15ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};

// Verbatim copy of euclidean_distance from src/persistent_cohomology.cpp, which
// is what the Rips path uses. Copied rather than paraphrased so the q = 1
// bit-exactness claim is tested against the real expression, including how the
// compiler contracts it.
double euclidean_distance(const double* p1, const double* p2, int dimension) {
  double sum = 0.0;
  for (int d = 0; d < dimension; ++d) {
    const double diff = p1[d] - p2[d];
    sum += diff * diff;
  }
  return std::sqrt(sum);
}

EllipsoidOptions options_for(const EllipsoidFixtureCase& c) {
  EllipsoidOptions o;
  o.neighborhood_size = c.neighborhood_size;
  if (c.pca_axes) {
    o.axes_mode = EllipsoidAxesMode::PcaSingularValues;
  } else {
    o.axes_mode = EllipsoidAxesMode::FixedRatio;
    o.axes_ratio = c.axes_ratio;
  }
  return o;
}

std::vector<double> random_cloud(Rng& rng, int n, int dim, double scale) {
  std::vector<double> pts;
  pts.reserve(std::size_t(n * dim));
  for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next() * scale);
  return pts;
}

}  // namespace

//---------------------------------------------------------------------------
// Linear algebra primitives
//---------------------------------------------------------------------------

TEST(eigen_2x2_diagonal_is_sorted_descending) {
  const double A[4] = {1.0, 0.0, 0.0, 4.0};
  double values[3], vectors[9];
  tdageom::detail_ellipsoid::eigen_symmetric(A, 2, values, vectors);
  CHECK_CLOSE(values[0], 4.0, 1e-15);
  CHECK_CLOSE(values[1], 1.0, 1e-15);
  // Dominant direction is e_y; the sign convention makes it +e_y.
  CHECK_CLOSE(vectors[0], 0.0, 1e-15);
  CHECK_CLOSE(vectors[1], 1.0, 1e-15);
}

TEST(eigen_matches_known_2x2) {
  // [[2,1],[1,2]] has eigenvalues 3 and 1 with eigenvectors (1,1)/sqrt2, (1,-1)/sqrt2.
  const double A[4] = {2.0, 1.0, 1.0, 2.0};
  double values[3], vectors[9];
  tdageom::detail_ellipsoid::eigen_symmetric(A, 2, values, vectors);
  CHECK_CLOSE(values[0], 3.0, 1e-14);
  CHECK_CLOSE(values[1], 1.0, 1e-14);
  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  CHECK_CLOSE(std::fabs(vectors[0]), inv_sqrt2, 1e-14);
  CHECK_CLOSE(std::fabs(vectors[1]), inv_sqrt2, 1e-14);
}

TEST(eigen_jacobi_reconstructs_random_symmetric) {
  Rng rng;
  for (int trial = 0; trial < 200; ++trial) {
    const int dim = 2 + trial % 2;  // 2 or 3
    double A[9] = {0};
    for (int i = 0; i < dim; ++i) {
      for (int j = i; j < dim; ++j) {
        const double x = rng.next();
        A[i * dim + j] = x;
        A[j * dim + i] = x;
      }
    }
    double values[3], vectors[9];
    tdageom::detail_ellipsoid::eigen_symmetric(A, dim, values, vectors);
    // Orthonormal rows.
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) {
        double d = 0;
        for (int k = 0; k < dim; ++k) {
          d += vectors[i * dim + k] * vectors[j * dim + k];
        }
        CHECK_CLOSE(d, i == j ? 1.0 : 0.0, 1e-13);
      }
    }
    // Descending eigenvalues.
    for (int i = 1; i < dim; ++i) CHECK(values[i - 1] >= values[i]);
    // A = sum lambda_a row_a row_a^T.
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) {
        double sum = 0;
        for (int a = 0; a < dim; ++a) {
          sum += values[a] * vectors[a * dim + i] * vectors[a * dim + j];
        }
        CHECK_CLOSE(sum, A[i * dim + j], 1e-12);
      }
    }
    // Deterministic sign: the largest-magnitude entry of each row is positive.
    for (int i = 0; i < dim; ++i) {
      int lead = 0;
      for (int d = 1; d < dim; ++d) {
        if (std::fabs(vectors[i * dim + d]) >
            std::fabs(vectors[i * dim + lead])) {
          lead = d;
        }
      }
      CHECK(vectors[i * dim + lead] > 0.0);
    }
  }
}

TEST(eigen_survives_repeated_and_zero_eigenvalues) {
  // Isotropic 3x3: every direction is an eigenvector, so the only requirement
  // is an orthonormal frame and the right eigenvalues.
  const double iso[9] = {2, 0, 0, 0, 2, 0, 0, 0, 2};
  double values[3], vectors[9];
  tdageom::detail_ellipsoid::eigen_symmetric(iso, 3, values, vectors);
  for (int i = 0; i < 3; ++i) CHECK_CLOSE(values[i], 2.0, 1e-14);
  // Rank-1 3x3 (a collinear neighbourhood): eigenvalues 3, 0, 0.
  const double rank1[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
  tdageom::detail_ellipsoid::eigen_symmetric(rank1, 3, values, vectors);
  CHECK_CLOSE(values[0], 3.0, 1e-14);
  CHECK_CLOSE(values[1], 0.0, 1e-14);
  CHECK_CLOSE(values[2], 0.0, 1e-14);
  for (int i = 0; i < 3; ++i) {
    double n = 0;
    for (int k = 0; k < 3; ++k) n += vectors[i * 3 + k] * vectors[i * 3 + k];
    CHECK_CLOSE(n, 1.0, 1e-13);
  }
}

TEST(eigen_survives_thin_coverage_cases) {
  // Degenerate 2x2 inputs an adversarial review ran out of tree. Every case
  // must produce a finite, unit-norm, orthonormal frame and a Sigma the
  // Cholesky factorization accepts — never a NaN.
  struct Case {
    const char* name;
    double A[4];
  };
  const Case cases[] = {
      // Exact identity: b == 0 and a == c, the fully degenerate branch where
      // every direction is an eigenvector.
      {"identity", {1.0, 0.0, 0.0, 1.0}},
      // Near-diagonal, b = 1e-14: far above rounding, so the solver must not
      // take the diagonal shortcut, and the frame must not lose norm to
      // cancellation.
      {"near_diagonal_b_1e-14", {1.0, 1e-14, 1e-14, 1.0}},
      // Equal diagonal with tiny antisymmetric noise: 0.5 * (A[1] + A[2])
      // cancels to exactly 0, so the solver takes the diagonal branch on a
      // matrix that is not exactly symmetric.
      {"equal_diag_antisymmetric_noise", {1.0, 1e-14, -1e-14, 1.0}},
  };
  for (const auto& tc : cases) {
    double values[3], vectors[9];
    tdageom::detail_ellipsoid::eigen_symmetric(tc.A, 2, values, vectors);
    for (int i = 0; i < 2; ++i) {
      CHECK(std::isfinite(values[i]));
      CHECK_CLOSE(values[i], 1.0, 2e-14);
      double n = 0;
      for (int d = 0; d < 2; ++d) {
        CHECK(std::isfinite(vectors[i * 2 + d]));
        n += vectors[i * 2 + d] * vectors[i * 2 + d];
      }
      CHECK_CLOSE(n, 1.0, 1e-14);
    }
    const double cross = vectors[0] * vectors[2] + vectors[1] * vectors[3];
    CHECK_CLOSE(cross, 0.0, 1e-14);
    CHECK(values[0] >= values[1]);
    // Sigma as the solver sees it — the symmetrized input — must stay
    // positive definite.
    const double sym[4] = {tc.A[0], 0.5 * (tc.A[1] + tc.A[2]),
                           0.5 * (tc.A[1] + tc.A[2]), tc.A[3]};
    double L[4];
    const bool spd = tdageom::detail_ellipsoid::cholesky(sym, 2, L);
    if (!spd) std::printf("  case %s: Cholesky failed\n", tc.name);
    CHECK(spd);
  }
}

//---------------------------------------------------------------------------
// Fitting
//---------------------------------------------------------------------------

TEST(fit_shape_matrix_matches_reference_oracle) {
  for (const auto& c : ellipsoid_fixture_cases()) {
    const auto fits = fit_ellipsoids(c.points, c.dim, options_for(c));
    const std::size_t n = fits.size();
    CHECK(n * std::size_t(c.dim * c.dim) == c.sigma.size());
    int bad_sigma = 0, bad_axes = 0;
    for (std::size_t i = 0; i < n; ++i) {
      for (int a = 0; a < c.dim; ++a) {
        const double want = c.semi_axes[i * std::size_t(c.dim) + std::size_t(a)];
        if (std::fabs(fits[i].semi_axes[std::size_t(a)] - want) >
            1e-11 * (1.0 + std::fabs(want))) {
          ++bad_axes;
        }
      }
      for (int e = 0; e < c.dim * c.dim; ++e) {
        const double want =
            c.sigma[i * std::size_t(c.dim * c.dim) + std::size_t(e)];
        if (std::fabs(fits[i].shape[std::size_t(e)] - want) >
            1e-11 * (1.0 + std::fabs(want))) {
          ++bad_sigma;
        }
      }
    }
    if (bad_axes || bad_sigma) {
      std::printf("  case %s: %d semi-axis, %d Sigma mismatches\n",
                  c.name.c_str(), bad_axes, bad_sigma);
    }
    CHECK(bad_axes == 0);
    CHECK(bad_sigma == 0);
  }
}

TEST(fit_frame_is_orthonormal_and_consistent_with_shape) {
  for (const auto& c : ellipsoid_fixture_cases()) {
    const auto fits = fit_ellipsoids(c.points, c.dim, options_for(c));
    for (const auto& e : fits) {
      const int dim = e.dim;
      CHECK_CLOSE(e.semi_axes[0], 1.0, 0.0);
      for (int i = 1; i < dim; ++i) {
        CHECK(e.semi_axes[std::size_t(i)] <= e.semi_axes[std::size_t(i - 1)]);
        CHECK(e.semi_axes[std::size_t(i)] > 0.0);
      }
      for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
          double d = 0;
          for (int k = 0; k < dim; ++k) {
            d += e.frame[std::size_t(i * dim + k)] *
                 e.frame[std::size_t(j * dim + k)];
          }
          CHECK_CLOSE(d, i == j ? 1.0 : 0.0, 1e-13);
        }
      }
      // Sigma * M == I.
      for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
          double s = 0;
          for (int k = 0; k < dim; ++k) {
            s += e.shape[std::size_t(i * dim + k)] *
                 e.inverse_shape[std::size_t(k * dim + j)];
          }
          CHECK_CLOSE(s, i == j ? 1.0 : 0.0, 1e-9);
        }
      }
    }
  }
}

TEST(fit_pca_mode_floors_degenerate_axes) {
  // Perfectly collinear 2D cloud: the second singular value is zero, so the
  // second semi-axis must land exactly on the floor rather than at 0.
  std::vector<double> pts;
  for (int i = 0; i < 12; ++i) {
    pts.push_back(0.25 * i);
    pts.push_back(0.5 * i);
  }
  EllipsoidOptions o;
  o.neighborhood_size = 5;
  o.axes_mode = EllipsoidAxesMode::PcaSingularValues;
  const auto fits = fit_ellipsoids(pts, 2, o);
  for (const auto& e : fits) {
    CHECK_CLOSE(e.semi_axes[0], 1.0, 0.0);
    CHECK_CLOSE(e.semi_axes[1], o.min_semi_axis, 1e-15);
  }
}

TEST(fit_all_neighbours_coincident_falls_back_to_ball) {
  // Every point identical: the local covariance is exactly zero, so the
  // singular-value ratio is 0/0. The reference sets every axis to 1; mirror it.
  std::vector<double> pts(10 * 2, 3.5);
  EllipsoidOptions o;
  o.neighborhood_size = 4;
  o.axes_mode = EllipsoidAxesMode::PcaSingularValues;
  const auto fits = fit_ellipsoids(pts, 2, o);
  for (const auto& e : fits) {
    CHECK(e.is_ball);
    CHECK_CLOSE(e.semi_axes[0], 1.0, 0.0);
    CHECK_CLOSE(e.semi_axes[1], 1.0, 0.0);
  }
}

TEST(fit_neighborhood_larger_than_cloud_is_clamped) {
  Rng rng;
  const auto pts = random_cloud(rng, 5, 2, 1.0);
  EllipsoidOptions o;
  o.neighborhood_size = 500;
  const auto fits = fit_ellipsoids(pts, 2, o);
  CHECK(fits.size() == 5);
}

TEST(fit_below_full_rank_neighbourhood_still_yields_spd_shape) {
  // k = 2 in 3D: the covariance of two points has rank 1, so two eigenvalues
  // are zero. FixedRatio does not read them, and the frame must stay usable.
  Rng rng;
  const auto pts = random_cloud(rng, 9, 3, 1.0);
  EllipsoidOptions o;
  o.neighborhood_size = 2;
  o.axes_ratio = 4.0;
  const auto fits = fit_ellipsoids(pts, 3, o);
  for (const auto& e : fits) {
    CHECK_CLOSE(e.semi_axes[0], 1.0, 0.0);
    CHECK_CLOSE(e.semi_axes[1], 1.0, 0.0);
    CHECK_CLOSE(e.semi_axes[2], 0.25, 1e-15);
    CHECK(!e.shape_cholesky.empty());
  }
}

TEST(fit_rejects_bad_input) {
  Rng rng;
  const auto pts2 = random_cloud(rng, 6, 2, 1.0);
  EllipsoidOptions o;
  o.neighborhood_size = 4;
  // Ambient dimension out of scope.
  CHECK_THROWS(fit_ellipsoids(pts2, 4, o));
  CHECK_THROWS(fit_ellipsoids(pts2, 1, o));
  // Ragged coordinate array.
  std::vector<double> ragged = pts2;
  ragged.pop_back();
  CHECK_THROWS(fit_ellipsoids(ragged, 2, o));
  // Non-finite coordinates.
  std::vector<double> nan_pts = pts2;
  nan_pts[3] = std::nan("");
  CHECK_THROWS(fit_ellipsoids(nan_pts, 2, o));
  // Bad options.
  EllipsoidOptions bad = o;
  bad.neighborhood_size = 1;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.axes_ratio = 0.5;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.tangent_dimension = 0;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.tangent_dimension = 3;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.min_semi_axis = 0.0;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.solver_tolerance = 0.0;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
  bad = o;
  bad.solver_max_iterations = 0;
  CHECK_THROWS(fit_ellipsoids(pts2, 2, bad));
}

//---------------------------------------------------------------------------
// Pair solver: structural properties
//---------------------------------------------------------------------------

TEST(k_function_is_monotone_increasing_in_r) {
  // K(s; r) = 1 - g(s)/r^2 with g independent of r, so for every fixed s the
  // K-function must be non-decreasing in r. This is what makes the birth
  // radius well defined (paper §3.1).
  Rng rng;
  const auto pts = random_cloud(rng, 14, 3, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 3.0;
  const auto fits = fit_ellipsoids(pts, 3, o);
  int violations = 0;
  for (std::size_t i = 0; i < fits.size(); ++i) {
    for (std::size_t j = i + 1; j < fits.size(); ++j) {
      const EllipsoidPencil p = ellipsoid_pencil(fits[i], fits[j]);
      for (int si = 1; si < 10; ++si) {
        const double s = si / 10.0;
        double prev = -std::numeric_limits<double>::infinity();
        for (int ri = 1; ri <= 20; ++ri) {
          const double cur = p.k(s, 0.25 * ri);
          if (cur < prev - 1e-12) ++violations;
          prev = cur;
        }
      }
    }
  }
  CHECK(violations == 0);
}

TEST(pair_birth_sits_at_the_sign_change_of_min_k) {
  // Oracle B on freshly computed births rather than on recorded ones.
  Rng rng;
  int checked = 0, bad = 0;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 16, dim, 2.0);
    EllipsoidOptions o;
    o.neighborhood_size = 7;
    o.axes_ratio = 2.5;
    const auto fits = fit_ellipsoids(pts, dim, o);
    for (std::size_t i = 0; i < fits.size(); ++i) {
      for (std::size_t j = i + 1; j < fits.size(); ++j) {
        const double r = ellipsoid_pair_birth(fits[i], fits[j]).radius;
        const EllipsoidPencil p = ellipsoid_pencil(fits[i], fits[j]);
        const double delta = 1e-4 * r;
        const double below = ellipsoid_min_k(p, r - delta, 400);
        const double above = ellipsoid_min_k(p, r + delta, 400);
        ++checked;
        if (!(below < 0.0 && above >= 0.0)) {
          ++bad;
          if (bad < 4) {
            std::printf("  dim=%d pair %zu-%zu r=%.12g minK-=%.3e minK+=%.3e\n",
                        dim, i, j, r, below, above);
          }
        }
      }
    }
  }
  std::printf("  Oracle B: %d/%d sign brackets confirmed\n", checked - bad,
              checked);
  CHECK(bad == 0);
}

TEST(pair_birth_enclosure_is_certified_and_tight) {
  Rng rng;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 14, dim, 2.0);
    EllipsoidOptions o;
    o.neighborhood_size = 6;
    o.axes_ratio = 4.0;
    const auto fits = fit_ellipsoids(pts, dim, o);
    for (std::size_t i = 0; i < fits.size(); ++i) {
      for (std::size_t j = i + 1; j < fits.size(); ++j) {
        const auto b = ellipsoid_pair_birth(fits[i], fits[j], 1e-9, 200);
        CHECK(b.converged);
        CHECK(b.radius_lower <= b.radius_upper);
        CHECK(b.radius == b.radius_lower);
        CHECK(b.radius_upper - b.radius_lower <= 1e-9 * b.radius_upper);
        CHECK(b.mu > 0.0);
        CHECK(b.mu < 1.0);
        // From the definition (Prop. 3.1: the ellipsoids at radius r intersect
        // iff min_s K(s; r) >= 0): the K-function must change sign across the
        // enclosure, separated just below it and intersecting just above.
        const EllipsoidPencil p = ellipsoid_pencil(fits[i], fits[j]);
        const double delta = 1e-6;
        CHECK(ellipsoid_min_k(p, b.radius_lower * (1.0 - delta), 400) < 0.0);
        CHECK(ellipsoid_min_k(p, b.radius_upper * (1.0 + delta), 400) >= 0.0);
      }
    }
  }
}

TEST(pair_birth_respects_the_rips_sandwich) {
  // Paper Prop. 2.5: R_{eps/q} subset E_eps^q subset R_eps. In birth radii that
  // reads dist/2 <= r_star <= q * dist/2, i.e. in the emitted filtration units
  // dist <= filtration <= q * dist.
  Rng rng;
  for (const double q : {1.5, 2.0, 5.0}) {
    for (int dim : {2, 3}) {
      const auto pts = random_cloud(rng, 18, dim, 2.0);
      EllipsoidOptions o;
      o.neighborhood_size = 7;
      o.axes_ratio = q;
      const auto res = ellipsoid_rips_edges(pts, dim, o);
      int below = 0, above = 0;
      for (const auto& e : res.edges) {
        const double dist = euclidean_distance(pts.data() + e.u * dim,
                                               pts.data() + e.v * dim, dim);
        if (e.filtration < dist * (1.0 - 1e-9)) ++below;
        if (e.filtration > q * dist * (1.0 + 1e-9)) ++above;
      }
      if (below || above) {
        std::printf("  q=%g dim=%d: %d below dist, %d above q*dist\n", q, dim,
                    below, above);
      }
      CHECK(below == 0);
      CHECK(above == 0);
    }
  }
}

TEST(pair_birth_isotropic_limit_reproduces_rips_bit_for_bit) {
  // q = 1 makes every ellipsoid the unit ball, so the birth must be exactly
  // the Rips edge length as the repo's Rips path computes it.
  Rng rng;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 40, dim, 2.0);
    EllipsoidOptions o;
    o.neighborhood_size = 8;
    o.axes_ratio = 1.0;
    const auto res = ellipsoid_rips_edges(pts, dim, o);
    CHECK(res.edges.size() == 40 * 39 / 2);
    int differ = 0;
    for (const auto& e : res.edges) {
      const double dist = euclidean_distance(pts.data() + e.u * dim,
                                             pts.data() + e.v * dim, dim);
      if (e.filtration != dist) ++differ;
    }
    if (differ) {
      std::printf("  dim=%d: %d/%zu edges differ from the Rips length\n", dim,
                  differ, res.edges.size());
    }
    CHECK(differ == 0);
  }
  // The same must hold in PCA-axes mode when the neighbourhood is isotropic
  // enough to floor every ratio at 1 — here, coincident neighbours.
  std::vector<double> dup(8 * 2, 1.25);
  dup[0] = 4.0;  // one point apart from the cluster
  EllipsoidOptions o;
  o.neighborhood_size = 3;
  o.axes_mode = EllipsoidAxesMode::PcaSingularValues;
  const auto res = ellipsoid_rips_edges(dup, 2, o);
  for (const auto& e : res.edges) {
    const double dist =
        euclidean_distance(dup.data() + e.u * 2, dup.data() + e.v * 2, 2);
    CHECK(e.filtration == dist);
  }
}

TEST(pair_birth_of_duplicate_points_is_zero) {
  std::vector<double> pts = {0, 0, 0, 0, 1, 0, 0, 1};  // points 0 and 1 identical
  EllipsoidOptions o;
  o.neighborhood_size = 3;
  const auto res = ellipsoid_rips_edges(pts, 2, o);
  bool seen = false;
  for (const auto& e : res.edges) {
    if (e.u == 0 && e.v == 1) {
      seen = true;
      CHECK_CLOSE(e.filtration, 0.0, 0.0);
    } else {
      CHECK(e.filtration > 0.0);
    }
  }
  CHECK(seen);
}

TEST(pair_birth_is_symmetric_in_its_arguments) {
  Rng rng;
  const auto pts = random_cloud(rng, 12, 3, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 3.0;
  const auto fits = fit_ellipsoids(pts, 3, o);
  for (std::size_t i = 0; i < fits.size(); ++i) {
    for (std::size_t j = i + 1; j < fits.size(); ++j) {
      const auto ab = ellipsoid_pair_birth(fits[i], fits[j], 1e-10, 200);
      const auto ba = ellipsoid_pair_birth(fits[j], fits[i], 1e-10, 200);
      CHECK_CLOSE(ab.radius, ba.radius, 1e-9 * (1.0 + ab.radius));
      CHECK_CLOSE(ab.mu, 1.0 - ba.mu, 1e-6);
    }
  }
}

TEST(pair_birth_scales_with_the_point_cloud) {
  // Ellipsoid fitting is scale equivariant (the semi-axis profile is
  // normalized), so scaling the cloud by c must scale every birth by c.
  Rng rng;
  const auto pts = random_cloud(rng, 14, 2, 1.0);
  std::vector<double> scaled;
  const double c = 7.5;
  for (const double x : pts) scaled.push_back(x * c);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 2.0;
  const auto a = ellipsoid_rips_edges(pts, 2, o);
  const auto b = ellipsoid_rips_edges(scaled, 2, o);
  CHECK(a.edges.size() == b.edges.size());
  for (std::size_t i = 0; i < a.edges.size(); ++i) {
    CHECK(a.edges[i].u == b.edges[i].u);
    CHECK(a.edges[i].v == b.edges[i].v);
    CHECK_CLOSE(b.edges[i].filtration, c * a.edges[i].filtration,
                1e-9 * c * (1.0 + a.edges[i].filtration));
  }
}

//---------------------------------------------------------------------------
// Fixture oracles
//---------------------------------------------------------------------------

TEST(edges_match_the_mit_ellphi_oracle) {
  // Oracle C. ellphi solves the same minimal-intersection-radius problem by an
  // independent route, so this is the tight numerical pin. Driven at a solver
  // tolerance of 1e-13 so what is being measured is the formulation, not our
  // default early stop.
  double worst = 0;
  std::size_t total = 0;
  for (const auto& c : ellipsoid_fixture_cases()) {
    EllipsoidOptions o = options_for(c);
    o.solver_tolerance = 1e-13;
    o.solver_max_iterations = 200;
    const auto res = ellipsoid_rips_edges(c.points, c.dim, o);
    std::map<std::pair<int, int>, double> got;
    for (const auto& e : res.edges) got[{e.u, e.v}] = e.filtration;
    int missing = 0, bad = 0;
    double case_worst = 0;
    for (const auto& e : c.edges) {
      const auto it = got.find({e.u, e.v});
      if (it == got.end()) {
        ++missing;
        continue;
      }
      const double err =
          std::fabs(it->second - e.filtration_c) / (1.0 + std::fabs(e.filtration_c));
      case_worst = std::max(case_worst, err);
      if (err > 1e-9) ++bad;
    }
    total += c.edges.size();
    worst = std::max(worst, case_worst);
    if (missing || bad) {
      std::printf("  case %s: %d missing, %d over tolerance (worst %.3e)\n",
                  c.name.c_str(), missing, bad, case_worst);
    }
    CHECK(missing == 0);
    CHECK(bad == 0);
  }
  std::printf("  Oracle C: %zu edges, worst relative deviation %.3e\n", total,
              worst);
}

TEST(default_solver_tolerance_holds_against_the_ellphi_oracle) {
  // Same comparison at the shipped default tolerance: every edge must land
  // inside the solver's own certified band rather than merely close by.
  double worst_ratio = 0;
  for (const auto& c : ellipsoid_fixture_cases()) {
    const EllipsoidOptions o = options_for(c);
    const auto res = ellipsoid_rips_edges(c.points, c.dim, o);
    std::map<std::pair<int, int>, double> got;
    for (const auto& e : res.edges) got[{e.u, e.v}] = e.filtration;
    int bad = 0;
    for (const auto& e : c.edges) {
      const auto it = got.find({e.u, e.v});
      if (it == got.end()) continue;
      // The filtration is 2 * a certified lower bound on r_star, so it may sit
      // below the true value by up to solver_tolerance relative, never above.
      const double band = o.solver_tolerance * (1.0 + e.filtration_c);
      const double err = it->second - e.filtration_c;
      worst_ratio = std::max(worst_ratio, std::fabs(err) / band);
      if (err > band || err < -band) ++bad;
    }
    if (bad) {
      std::printf("  case %s: %d edges outside the certified band\n",
                  c.name.c_str(), bad);
    }
    CHECK(bad == 0);
  }
  std::printf("  default tolerance: worst deviation is %.3f of the certified band\n",
              worst_ratio);
}

TEST(edges_match_the_reference_implementation_within_its_tolerance) {
  // Oracle A. The reference bisects until its radius bracket is narrower than
  // 1e-3, i.e. 2e-3 on the filtration value; that bound, not ours, is the
  // limit of what this comparison can assert.
  double worst = 0;
  std::size_t total = 0;
  for (const auto& c : ellipsoid_fixture_cases()) {
    const auto res = ellipsoid_rips_edges(c.points, c.dim, options_for(c));
    std::map<std::pair<int, int>, double> got;
    for (const auto& e : res.edges) got[{e.u, e.v}] = e.filtration;
    int bad = 0;
    for (const auto& e : c.edges) {
      const auto it = got.find({e.u, e.v});
      if (it == got.end()) continue;
      const double err = std::fabs(it->second - e.filtration_a);
      worst = std::max(worst, err);
      if (err > 2.0e-3) ++bad;
    }
    total += c.edges.size();
    if (bad) {
      std::printf("  case %s: %d edges outside the reference's 2e-3 band\n",
                  c.name.c_str(), bad);
    }
    CHECK(bad == 0);
  }
  std::printf("  Oracle A: %zu edges, worst deviation %.3e (band 2.0e-3)\n",
              total, worst);
}

TEST(fixture_births_pass_the_independent_k_function_verifier) {
  // Oracle B over the whole fixture, using the recorded ellphi births rather
  // than our own so the verifier is checking the fixture, not just us.
  std::size_t checked = 0, bad = 0;
  for (const auto& c : ellipsoid_fixture_cases()) {
    const auto fits = fit_ellipsoids(c.points, c.dim, options_for(c));
    for (const auto& e : c.edges) {
      const double r = 0.5 * e.filtration_c;
      if (!(r > 0.0)) continue;
      const EllipsoidPencil p = ellipsoid_pencil(fits[std::size_t(e.u)],
                                                 fits[std::size_t(e.v)]);
      const double delta = 1e-6 * r;
      const double below = ellipsoid_min_k(p, r - delta, 400);
      const double above = ellipsoid_min_k(p, r + delta, 400);
      ++checked;
      if (!(below < 0.0 && above >= 0.0)) {
        ++bad;
        if (bad < 4) {
          std::printf("  %s edge %d-%d r=%.12g minK-=%.3e minK+=%.3e\n",
                      c.name.c_str(), e.u, e.v, r, below, above);
        }
      }
    }
  }
  std::printf("  Oracle B: %zu/%zu sign brackets confirmed\n", checked - bad,
              checked);
  CHECK(bad == 0);
}

TEST(pencil_reproduces_the_dual_identity) {
  // K(s; r) = 1 - g(s)/r^2 is the bridge between the two formulations: both
  // parametrize the same pencil s * Sigma_A + (1-s) * Sigma_B, so the pencil
  // parameter and the dual's mu are the same variable. At r = r_star the
  // minimum of K must therefore be 0, and it must be attained at mu*.
  Rng rng;
  const auto pts = random_cloud(rng, 14, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 3.0;
  const auto fits = fit_ellipsoids(pts, 2, o);
  for (std::size_t i = 0; i < fits.size(); ++i) {
    for (std::size_t j = i + 1; j < fits.size(); ++j) {
      const auto b = ellipsoid_pair_birth(fits[i], fits[j], 1e-12, 200);
      const EllipsoidPencil p = ellipsoid_pencil(fits[i], fits[j]);
      CHECK_CLOSE(ellipsoid_min_k(p, b.radius, 400), 0.0, 1e-7);
      CHECK_CLOSE(p.k(b.mu, b.radius), 0.0, 1e-7);
    }
  }
}

//---------------------------------------------------------------------------
// Edge stream assembly
//---------------------------------------------------------------------------

TEST(edges_are_emitted_once_per_pair_in_ascending_order) {
  Rng rng;
  const auto pts = random_cloud(rng, 20, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 7;
  o.axes_ratio = 2.0;
  const auto res = ellipsoid_rips_edges(pts, 2, o);
  CHECK(res.edges.size() == 20 * 19 / 2);
  std::size_t seen = 0;
  for (int i = 0; i < 20; ++i) {
    for (int j = i + 1; j < 20; ++j) {
      CHECK(res.edges[seen].u == i);
      CHECK(res.edges[seen].v == j);
      ++seen;
    }
  }
}

TEST(max_filtration_prunes_without_changing_surviving_births) {
  Rng rng;
  const auto pts = random_cloud(rng, 26, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 7;
  o.axes_ratio = 2.0;
  const auto full = ellipsoid_rips_edges(pts, 2, o);
  EllipsoidOptions capped = o;
  capped.max_filtration = 1.0;
  const auto cut = ellipsoid_rips_edges(pts, 2, capped);
  CHECK(cut.edges.size() < full.edges.size());
  CHECK(cut.pruned_pairs > 0);
  std::map<std::pair<int, int>, double> want;
  for (const auto& e : full.edges) {
    if (e.filtration <= capped.max_filtration) want[{e.u, e.v}] = e.filtration;
  }
  CHECK(cut.edges.size() == want.size());
  for (const auto& e : cut.edges) {
    const auto it = want.find({e.u, e.v});
    CHECK(it != want.end());
    if (it != want.end()) CHECK_CLOSE(e.filtration, it->second, 0.0);
  }
}

TEST(pruning_bound_never_discards_a_surviving_edge) {
  // The prune uses a rigorous lower bound on the birth, so sweeping the cap
  // must never drop an edge whose true birth is under it.
  Rng rng;
  const auto pts = random_cloud(rng, 22, 3, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 8;
  o.axes_ratio = 4.0;
  const auto full = ellipsoid_rips_edges(pts, 3, o);
  for (const double cap : {0.4, 0.8, 1.6, 3.2}) {
    EllipsoidOptions capped = o;
    capped.max_filtration = cap;
    const auto cut = ellipsoid_rips_edges(pts, 3, capped);
    std::size_t expected = 0;
    for (const auto& e : full.edges) {
      if (e.filtration <= cap) ++expected;
    }
    CHECK(cut.edges.size() == expected);
    CHECK(cut.pruned_pairs + cut.edges.size() <= full.edges.size());
  }
}

TEST(solver_converges_on_every_fixture_pair) {
  for (const auto& c : ellipsoid_fixture_cases()) {
    const auto res = ellipsoid_rips_edges(c.points, c.dim, options_for(c));
    if (res.unconverged_pairs) {
      std::printf("  case %s: %zu unconverged pairs\n", c.name.c_str(),
                  res.unconverged_pairs);
    }
    CHECK(res.unconverged_pairs == 0);
  }
}

TEST(extreme_anisotropy_stays_bounded) {
  // q = 200 pushes the shape matrices to a condition number of 4e4, which is
  // where a naive solver loses the bracket.
  Rng rng;
  const auto pts = random_cloud(rng, 16, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 200.0;
  const auto res = ellipsoid_rips_edges(pts, 2, o);
  CHECK(res.unconverged_pairs == 0);
  for (const auto& e : res.edges) {
    const double dist =
        euclidean_distance(pts.data() + e.u * 2, pts.data() + e.v * 2, 2);
    CHECK(std::isfinite(e.filtration));
    CHECK(e.filtration >= dist * (1.0 - 1e-9));
    CHECK(e.filtration <= 200.0 * dist * (1.0 + 1e-9));
  }
}
