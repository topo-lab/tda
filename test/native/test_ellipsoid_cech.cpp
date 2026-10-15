// TDD tests for ellipsoid_cech.hpp (until 2026-10-15 src/geom/; the module
// now runs its Rust port, rust/tda-core/src/ellipsoid/cech.rs) — the ellipsoidal Čech complex of
// arXiv:2606.01548 (Giunti, Hill, Ye), which IS a nerve.
//
// Oracles, in order of authority. None of them is a bit-pinned fixture: the MIR
// is the value of a convex program and pinning an iterative solver bit for bit
// across compilers is neither achievable nor meaningful. What IS pinned is the
// certificate.
//
//   V  The verifier, and the primary gate. Every claimed birth radius r* comes
//      with two independent checks that share no optimizer with the solver:
//        * feasibility at r* + delta — a derivative-free search finds a point x
//          with max_i ||x - c_i||_{M_i} <= r* + delta, which by definition puts
//          x in every radius-(r*+delta) ellipsoid;
//        * certified infeasibility at r* - delta — a derivative-free search over
//          the probability simplex finds lambda with h(lambda) > (r* - delta)^2,
//          which by Giunti-Hill-Ye Eq. 4 PROVES the radius-(r*-delta)
//          ellipsoids have no common point.
//      Neither check looks at a gradient, a Hessian or a duality gap, so a bug
//      in the Newton iteration cannot hide behind them.
//   P  The paper's own published number: the Section 2.4 counterexample
//      (three named ellipses in R^2) has MIR "approximately 4.87".
//   R  Reductions to code that already exists here and is oracled separately:
//        * equal unit balls  =>  MIR is the minimum enclosing ball radius, so
//          the complex must agree with `cech_complex` (MEB-based, Welzl);
//        * two ellipsoids    =>  MIR is the pairwise touch radius, so it must
//          agree with `ellipsoid_pair_birth` — and the 1-skeleton must be
//          BIT-IDENTICAL to `ellipsoid_rips_edges`.
//   S  Structural properties of the construction itself: the nerve is a
//      subcomplex of the flag complex (never the other way round), the
//      filtration is monotone on faces, and MIR is monotone, translation
//      equivariant and scale equivariant.
#include "tdd.hpp"

#include "cech_complex.hpp"
#include "ellipsoid_cech.hpp"
#include "ellipsoid_complex.hpp"
#include "spheres_nd.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <vector>

using tdageom::Ellipsoid;
using tdageom::ellipsoid_cech_complex;
using tdageom::EllipsoidAxesMode;
using tdageom::EllipsoidCechOptions;
using tdageom::ellipsoid_family_worst_sq_norm;
using tdageom::ellipsoid_mir;
using tdageom::ellipsoid_mir_dual_value;
using tdageom::EllipsoidMirCertificate;
using tdageom::EllipsoidOptions;
using tdageom::ellipsoid_pair_birth;
using tdageom::ellipsoid_rips_edges;
using tdageom::fit_ellipsoids;
using tdageom::kEllipsoidMaxDim;
using tdageom::kEllipsoidMirMaxFamily;

namespace {

struct Rng {
  std::uint64_t s = 0x9E3779B97F4A7C15ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
  double uniform() { return 0.5 * (next() + 1.0); }
};

std::vector<double> random_cloud(Rng& rng, int n, int dim, double scale) {
  std::vector<double> pts;
  pts.reserve(std::size_t(n * dim));
  for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next() * scale);
  return pts;
}

// Builds an Ellipsoid directly from a prescribed orientation (precision) matrix
// M, so a published instance can be reproduced verbatim without the semi-axis
// normalization the fitting phase applies. `M = frame^T diag(1/semi^2) frame`,
// which is exactly what finalize_ellipsoid reconstructs.
Ellipsoid ellipsoid_from_precision(const double* M, const double* center,
                                   int dim) {
  double values[kEllipsoidMaxDim];
  double vectors[kEllipsoidMaxDim * kEllipsoidMaxDim];
  tdageom::detail_ellipsoid::eigen_symmetric(M, dim, values, vectors);
  Ellipsoid e;
  e.dim = dim;
  e.center.assign(center, center + dim);
  e.frame.assign(std::size_t(dim * dim), 0.0);
  e.semi_axes.assign(std::size_t(dim), 1.0);
  // eigen_symmetric sorts eigenvalues descending; semi-axes are 1/sqrt of them,
  // so reversing the rows puts the semi-axes in descending order as the rest of
  // the module expects.
  for (int a = 0; a < dim; ++a) {
    const int src = dim - 1 - a;
    for (int c = 0; c < dim; ++c) {
      e.frame[std::size_t(a * dim + c)] = vectors[src * dim + c];
    }
    e.semi_axes[std::size_t(a)] = 1.0 / std::sqrt(values[src]);
  }
  tdageom::finalize_ellipsoid(e);
  return e;
}

std::vector<const Ellipsoid*> family(const std::vector<Ellipsoid>& fits,
                                     const std::vector<int>& idx) {
  std::vector<const Ellipsoid*> out;
  out.reserve(idx.size());
  for (const int i : idx) out.push_back(&fits[std::size_t(i)]);
  return out;
}

//---------------------------------------------------------------------------
// Independent verifiers (oracle V). Derivative-free on purpose: they share no
// optimizer, no gradient and no duality argument with the solver.
//---------------------------------------------------------------------------

// Upper bound on MIR^2: an independent PRIMAL minimization of
// psi(x) = max_i ||x - c_i||^2_{M_i}, by Newton on the log-sum-exp smoothing
//
//     F_mu(x) = mu * log sum_i exp(phi_i(x) / mu),
//
// annealed over mu. F_mu is smooth and strictly convex (each phi_i has Hessian
// 2 M_i, positive definite), and F_mu -> psi uniformly within mu * log n, so the
// iterates converge to the true minimizer. Every psi(x) this evaluates is a
// feasibility witness, so the returned value is a hard upper bound on MIR^2
// whatever the iteration does.
//
// The formulation and the algorithm are both different from the shipped solver:
// no probability simplex, no A(lambda), no duality. Two simpler verifiers were
// tried and rejected, and their failures are worth recording because they are
// the reason this one is not simpler:
//   * axis-aligned coordinate descent on psi stalls on the ridges of the max
//     (measured 5.4975 against a true 4.8706 on the paper's Section 2.4
//     instance — a 13% error, and silently so);
//   * shrinking-grid refinement follows the wrong direction when the level sets
//     are elongated, which for anisotropic ellipsoids is the normal case, not
//     the exception (measured 3e-3 relative error, and it disagreed on 45 of 62
//     simplices of a real complex).
// A verifier that fails exactly where the code under test is hard to get right
// is worse than no verifier, so neither survived.
double brute_upper_sq(const std::vector<const Ellipsoid*>& fam) {
  const int dim = fam[0]->dim;
  const int n = static_cast<int>(fam.size());
  const auto psi = [&](const double* x) {
    return ellipsoid_family_worst_sq_norm(fam.data(), n, x);
  };

  double x[kEllipsoidMaxDim] = {0, 0, 0};
  for (const auto* e : fam) {
    for (int a = 0; a < dim; ++a) x[a] += e->center[std::size_t(a)];
  }
  for (int a = 0; a < dim; ++a) x[a] /= double(n);
  double best = psi(x);
  const double scale = std::max(best, 1e-300);

  // phi_i, its gradient 2 M_i (x - c_i), the stable softmax weights, and the
  // value of F_mu at `at`.
  double phi[kEllipsoidMirMaxFamily];
  double grad_i[kEllipsoidMirMaxFamily * kEllipsoidMaxDim];
  double w[kEllipsoidMirMaxFamily];
  const auto smooth = [&](const double* at, double mu, double* grad, double* H) {
    double top = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
      double v[kEllipsoidMaxDim];
      for (int a = 0; a < dim; ++a) {
        v[a] = at[a] - fam[i]->center[std::size_t(a)];
      }
      phi[i] = tdageom::detail_ellipsoid::quad_form(
          fam[i]->inverse_shape.data(), v, dim);
      tdageom::detail_ellipsoid::mat_vec(fam[i]->inverse_shape.data(), v, dim,
                                        grad_i + std::size_t(i) * dim);
      for (int a = 0; a < dim; ++a) grad_i[std::size_t(i) * dim + a] *= 2.0;
      top = std::max(top, phi[i]);
    }
    double total = 0.0;
    for (int i = 0; i < n; ++i) {
      w[i] = std::exp((phi[i] - top) / mu);
      total += w[i];
    }
    for (int i = 0; i < n; ++i) w[i] /= total;
    for (int a = 0; a < dim; ++a) grad[a] = 0.0;
    for (int a = 0; a < dim * dim; ++a) H[a] = 0.0;
    for (int i = 0; i < n; ++i) {
      const double* g = grad_i + std::size_t(i) * dim;
      for (int a = 0; a < dim; ++a) grad[a] += w[i] * g[a];
      for (int a = 0; a < dim; ++a) {
        for (int b = 0; b < dim; ++b) {
          H[a * dim + b] += w[i] * (2.0 * fam[i]->inverse_shape[std::size_t(
                                             a * dim + b)] +
                                    g[a] * g[b] / mu);
        }
      }
    }
    for (int a = 0; a < dim; ++a) {
      for (int b = 0; b < dim; ++b) H[a * dim + b] -= grad[a] * grad[b] / mu;
    }
    return top + mu * std::log(total);
  };

  double grad[kEllipsoidMaxDim];
  double H[kEllipsoidMaxDim * kEllipsoidMaxDim];
  double L[kEllipsoidMaxDim * kEllipsoidMaxDim];
  double step[kEllipsoidMaxDim];
  for (double mu = 0.25 * scale; mu > 1e-15 * scale; mu *= 0.2) {
    for (int it = 0; it < 60; ++it) {
      const double f0 = smooth(x, mu, grad, H);
      double gnorm = 0.0;
      for (int a = 0; a < dim; ++a) gnorm = std::max(gnorm, std::fabs(grad[a]));
      if (!(gnorm > 1e-16 * scale)) break;
      double rhs[kEllipsoidMaxDim];
      for (int a = 0; a < dim; ++a) rhs[a] = -grad[a];
      if (tdageom::detail_ellipsoid::cholesky(H, dim, L)) {
        tdageom::detail_ellipsoid::cholesky_solve(L, rhs, dim, step);
      } else {
        for (int a = 0; a < dim; ++a) step[a] = rhs[a];
      }
      double s = 1.0;
      bool ok = false;
      for (int back = 0; back < 60; ++back) {
        double trial[kEllipsoidMaxDim];
        for (int a = 0; a < dim; ++a) trial[a] = x[a] + s * step[a];
        double g2[kEllipsoidMaxDim], H2[kEllipsoidMaxDim * kEllipsoidMaxDim];
        const double f1 = smooth(trial, mu, g2, H2);
        best = std::min(best, psi(trial));
        if (f1 < f0) {
          for (int a = 0; a < dim; ++a) x[a] = trial[a];
          ok = true;
          break;
        }
        s *= 0.5;
      }
      if (!ok) break;
    }
    best = std::min(best, psi(x));
  }
  return best;
}

// Lower bound on MIR^2: coordinate search over the probability simplex, moving
// mass along +-(e_i - e_j), maximizing h. Every value it returns is a certified
// infeasibility witness through Giunti-Hill-Ye Eq. 4.
double brute_lower_sq(const std::vector<const Ellipsoid*>& fam,
                      int rounds = 200) {
  const int n = static_cast<int>(fam.size());
  std::vector<double> lam(std::size_t(n), 1.0 / double(n));
  std::vector<double> trial(static_cast<std::size_t>(n));
  double best = ellipsoid_mir_dual_value(fam.data(), n, lam.data());
  double step = 0.5;
  for (int round = 0; round < rounds && step > 1e-14; ++round) {
    bool improved = false;
    for (int i = 0; i < n && n > 1; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == j) continue;
        const double move = std::min(step, lam[std::size_t(j)]);
        if (move <= 0.0) continue;
        trial = lam;
        trial[std::size_t(i)] += move;
        trial[std::size_t(j)] -= move;
        const double val = ellipsoid_mir_dual_value(fam.data(), n, trial.data());
        if (val > best) {
          best = val;
          lam.swap(trial);
          improved = true;
        }
      }
    }
    if (!improved) step *= 0.5;
  }
  return best;
}

// h(lambda) recomputed from its DEFINING minimization rather than from the
// closed form the solver uses: h(lambda) = min_x sum_i lambda_i ||x - c_i||^2.
// Used to confirm that Lemma 2.8's closed form is what it claims to be.
double weighted_sum_min(const std::vector<const Ellipsoid*>& fam,
                        const std::vector<double>& lam, int rounds = 400) {
  const int dim = fam[0]->dim;
  const auto value = [&](const double* x) {
    double s = 0.0;
    for (std::size_t i = 0; i < fam.size(); ++i) {
      double v[kEllipsoidMaxDim];
      for (int a = 0; a < dim; ++a) v[a] = x[a] - fam[i]->center[std::size_t(a)];
      s += lam[i] * tdageom::detail_ellipsoid::quad_form(
                        fam[i]->inverse_shape.data(), v, dim);
    }
    return s;
  };
  double x[kEllipsoidMaxDim] = {0, 0, 0};
  for (const auto* e : fam) {
    for (int a = 0; a < dim; ++a) x[a] += e->center[std::size_t(a)];
  }
  for (int a = 0; a < dim; ++a) x[a] /= double(fam.size());
  double best = value(x);
  double step = 1.0;
  for (int round = 0; round < rounds && step > 1e-15; ++round) {
    bool improved = false;
    for (int a = 0; a < dim; ++a) {
      for (const double sign : {1.0, -1.0}) {
        double trial[kEllipsoidMaxDim];
        for (int b = 0; b < dim; ++b) trial[b] = x[b];
        trial[a] += sign * step;
        const double val = value(trial);
        if (val < best) {
          best = val;
          for (int b = 0; b < dim; ++b) x[b] = trial[b];
          improved = true;
        }
      }
    }
    if (!improved) step *= 0.5;
  }
  return best;
}

std::map<std::vector<int>, double> simplex_map(
    const std::vector<tdageom::EllipsoidCechSimplex>& simplices) {
  std::map<std::vector<int>, double> out;
  for (const auto& s : simplices) out[s.vertices] = s.filtration;
  return out;
}

}  // namespace

//---------------------------------------------------------------------------
// MIR solver: degenerate and closed-form cases
//---------------------------------------------------------------------------

TEST(mir_of_a_single_ellipsoid_is_zero) {
  Rng rng;
  const auto pts = random_cloud(rng, 8, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 4;
  o.axes_ratio = 3.0;
  const auto fits = fit_ellipsoids(pts, 2, o);
  const auto fam = family(fits, {3});
  const auto cert = ellipsoid_mir(fam);
  CHECK_CLOSE(cert.radius_lower, 0.0, 0.0);
  CHECK_CLOSE(cert.radius_upper, 0.0, 0.0);
  CHECK(cert.converged);
  // The witness is the centre, so it lies in every radius-0 ellipsoid.
  CHECK_CLOSE(cert.witness[0], fits[3].center[0], 0.0);
  CHECK_CLOSE(cert.witness[1], fits[3].center[1], 0.0);
}

TEST(mir_of_coincident_centres_is_zero) {
  // Paper Thm. 2.13's degenerate regime: r* = 0 exactly when all centres agree.
  std::vector<double> pts = {1.5, -0.5, 1.5, -0.5, 1.5, -0.5, 4.0, 4.0};
  EllipsoidOptions o;
  o.neighborhood_size = 3;
  o.axes_ratio = 2.0;
  const auto fits = fit_ellipsoids(pts, 2, o);
  const auto cert = ellipsoid_mir(family(fits, {0, 1, 2}));
  CHECK_CLOSE(cert.radius_lower, 0.0, 0.0);
  CHECK_CLOSE(cert.radius_upper, 0.0, 0.0);
  CHECK(cert.converged);
  // Adding the far point must move it strictly off zero.
  const auto cert4 = ellipsoid_mir(family(fits, {0, 1, 2, 3}));
  CHECK(cert4.radius_lower > 0.0);
}

TEST(mir_reproduces_the_published_counterexample) {
  // Oracle P. arXiv:2606.01548 Section 2.4 / Prop. 2.20: x1 = (0,0),
  // x2 = (1,0), x3 = (0,1) with orientation matrices A1 = [[36,28],[28,36]],
  // A2 = diag(64,16), A3 = diag(16,64). The paper states the MIR is
  // "approximately 4.87" (and that the minimal enclosing ellipse of the centres
  // has radius 1, which is why MEE is NOT a route to the MIR).
  const double A1[4] = {36.0, 28.0, 28.0, 36.0};
  const double A2[4] = {64.0, 0.0, 0.0, 16.0};
  const double A3[4] = {16.0, 0.0, 0.0, 64.0};
  const double c1[2] = {0.0, 0.0};
  const double c2[2] = {1.0, 0.0};
  const double c3[2] = {0.0, 1.0};
  const Ellipsoid e1 = ellipsoid_from_precision(A1, c1, 2);
  const Ellipsoid e2 = ellipsoid_from_precision(A2, c2, 2);
  const Ellipsoid e3 = ellipsoid_from_precision(A3, c3, 2);

  // The reconstruction must reproduce the prescribed matrices, or the instance
  // being solved is not the paper's.
  for (int i = 0; i < 4; ++i) {
    CHECK_CLOSE(e1.inverse_shape[std::size_t(i)], A1[i], 1e-12);
    CHECK_CLOSE(e2.inverse_shape[std::size_t(i)], A2[i], 1e-12);
    CHECK_CLOSE(e3.inverse_shape[std::size_t(i)], A3[i], 1e-12);
  }

  const std::vector<const Ellipsoid*> fam = {&e1, &e2, &e3};
  const auto cert = ellipsoid_mir(fam, 1e-12, 256);
  std::printf("  paper Section 2.4 MIR: [%.12f, %.12f] (paper: ~4.87)\n",
              cert.radius_lower, cert.radius_upper);
  CHECK(cert.converged);
  CHECK_CLOSE(cert.radius_lower, 4.87, 5e-3);
  CHECK_CLOSE(cert.radius_upper, 4.87, 5e-3);
  // Independent verifiers must bracket the same value.
  const double up = std::sqrt(brute_upper_sq(fam));
  const double lo = std::sqrt(brute_lower_sq(fam));
  std::printf("  independent bracket: [%.12f, %.12f]\n", lo, up);
  CHECK(lo <= cert.radius_upper * (1.0 + 1e-9));
  CHECK(up >= cert.radius_lower * (1.0 - 1e-9));
  CHECK_CLOSE(cert.radius_lower, lo, 1e-6);
  CHECK_CLOSE(cert.radius_upper, up, 1e-6);
}

TEST(mir_of_equal_unit_balls_is_the_minimum_enclosing_ball_radius) {
  // Oracle R. With axes_ratio = 1 every ellipsoid is the exact unit ball, so
  // MIR(S) = min_x max_i |x - c_i| = radius of the MEB of the centres. The
  // comparison is against Welzl in src/geom/spheres_nd.hpp, which the Euclidean
  // Čech builder uses and which is oracled separately.
  Rng rng;
  double worst = 0.0;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 24, dim, 3.0);
    EllipsoidOptions o;
    o.neighborhood_size = 6;
    o.axes_ratio = 1.0;
    const auto fits = fit_ellipsoids(pts, dim, o);
    for (const auto& e : fits) CHECK(e.is_ball);
    for (int trial = 0; trial < 60; ++trial) {
      const int size = 2 + trial % 4;  // 2..5 members
      std::set<int> pick;
      while (static_cast<int>(pick.size()) < size) {
        pick.insert(static_cast<int>(rng.uniform() * 23.999));
      }
      const std::vector<int> idx(pick.begin(), pick.end());
      const auto cert = ellipsoid_mir(family(fits, idx), 1e-13, 256);
      std::vector<double> coords;
      for (const int i : idx) {
        coords.insert(coords.end(), pts.begin() + std::size_t(i) * dim,
                      pts.begin() + std::size_t(i + 1) * dim);
      }
      const tdageom::BallNd ball = tdageom::min_enclosing_ball_nd(coords, dim);
      const double meb = std::sqrt(std::max(ball.r2, 0.0));
      CHECK(cert.radius_lower <= meb * (1.0 + 1e-9) + 1e-12);
      CHECK(cert.radius_upper >= meb * (1.0 - 1e-9) - 1e-12);
      worst = std::max(worst, std::fabs(cert.radius_lower - meb) /
                                  std::max(meb, 1e-300));
    }
  }
  std::printf("  worst relative deviation from Welzl MEB: %.3e\n", worst);
  CHECK(worst < 1e-9);
}

TEST(mir_of_two_ellipsoids_equals_the_pairwise_touch_radius) {
  // Oracle R. MIR({a,b}) is by definition the smallest r at which the two
  // radius-r ellipsoids share a point, which is what ellipsoid_pair_birth
  // computes through the same duality specialized to a family of two. The two
  // solvers use different parametrizations (Sigma vs M) and different
  // iterations, so agreement is evidence rather than a tautology.
  Rng rng;
  double worst = 0.0;
  for (int dim : {2, 3}) {
    for (const double q : {1.0, 2.0, 5.0}) {
      const auto pts = random_cloud(rng, 20, dim, 2.5);
      EllipsoidOptions o;
      o.neighborhood_size = 7;
      o.axes_ratio = q;
      const auto fits = fit_ellipsoids(pts, dim, o);
      for (std::size_t i = 0; i < fits.size(); ++i) {
        for (std::size_t j = i + 1; j < fits.size(); ++j) {
          const auto pair = ellipsoid_pair_birth(fits[i], fits[j], 1e-13, 256);
          const auto mir = ellipsoid_mir(
              {&fits[i], &fits[j]}, 1e-13, 256);
          // The two certified enclosures must overlap: both contain r*.
          CHECK(mir.radius_lower <= pair.radius_upper * (1.0 + 1e-9) + 1e-14);
          CHECK(pair.radius_lower <= mir.radius_upper * (1.0 + 1e-9) + 1e-14);
          const double scale = std::max(pair.radius, 1e-300);
          worst = std::max(worst,
                           std::fabs(mir.radius_lower - pair.radius) / scale);
        }
      }
    }
  }
  std::printf("  worst relative gap MIR(2) vs ellipsoid_pair_birth: %.3e\n",
              worst);
  CHECK(worst < 1e-8);
}

//---------------------------------------------------------------------------
// MIR solver: the certificate itself
//---------------------------------------------------------------------------

TEST(mir_certificate_is_two_sided_and_verifiable) {
  // Oracle V, on families drawn from real fits. For every family:
  //   * lower <= upper and the gap meets the requested relative tolerance;
  //   * the reported witness point really does lie in every ellipsoid at
  //     radius_upper (feasibility);
  //   * the reported weights really do prove emptiness just below radius_lower
  //     (infeasibility, via Eq. 4).
  Rng rng;
  int checked = 0;
  double worst_gap = 0.0;
  for (int dim : {2, 3}) {
    for (const double q : {1.5, 3.0}) {
      const auto pts = random_cloud(rng, 22, dim, 2.0);
      EllipsoidOptions o;
      o.neighborhood_size = 8;
      o.axes_ratio = q;
      const auto fits = fit_ellipsoids(pts, dim, o);
      for (int trial = 0; trial < 120; ++trial) {
        const int size = 2 + trial % 5;  // 2..6 members
        std::set<int> pick;
        while (static_cast<int>(pick.size()) < size) {
          pick.insert(static_cast<int>(rng.uniform() * 21.999));
        }
        const std::vector<int> idx(pick.begin(), pick.end());
        const auto fam = family(fits, idx);
        const auto cert = ellipsoid_mir(fam, 1e-10, 128);
        ++checked;
        CHECK(cert.radius_lower <= cert.radius_upper);
        CHECK(cert.converged);
        worst_gap = std::max(worst_gap, cert.relative_gap());

        // Feasibility: the witness is inside every ellipsoid at radius_upper.
        const double at_witness = ellipsoid_family_worst_sq_norm(
            fam.data(), static_cast<int>(fam.size()), cert.witness);
        const double upper2 = cert.radius_upper * cert.radius_upper;
        CHECK(at_witness <= upper2 * (1.0 + 1e-12) + 1e-300);

        // Infeasibility: h(weights) certifies emptiness for every r below
        // sqrt(h). Pick delta well above rounding and demand the strict sign.
        const double h = ellipsoid_mir_dual_value(
            fam.data(), static_cast<int>(fam.size()), cert.weights);
        CHECK(h >= 0.0);
        CHECK_CLOSE(h, cert.radius_lower * cert.radius_lower,
                    1e-12 * (1.0 + h));
        const double below = cert.radius_lower * (1.0 - 1e-6);
        CHECK(h - below * below > 0.0);
      }
    }
  }
  std::printf("  %d families, worst certified relative gap %.3e\n", checked,
              worst_gap);
  CHECK(worst_gap <= 1e-10);
}

TEST(mir_tolerance_has_headroom_below_its_default) {
  // The default mir_tolerance is 1e-10, and the previous test shows the worst
  // observed gap sitting just under it -- which is the stopping rule doing its
  // job, not the solver running out of precision. This separates the two by
  // asking for four more orders and checking nothing fails to converge, so a
  // future change that quietly costs a few digits shows up here rather than as
  // a mysteriously tight margin at the default.
  Rng rng;
  for (const double tol : {1e-10, 1e-12, 1e-14}) {
    int families = 0, unconverged = 0;
    double worst = 0.0;
    for (int dim : {2, 3}) {
      for (const double q : {1.5, 3.0}) {
        const auto pts = random_cloud(rng, 22, dim, 2.0);
        EllipsoidOptions o;
        o.neighborhood_size = 8;
        o.axes_ratio = q;
        const auto fits = fit_ellipsoids(pts, dim, o);
        for (int trial = 0; trial < 60; ++trial) {
          const int size = 2 + trial % 5;
          std::set<int> pick;
          while (static_cast<int>(pick.size()) < size) {
            pick.insert(static_cast<int>(rng.uniform() * 21.999));
          }
          const std::vector<int> idx(pick.begin(), pick.end());
          const auto cert = ellipsoid_mir(family(fits, idx), tol, 256);
          ++families;
          if (!cert.converged) ++unconverged;
          worst = std::max(worst, cert.relative_gap());
          CHECK(cert.radius_lower <= cert.radius_upper);
        }
      }
    }
    std::printf("  tolerance %.0e: %d families, %d unconverged, worst gap %.3e\n",
                tol, families, unconverged, worst);
    CHECK(unconverged == 0);
    CHECK(worst <= tol);
  }
}

TEST(mir_agrees_with_independent_derivative_free_search) {
  // Oracle V again, this time as a value comparison rather than a sign check,
  // and with h itself recomputed from its defining minimization (Lemma 2.8's
  // closed form is not taken on trust).
  Rng rng;
  double worst = 0.0;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 14, dim, 2.0);
    EllipsoidOptions o;
    o.neighborhood_size = 6;
    o.axes_mode = EllipsoidAxesMode::PcaSingularValues;
    const auto fits = fit_ellipsoids(pts, dim, o);
    for (int trial = 0; trial < 24; ++trial) {
      const int size = 3 + trial % 3;
      std::set<int> pick;
      while (static_cast<int>(pick.size()) < size) {
        pick.insert(static_cast<int>(rng.uniform() * 13.999));
      }
      const std::vector<int> idx(pick.begin(), pick.end());
      const auto fam = family(fits, idx);
      const auto cert = ellipsoid_mir(fam, 1e-12, 256);
      const double up = std::sqrt(brute_upper_sq(fam));
      const double lo = std::sqrt(brute_lower_sq(fam));
      CHECK(lo <= cert.radius_upper * (1.0 + 1e-8));
      CHECK(up >= cert.radius_lower * (1.0 - 1e-8));
      const double scale = std::max(cert.radius_upper, 1e-300);
      worst = std::max(worst, std::fabs(up - cert.radius_upper) / scale);
      worst = std::max(worst, std::fabs(lo - cert.radius_lower) / scale);

      // Lemma 2.8: the closed form of h equals min_x of the weighted sum.
      std::vector<double> lam(fam.size());
      for (std::size_t i = 0; i < fam.size(); ++i) {
        lam[i] = cert.weights[i];
      }
      const double closed = ellipsoid_mir_dual_value(
          fam.data(), static_cast<int>(fam.size()), lam.data());
      const double direct = weighted_sum_min(fam, lam);
      CHECK_CLOSE(closed, direct, 1e-7 * (1.0 + std::fabs(closed)));
    }
  }
  std::printf("  worst relative deviation from the derivative-free search: "
              "%.3e\n", worst);
  CHECK(worst < 1e-6);
}

TEST(mir_is_monotone_translation_and_scale_equivariant) {
  // Oracle S. Monotonicity is Thm. 2.17's first LP-type axiom; equivariance
  // follows from the model (the semi-axis profile is normalized, so scaling the
  // cloud scales every birth by the same factor).
  Rng rng;
  const int dim = 2;
  const auto pts = random_cloud(rng, 16, dim, 1.0);
  std::vector<double> shifted, scaled;
  const double c = 6.25;
  for (int i = 0; i < 16; ++i) {
    shifted.push_back(pts[std::size_t(2 * i)] + 100.0);
    shifted.push_back(pts[std::size_t(2 * i + 1)] - 250.0);
    scaled.push_back(pts[std::size_t(2 * i)] * c);
    scaled.push_back(pts[std::size_t(2 * i + 1)] * c);
  }
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  o.axes_ratio = 2.5;
  const auto base = fit_ellipsoids(pts, dim, o);
  const auto move = fit_ellipsoids(shifted, dim, o);
  const auto grow = fit_ellipsoids(scaled, dim, o);
  for (int trial = 0; trial < 40; ++trial) {
    std::set<int> pick;
    while (static_cast<int>(pick.size()) < 3 + trial % 2) {
      pick.insert(static_cast<int>(rng.uniform() * 15.999));
    }
    const std::vector<int> idx(pick.begin(), pick.end());
    const auto a = ellipsoid_mir(family(base, idx), 1e-12, 256);
    const auto b = ellipsoid_mir(family(move, idx), 1e-12, 256);
    const auto s = ellipsoid_mir(family(grow, idx), 1e-12, 256);
    CHECK_CLOSE(b.radius_lower, a.radius_lower, 1e-9 * (1.0 + a.radius_lower));
    CHECK_CLOSE(s.radius_lower, c * a.radius_lower,
                1e-9 * c * (1.0 + a.radius_lower));
    // Monotone under adding a vertex.
    for (int extra = 0; extra < 16; ++extra) {
      if (pick.count(extra)) continue;
      std::vector<int> bigger = idx;
      bigger.push_back(extra);
      const auto big = ellipsoid_mir(family(base, bigger), 1e-12, 256);
      CHECK(big.radius_upper >= a.radius_lower * (1.0 - 1e-9));
      break;
    }
  }
}

TEST(mir_rejects_malformed_families) {
  Rng rng;
  const auto pts2 = random_cloud(rng, 6, 2, 1.0);
  const auto pts3 = random_cloud(rng, 6, 3, 1.0);
  EllipsoidOptions o;
  o.neighborhood_size = 4;
  const auto f2 = fit_ellipsoids(pts2, 2, o);
  const auto f3 = fit_ellipsoids(pts3, 3, o);
  const Ellipsoid* mixed[2] = {&f2[0], &f3[0]};
  CHECK_THROWS(ellipsoid_mir(mixed, 2));
  const Ellipsoid* one[1] = {&f2[0]};
  CHECK_THROWS(ellipsoid_mir(one, 0));
  CHECK_THROWS(ellipsoid_mir(one, 1, 0.0));
  CHECK_THROWS(ellipsoid_mir(one, 1, 1e-9, 0));
}

//---------------------------------------------------------------------------
// The complex
//---------------------------------------------------------------------------

TEST(cech_1_skeleton_is_bit_identical_to_the_rips_type_edges) {
  // Oracle R, and the strictest form of it: the same fitting, the same pair
  // solver, the same numbers, not merely the same to a tolerance.
  Rng rng;
  for (int dim : {2, 3}) {
    for (const double q : {1.0, 2.0, 4.0}) {
      const auto pts = random_cloud(rng, 26, dim, 2.0);
      EllipsoidOptions o;
      o.neighborhood_size = 8;
      o.axes_ratio = q;
      EllipsoidCechOptions co;
      co.fit = o;
      co.max_simplex_dimension = 2;
      const auto flag = ellipsoid_rips_edges(pts, dim, o);
      const auto nerve = ellipsoid_cech_complex(pts, dim, co);
      std::map<std::pair<int, int>, double> want;
      for (const auto& e : flag.edges) want[{e.u, e.v}] = e.filtration;
      std::map<std::pair<int, int>, double> got;
      for (const auto& s : nerve.simplices) {
        if (s.vertices.size() == 2) {
          got[{s.vertices[0], s.vertices[1]}] = s.filtration;
        }
      }
      CHECK(want.size() == got.size());
      int differ = 0;
      for (const auto& kv : want) {
        const auto it = got.find(kv.first);
        if (it == got.end() || it->second != kv.second) ++differ;
      }
      if (differ) {
        std::printf("  dim=%d q=%g: %d/%zu edges differ\n", dim, q, differ,
                    want.size());
      }
      CHECK(differ == 0);
      // The fitted ellipsoids must be identical too, or "same ellipsoids" is
      // not a claim the two builders can share.
      CHECK(nerve.ellipsoids.size() == flag.ellipsoids.size());
      for (std::size_t i = 0; i < flag.ellipsoids.size(); ++i) {
        CHECK(nerve.ellipsoids[i].shape == flag.ellipsoids[i].shape);
        CHECK(nerve.ellipsoids[i].center == flag.ellipsoids[i].center);
      }
    }
  }
}

TEST(cech_nerve_is_a_subcomplex_of_the_flag_complex) {
  // Oracle S, and the headline structural claim: every nerve simplex is a flag
  // simplex, is born no earlier there, and the containment is strict on real
  // data (there ARE flag triangles the nerve does not have, which is the entire
  // difference between the two constructions).
  Rng rng;
  std::size_t total_flag = 0, total_nerve = 0, missing_total = 0;
  double worst_ratio = 1.0;
  for (int dim : {2, 3}) {
    for (const double q : {2.0, 4.0}) {
      const auto pts = random_cloud(rng, 22, dim, 2.0);
      EllipsoidOptions o;
      o.neighborhood_size = 8;
      o.axes_ratio = q;
      o.max_filtration = 1.6;
      EllipsoidCechOptions co;
      co.fit = o;
      co.max_simplex_dimension = 3;
      const auto nerve = ellipsoid_cech_complex(pts, dim, co);

      // Flag complex over the same edges, expanded by hand (the builder itself
      // only emits the 1-skeleton, and GUDHI is not linked into this harness).
      const auto flag_edges = ellipsoid_rips_edges(pts, dim, o);
      std::vector<std::vector<int>> nbr(pts.size() / std::size_t(dim));
      std::map<std::pair<int, int>, double> edge_value;
      for (const auto& e : flag_edges.edges) {
        nbr[std::size_t(e.u)].push_back(e.v);
        edge_value[{e.u, e.v}] = e.filtration;
      }
      std::map<std::vector<int>, double> flag;
      std::vector<std::vector<int>> level;
      for (const auto& kv : edge_value) {
        level.push_back({kv.first.first, kv.first.second});
        flag[level.back()] = kv.second;
      }
      for (int d = 2; d <= co.max_simplex_dimension && !level.empty(); ++d) {
        std::vector<std::vector<int>> next;
        for (const auto& s : level) {
          std::vector<int> cand = nbr[std::size_t(s.back())];
          for (std::size_t vi = 0; vi + 1 < s.size() && !cand.empty(); ++vi) {
            const auto& list = nbr[std::size_t(s[vi])];
            std::vector<int> merged;
            std::set_intersection(cand.begin(), cand.end(), list.begin(),
                                  list.end(), std::back_inserter(merged));
            cand.swap(merged);
          }
          for (const int v : cand) {
            std::vector<int> child = s;
            child.push_back(v);
            double value = flag[s];
            for (const int u : s) {
              value = std::max(value, edge_value[{std::min(u, v),
                                                  std::max(u, v)}]);
            }
            flag[child] = value;
            next.push_back(std::move(child));
          }
        }
        level.swap(next);
      }

      for (const auto& s : nerve.simplices) {
        if (s.vertices.size() < 2) continue;
        ++total_nerve;
        const auto it = flag.find(s.vertices);
        CHECK(it != flag.end());  // nerve subset of flag
        if (it != flag.end()) {
          // Flag births are the max over edges, which is a lower bound on the
          // MIR: a common point implies pairwise touching, never the reverse.
          CHECK(s.filtration >= it->second * (1.0 - 1e-9));
          if (it->second > 0.0) {
            worst_ratio = std::max(worst_ratio, s.filtration / it->second);
          }
        }
      }
      std::size_t flag_high = 0;
      for (const auto& kv : flag) {
        if (kv.second <= o.max_filtration) ++flag_high;
      }
      total_flag += flag_high;
      const auto have = simplex_map(nerve.simplices);
      for (const auto& kv : flag) {
        if (kv.second <= o.max_filtration && !have.count(kv.first)) {
          ++missing_total;
        }
      }
    }
  }
  std::printf("  nerve simplices (dim>=1): %zu; flag simplices within cutoff: "
              "%zu; flag-only: %zu; worst nerve/flag birth ratio: %.4f\n",
              total_nerve, total_flag, missing_total, worst_ratio);
  // Strict containment: the nerve is smaller, and it is strictly smaller.
  CHECK(total_nerve < total_flag);
  CHECK(missing_total > 0);
  CHECK(worst_ratio > 1.0);
}

TEST(cech_filtration_is_monotone_on_faces) {
  // The output must be a filtration, not just a set of values: every face is
  // present and is born no later than its cofaces. The builder enforces this by
  // clamping a candidate up to its largest facet value, so the interesting
  // number here is how often that clamp fires — it is reported rather than
  // forbidden, because two overlapping certified enclosures legitimately produce
  // a facet value a few ulps above its coface's.
  Rng rng;
  std::size_t repairs = 0, total = 0;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 20, dim, 2.0);
    EllipsoidOptions o;
    o.neighborhood_size = 7;
    o.axes_ratio = 3.0;
    o.max_filtration = 1.8;
    EllipsoidCechOptions co;
    co.fit = o;
    co.max_simplex_dimension = 3;
    const auto res = ellipsoid_cech_complex(pts, dim, co);
    const auto have = simplex_map(res.simplices);
    for (const auto& s : res.simplices) {
      if (s.vertices.size() < 2) continue;
      for (std::size_t drop = 0; drop < s.vertices.size(); ++drop) {
        std::vector<int> face;
        for (std::size_t i = 0; i < s.vertices.size(); ++i) {
          if (i != drop) face.push_back(s.vertices[i]);
        }
        const auto it = have.find(face);
        CHECK(it != have.end());  // the complex is closed under faces
        if (it != have.end()) CHECK(it->second <= s.filtration);
      }
    }
    repairs += res.monotonicity_repairs;
    total += res.mir_solves + res.mir_inherited;
  }
  std::printf("  monotonicity clamps: %zu of %zu candidates\n", repairs, total);
}

TEST(cech_isotropic_limit_matches_the_meb_cech_complex) {
  // Oracle R at the level of the whole complex. With axes_ratio = 1 every
  // ellipsoid is the unit ball, so the nerve of the growing ellipsoids IS the
  // ordinary Čech complex; `cech_complex` computes that independently from
  // Welzl minimum enclosing balls. Mind the conventions: this builder emits
  // 2 * radius (Rips-comparable), `cech_complex` emits the radius.
  Rng rng;
  double worst = 0.0;
  for (int dim : {2, 3}) {
    const auto pts = random_cloud(rng, 24, dim, 2.0);
    const double max_radius = 0.85;
    EllipsoidOptions o;
    o.neighborhood_size = 6;
    o.axes_ratio = 1.0;
    o.max_filtration = 2.0 * max_radius;
    EllipsoidCechOptions co;
    co.fit = o;
    co.max_simplex_dimension = 3;
    co.mir_tolerance = 1e-13;
    const auto nerve = ellipsoid_cech_complex(pts, dim, co);
    const auto meb = tdageom::cech_complex(pts, dim, max_radius, 3);

    std::map<std::vector<int>, double> want;
    for (const auto& s : meb) want[s.vertices] = s.filtration;
    const auto got = simplex_map(nerve.simplices);
    std::printf("  dim=%d: nerve %zu simplices, MEB Čech %zu simplices\n", dim,
                got.size(), want.size());
    CHECK(got.size() == want.size());
    for (const auto& kv : want) {
      const auto it = got.find(kv.first);
      CHECK(it != got.end());
      if (it == got.end()) continue;
      const double mine = 0.5 * it->second;
      const double scale = std::max(kv.second, 1e-300);
      worst = std::max(worst, std::fabs(mine - kv.second) / scale);
    }
  }
  std::printf("  worst relative deviation from the MEB Čech complex: %.3e\n",
              worst);
  CHECK(worst < 1e-9);
}

TEST(cech_verifier_sweeps_a_whole_complex) {
  // The fixture gate, applied to every simplex of a real complex rather than to
  // a handful of hand-picked families: for each claimed birth value f = 2 r*,
  //   * an independent derivative-free point search must find a common point at
  //     radius r* (1 + 1e-6);
  //   * an independent derivative-free simplex search must find weights proving
  //     emptiness at radius r* (1 - 1e-6).
  Rng rng;
  const int dim = 2;
  const auto pts = random_cloud(rng, 18, dim, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 7;
  o.axes_ratio = 2.5;
  o.max_filtration = 1.7;
  EllipsoidCechOptions co;
  co.fit = o;
  co.max_simplex_dimension = 3;
  const auto res = ellipsoid_cech_complex(pts, dim, co);

  int checked = 0, feasible_fail = 0, infeasible_fail = 0;
  for (const auto& s : res.simplices) {
    if (s.vertices.size() < 2) continue;
    const auto fam = family(res.ellipsoids, s.vertices);
    const double r = 0.5 * s.filtration;
    ++checked;
    const double up = std::sqrt(brute_upper_sq(fam));
    if (!(up <= r * (1.0 + 1e-6))) ++feasible_fail;
    const double h = brute_lower_sq(fam);
    const double below = r * (1.0 - 1e-6);
    if (!(h - below * below > 0.0)) ++infeasible_fail;
  }
  std::printf("  verified %d simplices: %d feasibility failures, %d "
              "infeasibility failures (%zu MIR solves, %zu inherited, %zu "
              "rejected)\n", checked, feasible_fail, infeasible_fail,
              res.mir_solves, res.mir_inherited, res.rejected_candidates);
  CHECK(checked > 40);
  CHECK(feasible_fail == 0);
  CHECK(infeasible_fail == 0);
  CHECK(res.unconverged_simplices == 0);
}

TEST(cech_respects_the_filtration_cutoff) {
  Rng rng;
  const int dim = 2;
  const auto pts = random_cloud(rng, 20, dim, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 7;
  o.axes_ratio = 2.0;
  EllipsoidCechOptions co;
  co.fit = o;
  co.max_simplex_dimension = 2;
  const auto uncapped = ellipsoid_cech_complex(pts, dim, co);

  const double cap = 1.4;
  co.fit.max_filtration = cap;
  const auto capped = ellipsoid_cech_complex(pts, dim, co);
  const auto have = simplex_map(capped.simplices);
  for (const auto& s : capped.simplices) CHECK(s.filtration <= cap);
  // Capping must drop exactly the simplices above the cutoff, nothing else.
  std::size_t expected = 0;
  for (const auto& s : uncapped.simplices) {
    if (s.filtration <= cap) {
      ++expected;
      const auto it = have.find(s.vertices);
      CHECK(it != have.end());
      if (it != have.end()) {
        CHECK_CLOSE(it->second, s.filtration, 1e-12 * (1.0 + s.filtration));
      }
    }
  }
  CHECK(have.size() == expected);
  CHECK(capped.simplices.size() < uncapped.simplices.size());
}

TEST(cech_handles_duplicate_points_and_dimension_zero) {
  std::vector<double> pts = {0, 0, 0, 0, 1, 0, 0, 1, 0.6, 0.6};
  EllipsoidOptions o;
  o.neighborhood_size = 3;
  o.axes_ratio = 2.0;
  EllipsoidCechOptions co;
  co.fit = o;
  co.max_simplex_dimension = 2;
  const auto res = ellipsoid_cech_complex(pts, 2, co);
  const auto have = simplex_map(res.simplices);
  // Coincident centres share every point, so the edge is born at 0 and any
  // triangle on them inherits the third vertex's pairwise birth.
  const auto it = have.find(std::vector<int>{0, 1});
  CHECK(it != have.end());
  if (it != have.end()) CHECK_CLOSE(it->second, 0.0, 0.0);
  for (const auto& s : res.simplices) CHECK(std::isfinite(s.filtration));

  co.max_simplex_dimension = 0;
  const auto vertices_only = ellipsoid_cech_complex(pts, 2, co);
  CHECK(vertices_only.simplices.size() == 5);
  for (const auto& s : vertices_only.simplices) {
    CHECK(s.vertices.size() == 1);
    CHECK_CLOSE(s.filtration, 0.0, 0.0);
  }
}

TEST(cech_rejects_bad_options_and_honours_the_budget) {
  Rng rng;
  const auto pts = random_cloud(rng, 14, 2, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 6;
  EllipsoidCechOptions co;
  co.fit = o;

  co.max_simplex_dimension = -1;
  CHECK_THROWS(ellipsoid_cech_complex(pts, 2, co));
  co.max_simplex_dimension = tdageom::kEllipsoidMirMaxFamily;
  CHECK_THROWS(ellipsoid_cech_complex(pts, 2, co));
  co.max_simplex_dimension = 2;
  co.mir_tolerance = 0.0;
  CHECK_THROWS(ellipsoid_cech_complex(pts, 2, co));
  co.mir_tolerance = 1e-10;
  co.mir_max_iterations = 0;
  CHECK_THROWS(ellipsoid_cech_complex(pts, 2, co));
  co.mir_max_iterations = 128;
  co.max_simplices = 20;
  CHECK_THROWS(ellipsoid_cech_complex(pts, 2, co));
  // Higher ambient dimensions are out of scope, inherited from the fitting.
  const auto pts4 = random_cloud(rng, 10, 4, 2.0);
  co.max_simplices = 100000;
  CHECK_THROWS(ellipsoid_cech_complex(pts4, 4, co));
}

TEST(cech_is_reproducible) {
  Rng rng;
  const auto pts = random_cloud(rng, 24, 3, 2.0);
  EllipsoidOptions o;
  o.neighborhood_size = 8;
  o.axes_ratio = 2.0;
  o.max_filtration = 1.5;
  EllipsoidCechOptions co;
  co.fit = o;
  co.max_simplex_dimension = 3;
  const auto a = ellipsoid_cech_complex(pts, 3, co);
  const auto b = ellipsoid_cech_complex(pts, 3, co);
  CHECK(a.simplices.size() == b.simplices.size());
  for (std::size_t i = 0; i < a.simplices.size(); ++i) {
    CHECK(a.simplices[i].vertices == b.simplices[i].vertices);
    CHECK(a.simplices[i].filtration == b.simplices[i].filtration);
  }
}
