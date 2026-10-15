// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-15): the module
// builds the ellipsoidal Čech complex with this header's Rust port,
// rust/tda-core/src/ellipsoid/cech.rs (the same values, order and error
// texts, bit for bit). This file (until then src/geom/ellipsoid_cech.hpp)
// stays here as the oracle of test_ellipsoid_cech.cpp and of the native
// differential benchmarks/rust_ellipsoid_cech; nothing in src/ includes it.
//
// Ellipsoidal Čech complex — a TRUE NERVE. Permissive, CGAL-free, header-only.
//
// This is the construction of Giunti, Hill and Ye, "Minimal intersection radius
// for n growing, non-homogeneous ellipsoids in R^d" (arXiv:2606.01548): a
// simplex sigma enters the complex at the smallest radius at which the
// ellipsoids of ALL its vertices share a common point. Contrast
// `ellipsoid_complex.hpp`, which inserts sigma as soon as its vertices'
// ellipsoids intersect PAIRWISE and is therefore a flag complex.
//
// Why this one may be called a nerve, spelled out.
//   * At every radius r the sets E_r(c_i) are ellipsoids, hence convex.
//   * An intersection of convex sets is convex, so for every subfamily S the
//     set  intersection_{i in S} E_r(c_i)  is convex, hence either empty or
//     contractible.
//   * A cover all of whose non-empty finite intersections are contractible is a
//     good cover, and the nerve lemma applies to it: the nerve of the cover is
//     homotopy equivalent to the union of the cover.
//   * By definition the complex built here IS that nerve at radius r: sigma is
//     a simplex exactly when the intersection over its vertices is non-empty.
//   * The inclusions of covers as r grows induce the inclusions of nerves, so
//     the statement holds at every scale simultaneously and the persistence of
//     this filtration is the persistence of the growing union of ellipsoids.
// Nothing in that argument needs the ellipsoids to be congruent, coaxial or
// even non-degenerate — only convex. The same argument fails outright for the
// flag complex, where pairwise intersection does not imply a common point (see
// Fig. 1 of the paper: three ellipses that meet pairwise long before they meet
// as a triple).
//
// Filtration convention, identical to `ellipsoid_complex.hpp`: the emitted
// value is `2 * r_star`, the Rips-comparable scale, so the two complexes are
// directly comparable panel to panel and the isotropic limit q = 1 reproduces
// Rips edge lengths. NOTE that the full Čech complex
// (`rust/tda-core/src/geometry/cech.rs`, the Euclidean, MEB-based Čech
// complex) emits the RADIUS, not twice it, so a differential test against it
// must divide by two.
//
// Ellipsoid model, taken verbatim from `ellipsoid_complex.hpp` so that the two
// builders describe the same ellipsoids: with Sigma = F^T diag(L^2) F and
// M = Sigma^{-1},
//
//     E_r(c) = { x : (x - c)^T M (x - c) <= r^2 },
//
// which is the paper's growing ellipsoid E_r(c, A) with orientation matrix
// A = M (Def. 2.1-2.2).
//
// Birth times. For a family S the birth radius is the minimal intersection
// radius
//
//     MIR(S) = min_x max_{i in S} ||x - c_i||_{M_i},
//
// a convex min-max of Mahalanobis norms. `ellipsoid_mir` solves it through the
// paper's Lagrangian dual (§2.1): with lambda in the probability simplex,
//
//     A(lambda) = sum lambda_i M_i,
//     m(lambda) = A(lambda)^{-1} sum lambda_i M_i c_i,
//     h(lambda) = sum lambda_i ||c_i - m(lambda)||^2_{M_i},   (Lemma 2.8)
//
// h is concave (Lemma 2.10, stated there as convexity of F = -h) and
//
//     MIR(S)^2 = max_{lambda in Delta} h(lambda)               (Thm. 2.12-2.13)
//
// with the intersection at radius r non-empty iff max_lambda (h(lambda) - r^2)
// <= 0 (Eq. 4). That last equivalence is what makes the answer CERTIFIED rather
// than merely converged, and it is the whole reason this solver is written the
// way it is:
//
//   * UPPER bound. Any point x is a feasibility witness: the family does
//     intersect at radius max_i ||x - c_i||_{M_i}, so MIR <= that value. The
//     solver reports the best such value it saw together with the point.
//   * LOWER bound. Any lambda in the simplex is an infeasibility witness: for
//     every r with r^2 < h(lambda) we get g(lambda; r) = h(lambda) - r^2 > 0,
//     and Eq. 4 then says the intersection at radius r is EMPTY. So
//     MIR >= sqrt(h(lambda)).
//
// Both bounds are valid for arbitrary iterates, so the correctness of the
// enclosure does not depend on the optimizer at all — only its width does.
// `solve` stops once (upper - lower) <= tolerance * upper and reports
// `converged = false` otherwise, never silently substituting "the iteration
// stopped moving" for "the answer is this".
//
// Optimizer. Projected Newton on the dual: the gradient of h is
// grad_i = ||c_i - m(lambda)||^2_{M_i} (Lemma 2.9) and the Hessian is
// -2 W^T A(lambda)^{-1} W with w_i = M_i (m(lambda) - c_i) (same lemma), both
// closed form. Steps are taken in the active face of the simplex, restricted to
// the tangent space {sum v_i = 0}, with the Newton system regularized on
// breakdown; a Frank-Wolfe step toward the currently worst-violated ellipsoid
// is the fallback that guarantees progress whenever the iterate is not optimal
// (its directional derivative is exactly max_i grad_i - h > 0, i.e. the
// certificate gap). Every accepted step strictly increases h, and the iteration
// count is hard-capped.
//
// The n = 2 case is NOT routed through this solver by the complex builder:
// MIR({a,b}) is by definition the smallest r at which E_r(a) and E_r(b) share a
// point, i.e. exactly the pairwise touch radius `ellipsoid_pair_birth` already
// computes with its own certificate, so edges are taken from that solver
// verbatim and the ellipsoidal Čech and Rips-type complexes have bit-identical
// 1-skeletons. `ellipsoid_mir` handles n = 2 correctly all the same, and the
// native tests pin the two against each other.
//
// Candidate enumeration. A nerve simplex needs all its pairwise intersections,
// so the nerve is a subcomplex of the flag complex of the pairwise-touch graph.
// The builder therefore enumerates cliques of that graph (the same incremental
// expansion the full Čech complex uses, rust/tda-core/src/geometry/nerve.rs)
// and keeps a candidate only if its MIR is within the cutoff. Nothing outside the flag complex is ever tested, and
// membership is decided by the MIR, never by the pairwise data.
//
// Scope: ambient dimension 2 and 3 only, inherited from the fitting phase.
#pragma once

#include "ellipsoid_complex.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace tdageom {

// Largest family the MIR solver accepts. The LP-type structure of the problem
// (Giunti-Hill-Ye Prop. 2.18: combinatorial dimension at most d + 1) means a
// birth time is always decided by at most d + 1 <= 4 of a simplex's vertices,
// so this bound is about the size of the fixed-size scratch buffers and not
// about the mathematics. A simplex of dimension 15 in a nerve of 2D or 3D
// ellipsoids is far past any budget a caller can afford anyway.
constexpr int kEllipsoidMirMaxFamily = 16;

// Two-sided certificate for MIR(S). `radius_lower` and `radius_upper` are hard
// bounds, not estimates:
//   * the family does NOT intersect at any radius < radius_lower, witnessed by
//     `weights` through Giunti-Hill-Ye Eq. 4;
//   * the family DOES intersect at radius_upper, witnessed by the point
//     `witness`, which satisfies max_i ||witness - c_i||_{M_i} = radius_upper.
struct EllipsoidMirCertificate {
  // The value the filtration uses: radius_lower, the conservative end (a
  // simplex is never claimed to be born earlier than it provably can be).
  double radius = 0;
  double radius_lower = 0;
  double radius_upper = 0;
  double witness[kEllipsoidMaxDim] = {0, 0, 0};
  // The infeasibility witness lambda, in the probability simplex over the
  // family in the order it was passed in. Only the first `family_size` entries
  // are meaningful.
  double weights[kEllipsoidMirMaxFamily] = {};
  int family_size = 0;
  // Dual iterations spent. On the reduction path (families larger than d + 1)
  // this is the TOTAL over the subproblems, not the count for any one of them:
  // each subproblem gets its own full `max_iterations` budget.
  int iterations = 0;
  // True once (radius_upper - radius_lower) <= tolerance * radius_upper.
  bool converged = true;

  double absolute_gap() const { return radius_upper - radius_lower; }
  double relative_gap() const {
    return radius_upper > 0.0 ? (radius_upper - radius_lower) / radius_upper
                              : 0.0;
  }
};

namespace detail_ellipsoid_cech {

using detail_ellipsoid::cholesky;
using detail_ellipsoid::cholesky_solve;
using detail_ellipsoid::dot;
using detail_ellipsoid::mat_vec;
using detail_ellipsoid::quad_form;

// One evaluation of the dual at `lambda`, in a frame translated so that the
// first family member sits at the origin. Translating is not cosmetic: A(lambda)
// is translation invariant but sum lambda_i M_i c_i is not, and for a cloud far
// from the origin the unshifted right-hand side loses the digits that carry the
// geometry.
struct MirEval {
  double m[kEllipsoidMaxDim] = {0, 0, 0};    // m(lambda), translated frame
  double q[kEllipsoidMirMaxFamily] = {};     // q_i = ||d_i - m||^2_{M_i}
  double chol[kEllipsoidMaxDim * kEllipsoidMaxDim] = {};  // Cholesky of A(lambda)
  double h = 0;                              // sum lambda_i q_i  (lower bound^2)
  double q_max = 0;                          // max_i q_i         (upper bound^2)
  int arg_max = 0;                           // smallest maximizing index
  bool ok = false;
};

inline MirEval mir_eval(const Ellipsoid* const* e, int n, int dim,
                        const double* offsets, const double* lambda) {
  MirEval out;
  double A[kEllipsoidMaxDim * kEllipsoidMaxDim] = {};
  double rhs[kEllipsoidMaxDim] = {};
  for (int i = 0; i < n; ++i) {
    const double li = lambda[i];
    if (li <= 0.0) continue;
    const double* M = e[i]->inverse_shape.data();
    const double* d = offsets + std::size_t(i) * dim;
    for (int a = 0; a < dim * dim; ++a) A[a] += li * M[a];
    double Md[kEllipsoidMaxDim];
    mat_vec(M, d, dim, Md);
    for (int a = 0; a < dim; ++a) rhs[a] += li * Md[a];
  }
  if (!cholesky(A, dim, out.chol)) return out;
  cholesky_solve(out.chol, rhs, dim, out.m);

  out.h = 0.0;
  out.q_max = -1.0;
  for (int i = 0; i < n; ++i) {
    double v[kEllipsoidMaxDim];
    const double* d = offsets + std::size_t(i) * dim;
    for (int a = 0; a < dim; ++a) v[a] = d[a] - out.m[a];
    double qi = quad_form(e[i]->inverse_shape.data(), v, dim);
    if (!(qi > 0.0)) qi = 0.0;  // also normalizes -0.0 and NaN-free rounding
    out.q[i] = qi;
    if (lambda[i] > 0.0) out.h += lambda[i] * qi;
    if (qi > out.q_max) {
      out.q_max = qi;
      out.arg_max = i;
    }
  }
  if (!(out.h > 0.0)) out.h = 0.0;
  out.ok = true;
  return out;
}

// Solves the small symmetric positive definite system B y = rhs in place
// (B is overwritten with its Cholesky factor, rhs with the solution).
inline bool small_spd_solve(double* B, int k, double* rhs) {
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = B[i * k + j];
      for (int t = 0; t < j; ++t) s -= B[i * k + t] * B[j * k + t];
      if (i == j) {
        if (!(s > 0.0)) return false;
        B[i * k + i] = std::sqrt(s);
      } else {
        B[i * k + j] = s / B[j * k + j];
      }
    }
  }
  for (int i = 0; i < k; ++i) {
    double s = rhs[i];
    for (int t = 0; t < i; ++t) s -= B[i * k + t] * rhs[t];
    rhs[i] = s / B[i * k + i];
  }
  for (int i = k - 1; i >= 0; --i) {
    double s = rhs[i];
    for (int t = i + 1; t < k; ++t) s -= B[t * k + i] * rhs[t];
    rhs[i] = s / B[i * k + i];
  }
  return true;
}

// Newton direction for maximizing h over the face of the simplex spanned by
// `support` (indices into the family), restricted to the tangent space
// { sum_{i in support} v_i = 0 } and zero outside the support.
//
// The negated Hessian of h is 2 W^T A(lambda)^{-1} W with w_i = M_i(m - c_i),
// which is positive semi-definite and always annihilates lambda itself (h is
// positively homogeneous of degree one, so sum lambda_i w_i = 0). Eliminating
// the equality constraint with the basis v_j = e_j - e_last removes exactly
// that direction, leaving a system that is generically positive definite; a
// ridge is added if it is not.
inline bool mir_newton_direction(const Ellipsoid* const* e, int n, int dim,
                                 const double* offsets, const MirEval& ev,
                                 const int* support, int k, double* v_out) {
  for (int i = 0; i < n; ++i) v_out[i] = 0.0;
  if (k < 2) return false;

  // w_i = M_i (m - d_i) and u_i = A(lambda)^{-1} w_i.
  double W[kEllipsoidMirMaxFamily * kEllipsoidMaxDim];
  double U[kEllipsoidMirMaxFamily * kEllipsoidMaxDim];
  for (int a = 0; a < k; ++a) {
    const int i = support[a];
    double t[kEllipsoidMaxDim];
    const double* d = offsets + std::size_t(i) * dim;
    for (int c = 0; c < dim; ++c) t[c] = ev.m[c] - d[c];
    mat_vec(e[i]->inverse_shape.data(), t, dim, W + std::size_t(a) * dim);
    cholesky_solve(ev.chol, W + std::size_t(a) * dim, dim,
                   U + std::size_t(a) * dim);
  }

  // X = -Hessian(h) on the support, then B = Z^T X Z with Z the basis above.
  double X[kEllipsoidMirMaxFamily * kEllipsoidMirMaxFamily];
  double scale = 0.0;
  for (int a = 0; a < k; ++a) {
    for (int b = 0; b <= a; ++b) {
      const double val = 2.0 * dot(W + std::size_t(a) * dim,
                                   U + std::size_t(b) * dim, dim);
      X[a * k + b] = val;
      X[b * k + a] = val;
    }
    scale = std::max(scale, std::fabs(X[a * k + a]));
  }

  const int last = k - 1;
  const int kk = k - 1;
  double B[kEllipsoidMirMaxFamily * kEllipsoidMirMaxFamily];
  double y[kEllipsoidMirMaxFamily];
  double ridge = 0.0;
  for (int attempt = 0; attempt < 4; ++attempt) {
    for (int a = 0; a < kk; ++a) {
      for (int b = 0; b < kk; ++b) {
        B[a * kk + b] = X[a * k + b] - X[a * k + last] - X[last * k + b] +
                        X[last * k + last];
      }
      B[a * kk + a] += ridge;
      y[a] = ev.q[support[a]] - ev.q[support[last]];
    }
    if (small_spd_solve(B, kk, y)) {
      double sum = 0.0;
      for (int a = 0; a < kk; ++a) {
        if (!std::isfinite(y[a])) return false;
        v_out[support[a]] = y[a];
        sum += y[a];
      }
      v_out[support[last]] = -sum;
      return true;
    }
    ridge = ridge > 0.0 ? ridge * 100.0 : 1e-12 * (scale + 1e-300);
  }
  return false;
}

// The dual solve proper. Only called with `count <= dim + 1`, which is what
// keeps the reduced Newton system non-degenerate: the negated Hessian is
// 2 W^T A^{-1} W with W of rank at most min(count, dim), so past dim + 1
// members the tangential system is structurally singular and the iteration
// stalls. `ellipsoid_mir` reduces bigger families to this case using the
// paper's own combinatorial-dimension bound.
inline EllipsoidMirCertificate mir_solve_direct(const Ellipsoid* const* members,
                                               int count, int dim,
                                               double tolerance,
                                               int max_iterations) {
  EllipsoidMirCertificate out;
  out.family_size = count;
  for (int a = 0; a < dim; ++a) {
    out.witness[a] = members[0]->center[std::size_t(a)];
  }
  if (count == 1) {
    out.weights[0] = 1.0;
    return out;
  }

  // Translate to the first centre. Also detects the coincident-centre case,
  // where every intersection already holds at radius 0 (paper Thm. 2.13's
  // degenerate regime).
  double offsets[kEllipsoidMirMaxFamily * kEllipsoidMaxDim];
  bool coincident = true;
  for (int i = 0; i < count; ++i) {
    for (int a = 0; a < dim; ++a) {
      const double d = members[i]->center[std::size_t(a)] -
                       members[0]->center[std::size_t(a)];
      offsets[std::size_t(i) * dim + a] = d;
      if (d != 0.0) coincident = false;
    }
  }
  if (coincident) {
    for (int i = 0; i < count; ++i) out.weights[i] = 1.0 / double(count);
    return out;
  }

  double lambda[kEllipsoidMirMaxFamily];
  double trial[kEllipsoidMirMaxFamily];
  double v[kEllipsoidMirMaxFamily];
  int support[kEllipsoidMirMaxFamily];
  for (int i = 0; i < count; ++i) lambda[i] = 1.0 / double(count);

  double best_h = 0.0;                                       // lower bound^2
  double best_q = std::numeric_limits<double>::infinity();    // upper bound^2
  for (int i = 0; i < count; ++i) out.weights[i] = lambda[i];
  out.converged = false;

  MirEval ev = mir_eval(members, count, dim, offsets, lambda);
  if (!ev.ok) {
    // A(lambda) is a positive combination of positive definite matrices, so
    // this cannot happen for well-formed input; if it somehow does, fall back
    // to the cheap feasible point of Lemma 2.16 (any centre works) rather than
    // returning a bound that is not certified.
    double worst = 0.0;
    for (int i = 0; i < count; ++i) {
      double t[kEllipsoidMaxDim];
      for (int a = 0; a < dim; ++a) t[a] = offsets[std::size_t(i) * dim + a];
      worst = std::max(worst,
                       quad_form(members[i]->inverse_shape.data(), t, dim));
    }
    out.radius_lower = 0.0;
    out.radius_upper = std::sqrt(worst);
    out.radius = 0.0;
    return out;
  }

  const auto record = [&](const MirEval& e_in, const double* lam) {
    if (e_in.h > best_h) {
      best_h = e_in.h;
      for (int i = 0; i < count; ++i) out.weights[i] = lam[i];
    }
    if (e_in.q_max < best_q) {
      best_q = e_in.q_max;
      for (int a = 0; a < dim; ++a) {
        out.witness[a] = members[0]->center[std::size_t(a)] + e_in.m[a];
      }
    }
  };
  record(ev, lambda);

  // Merit function for the line search: the certificate gap itself. Since h is
  // a convex combination of the q_i, always h <= r*^2 <= max_i q_i, so
  // gap = max_i q_i - h is non-negative and vanishes exactly at the optimum —
  // it is a valid merit function, and it is the quantity the caller is told
  // about. Insisting instead that h alone increase stalls the iteration at
  // roughly sqrt(machine epsilon): near the optimum h is flat to second order,
  // so it stops changing by a representable amount while lambda is still 1e-8
  // away and the upper bound, which moves only to FIRST order, is still 1e-8
  // out. Measured before this change: relative gaps bottoming out at 2e-9 with
  // the tolerance set to 1e-10. Accepting a step that improves EITHER bound is
  // safe regardless, because both bounds are valid at every iterate and only
  // the best of each is ever reported.
  const auto merit = [](const MirEval& e_in) { return e_in.q_max - e_in.h; };
  const auto is_progress = [&](const MirEval& cand, const MirEval& from) {
    return cand.h > from.h || merit(cand) < merit(from);
  };

  // Forms lambda + s * v, projected back onto the probability simplex, snapping
  // exactly to the faces the step reaches. The snap is not cosmetic: writing
  // lambda_i + s * v_i for the coordinate the step was chosen to zero leaves a
  // rounding residue around 1e-17 instead of a clean 0, the index stays in the
  // active set, and the NEXT step is then capped at s_max ~ 1e-19 and the
  // iteration freezes. Measured before this fix: 3D four-member families
  // stalling at a relative gap of 3e-3 after all 128 iterations. Testing
  // s * (-v_i) >= lambda_i instead of inspecting the difference decides the
  // same thing without the cancellation.
  const auto project = [&](double s) {
    double sum = 0.0;
    for (int i = 0; i < count; ++i) {
      double t = lambda[i] + s * v[i];
      if (v[i] < 0.0 && s * (-v[i]) >= lambda[i] * (1.0 - 1e-12)) t = 0.0;
      if (t < 0.0) t = 0.0;
      trial[i] = t;
      sum += t;
    }
    if (!(sum > 0.0)) return false;
    for (int i = 0; i < count; ++i) trial[i] /= sum;
    return true;
  };

  for (int it = 0; it < max_iterations; ++it) {
    out.iterations = it + 1;
    const double lo = std::sqrt(best_h);
    const double hi = std::sqrt(best_q);
    if (hi - lo <= tolerance * hi) {
      out.converged = true;
      break;
    }

    // Active face plus every ellipsoid that violates the KKT inequality
    // ||c_i - m||^2_{M_i} <= MIR^2 at the current iterate. `arg_max` always
    // violates it away from optimality, so the support is never empty.
    int k = 0;
    for (int i = 0; i < count; ++i) {
      if (lambda[i] > 0.0 || ev.q[i] > ev.h) support[k++] = i;
    }

    bool moved = false;
    // Projected Newton, purifying indices the model wants to push negative out
    // of an already-inactive coordinate (the classical active-set fix; with
    // k <= 16 the retry loop is free).
    for (int purge = 0; purge < count && k >= 2 && !moved; ++purge) {
      if (!mir_newton_direction(members, count, dim, offsets, ev, support, k,
                               v)) {
        break;
      }
      int drop = -1;
      for (int a = 0; a < k; ++a) {
        const int i = support[a];
        if (lambda[i] <= 0.0 && v[i] < 0.0) {
          drop = a;
          break;
        }
      }
      if (drop >= 0) {
        for (int a = drop; a + 1 < k; ++a) support[a] = support[a + 1];
        --k;
        continue;
      }
      // Directional derivative of h; a non-ascent direction is useless.
      double slope = 0.0;
      for (int i = 0; i < count; ++i) slope += ev.q[i] * v[i];
      if (!(slope > 0.0)) break;

      double s_max = 1.0;
      for (int i = 0; i < count; ++i) {
        if (v[i] < 0.0) s_max = std::min(s_max, -lambda[i] / v[i]);
      }
      double s = std::min(1.0, s_max);
      for (int back = 0; back < 60 && s > 0.0; ++back) {
        if (project(s)) {
          const MirEval cand = mir_eval(members, count, dim, offsets, trial);
          if (cand.ok && is_progress(cand, ev)) {
            for (int i = 0; i < count; ++i) lambda[i] = trial[i];
            ev = cand;
            record(ev, lambda);
            moved = true;
            break;
          }
        }
        s *= 0.5;
      }
      break;
    }

    if (moved) continue;

    // Frank-Wolfe fallback: step toward the worst-violated ellipsoid. Its
    // directional derivative is max_i q_i - h, which is positive precisely when
    // the certificate gap is open, so some step size improves h unless the
    // iterate is optimal to rounding.
    const int star = ev.arg_max;
    if (!(ev.q[star] > ev.h)) break;
    for (int i = 0; i < count; ++i) v[i] = (i == star ? 1.0 : 0.0) - lambda[i];
    double s = 1.0;
    for (int back = 0; back < 60; ++back) {
      if (project(s)) {
        const MirEval cand = mir_eval(members, count, dim, offsets, trial);
        if (cand.ok && is_progress(cand, ev)) {
          for (int i = 0; i < count; ++i) lambda[i] = trial[i];
          ev = cand;
          record(ev, lambda);
          moved = true;
          break;
        }
      }
      s *= 0.5;
    }
    if (!moved) break;
  }

  out.radius_lower = std::sqrt(best_h);
  out.radius_upper = std::sqrt(best_q);
  if (out.radius_upper < out.radius_lower) out.radius_upper = out.radius_lower;
  out.radius = out.radius_lower;
  return out;
}

}  // namespace detail_ellipsoid_cech

//=============================================================================
// Independent certificate oracles
//=============================================================================
// These two functions ARE the certificate, expressed without reference to any
// optimizer. The solver uses them to lift a certificate from a basis to the
// whole family; tests use them as verifiers. Keeping them public is deliberate:
// a caller who does not trust the solver can re-check any birth time with a
// handful of arithmetic.

// max_i ||x - c_i||^2_{M_i}. A value <= r^2 PROVES that the family's radius-r
// ellipsoids share the point x, hence MIR <= r.
inline double ellipsoid_family_worst_sq_norm(const Ellipsoid* const* members,
                                             int count, const double* x) {
  double worst = 0.0;
  for (int i = 0; i < count; ++i) {
    const int dim = members[i]->dim;
    double v[kEllipsoidMaxDim];
    for (int a = 0; a < dim; ++a) v[a] = x[a] - members[i]->center[std::size_t(a)];
    worst = std::max(worst, detail_ellipsoid_cech::quad_form(
                                members[i]->inverse_shape.data(), v, dim));
  }
  return worst;
}

// h(lambda) = sum lambda_i ||c_i - m(lambda)||^2_{M_i} (Giunti-Hill-Ye
// Lemma 2.8). By Eq. 4, any r with r^2 < h(lambda) PROVES the family's radius-r
// ellipsoids have empty intersection, hence MIR >= sqrt(h(lambda)). Returns a
// negative value if A(lambda) came out numerically indefinite, in which case
// nothing is certified.
inline double ellipsoid_mir_dual_value(const Ellipsoid* const* members,
                                       int count, const double* lambda) {
  if (count < 1 || count > kEllipsoidMirMaxFamily) {
    throw std::invalid_argument(
        "ellipsoid_mir_dual_value: unsupported family size");
  }
  const int dim = members[0]->dim;
  double offsets[kEllipsoidMirMaxFamily * kEllipsoidMaxDim];
  for (int i = 0; i < count; ++i) {
    for (int a = 0; a < dim; ++a) {
      offsets[std::size_t(i) * dim + a] =
          members[i]->center[std::size_t(a)] - members[0]->center[std::size_t(a)];
    }
  }
  const auto ev = detail_ellipsoid_cech::mir_eval(members, count, dim, offsets,
                                                  lambda);
  return ev.ok ? ev.h : -1.0;
}

// Minimal intersection radius of a family of ellipsoids, with a two-sided
// certificate. `members` are borrowed pointers; all must share the ambient
// dimension. `tolerance` is a certified RELATIVE error: on return
// radius_lower <= MIR <= radius_upper always holds, and `converged` says
// whether the enclosure met the tolerance within `max_iterations`.
//
// Families of more than d + 1 members are reduced with the paper's LP-type
// structure rather than solved directly. Prop. 2.18 bounds the combinatorial
// dimension by d + 1, so some basis B of size at most d + 1 has
// MIR(B) = MIR(S); monotonicity (Thm. 2.17) then gives
//
//     MIR(S) = max { MIR(T) : T subset of S, |T| = min(d + 1, |S|) },
//
// because every basis extends to such a T and every T is a subfamily. Each
// term is a non-degenerate d+1-member solve. Lifting the certificate is exact:
//   * the winning basis's weights, padded with zeros, are still an
//     infeasibility witness for S, since h only depends on the support;
//   * the winning basis's witness point is re-tested against the whole family,
//     which by Thm. 2.12 (the covering ellipsoid at r* is the singleton
//     {m(lambda*)}, and the S-intersection is a subset of it) is the same point
//     the full family's intersection first contains.
inline EllipsoidMirCertificate ellipsoid_mir(const Ellipsoid* const* members,
                                            int count, double tolerance = 1e-10,
                                            int max_iterations = 128) {
  if (count < 1) {
    throw std::invalid_argument("ellipsoid_mir: need at least one ellipsoid");
  }
  if (count > kEllipsoidMirMaxFamily) {
    throw std::invalid_argument(
        "ellipsoid_mir: family size " + std::to_string(count) +
        " exceeds the supported maximum " +
        std::to_string(kEllipsoidMirMaxFamily));
  }
  if (!(tolerance > 0.0)) {
    throw std::invalid_argument("ellipsoid_mir: tolerance must be positive");
  }
  if (max_iterations < 1) {
    throw std::invalid_argument(
        "ellipsoid_mir: max_iterations must be positive");
  }
  const int dim = members[0]->dim;
  for (int i = 1; i < count; ++i) {
    if (members[i]->dim != dim) {
      throw std::invalid_argument(
          "ellipsoid_mir: mismatched ambient dimensions");
    }
  }

  if (count <= dim + 1) {
    return detail_ellipsoid_cech::mir_solve_direct(members, count, dim,
                                                  tolerance, max_iterations);
  }

  const int basis = dim + 1;
  int pick[kEllipsoidMirMaxFamily];
  int best_pick[kEllipsoidMirMaxFamily];
  const Ellipsoid* sub[kEllipsoidMirMaxFamily];
  for (int a = 0; a < basis; ++a) pick[a] = a;

  EllipsoidMirCertificate best;
  bool have_best = false;
  int total_iterations = 0;
  while (true) {
    for (int a = 0; a < basis; ++a) sub[a] = members[pick[a]];
    const EllipsoidMirCertificate cert = detail_ellipsoid_cech::mir_solve_direct(
        sub, basis, dim, tolerance, max_iterations);
    total_iterations += cert.iterations;
    if (!have_best || cert.radius_lower > best.radius_lower) {
      best = cert;
      have_best = true;
      for (int a = 0; a < basis; ++a) best_pick[a] = pick[a];
    }
    // Next combination in lexicographic order.
    int a = basis - 1;
    while (a >= 0 && pick[a] == count - basis + a) --a;
    if (a < 0) break;
    ++pick[a];
    for (int b = a + 1; b < basis; ++b) pick[b] = pick[b - 1] + 1;
  }

  EllipsoidMirCertificate out;
  out.family_size = count;
  out.iterations = total_iterations;
  out.radius_lower = best.radius_lower;
  for (int a = 0; a < basis; ++a) out.weights[best_pick[a]] = best.weights[a];
  for (int a = 0; a < dim; ++a) out.witness[a] = best.witness[a];
  out.radius_upper = std::sqrt(std::max(
      0.0, ellipsoid_family_worst_sq_norm(members, count, out.witness)));
  if (out.radius_upper < out.radius_lower) out.radius_upper = out.radius_lower;
  out.radius = out.radius_lower;
  out.converged = out.radius_upper - out.radius_lower <=
                  tolerance * out.radius_upper;
  return out;
}

inline EllipsoidMirCertificate ellipsoid_mir(
    const std::vector<const Ellipsoid*>& members, double tolerance = 1e-10,
    int max_iterations = 128) {
  return ellipsoid_mir(members.data(), static_cast<int>(members.size()),
                       tolerance, max_iterations);
}

//=============================================================================
// The nerve
//=============================================================================

struct EllipsoidCechSimplex {
  std::vector<int> vertices;  // ascending
  // 2 * MIR(vertices), the Rips-comparable scale. See the header comment.
  double filtration = 0;
};

struct EllipsoidCechOptions {
  // Fitting, the pairwise birth solver and the filtration cutoff, all verbatim
  // from the Rips-type builder so that the two complexes are built over the
  // SAME ellipsoids and are comparable panel to panel.
  EllipsoidOptions fit;
  // Highest simplex dimension to enumerate.
  int max_simplex_dimension = 2;
  // Bounds the total output. Clique enumeration on dense input grows
  // combinatorially and in a browser an unbounded run means an OOM-killed tab
  // rather than a catchable error; same policy as `cech_complex`.
  std::size_t max_simplices = std::numeric_limits<std::size_t>::max();
  // Certified RELATIVE tolerance on MIR(S) for |S| >= 3. Tighter than the
  // pairwise default because the dual Newton iteration is cheap at these family
  // sizes; edges keep `fit.solver_tolerance` so that they stay bit-identical to
  // `ellipsoid_rips_edges`.
  double mir_tolerance = 1e-10;
  int mir_max_iterations = 128;
};

struct EllipsoidCechResult {
  std::vector<Ellipsoid> ellipsoids;
  // Vertices, then edges, then higher simplices in increasing dimension.
  std::vector<EllipsoidCechSimplex> simplices;
  // Pairs the cheap lower bound skipped without running the pair solver.
  std::size_t pruned_pairs = 0;
  // Pairs whose certified enclosure did not reach `fit.solver_tolerance`.
  std::size_t unconverged_pairs = 0;
  // Clique candidates of dimension >= 2 that reached the MIR solver.
  std::size_t mir_solves = 0;
  // Candidates resolved without a solve because the parent's feasibility
  // witness already lay inside the new vertex's ellipsoid, so the parent's
  // certified enclosure is valid for the child as well (this is the LP-type
  // locality property of Giunti-Hill-Ye Thm. 2.17 in action).
  std::size_t mir_inherited = 0;
  // Candidates whose certified enclosure did not reach `mir_tolerance`.
  std::size_t unconverged_simplices = 0;
  // Candidates whose emitted value had to be raised to its parent's to keep the
  // filtration monotone. Mathematically MIR is monotone under adding vertices
  // (Thm. 2.17), so this can only ever be last-bit solver slack; a non-zero
  // count means the two enclosures overlapped.
  std::size_t monotonicity_repairs = 0;
  // Candidates rejected because their MIR exceeded the cutoff. These are
  // exactly the simplices that the flag complex would have and the nerve does
  // not, restricted to what the cutoff admits.
  std::size_t rejected_candidates = 0;
};

// Builds the ellipsoidal Čech complex (the nerve) of the fitted ellipsoids.
inline EllipsoidCechResult ellipsoid_cech_complex(
    const std::vector<double>& points, int dim,
    const EllipsoidCechOptions& opts) {
  validate_ellipsoid_input(points, dim, opts.fit);
  if (opts.max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "ellipsoid_cech_complex: max_simplex_dimension must be non-negative");
  }
  if (opts.max_simplex_dimension + 1 > kEllipsoidMirMaxFamily) {
    throw std::invalid_argument(
        "ellipsoid_cech_complex: max_simplex_dimension must be at most " +
        std::to_string(kEllipsoidMirMaxFamily - 1) + ", got " +
        std::to_string(opts.max_simplex_dimension));
  }
  if (!(opts.mir_tolerance > 0.0)) {
    throw std::invalid_argument(
        "ellipsoid_cech_complex: mir_tolerance must be positive");
  }
  if (opts.mir_max_iterations < 1) {
    throw std::invalid_argument(
        "ellipsoid_cech_complex: mir_max_iterations must be positive");
  }

  EllipsoidCechResult out;
  EllipsoidComplexResult pairs = ellipsoid_rips_edges(points, dim, opts.fit);
  out.ellipsoids = std::move(pairs.ellipsoids);
  out.pruned_pairs = pairs.pruned_pairs;
  out.unconverged_pairs = pairs.unconverged_pairs;
  const int n = static_cast<int>(out.ellipsoids.size());

  const auto check_budget = [&](std::size_t count) {
    if (count > opts.max_simplices) {
      throw std::runtime_error(
          "ellipsoid_cech_complex: simplex budget exceeded (" +
          std::to_string(opts.max_simplices) +
          "); reduce max_filtration/max_simplex_dimension or raise "
          "max_simplices");
    }
  };

  check_budget(std::size_t(n));
  for (int i = 0; i < n; ++i) out.simplices.push_back({{i}, 0.0});
  if (opts.max_simplex_dimension == 0) return out;

  // 1-skeleton: taken from the pairwise solver verbatim. MIR of a two-element
  // family IS the pairwise touch radius, so this is the nerve's own definition
  // at dimension one and not a shortcut, and it makes the 1-skeletons of the
  // nerve and of the flag complex bit-identical.
  check_budget(out.simplices.size() + pairs.edges.size());
  // Adjacency of the pairwise-touch graph: ascending, only j > i.
  std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));
  struct Frontier {
    std::vector<int> vertices;
    double filtration = 0;
    double witness[kEllipsoidMaxDim] = {0, 0, 0};
    double radius_upper = 0;
    bool has_witness = false;
  };
  std::vector<Frontier> frontier;
  frontier.reserve(pairs.edges.size());
  for (const auto& e : pairs.edges) {
    nbr[std::size_t(e.u)].push_back(e.v);
    out.simplices.push_back({{e.u, e.v}, e.filtration});
    Frontier f;
    f.vertices = {e.u, e.v};
    f.filtration = e.filtration;
    frontier.push_back(std::move(f));
  }
  for (auto& list : nbr) std::sort(list.begin(), list.end());

  // Emitted values of the frontier's own dimension, so a candidate can be made
  // monotone against EVERY one of its facets and not just against the parent it
  // was expanded from. MIR is monotone under adding vertices (Thm. 2.17), so a
  // facet can only ever exceed its coface by the slack of two certified
  // enclosures that overlap; but a filtration that is non-monotone by one ulp is
  // still not a filtration, and persistence computed from it is not the
  // persistence of anything. Measured: this fires on real clouds, and repairing
  // only against the expansion parent left violations behind.
  std::vector<const Ellipsoid*> members;
  members.reserve(std::size_t(opts.max_simplex_dimension) + 1);
  std::map<std::vector<int>, double> facet_value;
  for (const auto& f : frontier) facet_value[f.vertices] = f.filtration;
  std::vector<int> facet;
  for (int d = 2; d <= opts.max_simplex_dimension && !frontier.empty(); ++d) {
    std::vector<Frontier> next;
    for (const auto& parent : frontier) {
      // Common neighbours greater than the last vertex: a candidate must be a
      // clique of the pairwise-touch graph, because a nerve simplex has all its
      // faces and in particular all its edges.
      std::vector<int> cand = nbr[std::size_t(parent.vertices.back())];
      for (std::size_t vi = 0; vi + 1 < parent.vertices.size() && !cand.empty();
           ++vi) {
        const auto& list = nbr[std::size_t(parent.vertices[vi])];
        std::vector<int> merged;
        std::set_intersection(cand.begin(), cand.end(), list.begin(),
                              list.end(), std::back_inserter(merged));
        cand.swap(merged);
      }

      for (const int v : cand) {
        const Ellipsoid& e_new = out.ellipsoids[std::size_t(v)];
        double radius_lower = 0.0;
        double radius_upper = 0.0;
        double witness[kEllipsoidMaxDim] = {0, 0, 0};

        // LP-type locality shortcut: if the parent's feasibility witness is
        // already inside the new vertex's ellipsoid at the parent's certified
        // upper radius, that same point certifies the child there, and
        // monotonicity of MIR certifies the child cannot be born before the
        // parent's lower radius. So the parent's enclosure is valid for the
        // child, with the same width and therefore the same relative accuracy.
        bool inherited = false;
        if (parent.has_witness) {
          double t[kEllipsoidMaxDim];
          for (int a = 0; a < dim; ++a) {
            t[a] = parent.witness[a] - e_new.center[std::size_t(a)];
          }
          const double q_new = detail_ellipsoid_cech::quad_form(
              e_new.inverse_shape.data(), t, dim);
          inherited = q_new <= parent.radius_upper * parent.radius_upper;
        }
        if (inherited) {
          radius_lower = 0.5 * parent.filtration;
          radius_upper = parent.radius_upper;
          for (int a = 0; a < dim; ++a) witness[a] = parent.witness[a];
          ++out.mir_inherited;
        } else {
          members.clear();
          for (const int u : parent.vertices) {
            members.push_back(&out.ellipsoids[std::size_t(u)]);
          }
          members.push_back(&e_new);
          const EllipsoidMirCertificate cert = ellipsoid_mir(
              members, opts.mir_tolerance, opts.mir_max_iterations);
          ++out.mir_solves;
          if (!cert.converged) ++out.unconverged_simplices;
          radius_lower = cert.radius_lower;
          radius_upper = cert.radius_upper;
          for (int a = 0; a < dim; ++a) witness[a] = cert.witness[a];
        }

        Frontier child;
        child.vertices = parent.vertices;
        child.vertices.push_back(v);

        double filtration = 2.0 * radius_lower;
        double faces = 0.0;
        bool closed = true;
        for (std::size_t drop = 0; drop < child.vertices.size(); ++drop) {
          facet.clear();
          for (std::size_t a = 0; a < child.vertices.size(); ++a) {
            if (a != drop) facet.push_back(child.vertices[a]);
          }
          const auto it = facet_value.find(facet);
          if (it == facet_value.end()) {
            closed = false;
            break;
          }
          faces = std::max(faces, it->second);
        }
        if (!closed) {
          // Cannot happen: MIR(facet) <= MIR(child) <= cutoff, and the clique
          // expansion enumerates every clique, so a kept coface always has all
          // its facets. Kept as a guard because emitting a simplex whose face is
          // missing would silently corrupt the simplex tree downstream.
          ++out.rejected_candidates;
          continue;
        }
        if (filtration < faces) {
          filtration = faces;
          ++out.monotonicity_repairs;
        }
        if (filtration > opts.fit.max_filtration) {
          ++out.rejected_candidates;
          continue;
        }

        child.filtration = filtration;
        child.radius_upper = radius_upper;
        for (int a = 0; a < dim; ++a) child.witness[a] = witness[a];
        child.has_witness = true;
        next.push_back(std::move(child));
        check_budget(out.simplices.size() + next.size());
      }
    }
    facet_value.clear();
    for (const auto& f : next) {
      out.simplices.push_back({f.vertices, f.filtration});
      facet_value[f.vertices] = f.filtration;
    }
    frontier.swap(next);
  }
  return out;
}

}  // namespace tdageom
