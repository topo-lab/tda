// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-15): the module
// builds wing complexes with this header's Rust port, rust/tda-core/src/wing
// (the same results, bits and orders, the same error texts). This file (until
// then src/geom/wing_complex.hpp) stays here as the oracle of test_wing.cpp
// and the native differential benchmarks/rust_wing/differential.cpp; nothing
// in src/ includes it.
//
// Permissive (CGAL-free) curvature-adaptive wing complex in R^2.
//
// Derived from the published definition, not from reference code (none was
// available on 2026-08-31: Weng–Zhao integrated the construction into an
// unreleased fork of a-zeg/ellipsoids).
//
// Paper (CC-BY 4.0), transcribed equations cited in place:
//   Zishan Weng, Minghui Zhao, "Persistent homology via curvature-adaptive
//   wing complexes", AIMS Mathematics 11(1):785–809, 2026.
//   doi:10.3934/math.2026034
//
//   Eq. 3.1  inward/outward unit normal α_x = −xO / |xO|
//            (O = centre of curvature; for a circle this is the outward
//            radial, α_x = (x−O)/|x−O|).
//   Eqs. 3.2–3.4  (q,θ)-wing = union of two parallelograms sharing the
//            normal spine AD of half-length qε, with wing edges of length ε
//            at angle θ to AD, swept toward the osculating-centre side.
//   Eq. 3.5  the complex is the flag (Rips-type) complex of pairwise wing
//            intersection; there is no nerve / good-cover claim.
//   Eq. 3.7  pair birth ε_{q,θ}(x,y) = min {ε : wings at x and y meet}.
//   Eq. 3.8  W_ε = {σ : every pair in σ has birth ≤ ε}.
//   Eq. 3.10 q=0 closed form: ε_{0,θ} = max{l_x(θ), l_y(θ)} at the
//            forward intersection of the wing-rays.
//   Eq. 4.3  circle closed form — the PDF's "α" is the dummy already used
//            for θ in Eq. 3.7; derivation in wing_circle_closed_form().
//
// Scope: R^2 only (paper §6 item 1). 3D is open research (saddle "inward"
// is ambiguous); this header will not attempt it.
//
// Homothety monotonicity (omitted as a theorem in the paper; one-line
// proof): each defining vector of W^{q,θ}_ε(x) (±q ε α_x, and the two wing
// edges of length ε at fixed angle θ) scales linearly with ε, so the wing
// is homothetic about x. Therefore s ≤ t ⇒ W_s(x) ⊆ W_t(x). Pairwise
// births are then well-defined single values, and the flag complex of a
// monotone edge-weight function is a one-parameter filtration. (Normals
// and (q,θ) held fixed; re-estimating normals per scale can break this.)
//
// Births are computed analytically from that homothety: a vertex
// x + ε v of the unit-scale wing lies on an edge y + ε e0 + σ(e1−e0) iff
// a 2×2 linear system in (ε, σ) holds. No iterative re-intersection.
// q=0 uses the ray formula (Eq. 3.10) directly.
//
// Normal modes:
//   (a) caller-supplied (exact-sampling / fixture mode);
//   (b) estimated: osculating-circle fit on k nearest neighbours, with
//       |κ| clamp falling back to the PCA tangent + chosen-side normal.
// Failure modes of (b), which the paper never addresses (it uses exact
// normals from the second derivative):
//   - inflection: the osculating centre jumps sides and α_x flips;
//   - normal flips: noise can reverse the wing, amplifying rather than
//     suppressing bottleneck bridging;
//   - two-scale coupling: k must sit between the noise scale and the
//     feature scale — unaddressed here beyond exposing k.
// kNN is O(n^2). TODO: replace with the kd-tree landing on the
// spatial-index branch.
//
// Both modes are readable back through wing_geometry(): it resolves normals
// through resolve_wing_normals(), the same call the builder makes, so a
// renderer never re-estimates and can never draw a wing whose birth is not
// the one on the barcode. Re-estimation would be a second code path and
// would silently produce a different wing.
//
// Renderer metadata (concave hexagon at scale t, one polygon per point):
//   A  = x + q t α,   D = x − q t α,
//   B  = A + t u,     C = D + t u,
//   B' = A + t u',    C' = D + t u',
//   where u, u' are the unit vectors at ±θ from the spine direction −α
//   (osculating-centre side). Outline order: A, B, C, D, C', B'.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tdageom {

struct WingVertex {
  double x = 0;
  double y = 0;
  double nx = 0;  // unit normal α (Eq. 3.1)
  double ny = 0;
};

struct WingEdge {
  int i = 0;
  int j = 0;
  double birth = 0;
};

struct WingSimplex {
  std::vector<int> vertices;
  double filtration = 0;
};

inline constexpr double kWingPi = 3.14159265358979323846;
inline constexpr double kWingInf = std::numeric_limits<double>::infinity();

// Relative |κ| clamp: if the fitted osculating radius exceeds this times
// the local kNN length scale, treat curvature as zero and use PCA.
inline constexpr double kWingCurvatureRadiusRel = 1.0e6;

// How the unit normal α the builder used was obtained. Reported per point by
// wing_geometry() so a caller drawing the wings can tell an exact normal from
// an estimated one, and an osculating fit from the degenerate fallback.
enum class WingNormalSource {
  // Mode (a): the caller supplied it; returned normalised, nothing was fitted.
  kSupplied = 0,
  // Mode (b), osculating-circle fit on the k nearest neighbours (Eq. 3.1).
  kOsculating = 1,
  // Mode (b), degenerate path: the circle fit was singular or its radius
  // exceeded kWingCurvatureRadiusRel times the local kNN scale, so the normal
  // is the 90° rotation of the PCA tangent, pointing away from the
  // neighbourhood centroid. Curvature carries no usable digits here.
  kTangent = 2,
  // Mode (b) with no neighbours at all (a one-point cloud): α defaults to
  // +e_x, which is a placeholder and not an estimate of anything. Unreachable
  // through the WASM entry points, which require at least 2 points.
  kIsolated = 3
};

// One point's normal exactly as the wing builder sees it: normalised, with the
// provenance and the two scales the |κ| clamp compares.
//
// Failure modes of the estimated modes are the header's, unchanged, and they
// apply to anything drawn from these records:
//   - inflection: the osculating centre jumps sides and α flips, so the wing
//     drawn at an inflection point may point the wrong way;
//   - normal flips: noise can reverse the wing;
//   - two-scale coupling: k must sit between the noise scale and the feature
//     scale. curvature_radius / neighborhood_scale is the ratio the clamp
//     tests, so a caller can see how close a point came to the fallback.
struct WingNormalFit {
  double x = 0;   // the sample point, copied through unchanged
  double y = 0;
  double nx = 0;  // unit normal α (Eq. 3.1)
  double ny = 0;
  WingNormalSource source = WingNormalSource::kSupplied;
  // Radius of the fitted osculating circle, i.e. 1/|κ|. +∞ when no usable fit
  // exists: caller-supplied normals (nothing was fitted) or a singular fit.
  // Finite together with source == kTangent means the clamp fired on a fit
  // that did succeed.
  double curvature_radius = kWingInf;
  // Mean distance to the k nearest neighbours, the length scale the clamp
  // compares the radius against. +∞ for caller-supplied normals.
  double neighborhood_scale = kWingInf;
};

// Renderer metadata for one wing: the normal the builder used plus the
// unit-scale concave hexagon of the header block. At scale ε the outline
// vertex v is (x, y) + ε * outline[v], in outline order A, B, C, D, C', B'.
// At q = 0 the spine collapses (A = D = the sample point) and the hexagon
// degenerates to the two wing segments, which is the geometry the q=0 birth
// formula (Eq. 3.10) uses.
struct WingGeometry {
  WingNormalFit normal;
  std::array<std::array<double, 2>, 6> outline{};
};

// Eq. 4.3, with the PDF's "α" identified as θ.
//
// Derivation (authority over the PDF extraction). Two points on a circle
// of radius r, angular separation φ, outward normals α = radial. The
// inner wing-rays of the q=0 wings meet on the angle bisector; the
// distance from each sample to that point is
//     r sin(φ/2) / sin(θ + φ/2)
// (ray from (r,0) in direction (−cos θ, sin θ) hits the ray at angle
// φ/2). For q > 0 the inner edges are the same rays translated to the
// inner spine endpoints D, which sit on the concentric circle of radius
// r − qε. Substituting r' = r − qε into the q=0 formula and solving for
// ε yields
//     ε = r sin(φ/2) / (q sin(φ/2) + sin(θ + φ/2)).
// Checks: q=0, θ=π/2 ⇒ ε = r tan(φ/2), matching Eq. 3.9 (tangent–
// tangent intersection on a circle).
inline double wing_circle_closed_form(double r, double phi, double q,
                                      double theta) {
  const double s = std::sin(0.5 * phi);
  const double den = q * s + std::sin(theta + 0.5 * phi);
  if (!(std::abs(den) > 1.0e-18)) return kWingInf;
  const double eps = r * s / den;
  return eps > 0.0 ? eps : kWingInf;
}

namespace detail_wing {

struct Vec2 {
  double x = 0;
  double y = 0;
};

inline Vec2 add(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 sub(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Vec2 mul(double s, Vec2 a) { return {s * a.x, s * a.y}; }
inline double dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline double cross(Vec2 a, Vec2 b) { return a.x * b.y - a.y * b.x; }
inline double norm2(Vec2 a) { return dot(a, a); }
inline double norm(Vec2 a) { return std::sqrt(norm2(a)); }

inline Vec2 rot(Vec2 v, double ang) {
  const double c = std::cos(ang);
  const double s = std::sin(ang);
  return {v.x * c - v.y * s, v.x * s + v.y * c};
}

inline Vec2 unit_or_zero(Vec2 v) {
  const double n = norm(v);
  if (n < 1.0e-18) return {0.0, 0.0};
  return {v.x / n, v.y / n};
}

// (q, θ) admissibility, shared by every entry point that builds a wing so the
// drawing and the births reject exactly the same parameters.
inline void require_wing_params(double q, double theta, const char* who) {
  if (!(q >= 0.0 && q <= 1.0) || !std::isfinite(q)) {
    throw std::invalid_argument(std::string(who) + ": q must lie in [0, 1]");
  }
  if (!(theta > 0.0 && theta <= kWingPi * 0.5) || !std::isfinite(theta)) {
    throw std::invalid_argument(std::string(who) +
                                ": theta must lie in (0, pi/2]");
  }
}

inline void require_unit_normal(WingVertex p, const char* who) {
  const double n2 = p.nx * p.nx + p.ny * p.ny;
  if (!(n2 > 0.25 && n2 < 4.0) || !std::isfinite(n2)) {
    throw std::invalid_argument(std::string(who) +
                                ": normal must be a finite nonzero vector");
  }
}

inline WingVertex normalized(WingVertex p) {
  const double n = std::sqrt(p.nx * p.nx + p.ny * p.ny);
  p.nx /= n;
  p.ny /= n;
  return p;
}

// Unit-scale wing: offsets from the sample point. At scale ε the Euclidean
// vertices are x + ε * offset. u, u' make angle θ with AD = −α (Eqs. 3.3–3.4).
struct UnitWing {
  Vec2 a, d, b, c, bp, cp;
  Vec2 u, up;
  bool degenerate = false;  // q == 0: parallelograms collapse to two segments
};

inline UnitWing unit_wing(Vec2 alpha, double q, double theta) {
  UnitWing w;
  const Vec2 inward = {-alpha.x, -alpha.y};  // −α, osculating-centre side
  w.u = rot(inward, theta);
  w.up = rot(inward, -theta);
  w.a = mul(q, alpha);
  w.d = mul(-q, alpha);
  w.b = add(w.a, w.u);
  w.c = add(w.d, w.u);
  w.bp = add(w.a, w.up);
  w.cp = add(w.d, w.up);
  w.degenerate = q <= 0.0;
  return w;
}

inline void consider_eps(double* best, double eps) {
  if (eps >= 0.0 && eps < *best && std::isfinite(eps)) *best = eps;
}

// Vertex x+ε v on edge [y+ε e0, y+ε e1]: (x−y) = ε(e0−v) + σ(e1−e0),
// 0 ≤ σ ≤ ε, ε > 0. Homothety 2×2 solve.
inline void consider_vertex_edge(double* best, Vec2 x, Vec2 v, Vec2 y, Vec2 e0,
                                 Vec2 e1) {
  const Vec2 d = sub(x, y);
  const Vec2 w0 = sub(e0, v);
  const Vec2 w1 = sub(e1, e0);
  const double det = cross(w0, w1);
  const double scale = (1.0 + norm(w0)) * (1.0 + norm(w1));
  if (std::abs(det) > 1.0e-14 * scale) {
    const double eps = cross(d, w1) / det;
    const double sig = cross(w0, d) / det;
    const double tol = 1.0e-10 * std::max(1.0, std::abs(eps));
    if (eps > 1.0e-15 && sig >= -tol && sig <= eps + tol) consider_eps(best, eps);
    return;
  }
  // |det| ≤ 1e-14·scale: vertex trajectory nearly parallel to the target
  // edge, so the 2×2 solve is ill-conditioned (ε-sensitivity ~ 1/det).
  // Fall back to exact vertex–vertex collinearity on this edge (σ ∈ {0, ε})
  // and skip a genuine vertex–edge first contact in that regime. This
  // trades exactness for robustness on a measure-zero-ish set of inputs;
  // the parallel-rays tests cover the exact-degenerate cases.
  auto hit_vertex = [&](Vec2 e) {
    const Vec2 w = sub(e, v);
    const double w2 = norm2(w);
    if (w2 < 1.0e-30) {
      if (norm2(d) < 1.0e-28) consider_eps(best, 0.0);
      return;
    }
    const double eps = dot(d, w) / w2;
    const Vec2 err = sub(d, mul(eps, w));
    if (eps > 1.0e-15 &&
        norm2(err) <= 1.0e-20 * std::max(1.0, norm2(d))) {
      consider_eps(best, eps);
    }
  };
  hit_vertex(e0);
  hit_vertex(e1);
}

// Closed parallelogram P = D + s(A−D) + t U, s,t ∈ [0,1] at unit scale.
// Used as a vertex-in-region filter on a candidate ε (the task's "+
// vertex-in-region checks"): at the solved ε, the contact vertex must
// land in the closed parallelogram of the other wing.
inline bool vertex_in_parallelogram(Vec2 p, Vec2 y, const Vec2 verts[4],
                                    double eps, double tol) {
  if (!(eps > 0.0)) {
    return norm(sub(p, y)) <= tol;
  }
  const Vec2 origin = add(y, mul(eps, verts[0]));
  const Vec2 e1 = mul(eps, sub(verts[1], verts[0]));
  const Vec2 e2 = mul(eps, sub(verts[3], verts[0]));
  const double det = cross(e1, e2);
  if (std::abs(det) < 1.0e-18 * eps * eps) {
    // Degenerate to a segment: project onto the longest side.
    Vec2 a = add(y, mul(eps, verts[0]));
    Vec2 b = add(y, mul(eps, verts[1]));
    if (norm2(sub(b, a)) < norm2(sub(add(y, mul(eps, verts[2])), a))) {
      b = add(y, mul(eps, verts[2]));
    }
    const Vec2 ab = sub(b, a);
    const double ab2 = norm2(ab);
    if (ab2 < 1.0e-30) return norm(sub(p, a)) <= tol;
    const double t = dot(sub(p, a), ab) / ab2;
    const Vec2 proj = add(a, mul(t, ab));
    return t >= -tol && t <= 1.0 + tol && norm(sub(p, proj)) <= tol;
  }
  const Vec2 rel = sub(p, origin);
  const double s = cross(rel, e2) / det;
  const double t = cross(e1, rel) / det;
  const double slop = tol / std::max(eps, 1.0e-12);
  return s >= -slop && s <= 1.0 + slop && t >= -slop && t <= 1.0 + slop;
}

inline void consider_vertex_against_quad(double* best, Vec2 x, Vec2 v, Vec2 y,
                                         const Vec2 quad[4]) {
  const int edges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
  for (const auto& e : edges) {
    const double before = *best;
    consider_vertex_edge(best, x, v, y, quad[e[0]], quad[e[1]]);
    if (*best < before) {
      const Vec2 p = add(x, mul(*best, v));
      // Pure numerical guard, not load-bearing. A genuine vertex–edge
      // solve already satisfies σ ∈ [0, ε] (contact on the edge segment
      // ⊆ the quad). This 1e-4 slop is looser than the solver's at every
      // scale and can only reject on ~1e-10-scale disagreement between
      // two checks of the same fact; kept as a cheap filter for
      // clearly-spurious 2×2 solutions.
      const double tol = 1.0e-4 * std::max(1.0, *best);
      if (!vertex_in_parallelogram(p, y, quad, *best, tol)) *best = before;
    }
  }
}

inline double pair_birth_general(Vec2 x, Vec2 ax, Vec2 y, Vec2 ay, double q,
                                 double theta) {
  const UnitWing wx = unit_wing(ax, q, theta);
  const UnitWing wy = unit_wing(ay, q, theta);
  const Vec2 qxp[2][4] = {{wx.a, wx.b, wx.c, wx.d}, {wx.a, wx.bp, wx.cp, wx.d}};
  const Vec2 qyp[2][4] = {{wy.a, wy.b, wy.c, wy.d}, {wy.a, wy.bp, wy.cp, wy.d}};
  double best = kWingInf;
  for (int pi = 0; pi < 2; ++pi) {
    for (int vi = 0; vi < 4; ++vi) {
      for (int pj = 0; pj < 2; ++pj) {
        consider_vertex_against_quad(&best, x, qxp[pi][vi], y, qyp[pj]);
        consider_vertex_against_quad(&best, y, qyp[pj][vi], x, qxp[pi]);
      }
    }
  }
  return best;
}

// Eq. 3.10: q=0 wings are two rays from the sample, at angle π−θ from α.
// Birth is min over the 2×2 forward ray pairs of max(t, s) at their
// intersection. Parallel rays: +∞ unless they are collinear and face
// each other (or one contains the other).
inline double pair_birth_q0(Vec2 x, Vec2 ax, Vec2 y, Vec2 ay, double theta) {
  const UnitWing wx = unit_wing(ax, 0.0, theta);
  const UnitWing wy = unit_wing(ay, 0.0, theta);
  const Vec2 ux[2] = {wx.u, wx.up};
  const Vec2 uy[2] = {wy.u, wy.up};
  double best = kWingInf;
  const Vec2 d = sub(y, x);
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      const Vec2 u = ux[i];
      const Vec2 v = uy[j];
      const double det = cross(u, v);
      if (std::abs(det) > 1.0e-14) {
        const double t = cross(d, v) / det;  // x + t u = y + s v
        const double s = cross(d, u) / det;
        if (t >= -1.0e-12 && s >= -1.0e-12) {
          consider_eps(&best, std::max(t, s));
        }
        continue;
      }
      // Parallel. Collinear iff d ∥ u. Birth is +∞ unless the spines (here
      // the sample points themselves, since q=0) lie on the common line
      // and the rays cover the gap.
      if (std::abs(cross(d, u)) > 1.0e-12 * std::max(norm(d), 1.0)) continue;
      const double u2 = norm2(u);
      const double v2 = norm2(v);
      if (u2 < 1.0e-30 || v2 < 1.0e-30) continue;
      const double t_y = dot(d, u) / u2;          // y = x + t_y u
      const double s_x = dot(sub(x, y), v) / v2;  // x = y + s_x v
      if (dot(u, v) < 0.0) {
        // Opposite rays: min max(t,s) subject to t+s = t_y, t≥0, s≥0.
        if (t_y > 1.0e-15 && s_x > 1.0e-15) consider_eps(&best, 0.5 * t_y);
      } else {
        // Same direction: the trailing origin reaches the leading origin.
        if (t_y > 1.0e-15) consider_eps(&best, t_y);
        if (s_x > 1.0e-15) consider_eps(&best, s_x);
      }
    }
  }
  return best;
}

inline double pair_birth(WingVertex a, WingVertex b, double q, double theta) {
  a = normalized(a);
  b = normalized(b);
  const Vec2 x{a.x, a.y};
  const Vec2 y{b.x, b.y};
  const Vec2 ax{a.nx, a.ny};
  const Vec2 ay{b.nx, b.ny};
  const double dist = norm(sub(x, y));
  if (dist < 1.0e-14) return 0.0;
  if (q <= 0.0) return pair_birth_q0(x, ax, y, ay, theta);
  return pair_birth_general(x, ax, y, ay, q, theta);
}

// Algebraic (Kåsa) circle fit of n points: x^2+y^2 = A x + B y + C,
// centre (A/2, B/2). Returns false on a singular / huge-radius fit.
inline bool fit_circle(const std::vector<Vec2>& pts, Vec2* centre,
                       double* radius) {
  const int n = static_cast<int>(pts.size());
  if (n < 3) return false;
  double mx = 0, my = 0;
  for (const auto& p : pts) {
    mx += p.x;
    my += p.y;
  }
  mx /= n;
  my /= n;
  double suu = 0, suv = 0, svv = 0, suuu = 0, svvv = 0, suvv = 0, svuu = 0;
  for (const auto& p : pts) {
    const double u = p.x - mx;
    const double v = p.y - my;
    const double uu = u * u;
    const double vv = v * v;
    suu += uu;
    svv += vv;
    suv += u * v;
    suuu += uu * u;
    svvv += vv * v;
    suvv += u * vv;
    svuu += v * uu;
  }
  const double det = suu * svv - suv * suv;
  if (std::abs(det) < 1.0e-18 * (1.0 + suu) * (1.0 + svv)) return false;
  const double rhs_u = 0.5 * (suuu + suvv);
  const double rhs_v = 0.5 * (svvv + svuu);
  const double uc = (svv * rhs_u - suv * rhs_v) / det;
  const double vc = (suu * rhs_v - suv * rhs_u) / det;
  centre->x = mx + uc;
  centre->y = my + vc;
  *radius = std::sqrt(uc * uc + vc * vc + (suu + svv) / n);
  return std::isfinite(centre->x) && std::isfinite(centre->y) &&
         std::isfinite(*radius) && *radius > 1.0e-18;
}

// PCA tangent at p from neighbours; chosen-side normal is the 90° rotation
// of the tangent that points *away* from the neighbour centroid (outward
// for a locally convex sample, matching Eq. 3.1 on a circle). If the
// centroid is degenerate, rotate the tangent 90° CCW.
inline Vec2 pca_normal(Vec2 p, const std::vector<Vec2>& nbrs) {
  double cxx = 0, cxy = 0, cyy = 0;
  Vec2 mean{0, 0};
  for (const auto& q : nbrs) {
    mean = add(mean, sub(q, p));
    const Vec2 d = sub(q, p);
    cxx += d.x * d.x;
    cxy += d.x * d.y;
    cyy += d.y * d.y;
  }
  const double n = static_cast<double>(nbrs.size());
  mean = mul(1.0 / std::max(n, 1.0), mean);
  // Larger-eigenvalue eigenvector of [[cxx,cxy],[cxy,cyy]] = tangent.
  const double tr = cxx + cyy;
  const double disc = std::sqrt(std::max(0.0, (cxx - cyy) * (cxx - cyy) +
                                                  4.0 * cxy * cxy));
  const double l1 = 0.5 * (tr + disc);
  Vec2 tangent;
  if (std::abs(cxy) > 1.0e-18 || std::abs(cxx - l1) > 1.0e-18) {
    tangent = {l1 - cyy, cxy};
    if (std::abs(tangent.x) + std::abs(tangent.y) < 1.0e-18) {
      tangent = {cxy, l1 - cxx};
    }
  } else {
    tangent = {1.0, 0.0};
  }
  tangent = unit_or_zero(tangent);
  if (norm2(tangent) < 0.5) tangent = {1.0, 0.0};
  const Vec2 n_ccw = {-tangent.y, tangent.x};
  const Vec2 n_cw = {tangent.y, -tangent.x};
  // Away from neighbour centroid ⇒ opposite mean(q − p).
  if (norm2(mean) < 1.0e-20) return n_ccw;
  return dot(n_ccw, mean) < 0.0 ? n_ccw : n_cw;
}

}  // namespace detail_wing

inline double wing_pair_birth(WingVertex a, WingVertex b, double q,
                              double theta) {
  detail_wing::require_wing_params(q, theta, "wing_pair_birth");
  detail_wing::require_unit_normal(a, "wing_pair_birth");
  detail_wing::require_unit_normal(b, "wing_pair_birth");
  return detail_wing::pair_birth(a, b, q, theta);
}

// Osculating-circle fit on k nearest neighbours, with PCA fallback: the one
// estimator in this header. Everything that needs estimated normals — the
// builder, the flat estimate_wing_normals() below, and the renderer-facing
// wing_geometry() — goes through this function, so no second copy exists that
// could drift and hand a renderer a different wing than the barcode's.
// `points_xy` is a flat [x0,y0,x1,y1,...] cloud. kNN is O(n^2); the
// neighbours are the k smallest (squared distance, index) pairs, ascending.
// TODO: replace O(n^2) kNN with the kd-tree landing on the spatial-index
// branch.
inline std::vector<WingNormalFit> estimate_wing_normal_fits(
    const std::vector<double>& points_xy, int k) {
  if (points_xy.size() % 2 != 0) {
    throw std::invalid_argument(
        "estimate_wing_normals: points length must be even (2D)");
  }
  const int n = static_cast<int>(points_xy.size() / 2);
  if (n <= 0) return {};
  if (k < 2) {
    throw std::invalid_argument(
        "estimate_wing_normals: k must be >= 2 (need 3 points for a circle)");
  }
  const int kk = std::min(k, std::max(n - 1, 0));
  std::vector<detail_wing::Vec2> pts(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    pts[static_cast<std::size_t>(i)] = {points_xy[static_cast<std::size_t>(i) * 2],
                                        points_xy[static_cast<std::size_t>(i) * 2 + 1]};
  }
  std::vector<WingNormalFit> out(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const auto p = pts[static_cast<std::size_t>(i)];
    WingNormalFit& fit = out[static_cast<std::size_t>(i)];
    fit.x = p.x;
    fit.y = p.y;
    std::vector<std::pair<double, int>> dist;
    dist.reserve(static_cast<std::size_t>(n - 1));
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      dist.push_back({detail_wing::norm2(detail_wing::sub(
                          pts[static_cast<std::size_t>(j)], p)),
                      j});
    }
    const int use_k = std::min(kk, static_cast<int>(dist.size()));
    if (use_k <= 0) {
      fit.nx = 1.0;
      fit.ny = 0.0;
      fit.source = WingNormalSource::kIsolated;
      continue;
    }
    // The k nearest by (squared distance, index), in that order: a unique
    // choice among tied distances (the lowest indices win) and a fixed order
    // for the sums of the circle fit and the PCA below, so the normals do not
    // depend on how a standard library partitions (std::nth_element on the
    // distance alone left both to the implementation until 2026-10-15).
    std::partial_sort(dist.begin(), dist.begin() + use_k, dist.end());
    dist.resize(static_cast<std::size_t>(use_k));
    std::vector<detail_wing::Vec2> nbrs;
    nbrs.reserve(static_cast<std::size_t>(use_k) + 1);
    nbrs.push_back(p);
    double scale = 0.0;
    for (const auto& dj : dist) {
      nbrs.push_back(pts[static_cast<std::size_t>(dj.second)]);
      scale += std::sqrt(std::max(dj.first, 0.0));
    }
    scale = (scale / static_cast<double>(use_k)) + 1.0e-18;
    fit.neighborhood_scale = scale;

    detail_wing::Vec2 nrm;
    detail_wing::Vec2 centre;
    double radius = 0.0;
    bool used_circle = false;
    const bool fitted =
        use_k >= 2 && detail_wing::fit_circle(nbrs, &centre, &radius);
    if (fitted) fit.curvature_radius = radius;
    if (fitted && radius <= kWingCurvatureRadiusRel * scale) {
      // Eq. 3.1: α = −xO/|xO| = (x − O)/|x − O|.
      const auto alpha = detail_wing::sub(p, centre);
      const double an = detail_wing::norm(alpha);
      if (an > 1.0e-18) {
        nrm = {alpha.x / an, alpha.y / an};
        used_circle = true;
      }
    }
    if (!used_circle) {
      std::vector<detail_wing::Vec2> only_nbrs(nbrs.begin() + 1, nbrs.end());
      nrm = detail_wing::pca_normal(p, only_nbrs);
    }
    fit.nx = nrm.x;
    fit.ny = nrm.y;
    fit.source = used_circle ? WingNormalSource::kOsculating
                             : WingNormalSource::kTangent;
  }
  return out;
}

// Flat [nx0,ny0,...] projection of estimate_wing_normal_fits(), for callers
// that only want the normals themselves.
inline std::vector<double> estimate_wing_normals(
    const std::vector<double>& points_xy, int k) {
  const auto fits = estimate_wing_normal_fits(points_xy, k);
  std::vector<double> out;
  out.reserve(fits.size() * 2);
  for (const auto& fit : fits) {
    out.push_back(fit.nx);
    out.push_back(fit.ny);
  }
  return out;
}

// Both normal modes, resolved the way the builder resolves them: a length-1
// `normals_or_k` is the neighbourhood size k and selects estimation, a
// length-2n one is caller-supplied normals. Either way the returned normals are
// validated and normalised, i.e. they are the normals the wings are actually
// built from — resolve_wing_vertices() and wing_geometry() are both projections
// of this one call.
inline std::vector<WingNormalFit> resolve_wing_normals(
    const std::vector<double>& points_xy,
    const std::vector<double>& normals_or_k) {
  if (points_xy.size() % 2 != 0 || points_xy.empty()) {
    throw std::invalid_argument(
        "resolve_wing_normals: points2d must be a non-empty flat 2D cloud");
  }
  for (double c : points_xy) {
    if (!std::isfinite(c)) {
      throw std::invalid_argument(
          "resolve_wing_normals: points2d coordinates must be finite");
    }
  }
  const int n = static_cast<int>(points_xy.size() / 2);
  if (normals_or_k.size() == 1) {
    const double kd = normals_or_k[0];
    if (!(kd >= 2.0) || !std::isfinite(kd) || std::floor(kd) != kd) {
      throw std::invalid_argument(
          "resolve_wing_normals: k must be an integer >= 2");
    }
    auto fits = estimate_wing_normal_fits(points_xy, static_cast<int>(kd));
    for (auto& fit : fits) {
      WingVertex v{fit.x, fit.y, fit.nx, fit.ny};
      detail_wing::require_unit_normal(v, "resolve_wing_normals");
      v = detail_wing::normalized(v);
      fit.nx = v.nx;
      fit.ny = v.ny;
    }
    return fits;
  }
  if (normals_or_k.size() != points_xy.size()) {
    throw std::invalid_argument(
        "resolve_wing_normals: normals must be length 1 (k) or 2n "
        "(supplied unit normals)");
  }
  std::vector<WingNormalFit> out(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    WingVertex v;
    v.x = points_xy[static_cast<std::size_t>(i) * 2];
    v.y = points_xy[static_cast<std::size_t>(i) * 2 + 1];
    v.nx = normals_or_k[static_cast<std::size_t>(i) * 2];
    v.ny = normals_or_k[static_cast<std::size_t>(i) * 2 + 1];
    detail_wing::require_unit_normal(v, "resolve_wing_normals");
    v = detail_wing::normalized(v);
    WingNormalFit& fit = out[static_cast<std::size_t>(i)];
    fit.x = v.x;
    fit.y = v.y;
    fit.nx = v.nx;
    fit.ny = v.ny;
    fit.source = WingNormalSource::kSupplied;
  }
  return out;
}

inline std::vector<WingVertex> resolve_wing_vertices(
    const std::vector<double>& points_xy,
    const std::vector<double>& normals_or_k) {
  const auto fits = resolve_wing_normals(points_xy, normals_or_k);
  std::vector<WingVertex> out(fits.size());
  for (std::size_t i = 0; i < fits.size(); ++i) {
    out[i] = {fits[i].x, fits[i].y, fits[i].nx, fits[i].ny};
  }
  return out;
}

// Per-point renderer metadata for the wings the builder builds: the normal it
// used (mode (a) or (b), see the header block) and the unit-scale hexagon
// outline. `normals_or_k` and (q, theta) are the builder's own arguments, so
// wing_geometry(points, q, theta, normals_or_k) and
// wing_complex(points, q, theta, normals_or_k, ...) describe the same wings by
// construction: both resolve normals through resolve_wing_normals() and both
// take the outline from detail_wing::unit_wing(), the function the birth solver
// intersects.
//
// Feeding the returned normals back in as a length-2n `normals_or_k` rebuilds
// the same complex bit for bit; that is pinned in test/native/test_wing.cpp and
// test/wing.test.mjs.
//
// The estimated-normal failure modes (inflection, flips, two-scale coupling)
// are the ones documented on WingNormalFit and in the header block: a wing
// drawn from an estimated normal is exactly as trustworthy as the birth that
// normal produced, no more.
inline std::vector<WingGeometry> wing_geometry(
    const std::vector<double>& points_xy, double q, double theta,
    const std::vector<double>& normals_or_k) {
  detail_wing::require_wing_params(q, theta, "wing_geometry");
  const auto fits = resolve_wing_normals(points_xy, normals_or_k);
  std::vector<WingGeometry> out;
  out.reserve(fits.size());
  for (const auto& fit : fits) {
    const detail_wing::UnitWing w =
        detail_wing::unit_wing({fit.nx, fit.ny}, q, theta);
    const detail_wing::Vec2 order[6] = {w.a, w.b, w.c, w.d, w.cp, w.bp};
    WingGeometry g;
    g.normal = fit;
    for (int v = 0; v < 6; ++v) {
      g.outline[static_cast<std::size_t>(v)] = {order[v].x, order[v].y};
    }
    out.push_back(g);
  }
  return out;
}

inline std::vector<WingEdge> wing_edge_births(
    const std::vector<WingVertex>& pts, double q, double theta,
    double max_eps = kWingInf) {
  const int n = static_cast<int>(pts.size());
  std::vector<WingEdge> edges;
  edges.reserve(static_cast<std::size_t>(n) * static_cast<std::size_t>(n) / 2);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const double b = wing_pair_birth(pts[static_cast<std::size_t>(i)],
                                       pts[static_cast<std::size_t>(j)], q,
                                       theta);
      if (std::isfinite(b) && b <= max_eps) {
        edges.push_back({i, j, b});
      }
    }
  }
  return edges;
}

// Flag (Rips-type) expansion of the wing edge-weight stream. Filtration of
// a simplex is the max pairwise birth (Eq. 3.8). Native tests use this;
// the WASM path hands the same edges to the Rust core's flag builder
// (rust/tda-core/src/complex/flag.rs), which is the same clique completion.
inline std::vector<WingSimplex> wing_complex(
    const std::vector<double>& points_xy, double q, double theta,
    const std::vector<double>& normals_or_k, int max_simplex_dimension,
    double max_eps = kWingInf) {
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "wing_complex: max_simplex_dimension must be non-negative");
  }
  if (!(max_eps > 0.0)) {
    throw std::invalid_argument("wing_complex: max_eps must be positive");
  }
  const auto pts = resolve_wing_vertices(points_xy, normals_or_k);
  const int n = static_cast<int>(pts.size());
  std::vector<WingSimplex> result;
  result.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) result.push_back({{i}, 0.0});
  if (max_simplex_dimension == 0 || n < 2) return result;

  const auto edges = wing_edge_births(pts, q, theta, max_eps);
  std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));
  std::vector<std::vector<double>> birth(
      static_cast<std::size_t>(n),
      std::vector<double>(static_cast<std::size_t>(n), kWingInf));
  for (const auto& e : edges) {
    result.push_back({{e.i, e.j}, e.birth});
    nbr[static_cast<std::size_t>(e.i)].push_back(e.j);
    birth[static_cast<std::size_t>(e.i)][static_cast<std::size_t>(e.j)] = e.birth;
    birth[static_cast<std::size_t>(e.j)][static_cast<std::size_t>(e.i)] = e.birth;
  }
  for (int i = 0; i < n; ++i) {
    std::sort(nbr[static_cast<std::size_t>(i)].begin(),
              nbr[static_cast<std::size_t>(i)].end());
  }
  if (max_simplex_dimension == 1) return result;

  std::vector<WingSimplex> frontier;
  for (const auto& e : edges) frontier.push_back({{e.i, e.j}, e.birth});
  for (int d = 2; d <= max_simplex_dimension && !frontier.empty(); ++d) {
    std::vector<WingSimplex> next;
    for (const auto& s : frontier) {
      std::vector<int> cand = nbr[static_cast<std::size_t>(s.vertices.back())];
      for (std::size_t vi = 0; vi + 1 < s.vertices.size() && !cand.empty();
           ++vi) {
        const auto& list = nbr[static_cast<std::size_t>(s.vertices[vi])];
        std::vector<int> merged;
        std::set_intersection(cand.begin(), cand.end(), list.begin(),
                              list.end(), std::back_inserter(merged));
        cand.swap(merged);
      }
      for (int v : cand) {
        double filt = s.filtration;
        for (int u : s.vertices) {
          filt = std::max(filt, birth[static_cast<std::size_t>(u)]
                                    [static_cast<std::size_t>(v)]);
        }
        if (filt <= max_eps) {
          auto vs = s.vertices;
          vs.push_back(v);
          next.push_back({std::move(vs), filt});
        }
      }
    }
    for (const auto& s : next) result.push_back(s);
    frontier.swap(next);
  }
  return result;
}

}  // namespace tdageom
