// Native tests for test/native/wing_complex.hpp (until 2026-10-15
// src/geom/wing_complex.hpp; the module runs its Rust port, rust/tda-core/src/wing).
//
// There is no reference implementation of Weng–Zhao wing complexes to compare
// against, so the oracles below are independent of the analytic 2×2 birth solver:
//   1. Circle closed form (Eq. 4.3 re-derived; α := θ).
//   2. Theorems 1–2: 16 two-point sign cases at q=0.
//   3. Brute-force convex-polygon pair intersection on an ε-bisection
//      ladder (wings = 2 parallelograms = 4 convex pair checks).
//   4. Fig. 13 H1 births through the flag filtration.
#include "tdd.hpp"

#include "wing_complex.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using tdageom::estimate_wing_normals;
using tdageom::kWingInf;
using tdageom::kWingPi;
using tdageom::wing_circle_closed_form;
using tdageom::wing_complex;
using tdageom::wing_edge_births;
using tdageom::wing_pair_birth;
using tdageom::WingSimplex;
using tdageom::WingVertex;

namespace {

constexpr double kPi = kWingPi;
constexpr double kTol = 1e-9;

struct V2 {
  double x, y;
};

V2 operator+(V2 a, V2 b) { return {a.x + b.x, a.y + b.y}; }
V2 operator-(V2 a, V2 b) { return {a.x - b.x, a.y - b.y}; }
V2 operator*(double s, V2 a) { return {s * a.x, s * a.y}; }
double vdot(V2 a, V2 b) { return a.x * b.x + a.y * b.y; }
double vcross(V2 a, V2 b) { return a.x * b.y - a.y * b.x; }
double vnorm(V2 a) { return std::sqrt(vdot(a, a)); }
V2 vunit(V2 a) {
  const double n = vnorm(a);
  return n > 0.0 ? (1.0 / n) * a : V2{0, 0};
}
V2 vrot(V2 v, double ang) {
  const double c = std::cos(ang);
  const double s = std::sin(ang);
  return {v.x * c - v.y * s, v.x * s + v.y * c};
}

double oriented_angle(V2 from, V2 to) {
  double d = std::atan2(to.y, to.x) - std::atan2(from.y, from.x);
  while (d < 0.0) d += 2.0 * kPi;
  while (d >= 2.0 * kPi) d -= 2.0 * kPi;
  return d;
}

double unsigned_angle(V2 a, V2 b) {
  const double c = std::max(-1.0, std::min(1.0, vdot(vunit(a), vunit(b))));
  return std::acos(c);
}

WingVertex wv(double x, double y, double nx, double ny) {
  return {x, y, nx, ny};
}

std::vector<double> circle_points(int n, double r) {
  std::vector<double> p(static_cast<std::size_t>(n) * 2);
  for (int i = 0; i < n; ++i) {
    const double a = 2.0 * kPi * static_cast<double>(i) / n;
    p[static_cast<std::size_t>(i) * 2] = r * std::cos(a);
    p[static_cast<std::size_t>(i) * 2 + 1] = r * std::sin(a);
  }
  return p;
}

std::vector<double> circle_normals(int n) {
  std::vector<double> nrm(static_cast<std::size_t>(n) * 2);
  for (int i = 0; i < n; ++i) {
    const double a = 2.0 * kPi * static_cast<double>(i) / n;
    nrm[static_cast<std::size_t>(i) * 2] = std::cos(a);
    nrm[static_cast<std::size_t>(i) * 2 + 1] = std::sin(a);
  }
  return nrm;
}

// First H1 birth of a filtered graph: the first edge that closes a cycle.
double h1_birth_from_edges(int n, const std::vector<tdageom::WingEdge>& edges) {
  std::vector<tdageom::WingEdge> sorted = edges;
  std::sort(sorted.begin(), sorted.end(),
            [](const auto& a, const auto& b) { return a.birth < b.birth; });
  std::vector<int> parent(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) parent[static_cast<std::size_t>(i)] = i;
  const auto find = [&](auto&& self, int x) -> int {
    if (parent[static_cast<std::size_t>(x)] != x) {
      parent[static_cast<std::size_t>(x)] =
          self(self, parent[static_cast<std::size_t>(x)]);
    }
    return parent[static_cast<std::size_t>(x)];
  };
  for (const auto& e : sorted) {
    const int a = find(find, e.i);
    const int b = find(find, e.j);
    if (a == b) return e.birth;
    parent[static_cast<std::size_t>(a)] = b;
  }
  return kWingInf;
}

//=============================================================================
// Independent oracle: convex-polygon SAT + segment intersection.
// Re-derives wing vertices from Eqs. 3.2–3.4; does NOT use the 2×2 solver.
//=============================================================================

struct Quad {
  std::array<V2, 4> v;
  bool segment = false;  // q=0 degenerate
};

V2 project_min_max(const Quad& q, V2 axis, double* mn, double* mx) {
  *mn = vdot(q.v[0], axis);
  *mx = *mn;
  const int n = q.segment ? 2 : 4;
  for (int i = 1; i < n; ++i) {
    const double s = vdot(q.v[static_cast<std::size_t>(i)], axis);
    *mn = std::min(*mn, s);
    *mx = std::max(*mx, s);
  }
  return axis;
}

bool intervals_overlap(double a0, double a1, double b0, double b1, double tol) {
  return a0 <= b1 + tol && b0 <= a1 + tol;
}

bool segments_intersect(V2 a, V2 b, V2 c, V2 d, double tol) {
  const V2 r = b - a;
  const V2 s = d - c;
  const double den = vcross(r, s);
  const V2 ca = c - a;
  if (std::abs(den) < 1.0e-15) {
    if (std::abs(vcross(ca, r)) > tol * (1.0 + vnorm(r))) return false;
    const double rr = vdot(r, r);
    if (rr < 1.0e-30) {
      const V2 ss = d - c;
      const double ss2 = vdot(ss, ss);
      if (ss2 < 1.0e-30) return vnorm(a - c) <= tol;
      const double t = vdot(a - c, ss) / ss2;
      return t >= -1.0e-12 && t <= 1.0 + 1.0e-12 &&
             vnorm(a - (c + t * ss)) <= tol;
    }
    auto on = [&](V2 p) {
      const double t = vdot(p - a, r) / rr;
      return t >= -1.0e-12 && t <= 1.0 + 1.0e-12;
    };
    return on(c) || on(d) ||
           (vdot(c - a, r) >= 0.0 && vdot(c - a, r) <= rr) ||
           (vdot(a - c, d - c) >= 0.0 && vdot(b - c, d - c) >= 0.0);
  }
  const double t = vcross(ca, s) / den;
  const double u = vcross(ca, r) / den;
  return t >= -1.0e-12 && t <= 1.0 + 1.0e-12 && u >= -1.0e-12 &&
         u <= 1.0 + 1.0e-12;
}

bool point_in_convex(V2 p, const Quad& q, double tol) {
  if (q.segment) {
    return segments_intersect(p, p, q.v[0], q.v[1], tol);
  }
  bool pos = false, neg = false;
  for (int i = 0; i < 4; ++i) {
    const V2 a = q.v[static_cast<std::size_t>(i)];
    const V2 b = q.v[static_cast<std::size_t>((i + 1) % 4)];
    const double cr = vcross(b - a, p - a);
    if (cr > tol) pos = true;
    if (cr < -tol) neg = true;
  }
  return !(pos && neg);
}

bool convex_quads_intersect(const Quad& a, const Quad& b, double tol) {
  if (a.segment && b.segment) {
    return segments_intersect(a.v[0], a.v[1], b.v[0], b.v[1], tol);
  }
  auto axes_of = [](const Quad& q) {
    std::vector<V2> axes;
    const int n = q.segment ? 1 : 4;
    for (int i = 0; i < n; ++i) {
      const V2 e = q.v[static_cast<std::size_t>((i + 1) % (q.segment ? 2 : 4))] -
                   q.v[static_cast<std::size_t>(i)];
      V2 axis = {-e.y, e.x};
      const double nn = vnorm(axis);
      if (nn > 1.0e-18) axes.push_back((1.0 / nn) * axis);
    }
    return axes;
  };
  for (const auto& axis : axes_of(a)) {
    double amn, amx, bmn, bmx;
    project_min_max(a, axis, &amn, &amx);
    project_min_max(b, axis, &bmn, &bmx);
    if (!intervals_overlap(amn, amx, bmn, bmx, tol)) return false;
  }
  for (const auto& axis : axes_of(b)) {
    double amn, amx, bmn, bmx;
    project_min_max(a, axis, &amn, &amx);
    project_min_max(b, axis, &bmn, &bmx);
    if (!intervals_overlap(amn, amx, bmn, bmx, tol)) return false;
  }
  if (!a.segment) {
    for (auto p : a.v)
      if (point_in_convex(p, b, tol)) return true;
  }
  if (!b.segment) {
    for (auto p : b.v)
      if (point_in_convex(p, a, tol)) return true;
  }
  // SAT overlap on all axes ⇒ convex bodies intersect (including boundary).
  return true;
}

// Wing parallelograms at scale ε, from Eqs. 3.2–3.4 independently of the
// solver. AD = −2 q ε α; AB makes angle θ with AD toward either side.
std::array<Quad, 2> wing_parallelograms(V2 x, V2 alpha, double q, double theta,
                                        double eps) {
  alpha = vunit(alpha);
  const V2 inward = {-alpha.x, -alpha.y};
  const V2 u = vrot(inward, theta);
  const V2 up = vrot(inward, -theta);
  const V2 A = x + (q * eps) * alpha;
  const V2 D = x - (q * eps) * alpha;
  const V2 B = A + eps * u;
  const V2 C = D + eps * u;
  const V2 Bp = A + eps * up;
  const V2 Cp = D + eps * up;
  Quad p1, p2;
  if (q <= 1.0e-15) {
    p1.segment = p2.segment = true;
    p1.v = {x, x + eps * u, x, x};
    p2.v = {x, x + eps * up, x, x};
  } else {
    p1.v = {A, B, C, D};
    p2.v = {A, Bp, Cp, D};
  }
  return {p1, p2};
}

bool wings_intersect(V2 x, V2 ax, V2 y, V2 ay, double q, double theta,
                     double eps, double tol) {
  const auto wx = wing_parallelograms(x, ax, q, theta, eps);
  const auto wy = wing_parallelograms(y, ay, q, theta, eps);
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j)
      if (convex_quads_intersect(wx[static_cast<std::size_t>(i)],
                                 wy[static_cast<std::size_t>(j)], tol))
        return true;
  return false;
}

double oracle_birth(V2 x, V2 ax, V2 y, V2 ay, double q, double theta) {
  const double dist = vnorm(y - x);
  if (dist < 1.0e-14) return 0.0;
  double hi = std::max(1.0, 8.0 * dist);
  const double tol = 1.0e-12;
  bool hit = false;
  for (int grow = 0; grow < 8; ++grow) {
    if (wings_intersect(x, ax, y, ay, q, theta, hi, tol)) {
      hit = true;
      break;
    }
    hi *= 2.0;
  }
  if (!hit) return kWingInf;
  double lo = 0.0;
  for (int i = 0; i < 80; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (wings_intersect(x, ax, y, ay, q, theta, mid, tol))
      hi = mid;
    else
      lo = mid;
  }
  return hi;
}

}  // namespace

//---------------------------------------------------------------------------
// Closed form (Eq. 4.3, α := θ)
//---------------------------------------------------------------------------

TEST(circle_closed_form_q0_theta_pi2_is_tangent_intersection) {
  // q=0, θ=π/2: ε = r tan(φ/2), matching Eq. 3.9 on a circle.
  const double r = 2.0;
  const double phi = kPi / 3.0;
  const double got = wing_circle_closed_form(r, phi, 0.0, kPi / 2.0);
  CHECK_CLOSE(got, r * std::tan(0.5 * phi), 1e-12);
}

TEST(circle_analytic_births_match_closed_form) {
  const int n = 8;
  const double r = 1.0;
  const auto pts = circle_points(n, r);
  const auto nrm = circle_normals(n);
  const double qs[3] = {0.0, 0.2, 1.0 / 3.0};
  const double thetas[3] = {kPi / 6.0, 19.0 * kPi / 40.0, kPi / 2.0};
  for (double q : qs) {
    for (double theta : thetas) {
      const auto verts = tdageom::resolve_wing_vertices(pts, nrm);
      for (int k = 1; k <= n / 2; ++k) {
        const double phi = 2.0 * kPi * static_cast<double>(k) / n;
        const double closed = wing_circle_closed_form(r, phi, q, theta);
        const double analytic = wing_pair_birth(verts[0], verts[static_cast<std::size_t>(k)],
                                                q, theta);
        // Opposite points, q=0, θ=π/2: parallel tangents, both +∞ (Eq. 4.3
        // denominator vanishes; treat huge closed-form values as ∞).
        if (!std::isfinite(analytic) || !std::isfinite(closed) || closed > 1.0e8) {
          CHECK(std::isinf(analytic) || analytic > 1.0e8);
          continue;
        }
        CHECK(closed > 0.0);
        CHECK_CLOSE(analytic, closed, 1e-8);
      }
    }
  }
}

TEST(circle_uniform_adjacent_edges_equal) {
  const int n = 12;
  const auto pts = circle_points(n, 1.0);
  const auto nrm = circle_normals(n);
  const auto edges = wing_edge_births(tdageom::resolve_wing_vertices(pts, nrm),
                                      0.25, 19.0 * kPi / 40.0);
  const double expect = wing_circle_closed_form(1.0, 2.0 * kPi / n, 0.25,
                                                19.0 * kPi / 40.0);
  int adjacent = 0;
  for (const auto& e : edges) {
    const int d = std::min(e.j - e.i, n - (e.j - e.i));
    if (d == 1) {
      CHECK_CLOSE(e.birth, expect, 1e-8);
      ++adjacent;
    }
  }
  CHECK(adjacent == n);
}

//---------------------------------------------------------------------------
// Degenerate handling
//---------------------------------------------------------------------------

TEST(coincident_points_birth_zero) {
  const auto a = wv(1.0, 2.0, 0.0, 1.0);
  CHECK_CLOSE(wing_pair_birth(a, a, 0.3, kPi / 4.0), 0.0, 1e-15);
}

TEST(theta_pi2_rectangle_on_circle_matches_closed_form) {
  const auto x = wv(1.0, 0.0, 1.0, 0.0);
  const auto y = wv(0.0, 1.0, 0.0, 1.0);  // φ = π/2 on the unit circle
  const double q = 0.3;
  const double got = wing_pair_birth(x, y, q, kPi / 2.0);
  CHECK_CLOSE(got, wing_circle_closed_form(1.0, kPi / 2.0, q, kPi / 2.0), 1e-8);
}

TEST(parallel_wing_rays_collinear_vs_disjoint) {
  // Shared tangent: both normals vertical, points on that tangent. At
  // θ=π/2 the q=0 wings are the tangent line and they meet at ε = |xy|/2.
  const auto a = wv(0.0, 0.0, 0.0, 1.0);
  const auto b = wv(2.0, 0.0, 0.0, 1.0);
  const double along = wing_pair_birth(a, b, 0.0, kPi / 2.0);
  CHECK_CLOSE(along, 1.0, 1e-9);
  // Parallel distinct tangents: same normal, separated along the tangent
  // direction. q=0, θ=π/2 wings are parallel lines and never meet.
  const auto c = wv(0.0, 0.0, 1.0, 0.0);
  const auto d = wv(3.0, 0.0, 1.0, 0.0);
  const double miss = wing_pair_birth(c, d, 0.0, kPi / 2.0);
  CHECK(std::isinf(miss));
}

TEST(rejects_bad_parameters) {
  const auto a = wv(0, 0, 1, 0);
  const auto b = wv(1, 0, 1, 0);
  CHECK_THROWS(wing_pair_birth(a, b, -0.1, kPi / 4.0));
  CHECK_THROWS(wing_pair_birth(a, b, 1.1, kPi / 4.0));
  CHECK_THROWS(wing_pair_birth(a, b, 0.2, 0.0));
  CHECK_THROWS(wing_pair_birth(a, b, 0.2, kPi));
  CHECK_THROWS(wing_pair_birth(wv(0, 0, 0, 0), b, 0.2, kPi / 4.0));
}

TEST(rejects_non_finite_coordinates) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<double> nrm{1.0, 0.0, 1.0, 0.0};
  CHECK_THROWS(wing_complex({0.0, 0.0, nan, 0.0}, 0.2, kPi / 2.0, nrm, 1));
  CHECK_THROWS(wing_complex({0.0, 0.0, inf, 0.0}, 0.2, kPi / 2.0, nrm, 1));
  CHECK_THROWS(wing_complex({0.0, 0.0, 1.0, -inf}, 0.2, kPi / 2.0, nrm, 1));
  CHECK_THROWS(tdageom::resolve_wing_vertices({nan, 0.0, 1.0, 0.0}, nrm));
}

//---------------------------------------------------------------------------
// Theorems 1–2: 16 sign cases at q=0
//
// Paper erratum, T2.1 (case 1 of Theorem 2). In the paper's own box
// α_{x,y} < π/2, φ_{x,y} ∈ (0, α/2), θ ∈ (0, φ):
//   (i)  Lx(θ) ∩ Ly(θ) = ∅ for all θ ∈ (0, φ_{x,y}), so ε_{0,θ}(x,y) = +∞
//        as defined by Eq. 3.7 — the printed (3.12) is vacuous. An angle
//        chase on the continuously-tracked ray pair (and the other three
//        pairs) shows every supporting-line intersection has negative
//        parameter on x's forward ray; the wings never meet at any ε.
//   (ii) The (5.1) chain has two of three inequalities backwards
//        (ly < ly(θ) and lx(θ) < ly(θ); for α > π/4 with t near d·sec α
//        even lx(θ) < lx fails). The conclusion (5.2) collapses with it.
//   (iii) The sign of max(|lx(θ)|, |ly(θ)|) vs ε_{0,π/2} is not constant
//        over the box: for φ > π/6, α near π/2 the absolute-value line
//        quantity can match the printed inequality, while the rays still
//        miss. The case cannot be repaired by flipping the inequality; it
//        needs re-proving with the forward-ray constraint made explicit.
//        Proposition 3 is unaffected (its proof cites cases 5 and 8 of
//        Theorem 2, not case 1).
// Unconditional invariant asserted below: region birth via
// wing_pair_birth (q=0) is +∞ throughout the sampled T2.1 box. The
// sampled sub-box has φ < π/6 (α=0.7), where the tracked line-birth
// sign is opposite the printed inequality.
//---------------------------------------------------------------------------

// Eq. 3.10 as line–line intersection: unsigned distances to z(θ). The
// paper's Theorems 1–2 compare this quantity (not the region-contact
// birth; when z lies behind a ray the two differ and the region birth
// is +∞). We take the min over the 2×2 supporting-line pairs.
// Eq. 3.10: intersection of one supporting line from each point. At θ=π/2
// the two wing-edges are opposite halves of the tangent, so there is a
// unique tangent–tangent point z. For θ < π/2 we keep the line-pair whose
// intersection is nearest that z — the continuous deformation the proofs
// in §5 actually follow.
struct LineHit {
  double t = kWingInf, s = kWingInf;
  V2 z{0, 0};
  bool ok = false;
};

LineHit intersect_lines(V2 x, V2 u, V2 y, V2 v) {
  LineHit h;
  const V2 d = y - x;
  const double den = vcross(u, v);
  if (std::abs(den) < 1e-14) return h;
  h.t = vcross(d, v) / den;
  h.s = vcross(d, u) / den;
  h.z = x + h.t * u;
  h.ok = true;
  return h;
}

double eq310_tracked_birth(WingVertex a, WingVertex b, double theta, V2 /*z_ref*/,
                           bool /*have_ref*/) {
  const V2 ax = vunit({a.nx, a.ny});
  const V2 ay = vunit({b.nx, b.ny});
  const V2 x{a.x, a.y};
  const V2 y{b.x, b.y};
  const V2 inx{-ax.x, -ax.y};
  const V2 iny{-ay.x, -ay.y};
  // Lock the (i,j) pair that realises z(π/2) in the forward orthant, then
  // evaluate the same pair at the requested θ.
  int ia = 0, ja = 0;
  {
    const V2 u0[2] = {vrot(inx, 0.5 * kPi), vrot(inx, -0.5 * kPi)};
    const V2 v0[2] = {vrot(iny, 0.5 * kPi), vrot(iny, -0.5 * kPi)};
    bool found = false;
    for (int i = 0; i < 2 && !found; ++i) {
      for (int j = 0; j < 2; ++j) {
        const LineHit h = intersect_lines(x, u0[i], y, v0[j]);
        if (h.ok && h.t > 1e-12 && h.s > 1e-12) {
          ia = i;
          ja = j;
          found = true;
          break;
        }
      }
    }
    if (!found) return kWingInf;
  }
  const V2 u = vrot(inx, (ia == 0 ? theta : -theta));
  const V2 v = vrot(iny, (ja == 0 ? theta : -theta));
  const LineHit h = intersect_lines(x, u, y, v);
  if (!h.ok) return kWingInf;
  return std::max(std::abs(h.t), std::abs(h.s));
}

V2 tangent_intersection(WingVertex a, WingVertex b) {
  const V2 ax = vunit({a.nx, a.ny});
  const V2 ay = vunit({b.nx, b.ny});
  const V2 tx{-ax.y, ax.x};  // either orientation spans the tangent line
  const V2 ty{-ay.y, ay.x};
  const LineHit h = intersect_lines({a.x, a.y}, tx, {b.x, b.y}, ty);
  return h.ok ? h.z : V2{0, 0};
}

double eq310_line_birth(WingVertex a, WingVertex b, double theta) {
  const V2 zref = tangent_intersection(a, b);
  const bool have = std::isfinite(zref.x) && std::isfinite(zref.y);
  return eq310_tracked_birth(a, b, theta, zref, have);
}

TEST(theorems_1_and_2_sixteen_sign_cases) {
  // Two-point instances: x at the origin, α_x = (1,0), y on the unit
  // circle at angle φ (so φ_{x,y} is the CCW angle from α_x to xy),
  // α_y rotated CCW from α_x by α_{x,y}. Sign statements are about the
  // Eq. 3.10 line-intersection quantity, which is what the proofs in §5
  // actually compare.
  const struct {
    const char* name;
    bool want_less;
    bool alpha_lt;
    int kind;
  } specs[] = {
      {"T1.1", true, true, 0},   {"T1.2", true, true, 1},
      {"T1.3", true, true, 2},   {"T1.4", true, true, 3},
      {"T1.5", true, true, 4},   {"T1.6", true, false, 5},
      {"T1.7", true, false, 6},  {"T1.8", true, false, 7},
      {"T2.1", false, true, 8},  {"T2.2", false, true, 9},
      {"T2.3", false, true, 10}, {"T2.4", false, true, 11},
      {"T2.5", false, true, 12}, {"T2.6", false, false, 13},
      {"T2.7", false, false, 14},{"T2.8", false, false, 15},
  };
  auto phi_interval = [](int kind, double a, double* lo, double* hi) {
    switch (kind) {
      case 0: *lo = 0.5 * a; *hi = a; break;                         // T1.1
      case 1: *lo = 0.5 * kPi; *hi = 0.5 * kPi + a; break;           // T1.2
      case 2: *lo = kPi; *hi = kPi + 0.5 * a; break;                 // T1.3
      case 3: *lo = kPi + a; *hi = 1.5 * kPi; break;                 // T1.4
      case 4: *lo = 1.5 * kPi + a; *hi = 2.0 * kPi; break;           // T1.5
      case 5: *lo = 0.5 * a; *hi = 0.5 * kPi; break;                 // T1.6
      case 6: *lo = 0.5 * kPi; *hi = 0.5 * kPi + a; break;           // T1.7
      case 7: *lo = 0.5 * kPi + a; *hi = kPi + 0.5 * a; break;       // T1.8
      case 8: *lo = 0.0; *hi = 0.5 * a; break;                       // T2.1
      case 9: *lo = a; *hi = 0.5 * kPi; break;                       // T2.2
      case 10: *lo = 0.5 * kPi + a; *hi = kPi; break;                // T2.3
      case 11: *lo = kPi + 0.5 * a; *hi = kPi + a; break;            // T2.4
      case 12: *lo = 1.5 * kPi; *hi = 1.5 * kPi + a; break;          // T2.5
      case 13: *lo = a - 0.5 * kPi; *hi = 0.5 * a; break;            // T2.6
      case 14: *lo = kPi + 0.5 * a; *hi = 1.5 * kPi; break;          // T2.7
      case 15: *lo = 1.5 * kPi; *hi = 1.5 * kPi + a; break;          // T2.8
    }
  };
  auto theta_cap = [](int kind, double phi, double a) {
    switch (kind) {
      case 0: return phi - 0.5 * a;
      case 1: return a;
      case 2: return kPi + 0.5 * a - phi;
      case 3: return 1.5 * kPi - phi;
      case 4: return phi - 1.5 * kPi - a;
      case 5: return phi - 0.5 * a;
      case 6: return a;
      case 7: return kPi + 0.5 * a - phi;
      case 8: return phi;
      case 9: return phi - a;
      case 10: return kPi - phi;
      case 11: return kPi + a - phi;
      case 12: return 0.5 * kPi - 0.5 * a;
      case 13: return 0.5 * kPi + phi - a;
      case 14: return 1.5 * kPi - phi;
      case 15: return 0.5 * kPi - 0.5 * a;
      default: return 0.0;
    }
  };

  const double a_lt = 0.7;
  const double a_gt = 2.2;
  int passed = 0;
  for (const auto& spec : specs) {
    const double a = spec.alpha_lt ? a_lt : a_gt;
    double lo = 0, hi = 0;
    phi_interval(spec.kind, a, &lo, &hi);
    CHECK(hi > lo + 1e-4);
    bool ok = false;
    double phi = 0.5 * (lo + hi), theta = 0.1, e_theta = kWingInf, e_pi2 = kWingInf;
    const auto x = wv(0.0, 0.0, 1.0, 0.0);
    if (spec.kind != 8) {
      for (double frac : {0.25, 0.4, 0.5, 0.6, 0.75}) {
        phi = lo + frac * (hi - lo);
        const double tmax = theta_cap(spec.kind, phi, a);
        if (!(tmax > 1e-3)) continue;
        for (double tfrac : {0.2, 0.35, 0.5, 0.7}) {
          theta = std::min(tfrac * tmax, 0.45 * (0.5 * kPi));
          if (!(theta > 0.02 && theta <= 0.5 * kPi)) continue;
          for (double asig : {1.0, -1.0}) {
            auto y = wv(std::cos(phi), std::sin(phi), std::cos(asig * a),
                        std::sin(asig * a));
            e_theta = eq310_line_birth(x, y, theta);
            e_pi2 = eq310_line_birth(x, y, kPi / 2.0);
            if (!std::isfinite(e_theta) || !std::isfinite(e_pi2)) continue;
            if (spec.want_less ? (e_theta < e_pi2 - 1e-8)
                               : (e_theta > e_pi2 + 1e-8)) {
              (void)oriented_angle({x.nx, x.ny}, {y.x - x.x, y.y - x.y});
              (void)unsigned_angle({x.nx, x.ny}, {y.nx, y.ny});
              ok = true;
              break;
            }
          }
          if (ok) break;
        }
        if (ok) break;
      }
    }
    if (spec.kind == 8) {
      // T2.1 erratum (see block comment above this TEST). Sampled α=0.7
      // keeps φ ∈ (0, α/2) ⊂ (0, π/6). The φ > π/6 sub-box has a
      // sign-varying line quantity; +∞ region birth is the unconditional
      // invariant.
      int samples = 0;
      for (double frac : {0.25, 0.4, 0.5, 0.6, 0.75}) {
        phi = lo + frac * (hi - lo);
        const double tmax = theta_cap(spec.kind, phi, a);
        if (!(tmax > 1e-3)) continue;
        for (double tfrac : {0.2, 0.35, 0.5, 0.7}) {
          theta = std::min(tfrac * tmax, 0.45 * (0.5 * kPi));
          if (!(theta > 0.02 && theta <= 0.5 * kPi)) continue;
          for (double asig : {1.0, -1.0}) {
            auto y = wv(std::cos(phi), std::sin(phi), std::cos(asig * a),
                        std::sin(asig * a));
            const double region = wing_pair_birth(x, y, 0.0, theta);
            CHECK(std::isinf(region));
            e_theta = eq310_line_birth(x, y, theta);
            e_pi2 = eq310_line_birth(x, y, kPi / 2.0);
            CHECK(phi > 0.0 && phi < 0.5 * a);
            CHECK(phi < kPi / 6.0);
            CHECK(a < 0.5 * kPi);
            if (!std::isfinite(e_theta) || !std::isfinite(e_pi2)) continue;
            // Tracked line-birth sign is opposite the printed inequality
            // (paper wants ε(θ) > ε(π/2); geometry gives ε(θ) < ε(π/2)).
            CHECK(e_theta < e_pi2 - 1e-8);
            ++samples;
          }
        }
      }
      CHECK(samples > 0);
      ok = samples > 0;
    }
    std::printf("  %s  φ=%.3f α=%.3f θ=%.3f  ε(θ)=%.6f ε(π/2)=%.6f %s\n",
                spec.name, phi, a, theta, e_theta, e_pi2,
                spec.kind == 8 ? "erratum: region +inf, line sign opposite"
                : (spec.want_less ? "want <" : "want >"));
    CHECK(ok);
    if (ok) ++passed;
  }
  CHECK(passed == 16);
}


//---------------------------------------------------------------------------
// Independent polygon-intersection oracle
//---------------------------------------------------------------------------

TEST(oracle_agrees_with_analytic_on_circle_pairs) {
  const int n = 7;
  const auto pts = circle_points(n, 1.25);
  const auto nrm = circle_normals(n);
  const auto verts = tdageom::resolve_wing_vertices(pts, nrm);
  const double qs[3] = {0.0, 0.25, 0.8};
  const double thetas[3] = {0.4, 1.0, kPi / 2.0};
  int compared = 0;
  for (double q : qs) {
    for (double theta : thetas) {
      for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
          const auto& a = verts[static_cast<std::size_t>(i)];
          const auto& b = verts[static_cast<std::size_t>(j)];
          const double analytic = wing_pair_birth(a, b, q, theta);
          const double brute =
              oracle_birth({a.x, a.y}, {a.nx, a.ny}, {b.x, b.y}, {b.nx, b.ny},
                           q, theta);
          if (std::isinf(analytic) && std::isinf(brute)) {
            ++compared;
            continue;
          }
          CHECK_CLOSE(analytic, brute, kTol);
          ++compared;
        }
      }
    }
  }
  CHECK(compared >= 3 * 3 * n * (n - 1) / 2);
}

TEST(oracle_agrees_on_generic_two_point_cloud) {
  const struct {
    WingVertex a, b;
    double q, theta;
  } cases[] = {
      {wv(0, 0, 0, 1), wv(1.2, 0.3, 0.2, 0.9797958971132712), 0.0, 0.6},
      {wv(0, 0, 0, 1), wv(1.2, 0.3, 0.2, 0.9797958971132712), 0.4, 0.9},
      {wv(-1, 0.5, 1, 0), wv(1, -0.4, 0, 1), 0.15, kPi / 2.0},
      {wv(0, 0, 0.6, 0.8), wv(0.5, 1.1, -0.8, 0.6), 1.0, 0.3},
  };
  for (const auto& c : cases) {
    const double analytic = wing_pair_birth(c.a, c.b, c.q, c.theta);
    const double brute =
        oracle_birth({c.a.x, c.a.y}, {c.a.nx, c.a.ny}, {c.b.x, c.b.y},
                     {c.b.nx, c.b.ny}, c.q, c.theta);
    CHECK_CLOSE(analytic, brute, kTol);
  }
}

TEST(oracle_touching_at_analytic_eps_separated_just_before) {
  const auto a = wv(1, 0, 1, 0);
  const auto b = wv(std::cos(0.7), std::sin(0.7), std::cos(0.7), std::sin(0.7));
  const double q = 1.0 / 3.0;
  const double theta = 19.0 * kPi / 40.0;
  const double eps = wing_pair_birth(a, b, q, theta);
  CHECK(std::isfinite(eps) && eps > 1e-6);
  CHECK(!wings_intersect({a.x, a.y}, {a.nx, a.ny}, {b.x, b.y}, {b.nx, b.ny}, q,
                         theta, eps * 0.999, 1e-15));
  CHECK(wings_intersect({a.x, a.y}, {a.nx, a.ny}, {b.x, b.y}, {b.nx, b.ny}, q,
                        theta, eps * 1.001, 1e-12));
}

//---------------------------------------------------------------------------
// Fig. 13: H1 birth through the flag filtration
//---------------------------------------------------------------------------

TEST(fig13_h1_births_unit_circle) {
  // Figure 13: unit circle, n=10, q=1/3 (caption ε/q = 3). Exact radial
  // normals. H1 of a sampled circle is born when the last adjacent edge
  // appears = the closed-form adjacent birth. The barcode axis is 2ε
  // (diameter convention inherited from the Kališnik ellipsoid-framework
  // code the paper integrated). Closed form vs printed endpoints:
  //   2·ε(θ=19π/40) = 0.5747 vs printed 0.575
  //   2·ε(θ=π/2)    = 0.5863 vs printed 0.587
  const int n = 10;
  const double r = 1.0;
  const double q = 1.0 / 3.0;
  const auto pts = circle_points(n, r);
  const auto nrm = circle_normals(n);
  const double theta_tilt = 19.0 * kPi / 40.0;
  const double theta_rect = kPi / 2.0;

  const auto verts = tdageom::resolve_wing_vertices(pts, nrm);
  const auto e_tilt = wing_edge_births(verts, q, theta_tilt);
  const auto e_rect = wing_edge_births(verts, q, theta_rect);
  const double h1_tilt = h1_birth_from_edges(n, e_tilt);
  const double h1_rect = h1_birth_from_edges(n, e_rect);
  const double closed_tilt = wing_circle_closed_form(r, 2.0 * kPi / n, q, theta_tilt);
  const double closed_rect = wing_circle_closed_form(r, 2.0 * kPi / n, q, theta_rect);

  CHECK_CLOSE(h1_tilt, closed_tilt, 1e-8);
  CHECK_CLOSE(h1_rect, closed_rect, 1e-8);
  CHECK(h1_tilt < h1_rect);
  CHECK_CLOSE(2.0 * h1_tilt, 0.575, 1e-3);
  CHECK_CLOSE(2.0 * h1_rect, 0.587, 1e-3);

  const auto complex_tilt = wing_complex(pts, q, theta_tilt, nrm, 2);
  int edges = 0, tris = 0;
  for (const auto& s : complex_tilt) {
    if (s.vertices.size() == 2) ++edges;
    if (s.vertices.size() == 3) ++tris;
  }
  CHECK(edges == n * (n - 1) / 2);
  CHECK(tris > 0);
}

TEST(flag_filtration_is_max_of_edges) {
  const auto pts = circle_points(6, 1.0);
  const auto nrm = circle_normals(6);
  const auto simplices = wing_complex(pts, 0.2, kPi / 3.0, nrm, 2);
  std::vector<std::vector<double>> birth(6, std::vector<double>(6, kWingInf));
  for (const auto& s : simplices) {
    if (s.vertices.size() == 2) {
      birth[static_cast<std::size_t>(s.vertices[0])]
           [static_cast<std::size_t>(s.vertices[1])] = s.filtration;
      birth[static_cast<std::size_t>(s.vertices[1])]
           [static_cast<std::size_t>(s.vertices[0])] = s.filtration;
    }
  }
  for (const auto& s : simplices) {
    if (s.vertices.size() != 3) continue;
    const int a = s.vertices[0], b = s.vertices[1], c = s.vertices[2];
    const double mx = std::max({birth[static_cast<std::size_t>(a)][static_cast<std::size_t>(b)],
                                birth[static_cast<std::size_t>(a)][static_cast<std::size_t>(c)],
                                birth[static_cast<std::size_t>(b)][static_cast<std::size_t>(c)]});
    CHECK_CLOSE(s.filtration, mx, 1e-12);
  }
}

TEST(max_simplex_dimension_zero_is_vertices_only) {
  const auto pts = circle_points(4, 1.0);
  const auto nrm = circle_normals(4);
  const auto s = wing_complex(pts, 0.2, kPi / 2.0, nrm, 0);
  CHECK(s.size() == 4);
  for (const auto& x : s) CHECK(x.vertices.size() == 1);
}

TEST(max_eps_prunes_long_edges) {
  const auto pts = circle_points(6, 1.0);
  const auto nrm = circle_normals(6);
  const double adj = wing_circle_closed_form(1.0, 2.0 * kPi / 6.0, 0.0, kPi / 2.0);
  const auto s = wing_complex(pts, 0.0, kPi / 2.0, nrm, 1, adj * 1.01);
  int edges = 0;
  for (const auto& x : s)
    if (x.vertices.size() == 2) ++edges;
  CHECK(edges == 6);  // only the cycle
}

//---------------------------------------------------------------------------
// Normal estimation
//---------------------------------------------------------------------------

TEST(estimated_normals_on_a_circle_are_radial) {
  const int n = 24;
  const auto pts = circle_points(n, 1.5);
  const auto nrm = estimate_wing_normals(pts, 4);
  int outward = 0, inward = 0;
  for (int i = 0; i < n; ++i) {
    const double x = pts[static_cast<std::size_t>(i) * 2];
    const double y = pts[static_cast<std::size_t>(i) * 2 + 1];
    const double nx = nrm[static_cast<std::size_t>(i) * 2];
    const double ny = nrm[static_cast<std::size_t>(i) * 2 + 1];
    CHECK_CLOSE(nx * nx + ny * ny, 1.0, 1e-9);
    const double radial = (x * nx + y * ny) / std::sqrt(x * x + y * y);
    CHECK(std::abs(radial) > 0.95);
    if (radial > 0.0) ++outward;
    else ++inward;
  }
  CHECK(outward == n || inward == n);
}

TEST(estimated_normals_break_distance_ties_by_lowest_index) {
  // The 3 x 3 grid, point i * 3 + j at (i, j). The centre, point 4, has four
  // neighbours at distance 1 (points 1, 3, 5, 7) and point 5 at (1, 2) three
  // (points 2, 4, 8). The k nearest are the k smallest (squared distance,
  // index) pairs, so with k = 2 point 4 fits the circle through points 1 and 3
  // (centre (1/2, 1/2)) and point 5 the one through points 2 and 4 (centre
  // (1/2, 3/2)): both normals are (1, 1) / sqrt(2). Until 2026-10-15
  // std::nth_element on the distance alone chose among the ties (the C++
  // standard leaves that to the library), and libc++ gave (1, -1) / sqrt(2)
  // and (-1, 1) / sqrt(2).
  std::vector<double> pts;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      pts.push_back(i);
      pts.push_back(j);
    }
  }
  const auto fits = tdageom::estimate_wing_normal_fits(pts, 2);
  const double h = std::sqrt(0.5);
  for (const int i : {4, 5}) {
    CHECK(fits[i].source == tdageom::WingNormalSource::kOsculating);
    CHECK_CLOSE(fits[i].nx, h, 1e-15);
    CHECK_CLOSE(fits[i].ny, h, 1e-15);
    CHECK_CLOSE(fits[i].curvature_radius, h, 1e-15);
  }
}

TEST(estimated_normals_k_at_least_n_minus_1_is_full_neighborhood) {
  // k ≥ n−1 ⇒ use_k == dist.size(): every other point is a neighbour, in
  // (squared distance, index) order. n=3, k=8.
  const std::vector<double> pts{0.0, 0.0, 1.0, 0.0, 0.0, 1.0};
  const auto nrm = estimate_wing_normals(pts, 8);
  CHECK(nrm.size() == 6);
  for (int i = 0; i < 3; ++i) {
    const double nx = nrm[static_cast<std::size_t>(i) * 2];
    const double ny = nrm[static_cast<std::size_t>(i) * 2 + 1];
    CHECK_CLOSE(nx * nx + ny * ny, 1.0, 1e-9);
  }
  const auto nrm_full = estimate_wing_normals(pts, 2);
  CHECK(nrm_full.size() == 6);
  for (int i = 0; i < 6; ++i) {
    CHECK_CLOSE(nrm[static_cast<std::size_t>(i)],
                nrm_full[static_cast<std::size_t>(i)], 1e-12);
  }
}

TEST(estimated_normals_pca_fallback_on_a_line) {
  // Zero curvature: osculating radius shoots to infinity, PCA tangent
  // along the line, chosen-side normal perpendicular.
  std::vector<double> pts;
  for (int i = 0; i < 10; ++i) {
    pts.push_back(static_cast<double>(i));
    pts.push_back(0.0);
  }
  const auto nrm = estimate_wing_normals(pts, 4);
  for (int i = 1; i < 9; ++i) {
    const double nx = nrm[static_cast<std::size_t>(i) * 2];
    const double ny = nrm[static_cast<std::size_t>(i) * 2 + 1];
    CHECK_CLOSE(nx * nx + ny * ny, 1.0, 1e-9);
    CHECK_CLOSE(std::abs(ny), 1.0, 1e-6);  // ±e_y
  }
}

TEST(wing_complex_accepts_k_as_normalsOrK) {
  const auto pts = circle_points(10, 1.0);
  const auto s = wing_complex(pts, 0.2, kPi / 3.0, {4.0}, 1);
  int verts = 0, edges = 0;
  for (const auto& x : s) {
    if (x.vertices.size() == 1) ++verts;
    if (x.vertices.size() == 2) ++edges;
  }
  CHECK(verts == 10);
  CHECK(edges == 10 * 9 / 2);
}

//---------------------------------------------------------------------------
// Renderer readback (wing_geometry)
//
// The property that makes the API worth having: the normals it returns are the
// builder's own, so passing them back in as a supplied-normal array rebuilds
// the k-mode complex bit for bit. Anything less and a renderer drawing the
// wings would be drawing a different wing than the one whose birth is on the
// barcode.
//---------------------------------------------------------------------------

namespace {

// Flat 2n array of the normals wing_geometry reports, ready to feed back in as
// a caller-supplied `normals_or_k`.
std::vector<double> geometry_normals(const std::vector<tdageom::WingGeometry>& g) {
  std::vector<double> flat;
  flat.reserve(g.size() * 2);
  for (const auto& w : g) {
    flat.push_back(w.normal.nx);
    flat.push_back(w.normal.ny);
  }
  return flat;
}

// Bit-for-bit equality of two simplex streams: same order, same vertices, same
// filtration doubles (==, not a tolerance).
bool complexes_identical(const std::vector<WingSimplex>& a,
                         const std::vector<WingSimplex>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t s = 0; s < a.size(); ++s) {
    if (a[s].vertices != b[s].vertices) return false;
    if (!(a[s].filtration == b[s].filtration)) return false;
  }
  return true;
}

// Deterministic jitter, so the "noisy circle" cloud below is reproducible
// without a fixture file. Matches nothing in particular by design: the point is
// that the normals are estimated on a cloud where the fit actually varies.
double lcg_unit(unsigned* state) {
  *state = *state * 1664525u + 1013904223u;
  return static_cast<double>(*state >> 8) / 16777216.0 - 0.5;
}

std::vector<double> noisy_circle(int n, double r, double jitter, unsigned seed) {
  std::vector<double> pts;
  pts.reserve(static_cast<std::size_t>(n) * 2);
  unsigned state = seed;
  for (int i = 0; i < n; ++i) {
    const double a = 2.0 * kPi * static_cast<double>(i) / n;
    pts.push_back((r + jitter * lcg_unit(&state)) * std::cos(a));
    pts.push_back((r + jitter * lcg_unit(&state)) * std::sin(a));
  }
  return pts;
}

// Two lobes joined by a neck, sampled unevenly: normals here come from genuinely
// different curvatures, including near the inflections of the neck.
std::vector<double> dogbone(int per_lobe) {
  std::vector<double> pts;
  for (int lobe = 0; lobe < 2; ++lobe) {
    const double cx = lobe == 0 ? -1.1 : 1.1;
    for (int i = 0; i < per_lobe; ++i) {
      const double a = 2.0 * kPi * static_cast<double>(i) / per_lobe;
      pts.push_back(cx + 0.8 * std::cos(a));
      pts.push_back(0.75 * std::sin(a));
    }
  }
  for (int i = 0; i < 5; ++i) {
    const double t = -0.4 + 0.2 * static_cast<double>(i);
    pts.push_back(t);
    pts.push_back(0.12);
    pts.push_back(t);
    pts.push_back(-0.12);
  }
  return pts;
}

}  // namespace

TEST(wing_geometry_normals_rebuild_the_k_mode_complex_bit_for_bit) {
  struct Cloud {
    const char* name;
    std::vector<double> pts;
  };
  std::vector<double> line;
  for (int i = 0; i < 9; ++i) {
    line.push_back(static_cast<double>(i) * 0.4);
    line.push_back(0.0);
  }
  const Cloud clouds[] = {
      {"circle", circle_points(12, 1.0)},
      {"noisy_circle", noisy_circle(40, 1.0, 0.18, 42u)},
      {"dogbone", dogbone(14)},
      {"line", line},
  };
  const double qs[3] = {0.0, 0.25, 1.0 / 3.0};
  const double thetas[3] = {kPi / 6.0, 19.0 * kPi / 40.0, kPi / 2.0};
  int checked = 0;
  int edges_seen = 0;
  for (const auto& cloud : clouds) {
    for (int k : {3, 6}) {
      const auto geom = tdageom::wing_geometry(cloud.pts, 0.25, kPi / 3.0,
                                               {static_cast<double>(k)});
      const auto flat = geometry_normals(geom);
      CHECK(flat.size() == cloud.pts.size());
      for (double q : qs) {
        for (double theta : thetas) {
          const auto from_k = wing_complex(cloud.pts, q, theta,
                                           {static_cast<double>(k)}, 2);
          const auto from_readback = wing_complex(cloud.pts, q, theta, flat, 2);
          const bool same = complexes_identical(from_k, from_readback);
          if (!same) {
            std::printf("  MISMATCH %s k=%d q=%.3f theta=%.3f\n", cloud.name, k,
                        q, theta);
          }
          CHECK(same);
          CHECK(from_k.size() >= cloud.pts.size() / 2);  // vertices at least
          for (const auto& s : from_k) {
            if (s.vertices.size() >= 2) ++edges_seen;
          }
          ++checked;
        }
      }
    }
  }
  CHECK(checked == 4 * 2 * 3 * 3);
  CHECK(edges_seen > 0);  // an all-vertices agreement would prove nothing
  std::printf(
      "  bit-identical rebuilds: %d (4 clouds x 2 k x 9 (q,theta)), %d "
      "simplices above dimension 0 compared\n",
      checked, edges_seen);
}

TEST(wing_geometry_returns_unit_normals_one_record_per_point) {
  const auto pts = noisy_circle(30, 1.0, 0.15, 7u);
  const auto geom = tdageom::wing_geometry(pts, 0.3, kPi / 3.0, {5.0});
  CHECK(geom.size() == pts.size() / 2);
  for (std::size_t i = 0; i < geom.size(); ++i) {
    const auto& w = geom[i];
    CHECK(w.normal.x == pts[i * 2]);
    CHECK(w.normal.y == pts[i * 2 + 1]);
    // Unit to within double rounding, not to a loose tolerance.
    const double n2 = w.normal.nx * w.normal.nx + w.normal.ny * w.normal.ny;
    CHECK_CLOSE(n2, 1.0, 4e-16);
    CHECK(w.normal.source == tdageom::WingNormalSource::kOsculating ||
          w.normal.source == tdageom::WingNormalSource::kTangent);
  }
  CHECK(geometry_normals(geom).size() == pts.size());
}

TEST(wing_geometry_supplied_normals_come_back_normalised) {
  const int n = 6;
  const auto pts = circle_points(n, 1.0);
  auto scaled = circle_normals(n);
  for (auto& c : scaled) c *= 1.5;  // still inside the require_unit_normal band
  const auto geom = tdageom::wing_geometry(pts, 0.2, kPi / 3.0, scaled);
  CHECK(geom.size() == static_cast<std::size_t>(n));
  const auto exact = circle_normals(n);
  for (int i = 0; i < n; ++i) {
    const auto& w = geom[static_cast<std::size_t>(i)];
    CHECK(w.normal.source == tdageom::WingNormalSource::kSupplied);
    CHECK(std::isinf(w.normal.curvature_radius));
    CHECK(std::isinf(w.normal.neighborhood_scale));
    CHECK_CLOSE(w.normal.nx, exact[static_cast<std::size_t>(i) * 2], 1e-15);
    CHECK_CLOSE(w.normal.ny, exact[static_cast<std::size_t>(i) * 2 + 1], 1e-15);
  }
  // Feeding the reported normals back in reproduces the supplied-normal
  // complex bit for bit, exactly as in the k case. (It is NOT bit-identical to
  // passing `exact` instead: 1.5*cos(a) / |1.5*(cos a, sin a)| differs from
  // cos(a) in the last bits, and the builder divides by the same length, so the
  // readback matches the run it came from rather than the ideal input.)
  CHECK(complexes_identical(
      wing_complex(pts, 0.2, kPi / 3.0, scaled, 2),
      wing_complex(pts, 0.2, kPi / 3.0, geometry_normals(geom), 2)));
}

TEST(wing_geometry_outline_is_the_hexagon_of_eqs_3_2_to_3_4) {
  const auto pts = noisy_circle(9, 1.0, 0.1, 11u);
  for (double q : {0.0, 0.25, 1.0}) {
    for (double theta : {0.4, 19.0 * kPi / 40.0, kPi / 2.0}) {
      const auto geom = tdageom::wing_geometry(pts, q, theta, {4.0});
      for (double eps : {0.25, 1.0, 3.5}) {
        for (const auto& w : geom) {
          // Independent re-derivation with the oracle's own rotations.
          const V2 x{w.normal.x, w.normal.y};
          const V2 alpha{w.normal.nx, w.normal.ny};
          const V2 inward = {-alpha.x, -alpha.y};
          const V2 u = vrot(inward, theta);
          const V2 up = vrot(inward, -theta);
          const V2 A = x + (q * eps) * alpha;
          const V2 D = x - (q * eps) * alpha;
          const V2 want[6] = {A, A + eps * u, D + eps * u, D, D + eps * up,
                              A + eps * up};
          for (int v = 0; v < 6; ++v) {
            const double gx =
                x.x + eps * w.outline[static_cast<std::size_t>(v)][0];
            const double gy =
                x.y + eps * w.outline[static_cast<std::size_t>(v)][1];
            CHECK_CLOSE(gx, want[v].x, 1e-14);
            CHECK_CLOSE(gy, want[v].y, 1e-14);
          }
        }
      }
    }
  }
}

TEST(wing_geometry_q0_outline_collapses_to_the_two_wing_segments) {
  const auto pts = circle_points(5, 1.0);
  const auto geom = tdageom::wing_geometry(pts, 0.0, kPi / 3.0,
                                           circle_normals(5));
  for (const auto& w : geom) {
    // A == D == the sample point, so the hexagon is the two segments the q=0
    // birth formula (Eq. 3.10) intersects.
    CHECK(w.outline[0][0] == 0.0 && w.outline[0][1] == 0.0);
    CHECK(w.outline[3][0] == 0.0 && w.outline[3][1] == 0.0);
    CHECK(w.outline[1][0] == w.outline[2][0]);
    CHECK(w.outline[1][1] == w.outline[2][1]);
    CHECK(w.outline[4][0] == w.outline[5][0]);
    CHECK(w.outline[4][1] == w.outline[5][1]);
  }
}

TEST(wing_geometry_reports_both_kappa_clamp_paths) {
  // Path 1: exactly collinear input. fit_circle's normal equations are
  // singular, so no radius exists at all and the PCA tangent takes over.
  std::vector<double> line;
  for (int i = 0; i < 10; ++i) {
    line.push_back(static_cast<double>(i));
    line.push_back(0.0);
  }
  const auto flat = tdageom::wing_geometry(line, 0.3, kPi / 3.0, {4.0});
  for (const auto& w : flat) {
    CHECK(w.normal.source == tdageom::WingNormalSource::kTangent);
    CHECK(std::isinf(w.normal.curvature_radius));
    CHECK(std::isfinite(w.normal.neighborhood_scale));
    CHECK_CLOSE(std::abs(w.normal.ny), 1.0, 1e-6);  // ±e_y
  }

  // Path 2: an arc of radius 1e7 sampled at spacing 1. The fit succeeds, but
  // the radius exceeds kWingCurvatureRadiusRel times the kNN scale, so the
  // clamp fires and the reported radius shows why.
  auto arc = [](double radius, int n) {
    std::vector<double> pts;
    for (int i = 0; i < n; ++i) {
      const double a = (static_cast<double>(i) - 0.5 * (n - 1)) / radius;
      pts.push_back(radius * std::sin(a));
      pts.push_back(radius * (std::cos(a) - 1.0));
    }
    return pts;
  };
  const auto flat_arc = tdageom::wing_geometry(arc(1.0e7, 9), 0.3, kPi / 3.0,
                                               {4.0});
  const auto& mid = flat_arc[4];
  CHECK(mid.normal.source == tdageom::WingNormalSource::kTangent);
  CHECK(std::isfinite(mid.normal.curvature_radius));
  CHECK(mid.normal.curvature_radius >
        tdageom::kWingCurvatureRadiusRel * mid.normal.neighborhood_scale);
  std::printf("  clamp fired at radius %.4e, kNN scale %.4f (ratio %.3e)\n",
              mid.normal.curvature_radius, mid.normal.neighborhood_scale,
              mid.normal.curvature_radius / mid.normal.neighborhood_scale);

  // A curved arc well inside the clamp keeps its osculating normal, so the two
  // paths above are not the only outcome available.
  const auto curved = tdageom::wing_geometry(circle_points(16, 2.0), 0.3,
                                             kPi / 3.0, {4.0});
  for (const auto& w : curved) {
    CHECK(w.normal.source == tdageom::WingNormalSource::kOsculating);
    CHECK_CLOSE(w.normal.curvature_radius, 2.0, 1e-9);
  }
}

TEST(wing_geometry_isolated_point_reports_the_placeholder_normal) {
  // One-point cloud: no neighbours, so there is nothing to estimate and the
  // record says so rather than pretending to a fit.
  const auto geom = tdageom::wing_geometry({0.5, -0.25}, 0.3, kPi / 3.0, {4.0});
  CHECK(geom.size() == 1);
  CHECK(geom[0].normal.source == tdageom::WingNormalSource::kIsolated);
  CHECK(geom[0].normal.nx == 1.0);
  CHECK(geom[0].normal.ny == 0.0);
  CHECK(std::isinf(geom[0].normal.curvature_radius));
  CHECK(std::isinf(geom[0].normal.neighborhood_scale));
}

TEST(wing_geometry_rejects_the_same_inputs_the_builder_rejects) {
  const std::vector<double> pts{0.0, 0.0, 1.0, 0.0};
  const std::vector<double> nrm{1.0, 0.0, 1.0, 0.0};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS(tdageom::wing_geometry(pts, -0.1, kPi / 4.0, nrm));
  CHECK_THROWS(tdageom::wing_geometry(pts, 1.1, kPi / 4.0, nrm));
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, 0.0, nrm));
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, kPi, nrm));
  CHECK_THROWS(tdageom::wing_geometry({0.0, 0.0, nan, 0.0}, 0.2, kPi / 4.0, nrm));
  CHECK_THROWS(tdageom::wing_geometry({0.0, 0.0, 1.0}, 0.2, kPi / 4.0, nrm));
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, kPi / 4.0, {1.0}));      // k < 2
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, kPi / 4.0, {2.5}));      // k not integer
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, kPi / 4.0, {1.0, 0.0, 1.0}));
  CHECK_THROWS(tdageom::wing_geometry(pts, 0.2, kPi / 4.0, {0.0, 0.0, 1.0, 0.0}));
}

TEST(estimate_wing_normals_is_the_flat_projection_of_the_fits) {
  const auto pts = noisy_circle(20, 1.0, 0.2, 3u);
  const auto fits = tdageom::estimate_wing_normal_fits(pts, 5);
  const auto flat = estimate_wing_normals(pts, 5);
  CHECK(flat.size() == fits.size() * 2);
  for (std::size_t i = 0; i < fits.size(); ++i) {
    CHECK(flat[i * 2] == fits[i].nx);
    CHECK(flat[i * 2 + 1] == fits[i].ny);
  }
}

TEST(q0_fast_path_matches_circle_closed_form) {
  const auto a = wv(1, 0, 1, 0);
  const double phi = 0.8;
  const auto b = wv(std::cos(phi), std::sin(phi), std::cos(phi), std::sin(phi));
  for (double theta : {0.3, 0.9, kPi / 2.0}) {
    CHECK_CLOSE(wing_pair_birth(a, b, 0.0, theta),
                wing_circle_closed_form(1.0, phi, 0.0, theta), 1e-9);
  }
}
